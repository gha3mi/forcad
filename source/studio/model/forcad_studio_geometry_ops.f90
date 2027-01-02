module forcad_studio_geometry_ops
    use fordebug, only: debug
    use, intrinsic :: iso_c_binding, only: c_double
    use forcad_core, only: rk, transform_t => transform
    use forcad_studio_core_parameters, only: extract_native_slice,extract_native_boundaries
    use forcad_studio_selection, only: patch_edge_boundaries,edge_total,selection_set_t
    use forcad_studio_core_transforms, only: studio_native_patch
    use forcad_studio_document, only: studio_document_t, record_document_properties
    use forcad_studio_patch_groups, only: count_multipatches, refresh_multipatch, multipatch_contains,split_assembly_member
    use forcad_studio_scene, only: refresh_studio_scene, studio_scene_is_visible, studio_scene_set_visible, copy_studio_material, &
        snapshot_scene_properties,scene_has_entry
    use forcad_studio_labels, only: number_text,integer_text
    implicit none(type, external)
    private

    public :: independent_patch_ids, read_geometry_target, commit_document_transform, commit_patch_range, commit_patch_section, rename_document_patch
    public :: commit_document_visibility,commit_patch_reverse,commit_patch_edge

contains

    subroutine read_geometry_target(document,kind,patch_id,assembly_id,patch_kind,patch_ids,name)
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: kind,patch_id,assembly_id
        integer, intent(out) :: patch_kind
        integer, allocatable, intent(out) :: patch_ids(:)
        character(:), allocatable, intent(out) :: name

        name=''
        patch_kind=kind
        allocate(patch_ids(0))
        if(assembly_id>0)then
            if(assembly_id>count_multipatches(document%multipatches))return
            associate(definition=>document%multipatches%groups(assembly_id)%definition)
                patch_kind=definition%kind
                patch_ids=definition%members
                name=definition%name
            end associate
            return
        end if
        if(assembly_id<0.or.kind<1.or.kind>3.or.patch_id<1)return
        if(.not.document%has_patch(kind,patch_id))return
        patch_ids=[patch_id]
        name=document%patches%patch_name(kind,patch_id)
    end subroutine read_geometry_target

    ! selection_set_t already guarantees uniqueness. Validate the complete
    ! ordered set before allowing a pivot calculation or staging an edit.
    subroutine independent_patch_ids(document,items,kind,ids)
        type(studio_document_t),intent(in) :: document
        type(selection_set_t),intent(in) :: items
        integer,intent(out) :: kind
        integer,allocatable,intent(out) :: ids(:)
        integer :: i

        kind=0
        allocate(ids(items%count()))
        do i=1,size(ids)
            associate(item=>items%at(i))
                if(i==1)kind=item%rank
                if(.not.item%is_patch().or.item%rank/=kind)exit
                if(.not.document%has_patch(kind,item%id))exit
                if(document%in_multipatch(kind,item%id))exit
                ids(i)=item%id
            end associate
        end do
        if(i<=size(ids))then
            kind=0
            deallocate(ids)
            allocate(ids(0))
        end if
    end subroutine independent_patch_ids

    subroutine commit_document_transform(document,patch_kind,patch_ids,assembly_id,transform,changed,error,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        type(studio_document_t), intent(inout) :: document
        integer, intent(in) :: patch_kind,patch_ids(:),assembly_id
        type(transform_t), intent(in) :: transform
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: error
        integer :: i

        changed=.false.
        error='Select a curve, surface, volume or assembly to transform.'
        if(size(patch_ids)==0.or.assembly_id<0)return
        if(assembly_id>0)then
            if(assembly_id>count_multipatches(document%multipatches))return
            call refresh_multipatch(document%multipatches,assembly_id,.false.,catalog=document%patches)
            error='Validate the multipatch and resolve its interfaces before transforming it.'
            associate(assembly=>document%multipatches%groups(assembly_id))
                if(.not.allocated(assembly%native))return
                error='The transform targets do not match the assembly members.'
                if(patch_kind/=assembly%definition%kind.or.size(patch_ids)/=size(assembly%definition%members))return
                if(any(patch_ids/=assembly%definition%members))return
                call document%patches%transform(patch_kind,patch_ids,transform,changed,error, &
                    assembly%native,multipatch_id=assembly_id,diagnostic=diagnostic)
            end associate
        else
            do i=1,size(patch_ids)
                if(document%in_multipatch(patch_kind,patch_ids(i)))then
                    error='Transform the multipatch as a whole or detach its member first.'
                    return
                end if
            end do
            call document%patches%transform(patch_kind,patch_ids,transform,changed,error,diagnostic=diagnostic)
        end if
    end subroutine commit_document_transform

    subroutine remember_volume_appearance(document,ids)
        type(studio_document_t),intent(inout) :: document
        integer,intent(in) :: ids(:)
        integer :: targets(2,size(ids))

        targets(1,:)=3
        targets(2,:)=ids
        call document%patches%bind_appearance(snapshot_scene_properties(document%scene,targets))
    end subroutine remember_volume_appearance

    subroutine commit_patch_reverse(document,kind,source,axis,changed,error)
        type(studio_document_t),intent(inout) :: document
        integer,intent(in) :: kind,source,axis
        logical,intent(out) :: changed
        character(:),allocatable,intent(out) :: error
        integer :: high

        if(document%in_multipatch(kind,source))then
            changed=.false.
            error='Detach the patch from its multipatch before reversing a direction.'
            return
        end if
        call document%patches%reverse(kind,axis,changed,error,patch_id=source)
        if(.not.changed.or.kind/=3)return
        if(.not.scene_has_entry(document%scene,kind,source))return
        high=2*axis
        associate(faces=>document%scene%catalog(kind)%entries(source)%face_ids)
            if(faces(high-1)==faces(high))return
            call remember_volume_appearance(document,[source])
            faces(high-1:high)=faces(high:high-1:-1)
        end associate
    end subroutine commit_patch_reverse

    subroutine commit_patch_range(document,kind,source,axis,lower,upper,splitting,created,error,split_members,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        type(studio_document_t), intent(inout) :: document
        integer, intent(in) :: kind,source,axis
        real(c_double), intent(in) :: lower,upper
        logical, intent(in) :: splitting
        integer, intent(out) :: created
        character(:), allocatable, intent(out) :: error
        integer, allocatable, optional, intent(out) :: split_members(:,:)
        integer :: group,i,low,high,n
        integer,allocatable :: children(:,:),cut_axes(:),changed_ids(:)
        logical :: source_visible
        real(rk) :: bounds(2,3)

        created=0
        error='Select a patch and one of its parameter directions.'
        if(axis<1.or.axis>kind.or..not.document%has_patch(kind,source))return
        if(.not.splitting)then
            if(kind==3)then
                if(.not.document%patches%read_bounds(kind,source,bounds))return
            end if
            call document%patches%extract(kind,axis,lower,upper,created,error,patch_id=source,diagnostic=diagnostic)
            if(len(error)>0.or.created==0)return
            call refresh_studio_scene(document%scene,catalog=document%patches)
            call copy_studio_material(document%scene,kind,source,created)
            if(kind==3)then
                associate(faces=>document%scene%catalog(kind)%entries(created)%face_ids)
                    if(lower>bounds(1,axis))faces(2*axis-1)=0
                    if(upper<bounds(2,axis))faces(2*axis)=0
                end associate
            end if
            return
        end if

        do group=1,count_multipatches(document%multipatches)
            if(.not.multipatch_contains(document%multipatches,group,kind,source))cycle
            call split_assembly_member(document%multipatches,group,source,axis,real(lower,rk),created,error, &
                document%patches,document%meshes,children,diagnostic,cut_axes)
            if(len(error)>0)return
            call document%patches%set_active(kind,created)
            exit
        end do
        if(.not.allocated(children))then
            call document%patches%split(kind,axis,lower,created,error,patch_id=source,diagnostic=diagnostic)
            if(len(error)>0.or.created==0)return
            children=reshape([source,created],[2,1])
            cut_axes=[axis]
        end if

        call refresh_studio_scene(document%scene,catalog=document%patches)
        if(kind==3)then
            ! Only lower children reuse existing IDs. Save the original links
            ! before replacing their high faces with the newly exposed cuts.
            allocate(changed_ids(size(children,2)))
            n=0
            do i=1,size(children,2)
                if(document%scene%catalog(kind)%entries(children(1,i))%face_ids(2*cut_axes(i))==0)cycle
                n=n+1
                changed_ids(n)=children(1,i)
            end do
            if(n>0)call remember_volume_appearance(document,changed_ids(:n))
        end if
        do i=1,size(children,2)
            low=children(1,i)
            high=children(2,i)
            source_visible=studio_scene_is_visible(document%scene,kind,low,catalog=document%patches)
            call copy_studio_material(document%scene,kind,low,high)
            if(kind==3)then
                document%scene%catalog(kind)%entries(low)%face_ids(2*cut_axes(i))=0
                document%scene%catalog(kind)%entries(high)%face_ids(2*cut_axes(i)-1)=0
            end if
            call studio_scene_set_visible(document%scene,kind,high,source_visible,catalog=document%patches)
        end do
        if(present(split_members))call move_alloc(children,split_members)
    end subroutine commit_patch_range

    subroutine commit_patch_edge(document,kind,source,edge,created,error,diagnostic)
        type(studio_document_t), intent(inout) :: document
        integer, intent(in) :: kind,source,edge
        integer, intent(out) :: created
        character(:),allocatable,intent(out) :: error
        type(debug),optional,intent(out) :: diagnostic
        type(studio_native_patch) :: batch(1)
        integer :: sides(2),result_kind
        character(:), allocatable :: name

        created=0
        error='Choose an existing surface or volume edge.'
        if(kind<2.or.kind>3)return
        if(edge<1.or.edge>edge_total(kind).or..not.document%has_patch(kind,source))return
        sides=patch_edge_boundaries(kind,edge)
        call document%patches%copy_geometry(kind,source,batch(1)%geometry)
        call extract_native_boundaries(batch(1)%geometry,sides,error,diagnostic)
        if(len(error)>0)return
        name=document%patches%patch_name(kind,source)//' · Edge '//integer_text(edge)
        call document%patches%publish(batch,[name],result_kind,created,error,operation='edge extraction')
        if(len(error)>0.or.created==0)return
        call refresh_studio_scene(document%scene,catalog=document%patches)
        call copy_studio_material(document%scene,kind,source,created,edge_sides=sides)
    end subroutine commit_patch_edge

    subroutine commit_patch_section(document,kind,source,axis,parameter,created,error,diagnostic)
        type(studio_document_t), intent(inout) :: document
        integer, intent(in) :: kind,source,axis
        real(c_double), intent(in) :: parameter
        integer, intent(out) :: created
        character(:), allocatable, intent(out) :: error
        type(debug), optional, intent(out) :: diagnostic
        type(studio_native_patch) :: sections(1)
        class(*), allocatable :: geometry
        character(*), parameter :: axes='UVW'
        character(:), allocatable :: name
        integer :: result_kind,face
        real(rk) :: bounds(2,3)

        created=0
        error='Select a surface or volume and one of its parameter directions.'
        if(kind<2.or.kind>3.or.axis<1.or.axis>kind)return
        if(.not.document%has_patch(kind,source))return
        face=0
        if(kind==3)then
            if(.not.document%patches%read_bounds(kind,source,bounds))return
            if(parameter==bounds(1,axis))face=2*axis-1
            if(parameter==bounds(2,axis))face=2*axis
        end if
        call document%patches%copy_geometry(kind,source,geometry)
        if(.not.allocated(geometry))return
        call extract_native_slice(geometry,axis,real(parameter,rk),sections(1)%geometry,error,diagnostic)
        if(len(error)>0)return
        name=document%patches%patch_name(kind,source)//' · '//axes(axis:axis)//' = '//number_text(parameter)
        call document%patches%publish(sections,[name],result_kind,created,error,operation='section extraction')
        if(len(error)>0.or.created==0)return
        call refresh_studio_scene(document%scene,catalog=document%patches)
        if(kind==3)call copy_studio_material(document%scene,kind,source,created,section_face=face)
    end subroutine commit_patch_section

    subroutine rename_document_patch(document,kind,variant,name,changed,error)
        type(studio_document_t), intent(inout) :: document
        integer, intent(in) :: kind,variant
        character(*), intent(in) :: name
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: error

        changed=.false.
        error='That patch is unavailable in this project.'
        if(.not.document%has_patch(kind,variant))return
        error=''
        if(trim(adjustl(name))==document%patches%patch_name(kind,variant))return
        call document%patches%rename(kind,variant,name,error)
        changed=len(error)==0
    end subroutine rename_document_patch

    subroutine commit_document_visibility(document,visible,changed,error,patches,meshes)
        type(studio_document_t), intent(inout) :: document
        logical, intent(in) :: visible
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: error
        integer, intent(in), optional :: patches(:,:),meshes(:)
        integer, allocatable :: patch_changes(:,:),mesh_changes(:)
        integer :: i,kind,id,npatches,nmeshes

        changed=.false.
        error=''
        npatches=0
        nmeshes=0
        if(present(patches))then
            allocate(patch_changes(2,size(patches,2)))
            do i=1,size(patches,2)
                kind=patches(1,i)
                id=patches(2,i)
                if(.not.document%has_patch(kind,id))cycle
                if(studio_scene_is_visible(document%scene,kind,id,catalog=document%patches).eqv.visible)cycle
                npatches=npatches+1
                patch_changes(:,npatches)=[kind,id]
            end do
        else
            allocate(patch_changes(2,0))
        end if
        if(present(meshes))then
            allocate(mesh_changes(size(meshes)))
            do i=1,size(meshes)
                id=meshes(i)
                if(id<1.or.id>document%mesh_count())cycle
                if(document%meshes(id)%visible.eqv.visible)cycle
                nmeshes=nmeshes+1
                mesh_changes(nmeshes)=id
            end do
        else
            allocate(mesh_changes(0))
        end if
        if(npatches+nmeshes==0)return

        if(.not.record_document_properties(document,'Visibility',patches=patch_changes(:,:npatches),meshes=mesh_changes(:nmeshes)))then
            error='Could not record visibility in the edit history.'
            return
        end if
        if(npatches>0)then
            call refresh_studio_scene(document%scene,catalog=document%patches)
            do i=1,npatches
                kind=patch_changes(1,i)
                id=patch_changes(2,i)
                document%scene%catalog(kind)%entries(id)%visible=visible
            end do
            call refresh_studio_scene(document%scene,catalog=document%patches)
        end if
        do i=1,nmeshes
            document%meshes(mesh_changes(i))%visible=visible
        end do
        changed=.true.
    end subroutine commit_document_visibility
end module forcad_studio_geometry_ops

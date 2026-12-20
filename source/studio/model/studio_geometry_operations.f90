module studio_geometry_operations
    use fordebug, only: debug
    use, intrinsic :: iso_c_binding, only: c_double
    use studio_forcad, only: rk, affine_transform_t, extract_native_slice, studio_native_patch
    use studio_document, only: studio_document_t, document_has_patch, document_mesh_count, &
        record_document_properties
    use studio_single_patch, only: commit_patch_transform, single_patch_name, &
        rename_single_patch, commit_single_patch_split, commit_single_patch_extract, &
        copy_single_patch_geometry, publish_native_patches,set_active_patch,commit_single_patch_reverse,read_single_patch_bounds
    use studio_multipatch_collection, only: count_multipatches, refresh_multipatch, multipatch_contains,split_assembly_member
    use studio_scene, only: refresh_studio_scene, studio_scene_is_visible, studio_scene_set_visible, copy_studio_material, &
        snapshot_scene_properties,scene_has_entry
    use studio_presentation_text, only: number_text
    implicit none(type, external)
    private

    public :: read_geometry_target, commit_document_transform, commit_patch_range, commit_patch_section, rename_document_patch
    public :: commit_document_visibility,commit_patch_reverse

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
        if(.not.document_has_patch(document,kind,patch_id))return
        patch_ids=[patch_id]
        name=document%patches%patch_name(kind,patch_id)
    end subroutine read_geometry_target

    subroutine commit_document_transform(document,patch_kind,patch_ids,assembly_id,transform,changed,error,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        type(studio_document_t), intent(inout) :: document
        integer, intent(in) :: patch_kind,patch_ids(:),assembly_id
        type(affine_transform_t), intent(in) :: transform
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: error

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
                call commit_patch_transform(patch_kind,patch_ids,transform,changed,error, &
                    assembly%native,multipatch_id=assembly_id,catalog=document%patches,diagnostic=diagnostic)
            end associate
        else
            call commit_patch_transform(patch_kind,patch_ids,transform,changed,error,catalog=document%patches,diagnostic=diagnostic)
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

        call commit_single_patch_reverse(kind,axis,changed,error,catalog=document%patches,patch_id=source)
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
        if(axis<1.or.axis>kind.or..not.document_has_patch(document,kind,source))return
        if(.not.splitting)then
            if(kind==3)then
                if(.not.read_single_patch_bounds(kind,source,document%patches,bounds))return
            end if
            call commit_single_patch_extract(kind,axis,lower,upper,created,error,catalog=document%patches,patch_id=source,diagnostic=diagnostic)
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
            call set_active_patch(kind,created,catalog=document%patches)
            exit
        end do
        if(.not.allocated(children))then
            call commit_single_patch_split(kind,axis,lower,created,error,catalog=document%patches,patch_id=source,diagnostic=diagnostic)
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
        if(.not.document_has_patch(document,kind,source))return
        face=0
        if(kind==3)then
            if(.not.read_single_patch_bounds(kind,source,document%patches,bounds))return
            if(parameter==bounds(1,axis))face=2*axis-1
            if(parameter==bounds(2,axis))face=2*axis
        end if
        call copy_single_patch_geometry(kind,source,geometry,catalog=document%patches)
        if(.not.allocated(geometry))return
        call extract_native_slice(geometry,axis,real(parameter,rk),sections(1)%geometry,error,diagnostic)
        if(len(error)>0)return
        name=single_patch_name(kind,source,catalog=document%patches)//' · '//axes(axis:axis)//' = '//number_text(parameter)
        call publish_native_patches(sections,[name],result_kind,created,error,operation='section extraction',catalog=document%patches)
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
        if(.not.document_has_patch(document,kind,variant))return
        error=''
        if(trim(adjustl(name))==single_patch_name(kind,variant,catalog=document%patches))return
        call rename_single_patch(kind,variant,name,error,catalog=document%patches)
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
                if(.not.document_has_patch(document,kind,id))cycle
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
                if(id<1.or.id>document_mesh_count(document))cycle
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
end module studio_geometry_operations

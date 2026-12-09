! Scene links, native validation snapshots, and Undo for multipatch definitions.
module studio_multipatch_collection
    use fordebug, only: debug
    use forcad, only: rk,nurbs_multipatch_volume,multipatch_connection,nurbs_volume
    use, intrinsic :: iso_fortran_env, only: int64
    use studio_multipatch, only: multipatch_draft, multipatch_join, multipatch_result, inspect_multipatch
    use studio_single_patch, only: single_patch_revision, single_patch_mesh_revision, next_patch_revision, usable_undo_stamp, &
        studio_native_patch, publish_native_patches, single_patch_undo_stamp, undo_single_patch, studio_patch_catalog, &
        studio_patch_replay,redo_single_patch,release_patch_replay,commit_native_patch_edits,patch_history_project, &
        staged_patch_view,staged_patch_validator,validate_native_patch_preview,commit_patch_transform
    use studio_presentation_text, only: integer_text
    use studio_linked_construction, only: linked_recipe_t,capture_linked_recipe,linked_recipe_status, &
        linked_current,joined_face_operation
    use studio_selection, only: selection_target_t,selection_patch
    use studio_forcad, only: joined_cells_match,native_patch_kind,affine_transform_t
    use studio_mesh, only: studio_mesh_t, build_planned_volume_mesh
    use studio_history_storage, only: empty_history_blob,history_blob,release_history_blob
    use studio_multipatch_stream, only: save_group_history,load_group_history
    implicit none(type, external)
    private
    integer, parameter :: created=1, revised=2, removed=3

    type :: multipatch_entry
        type(multipatch_draft) :: definition
        type(multipatch_result) :: validation
        class(*), allocatable :: native
        integer(int64), allocatable :: revisions(:)
    end type multipatch_entry

    type :: multipatch_edit
        integer :: action=0,index=0
        integer(int64) :: stamp=0_int64, batch_stamp=0_int64
        type(history_blob) :: previous=empty_history_blob
    end type multipatch_edit

    type, public :: multipatch_replay
        type(multipatch_edit), private :: edit
        type(history_blob), private :: displaced=empty_history_blob
        type(studio_patch_replay), private :: patches
    end type multipatch_replay

    type, public :: multipatch_collection
        type(multipatch_entry), allocatable :: groups(:)
        type(multipatch_edit), allocatable, private :: history(:)
    end type multipatch_collection

    type :: staged_group_check
        type(multipatch_result) :: validation
        class(*),allocatable :: native
    end type staged_group_check

    type,extends(staged_patch_validator) :: assembly_edit_validator
        type(multipatch_collection),pointer :: collection=>null()
        type(staged_group_check),allocatable :: groups(:)
        integer :: primary=0
    contains
        procedure :: check=>check_staged_assembly_edits
        procedure :: rebuild_joined=>stage_joined_extension
    end type assembly_edit_validator

    public :: append_staged_groups
    public :: extend_assembly_face,publish_assembly_extension,attach_multipatch_revision,split_assembly_member
    public :: count_multipatches, save_multipatch, remove_multipatch, refresh_multipatch, multipatch_validation_current
    public :: multipatch_undo_stamp, undo_multipatch, multipatch_contains
    public :: publish_multipatch_volume
    interface publish_multipatch_volume
        module procedure publish_constructed_assembly
    end interface
    public :: restore_multipatch_definitions, publish_constructed_assembly, move_multipatch_collection
    public :: redo_multipatch,release_multipatch_replay,clear_multipatch_history,multipatch_construction_stamp
    public :: append_multipatch_definitions,truncate_multipatches
    public :: erase_multipatch_definitions,insert_multipatch_definitions
    public :: commit_multipatch_patch_edits, validate_multipatch_patch_edits,commit_assembly_aware_transform
    public :: joined_extension_group
contains
    subroutine commit_multipatch_patch_edits(collection,id,kind,targets,candidates,operation,catalog,changed,error,preserve_mesh)
        type(multipatch_collection),target,intent(inout) :: collection
        integer, intent(in) :: id,kind,targets(:)
        type(studio_native_patch), intent(inout) :: candidates(:)
        character(*), intent(in) :: operation
        type(studio_patch_catalog), intent(inout) :: catalog
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: error
        logical, intent(in), optional :: preserve_mesh
        type(assembly_edit_validator) :: validator

        validator%collection=>collection
        validator%primary=id
        call commit_native_patch_edits(kind,targets,candidates,id,changed,error,catalog,operation,preserve_mesh,validator)
        if(changed)call publish_validated_groups(collection,catalog,validator)
    end subroutine commit_multipatch_patch_edits

    subroutine commit_assembly_aware_transform(collection,id,kind,targets,transform,catalog,changed,error)
        type(multipatch_collection),target,intent(inout) :: collection
        integer,intent(in) :: id,kind,targets(:)
        type(affine_transform_t),intent(in) :: transform
        type(studio_patch_catalog),intent(inout) :: catalog
        logical,intent(out) :: changed
        character(:),allocatable,intent(out) :: error
        type(assembly_edit_validator) :: validator

        changed=.false.
        error='Select a curve, surface, volume or assembly to transform.'
        if(size(targets)==0.or.id<0.or.id>count_multipatches(collection))return
        validator%collection=>collection
        validator%primary=id
        if(id>0)then
            call refresh_multipatch(collection,id,.false.,catalog)
            associate(assembly=>collection%groups(id))
                error='Validate the multipatch and resolve its interfaces before transforming it.'
                if(.not.allocated(assembly%native))return
                error='The transform targets do not match the assembly members.'
                if(kind/=assembly%definition%kind.or.size(targets)/=size(assembly%definition%members))return
                if(any(targets/=assembly%definition%members))return
                call commit_patch_transform(kind,targets,transform,changed,error,assembly%native,id,catalog,validator)
            end associate
        else if(count_multipatches(collection)>0)then
            call commit_patch_transform(kind,targets,transform,changed,error,catalog=catalog,validator=validator)
        else
            call commit_patch_transform(kind,targets,transform,changed,error,catalog=catalog)
        end if
        if(changed)call publish_validated_groups(collection,catalog,validator)
    end subroutine commit_assembly_aware_transform

    subroutine publish_validated_groups(collection,catalog,validator)
        type(multipatch_collection),intent(inout) :: collection
        type(studio_patch_catalog),intent(in) :: catalog
        type(assembly_edit_validator),intent(inout) :: validator
        integer :: group,i

        if(.not.allocated(validator%groups))return
        do group=1,size(validator%groups)
            if(.not.allocated(validator%groups(group)%native))cycle
            associate(entry=>collection%groups(group),checked=>validator%groups(group))
                entry%validation=checked%validation
                call move_alloc(checked%native,entry%native)
                entry%revisions=[(single_patch_revision(entry%definition%kind,entry%definition%members(i),catalog), &
                    i=1,size(entry%definition%members))]
            end associate
        end do
    end subroutine publish_validated_groups

    subroutine check_staged_assembly_edits(self,catalog,patches,error)
        class(assembly_edit_validator),intent(inout) :: self
        type(studio_patch_catalog),intent(in) :: catalog
        type(staged_patch_view),intent(in) :: patches(:)
        character(:),allocatable,intent(out) :: error
        integer :: group,i,rank
        logical :: affected

        error=''
        allocate(self%groups(count_multipatches(self%collection)))
        do group=1,size(self%groups)
            associate(definition=>self%collection%groups(group)%definition,checked=>self%groups(group))
                rank=definition%kind
                affected=group==self%primary
                if(.not.affected.and.allocated(definition%joins))then
                    do i=1,size(definition%joins)
                        associate(join=>definition%joins(i))
                            if(join%continuity<0)cycle
                            if(.not.any(patches%kind==rank.and.(patches%id==join%patch_a.or.patches%id==join%patch_b)))cycle
                        end associate
                        affected=.true.
                        exit
                    end do
                end if
                if(.not.affected)cycle
                call inspect_multipatch(definition,checked%validation,checked%native,catalog=catalog,staged=patches)
                if(checked%validation%valid)cycle
                error=rejected_join_edit(definition,checked%validation)
                return
            end associate
        end do
    end subroutine check_staged_assembly_edits

    subroutine stage_joined_extension(self,catalog,source_id,side,result_id,source,vector,result,error)
        class(assembly_edit_validator),intent(inout) :: self
        type(studio_patch_catalog),intent(in) :: catalog
        integer,intent(in) :: source_id,side,result_id
        class(*),intent(in) :: source
        real(rk),intent(in) :: vector(3)
        class(*),allocatable,intent(out) :: result
        character(:),allocatable,intent(out) :: error
        type(nurbs_volume) :: solid
        type(debug) :: diagnostic
        type(multipatch_result) :: checked
        class(*),allocatable :: refreshed
        integer :: group,source_member,result_member

        error='The original linked extension seam is missing or ambiguous.'
        group=joined_extension_group(self%collection,source_id,side,result_id)
        if(group<=0)return
        associate(entry=>self%collection%groups(group))
            source_member=findloc(entry%definition%members,source_id,dim=1)
            result_member=findloc(entry%definition%members,result_id,dim=1)
            if(min(source_member,result_member)<1)return
            select type(source)
            type is(nurbs_volume)
                if(entry_validation_current(entry,catalog).and.allocated(entry%native))then
                    select type(native=>entry%native)
                    type is(nurbs_multipatch_volume)
                        call native%prepare_joined_face_update(source_member,side,result_member,source,vector,solid,diagnostic)
                    class default
                        return
                    end select
                else
                    call inspect_multipatch(entry%definition,checked,refreshed,catalog=catalog)
                    if(.not.checked%valid.or..not.allocated(refreshed))return
                    select type(native=>refreshed)
                    type is(nurbs_multipatch_volume)
                        call native%prepare_joined_face_update(source_member,side,result_member,source,vector,solid,diagnostic)
                    class default
                        return
                    end select
                end if
            class default
                return
            end select
        end associate
        error='The linked extension could not keep its original seam and outward displacement.'
        if(.not.diagnostic%ok)return
        allocate(result,source=solid)
        error=''
    end subroutine stage_joined_extension

    integer function joined_extension_group(collection,source_id,side,result_id) result(group)
        type(multipatch_collection),intent(in) :: collection
        integer,intent(in) :: source_id,side,result_id
        integer :: i,join

        group=0
        do i=1,count_multipatches(collection)
            associate(definition=>collection%groups(i)%definition)
                if(definition%kind/=3.or..not.allocated(definition%joins))cycle
                do join=1,size(definition%joins)
                    associate(seam=>definition%joins(join))
                        if(seam%patch_a/=source_id.or.seam%side_a/=side.or. &
                            seam%patch_b/=result_id.or.seam%side_b/=5)cycle
                    end associate
                    if(group/=0)then
                        group=-1
                        return
                    end if
                    group=i
                end do
            end associate
        end do
    end function joined_extension_group

    subroutine validate_multipatch_patch_edits(collection,id,kind,targets,candidates,catalog,error)
        type(multipatch_collection),target,intent(in) :: collection
        integer,intent(in) :: id,kind,targets(:)
        type(studio_native_patch),intent(inout) :: candidates(:)
        type(studio_patch_catalog),intent(in) :: catalog
        character(:),allocatable,intent(out) :: error
        type(assembly_edit_validator) :: validator

        validator%collection=>collection
        validator%primary=id
        call validate_native_patch_preview(kind,targets,candidates,catalog,validator,error)
    end subroutine validate_multipatch_patch_edits

    function rejected_join_edit(definition,checked) result(error)
        type(multipatch_draft),intent(in) :: definition
        type(multipatch_result),intent(in) :: checked
        character(:),allocatable :: error
        integer :: join

        error='The edit would violate a join in '//definition%name//'.'
        do join=1,size(checked%joins)
            if(checked%joins(join)%valid)cycle
            error=error//' Join '//integer_text(join)//' · '//checked%joins(join)%message
            exit
        end do
    end function rejected_join_edit

    subroutine move_multipatch_collection(source,destination)
        type(multipatch_collection), intent(inout) :: source
        type(multipatch_collection), intent(out) :: destination

        call move_alloc(source%groups,destination%groups)
        call move_alloc(source%history,destination%history)
    end subroutine move_multipatch_collection

    subroutine restore_multipatch_definitions(collection,definitions,catalog,meshes)
        type(studio_mesh_t), intent(inout), optional :: meshes(:)
        type(multipatch_collection), intent(out) :: collection
        type(multipatch_draft), intent(in) :: definitions(:)
        type(studio_patch_catalog), intent(in), optional :: catalog
        integer :: i

        allocate(collection%groups(size(definitions)))
        do i=1,size(definitions)
            collection%groups(i)%definition=definitions(i)
            call update_entry(collection%groups(i),.true.,catalog)
            call refresh_mesh_links(collection%groups(i)%definition,meshes)
        end do
    end subroutine restore_multipatch_definitions

    integer function count_multipatches(collection) result(n)
        type(multipatch_collection), intent(in) :: collection
        n=0
        if(allocated(collection%groups))n=size(collection%groups)
    end function count_multipatches

    logical function multipatch_contains(collection,id,kind,variant) result(included)
        type(multipatch_collection), intent(in) :: collection
        integer, intent(in) :: id,kind,variant
        included=.false.
        if(id<1.or.id>count_multipatches(collection))return
        associate(definition=>collection%groups(id)%definition)
            included=definition%kind==kind.and.any(definition%members==variant)
        end associate
    end function multipatch_contains

    logical function entry_validation_current(entry,catalog) result(current)
        type(multipatch_entry), intent(in) :: entry
        type(studio_patch_catalog), intent(in), optional :: catalog
        integer :: i

        current=.false.
        if(.not.allocated(entry%revisions).or..not.allocated(entry%definition%members))return
        if(size(entry%revisions)/=size(entry%definition%members))return
        do i=1,size(entry%revisions)
            if(entry%revisions(i)/=single_patch_revision(entry%definition%kind,entry%definition%members(i),catalog))return
        end do
        current=.true.
    end function entry_validation_current

    logical function multipatch_validation_current(collection,id,catalog) result(current)
        type(multipatch_collection), intent(in) :: collection
        integer, intent(in) :: id
        type(studio_patch_catalog), intent(in), optional :: catalog

        current=.false.
        if(id<1.or.id>count_multipatches(collection))return
        current=entry_validation_current(collection%groups(id),catalog)
    end function multipatch_validation_current

    subroutine update_entry(entry,force,catalog)
        type(multipatch_entry), intent(inout) :: entry
        logical, intent(in) :: force
        type(studio_patch_catalog), intent(in), optional :: catalog
        integer :: i

        if(.not.force)then
            if(entry_validation_current(entry,catalog))return
        end if
        associate(definition=>entry%definition)
            call inspect_multipatch(definition,entry%validation,entry%native,catalog=catalog)
            if(allocated(definition%members))then
                entry%revisions=[(single_patch_revision(definition%kind,definition%members(i),catalog), &
                    i=1,size(definition%members))]
            else if(allocated(entry%revisions))then
                deallocate(entry%revisions)
            end if
        end associate
    end subroutine update_entry

    subroutine refresh_multipatch(collection,id,force,catalog)
        type(multipatch_collection), intent(inout) :: collection
        integer, intent(in) :: id
        logical, intent(in) :: force
        type(studio_patch_catalog), intent(in), optional :: catalog
        if(id<1.or.id>count_multipatches(collection))return
        call update_entry(collection%groups(id),force,catalog)
    end subroutine refresh_multipatch

    subroutine remember(collection,edit)
        type(multipatch_collection), intent(inout) :: collection
        type(multipatch_edit), intent(in) :: edit

        if(.not.allocated(collection%history))allocate(collection%history(0))
        collection%history=[collection%history,edit]
    end subroutine remember

    subroutine save_multipatch(collection,id,definition,error,catalog,meshes)
        type(multipatch_collection), intent(inout) :: collection
        type(studio_mesh_t), intent(inout), optional :: meshes(:)
        integer, intent(inout) :: id
        type(multipatch_draft), intent(in) :: definition
        character(:), allocatable, intent(out) :: error
        type(studio_patch_catalog), intent(inout), optional :: catalog
        type(multipatch_entry) :: entry
        type(multipatch_edit) :: edit
        integer :: n,i

        n=count_multipatches(collection)
        error='Select a valid multipatch.'
        if(id<0.or.id>n)return
        if(.not.allocated(definition%name).or..not.allocated(definition%members))return
        error='Enter a name for the multipatch.'
        if(len_trim(definition%name)==0)return
        do i=1,n
            if(i==id)cycle
            if(collection%groups(i)%definition%name/=trim(definition%name))cycle
            error='A multipatch already uses this name.'
            return
        end do
        entry%definition=definition
        entry%definition%name=trim(definition%name)
        call update_entry(entry,.true.,catalog)
        if(.not.entry%validation%valid)then
            error=entry%validation%message
            return
        end if
        call store_entry(collection,id,entry,edit,error,catalog,meshes)
    end subroutine save_multipatch

    subroutine publish_constructed_assembly(collection,name,patches,names,joins,id,error,mesh_samples,mesh,catalog)
        type(multipatch_collection), intent(inout) :: collection
        character(*), intent(in) :: name,names(:)
        type(studio_native_patch), intent(in) :: patches(:)
        type(multipatch_join), intent(in) :: joins(:)
        integer, intent(out) :: id
        character(:), allocatable, intent(out) :: error
        type(studio_patch_catalog), intent(inout), optional :: catalog
        type(multipatch_entry) :: entry
        type(multipatch_edit) :: edit
        integer :: first,last,kind,i
        integer :: resolution(3,size(patches))
        integer, optional, intent(in) :: mesh_samples(3)
        type(studio_mesh_t), optional, intent(out) :: mesh

        id=0
        error='Enter a name for the multipatch.'
        if(len_trim(name)==0)return
        do i=1,count_multipatches(collection)
            if(collection%groups(i)%definition%name/=trim(name))cycle
            error='A multipatch already uses the name '//trim(name)//'. Ask for a different name.'
            return
        end do

        ! Validate the complete native group before publishing any catalog rows.
        if(size(patches)<2.or.size(names)/=size(patches))then
            error='An assembly requires at least two named patches.'
            return
        end if
        if(any([(.not.allocated(patches(i)%geometry),i=1,size(patches))]))then
            error='A construction patch is unavailable.'
            return
        end if
        kind=native_patch_kind(patches(1)%geometry)
        if(any([(native_patch_kind(patches(i)%geometry)/=kind,i=2,size(patches))]))then
            error='Assembly members must have the same dimension.'
            return
        end if
        if(present(mesh_samples).and.kind/=3)then
            error='A stitched hex mesh requires volume patches.'
            return
        end if
        entry%definition%kind=kind
        entry%definition%name=trim(name)
        entry%definition%members=[(i,i=1,size(patches))]
        entry%definition%joins=joins
        call inspect_multipatch(entry%definition,entry%validation,entry%native,patches)
        if(.not.entry%validation%valid)then
            error=entry%validation%message
            return
        end if

        ! Sample the approved mesh before either object enters the project.
        resolution=4
        if(present(mesh_samples).and.present(mesh))then
            call build_planned_volume_mesh(mesh_samples,joins,entry%native,mesh,error)
            if(len(error)>0)return
            resolution=7
        end if
        call publish_native_patches(patches,names,kind,last,error,resolutions=resolution, &
            operation='multipatch construction',catalog=catalog)
        if(len(error)>0)return
        first=last-size(patches)+1
        entry%definition%members=entry%definition%members+first-1
        entry%definition%joins%patch_a=entry%definition%joins%patch_a+first-1
        entry%definition%joins%patch_b=entry%definition%joins%patch_b+first-1
        entry%revisions=[(single_patch_revision(kind,i,catalog=catalog),i=first,last)]
        edit%batch_stamp=single_patch_undo_stamp(catalog=catalog)
        call store_entry(collection,id,entry,edit,error,catalog)
        if(len(error)>0)return
        if(present(mesh_samples).and.present(mesh))then
            mesh%group=id
            mesh%name=trim(name)//' · Hex mesh'
            mesh%source_group=trim(name)
            mesh%parts%variant=collection%groups(id)%definition%members
            mesh%parts%revision=[(single_patch_mesh_revision(kind,i,catalog=catalog),i=first,last)]
            mesh%construction_stamp=multipatch_undo_stamp(collection,catalog)
        end if
    end subroutine publish_constructed_assembly

    subroutine split_assembly_member(collection,group,source,axis,value,created,error,catalog,meshes,children)
        use forcad, only: nurbs_multipatch_curve,nurbs_multipatch_surface,nurbs_curve,nurbs_surface
        use studio_single_patch, only: single_patch_name,studio_patch_resolution
        type(multipatch_collection),intent(inout) :: collection
        integer,intent(in) :: group,source,axis
        real(rk),intent(in) :: value
        integer,intent(out) :: created
        character(:),allocatable,intent(out) :: error
        type(studio_patch_catalog),intent(inout) :: catalog
        type(studio_mesh_t),intent(inout),optional :: meshes(:)
        integer,allocatable,intent(out) :: children(:,:)
        class(*),allocatable :: native
        type(multipatch_draft) :: definition
        type(multipatch_connection) :: c
        type(history_blob) :: previous
        type(studio_native_patch),allocatable :: pieces(:)
        integer,allocatable :: upper(:),ids(:),resolution(:,:)
        character(:),allocatable :: names(:),label
        integer :: member,n,added,njoin,i,j,part,id,other,maxlen,kind,last
        type(nurbs_curve) :: curve
        type(nurbs_surface) :: surface
        type(nurbs_volume) :: volume

        created=0
        error='Choose a member of a valid assembly.'
        if(group<1.or.group>count_multipatches(collection))return
        call refresh_multipatch(collection,group,.false.,catalog)
        associate(entry=>collection%groups(group))
            if(.not.entry%validation%valid.or..not.allocated(entry%native))return
            definition=entry%definition
            member=findloc(definition%members,source,dim=1)
            if(member==0)return
            error='ForCAD could not split the assembly. Check the parameter, propagated cut, wrapping and interface continuity.'
            select type(original=>entry%native)
            type is(nurbs_multipatch_curve)
                allocate(nurbs_multipatch_curve::native)
                select type(native)
                type is(nurbs_multipatch_curve)
                    call original%split_member_copy(member,axis,value,native,upper)
                    if(.not.native%err%ok)return
                    njoin=native%get_nconnection()
                end select
            type is(nurbs_multipatch_surface)
                allocate(nurbs_multipatch_surface::native)
                select type(native)
                type is(nurbs_multipatch_surface)
                    call original%split_member_copy(member,axis,value,native,upper)
                    if(.not.native%err%ok)return
                    njoin=native%get_nconnection()
                end select
            type is(nurbs_multipatch_volume)
                allocate(nurbs_multipatch_volume::native)
                select type(native)
                type is(nurbs_multipatch_volume)
                    call original%split_member_copy(member,axis,value,native,upper)
                    if(.not.native%err%ok)return
                    njoin=native%get_nconnection()
                end select
            class default
                return
            end select
        end associate
        n=size(upper)
        added=count(upper>0)
        kind=definition%kind
        allocate(ids(2*added),resolution(3,2*added),pieces(2*added),children(2,added))
        maxlen=1
        do i=1,n
            if(upper(i)==0)cycle
            id=definition%members(i)
            do other=1,count_multipatches(collection)
                if(other==group)cycle
                if(multipatch_contains(collection,other,kind,id))then
                    error='A patch affected by this split belongs to another assembly. Resolve the shared membership first.'
                    return
                end if
            end do
            label=single_patch_name(kind,id,catalog)
            maxlen=max(maxlen,len(label)+len(' · Upper'))
        end do
        allocate(character(maxlen)::names(2*added))
        do i=1,n
            if(upper(i)==0)cycle
            j=upper(i)-n
            id=definition%members(i)
            children(:,j)=[id,catalog%patch_count(kind)+j]
            ids(j)=id
            ids(added+j)=0
            names(j)=single_patch_name(kind,id,catalog)
            names(added+j)=trim(names(j))//' · Upper'
            resolution(:,j)=studio_patch_resolution(kind,id,catalog)
            resolution(:,added+j)=resolution(:,j)
            do part=0,1
                id=merge(i,upper(i),part==0)
                select type(native)
                type is(nurbs_multipatch_curve)
                    curve=native%get_patch(id)
                    allocate(pieces(j+added*part)%geometry,source=curve)
                type is(nurbs_multipatch_surface)
                    surface=native%get_patch(id)
                    allocate(pieces(j+added*part)%geometry,source=surface)
                type is(nurbs_multipatch_volume)
                    volume=native%get_patch(id)
                    allocate(pieces(j+added*part)%geometry,source=volume)
                end select
            end do
        end do
        definition%members=[definition%members,children(2,:)]
        if(allocated(definition%joins))deallocate(definition%joins)
        allocate(definition%joins(njoin))
        do i=1,njoin
            select type(native)
            type is(nurbs_multipatch_curve)
                c=native%get_connection(i)
            type is(nurbs_multipatch_surface)
                c=native%get_connection(i)
            type is(nurbs_multipatch_volume)
                c=native%get_connection(i)
            end select
            associate(join=>definition%joins(i))
                join%patch_a=definition%members(c%get_patch_a())
                join%patch_b=definition%members(c%get_patch_b())
                join%side_a=c%get_side_a()
                join%side_b=c%get_side_b()
                join%continuity=c%get_continuity()
                join%reverse=c%is_reversed()
                join%swap=c%is_swapped()
                join%flip=c%is_flipped([1,2])
                join%geometric=c%is_geometric()
                if(join%geometric)join%reparameterization=c%get_reparameterization()
            end associate
        end do
        deallocate(native)
        error='Could not save the assembly topology for Undo.'
        if(.not.save_group_history([collection%groups(group)%definition],previous,patch_history_project(catalog)))return
        call publish_native_patches(pieces,names,kind,last,error,resolutions=resolution,operation='split assembly',catalog=catalog,replace_ids=ids)
        if(len(error)>0)then
            call release_history_blob(previous)
            return
        end if
        call attach_multipatch_revision(collection,group,definition,single_patch_undo_stamp(catalog=catalog),previous,catalog,meshes)
        created=children(2,upper(member)-n)
    end subroutine split_assembly_member

    subroutine extend_assembly_face(collection,group,source,side,vector,name,created,error,catalog,meshes,preview,preview_join, &
        linked,preview_link)
        type(multipatch_collection),intent(inout) :: collection
        integer,intent(in) :: group,source,side
        real(rk),intent(in) :: vector(3)
        character(*),intent(in) :: name
        integer,intent(out) :: created
        character(:),allocatable,intent(out) :: error
        type(studio_patch_catalog),intent(inout) :: catalog
        type(studio_mesh_t),intent(inout),optional :: meshes(:)
        type(studio_native_patch),intent(out),optional :: preview
        type(multipatch_join),intent(out),optional :: preview_join
        logical,intent(in),optional :: linked
        type(linked_recipe_t),intent(out),optional :: preview_link
        type(linked_recipe_t) :: recipe
        type(debug) :: diagnostic
        type(nurbs_volume) :: addition
        type(multipatch_connection) :: connection
        type(multipatch_join) :: join
        type(studio_native_patch) :: patches(1)
        integer :: member

        created=0
        error='Choose an exterior face of a volume in the target assembly.'
        if(len_trim(name)==0.or..not.multipatch_contains(collection,group,3,source))return
        call refresh_multipatch(collection,group,.false.,catalog)
        associate(entry=>collection%groups(group))
            if(.not.entry%validation%valid.or..not.allocated(entry%native))return
            select type(native=>entry%native)
            type is(nurbs_multipatch_volume)
                member=findloc(entry%definition%members,source,dim=1)
                call native%prepare_face_extension(member,side,vector,addition,connection,diagnostic)
            class default
                return
            end select
        end associate
        error='ForCAD could not extend this face. Choose an unconnected exterior face and a displacement pointing out of the volume.'
        if(.not.diagnostic%ok)return
        if(present(linked))then
            if(linked)then
                call capture_linked_recipe(catalog,joined_face_operation,[selection_target_t(selection_patch,source,3)], &
                    recipe,error,vector=vector,axis=side)
                if(len(error)>0)return
            end if
        end if
        allocate(patches(1)%geometry,source=addition)
        join%patch_a=source
        join%side_a=connection%get_side_a()
        join%side_b=connection%get_side_b()
        join%continuity=connection%get_continuity()
        join%reverse=connection%is_reversed()
        join%swap=connection%is_swapped()
        join%flip=connection%is_flipped([1,2])
        if(present(preview))then
            call move_alloc(patches(1)%geometry,preview%geometry)
            if(present(preview_join))preview_join=join
            if(present(preview_link))preview_link=recipe
            error=''
            return
        end if
        if(allocated(recipe%profiles))then
            call publish_assembly_extension(collection,group,patches,[trim(name)],join,created,error,catalog,meshes,link=recipe)
        else
            call publish_assembly_extension(collection,group,patches,[trim(name)],join,created,error,catalog,meshes)
        end if
    end subroutine extend_assembly_face

    subroutine publish_assembly_extension(collection,group,patches,names,new_join,created,error,catalog,meshes,link)
        type(multipatch_collection),intent(inout) :: collection
        integer,intent(in) :: group
        type(studio_native_patch),intent(in) :: patches(:)
        character(*),intent(in) :: names(:)
        type(multipatch_join),intent(in) :: new_join
        integer,intent(out) :: created
        character(:),allocatable,intent(out) :: error
        type(studio_patch_catalog),intent(inout) :: catalog
        type(studio_mesh_t),optional,intent(inout) :: meshes(:)
        type(linked_recipe_t),optional,intent(in) :: link
        type(multipatch_draft) :: definition
        type(multipatch_join) :: join
        type(history_blob) :: previous
        integer :: kind,id
        created=0
        error='The target assembly or its source face is no longer available.'
        if(.not.multipatch_contains(collection,group,3,new_join%patch_a))return
        if(size(patches)/=1.or.size(names)/=1)return
        if(present(link))then
            if(link%operation/=joined_face_operation.or.link%extension_side/=new_join%side_a)return
            if(.not.allocated(link%profiles))return
            if(size(link%profiles)/=1)return
            if(link%profiles(1)%target%rank/=3.or.link%profiles(1)%target%id/=new_join%patch_a)return
            if(linked_recipe_status(catalog,link)/=linked_current)return
        end if
        definition=collection%groups(group)%definition
        join=new_join
        error='Could not record the multipatch changes on disk.'
        if(.not.save_group_history([definition],previous,patch_history_project(catalog)))return
        call publish_native_patches(patches,names,kind,id,error,operation='extend multipatch face',catalog=catalog,link=link)
        if(len(error)>0)then
            call release_history_blob(previous)
            return
        end if
        join%patch_b=id
        definition%members=[definition%members,id]
        if(.not.allocated(definition%joins))allocate(definition%joins(0))
        definition%joins=[definition%joins,join]
        call attach_multipatch_revision(collection,group,definition,single_patch_undo_stamp(catalog=catalog),previous,catalog,meshes)
        created=id
    end subroutine publish_assembly_extension

    subroutine attach_multipatch_revision(collection,id,definition,batch_stamp,previous,catalog,meshes)
        type(multipatch_collection),intent(inout) :: collection
        integer,intent(in) :: id
        type(multipatch_draft),intent(in) :: definition
        integer(int64),intent(in) :: batch_stamp
        type(history_blob),intent(in) :: previous
        type(studio_patch_catalog),intent(in) :: catalog
        type(studio_mesh_t),intent(inout),optional :: meshes(:)
        type(multipatch_entry) :: entry
        type(multipatch_edit) :: edit
        entry%definition=definition
        call update_entry(entry,.true.,catalog)
        edit%previous=previous
        edit%batch_stamp=batch_stamp
        edit%action=revised
        edit%index=id
        edit%stamp=next_patch_revision()
        call replace_group(entry,collection%groups(id),meshes)
        call remember(collection,edit)
    end subroutine attach_multipatch_revision

    subroutine store_entry(collection,id,entry,edit,error,catalog,meshes)
        type(multipatch_collection), intent(inout) :: collection
        type(studio_mesh_t), intent(inout), optional :: meshes(:)
        integer, intent(inout) :: id
        type(multipatch_entry), intent(inout) :: entry
        type(multipatch_edit), intent(inout) :: edit
        character(:), allocatable, intent(out) :: error
        type(studio_patch_catalog), intent(in), optional :: catalog

        error=''
        if(id==0)then
            id=count_multipatches(collection)+1
            edit%action=created
            call insert_group(collection,id,entry,meshes)
        else
            edit%action=revised
            if(.not.save_group_history([collection%groups(id)%definition],edit%previous,patch_history_project(catalog)))then
                error='Could not record the multipatch changes on disk.'
                return
            end if
            call replace_group(entry,collection%groups(id),meshes)
        end if
        edit%index=id
        edit%stamp=next_patch_revision()
        call remember(collection,edit)
    end subroutine store_entry

    subroutine remove_multipatch(collection,id,catalog,error)
        type(multipatch_collection), intent(inout) :: collection
        integer, intent(in) :: id
        type(studio_patch_catalog), intent(inout), optional :: catalog
        character(:), allocatable, intent(out), optional :: error
        type(multipatch_edit) :: edit

        if(present(error))error='Select a valid multipatch.'
        if(id<1.or.id>count_multipatches(collection))return
        if(.not.save_group_history([collection%groups(id)%definition],edit%previous,patch_history_project(catalog)))then
            if(present(error))error='Could not record the removed multipatch on disk.'
            return
        end if
        edit%action=removed
        edit%index=id
        edit%stamp=next_patch_revision()
        call remember(collection,edit)
        call remove_group(collection,id)
        if(present(error))error=''
    end subroutine remove_multipatch

    integer(int64) function multipatch_undo_stamp(collection,catalog) result(stamp)
        type(multipatch_collection), intent(in) :: collection
        type(studio_patch_catalog), intent(in), optional :: catalog

        stamp=0
        if(.not.allocated(collection%history))return
        if(size(collection%history)==0)return
        associate(edit=>collection%history(size(collection%history)))
            if(edit%batch_stamp>0)then
                if(usable_undo_stamp(edit%batch_stamp,catalog=catalog)==0)return
            end if
            stamp=usable_undo_stamp(edit%stamp,catalog=catalog)
        end associate
    end function multipatch_undo_stamp

    integer(int64) function multipatch_construction_stamp(collection,catalog) result(stamp)
        type(multipatch_collection), intent(in) :: collection
        type(studio_patch_catalog), intent(in), optional :: catalog

        stamp=0
        if(multipatch_undo_stamp(collection,catalog)==0)return
        associate(edit=>collection%history(size(collection%history)))
            if(edit%batch_stamp>0)stamp=edit%stamp
        end associate
    end function multipatch_construction_stamp

    subroutine undo_multipatch(collection,selection,message,creation_stamp,catalog,replay,meshes)
        type(multipatch_collection), intent(inout) :: collection
        type(studio_mesh_t), intent(inout), optional :: meshes(:)
        integer, intent(out) :: selection
        character(:), allocatable, intent(out) :: message
        integer(int64), optional, intent(out) :: creation_stamp
        type(studio_patch_catalog), intent(inout), optional :: catalog
        type(multipatch_replay), intent(out), optional :: replay
        type(multipatch_entry) :: restored
        type(multipatch_draft), allocatable :: definitions(:)
        type(multipatch_edit) :: edit
        type(history_blob) :: displaced
        integer :: at,id,kind
        character(:), allocatable :: error

        selection=0
        message=''
        if(present(creation_stamp))creation_stamp=0
        if(multipatch_undo_stamp(collection,catalog)==0)return
        at=size(collection%history)
        edit=collection%history(at)
        id=edit%index
        if(edit%action/=created)then
            if(.not.load_group_history(edit%previous,definitions))then
                message='Could not read the multipatch history.'
                return
            end if
            if(size(definitions)/=1)return
            restored%definition=definitions(1)
        end if
        if(present(replay).and.edit%action/=removed)then
            if(.not.save_group_history([collection%groups(id)%definition],displaced,patch_history_project(catalog)))then
                message='Could not write the multipatch redo data.'
                return
            end if
        end if

        if(edit%batch_stamp>0)then
            if(single_patch_undo_stamp(catalog=catalog)/=edit%batch_stamp)then
                message='Undo the later geometry edit first.'
                call release_history_blob(displaced)
                return
            end if
            if(present(replay))then
                call undo_single_patch(kind,error,catalog=catalog,replay=replay%patches)
            else
                call undo_single_patch(kind,error,catalog=catalog)
            end if
            if(len(error)>0.or.kind==0)then
                message=error
                call release_history_blob(displaced)
                return
            end if
        end if
        if(edit%action/=created)call update_entry(restored,.true.,catalog)
        select case(edit%action)
        case(created)
            message='Multipatch creation undone'
            if(edit%batch_stamp>0)then
                message='Multipatch construction undone'
                if(present(creation_stamp))creation_stamp=edit%stamp
            end if
            call remove_group(collection,id)
        case(revised)
            call replace_group(restored,collection%groups(id),meshes)
            message='Multipatch changes undone'
            selection=id
        case(removed)
            call insert_group(collection,id,restored,meshes)
            message='Multipatch restored'
            selection=id
        case default
            message='The multipatch Undo entry has an unknown action.'
            call release_history_blob(displaced)
            return
        end select
        collection%history=collection%history(:at-1)
        if(present(replay))then
            replay%edit=edit
            replay%displaced=displaced
        else
            call release_history_blob(edit%previous)
        end if
    end subroutine undo_multipatch

    subroutine redo_multipatch(collection,replay,changed,message,catalog,meshes)
        type(multipatch_collection), intent(inout) :: collection
        type(studio_mesh_t), intent(inout), optional :: meshes(:)
        type(multipatch_replay), intent(inout) :: replay
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: message
        type(studio_patch_catalog), intent(inout), optional :: catalog
        type(multipatch_draft), allocatable :: definitions(:)
        type(multipatch_entry) :: restored
        integer :: id

        changed=.false.
        message='Could not read the multipatch redo data.'
        id=replay%edit%index
        if(replay%edit%action/=removed)then
            if(.not.load_group_history(replay%displaced,definitions))return
            if(size(definitions)/=1)return
            restored%definition=definitions(1)
        end if
        if(replay%edit%batch_stamp>0)then
            call redo_single_patch(replay%patches,message,catalog)
            if(len(message)>0)return
        end if
        select case(replay%edit%action)
        case(created)
            call update_entry(restored,.true.,catalog)
            call insert_group(collection,id,restored,meshes)
        case(revised)
            call update_entry(restored,.true.,catalog)
            call replace_group(restored,collection%groups(id),meshes)
        case(removed)
            call remove_group(collection,id)
        case default
            message='The multipatch Redo entry has an unknown action.'
            return
        end select
        call remember(collection,replay%edit)
        replay%edit=multipatch_edit()
        call release_history_blob(replay%displaced)
        changed=.true.
        message=''
    end subroutine redo_multipatch

    subroutine release_multipatch_replay(replay)
        type(multipatch_replay), intent(inout) :: replay

        call release_history_blob(replay%edit%previous)
        call release_history_blob(replay%displaced)
        call release_patch_replay(replay%patches)
    end subroutine release_multipatch_replay

    subroutine clear_multipatch_history(collection)
        type(multipatch_collection), intent(inout) :: collection
        integer :: i

        if(.not.allocated(collection%history))return
        do i=1,size(collection%history)
            call release_history_blob(collection%history(i)%previous)
        end do
        deallocate(collection%history)
    end subroutine clear_multipatch_history

    subroutine replace_group(replacement,current,meshes)
        type(multipatch_entry), intent(inout) :: replacement,current
        type(studio_mesh_t), intent(inout), optional :: meshes(:)

        call refresh_mesh_links(replacement%definition,meshes,current%definition%name)
        call move_group(replacement,current)
    end subroutine replace_group

    subroutine refresh_mesh_links(definition,meshes,previous_name)
        type(multipatch_draft), intent(in) :: definition
        type(studio_mesh_t), intent(inout), optional :: meshes(:)
        character(*), intent(in), optional :: previous_name
        integer :: i

        if(.not.present(meshes))return
        do i=1,size(meshes)
            associate(mesh=>meshes(i))
                if(.not.allocated(mesh%source_group))cycle
                if(present(previous_name))then
                    if(mesh%source_group==previous_name)mesh%source_group=definition%name
                end if
                if(mesh%source_group/=definition%name.or..not.allocated(mesh%connected_cells))cycle
                mesh%joins_current=.false.
                if(.not.allocated(definition%joins).or..not.allocated(mesh%parts))cycle
                if(size(definition%joins)==0.or.definition%kind/=3)cycle
                if(size(definition%members)/=size(mesh%parts))cycle
                if(any(definition%members/=mesh%parts%variant))cycle
                mesh%joins_current=joined_cells_match(mesh%parts,definition%joins,mesh%connected_cells)
            end associate
        end do
    end subroutine refresh_mesh_links

    subroutine move_group(source,destination)
        type(multipatch_entry), intent(inout) :: source
        type(multipatch_entry), intent(out) :: destination

        destination%definition%kind=source%definition%kind
        call move_alloc(source%definition%name,destination%definition%name)
        call move_alloc(source%definition%members,destination%definition%members)
        call move_alloc(source%definition%joins,destination%definition%joins)
        destination%validation=source%validation
        call move_alloc(source%native,destination%native)
        call move_alloc(source%revisions,destination%revisions)
    end subroutine move_group

    subroutine append_staged_groups(collection,staged)
        type(multipatch_collection),intent(inout) :: collection,staged
        type(multipatch_entry),allocatable :: resized(:)
        integer :: i,n
        n=count_multipatches(collection)
        if(n==0)then
            call move_alloc(staged%groups,collection%groups)
            return
        end if
        allocate(resized(n+size(staged%groups)))
        do i=1,n
            call move_group(collection%groups(i),resized(i))
        end do
        do i=1,size(staged%groups)
            call move_group(staged%groups(i),resized(n+i))
        end do
        call move_alloc(resized,collection%groups)
    end subroutine

    subroutine insert_group(collection,id,entry,meshes)
        type(studio_mesh_t), intent(inout), optional :: meshes(:)
        type(multipatch_collection), intent(inout) :: collection
        integer, intent(in) :: id
        type(multipatch_entry), intent(inout) :: entry
        type(multipatch_entry), allocatable :: resized(:)
        integer :: n,i

        n=count_multipatches(collection)
        allocate(resized(n+1))
        do i=1,id-1
            call move_group(collection%groups(i),resized(i))
        end do
        call refresh_mesh_links(entry%definition,meshes)
        call move_group(entry,resized(id))
        do i=id,n
            call move_group(collection%groups(i),resized(i+1))
        end do
        call move_alloc(resized,collection%groups)
    end subroutine insert_group

    subroutine remove_group(collection,id)
        type(multipatch_collection), intent(inout) :: collection
        integer, intent(in) :: id
        type(multipatch_entry), allocatable :: resized(:)
        integer :: n,i

        n=count_multipatches(collection)
        allocate(resized(n-1))
        do i=1,id-1
            call move_group(collection%groups(i),resized(i))
        end do
        do i=id+1,n
            call move_group(collection%groups(i),resized(i-1))
        end do
        call move_alloc(resized,collection%groups)
    end subroutine remove_group

    subroutine truncate_multipatches(collection,n)
        type(multipatch_collection), intent(inout) :: collection
        integer, intent(in) :: n
        type(multipatch_entry), allocatable :: retained(:)
        integer :: i

        if(n==count_multipatches(collection))return
        allocate(retained(n))
        do i=1,n
            call move_group(collection%groups(i),retained(i))
        end do
        call move_alloc(retained,collection%groups)
    end subroutine truncate_multipatches

    subroutine append_multipatch_definitions(collection,definitions,catalog,meshes)
        type(studio_mesh_t), intent(inout), optional :: meshes(:)
        type(multipatch_collection), intent(inout) :: collection
        type(multipatch_draft), intent(in) :: definitions(:)
        type(studio_patch_catalog), intent(in), optional :: catalog
        type(multipatch_entry), allocatable :: groups(:)
        integer :: i,n

        if(size(definitions)==0)return
        n=count_multipatches(collection)
        allocate(groups(n+size(definitions)))
        do i=1,n
            call move_group(collection%groups(i),groups(i))
        end do
        do i=1,size(definitions)
            groups(n+i)%definition=definitions(i)
            call update_entry(groups(n+i),.true.,catalog)
            call refresh_mesh_links(groups(n+i)%definition,meshes)
        end do
        call move_alloc(groups,collection%groups)
    end subroutine append_multipatch_definitions

    subroutine erase_multipatch_definitions(collection,positions)
        type(multipatch_collection), intent(inout) :: collection
        integer, intent(in) :: positions(:)
        type(multipatch_entry), allocatable :: retained(:)
        logical, allocatable :: deleted(:)
        integer :: size_before,source,target

        if(size(positions)==0)return
        size_before=count_multipatches(collection)
        allocate(deleted(size_before),source=.false.)
        deleted(positions)=.true.
        allocate(retained(size_before-size(positions)))
        target=0
        do source=1,size_before
            if(deleted(source))cycle
            target=target+1
            call move_group(collection%groups(source),retained(target))
        end do
        call move_alloc(retained,collection%groups)
    end subroutine erase_multipatch_definitions

    subroutine insert_multipatch_definitions(collection,positions,definitions,catalog,meshes)
        type(studio_mesh_t), intent(inout), optional :: meshes(:)
        type(multipatch_collection), intent(inout) :: collection
        integer, intent(in) :: positions(:)
        type(multipatch_draft), intent(in) :: definitions(:)
        type(studio_patch_catalog), intent(in) :: catalog
        type(multipatch_entry), allocatable :: restored(:)
        logical, allocatable :: inserted(:)
        integer :: size_after,source,target,i

        if(size(positions)==0)return
        size_after=count_multipatches(collection)+size(positions)
        allocate(restored(size_after),inserted(size_after))
        inserted=.false.
        inserted(positions)=.true.
        do i=1,size(positions)
            target=positions(i)
            restored(target)%definition=definitions(i)
            call update_entry(restored(target),.true.,catalog)
            call refresh_mesh_links(restored(target)%definition,meshes)
        end do
        source=0
        do target=1,size_after
            if(inserted(target))cycle
            source=source+1
            call move_group(collection%groups(source),restored(target))
        end do
        call move_alloc(restored,collection%groups)
    end subroutine insert_multipatch_definitions
end module studio_multipatch_collection

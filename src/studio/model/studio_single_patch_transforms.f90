submodule (studio_single_patch) studio_single_patch_transforms
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use studio_forcad, only: rotation_matrix, transform_patch, transform_assembly
    use studio_units, only: valid_unit_id, model_length
    use studio_link_recipe_types, only: joined_face_operation
    implicit none(type, external)

contains

    module procedure commit_patch_transform
        type(patch_entry), allocatable :: candidates(:)
        type(studio_native_patch), allocatable :: members(:)
        type(affine_transform_t) :: identity
        character(:), allocatable :: operation
        integer :: i,variant

        changed=.false.
        error='Select geometry to transform.'
        if(kind<1.or.kind>3.or.size(variants)==0)return
        error='Enter finite transform values.'
        if(.not.all(ieee_is_finite(transform%linear)).or..not.all(ieee_is_finite(transform%offset)).or. &
            .not.all(ieee_is_finite(transform%pivot)))return
        if(all(transform%linear==identity%linear).and.all(transform%offset==0.0_c_double))then
            error=''
            return
        end if
        allocate(candidates(size(variants)))
        do i=1,size(variants)
            variant=variants(i)
            error='An object in this transform is unavailable.'
            if(any(variants(:i-1)==variant))return
            if(.not.copy_patch_snapshot(kind,variant,candidates(i),catalog))return
        end do
        error='ForCAD could not apply the transformation.'
        if(present(native_model))then
            if(any(candidates%link%operation==joined_face_operation).and.any(transform%linear/=identity%linear))then
                error='Move a linked assembly by translation. Its extensions keep their original world direction.'
                return
            end if
            if(any(candidates%dimension/=kind))return
            allocate(members(size(candidates)))
            if(.not.transform_assembly(native_model,kind,transform,members))return
            do i=1,size(candidates)
                call move_alloc(members(i)%geometry,candidates(i)%geometry)
            end do
            operation='multipatch transform'
        else
            do i=1,size(candidates)
                if(.not.transform_patch(candidates(i)%geometry,transform))return
            end do
            operation='transform'
        end if
        call publish_patch_set_edit(kind,variants,candidates,operation,changed,error,multipatch_id,catalog,validator=validator)
    end procedure commit_patch_transform

    module procedure validate_native_patch_preview
        type(patch_entry),allocatable,target :: staged(:),candidates(:)
        integer,allocatable :: roots(:)
        integer :: i

        call take_native_edit_candidates(kind,variants,patches,catalog,candidates,error)
        if(len(error)>0)return
        call choose_edit_roots(candidates,roots,error)
        if(len(error)==0)then
            call move_edit_roots(candidates,roots,staged)
            staged%revision=preview_revision
            call stage_linked_dependents(catalog,staged,preview=.true.,validator=validator,required_error=error)
            if(len(error)==0)call check_staged_geometry(catalog,staged,validator,error)
            call restore_edit_roots(candidates,roots,staged)
        end if
        do i=1,size(variants)
            call move_alloc(candidates(i)%geometry,patches(i)%geometry)
        end do
    end procedure validate_native_patch_preview

    module procedure commit_native_patch_edits
        type(patch_entry),allocatable,target :: candidates(:)
        integer :: i

        changed=.false.
        call take_native_edit_candidates(kind,variants,patches,catalog,candidates,error)
        if(len(error)>0)return
        call publish_patch_set_edit(kind,variants,candidates,operation,changed,error,multipatch_id,catalog,preserve_mesh,validator)
        if(.not.changed)then
            do i=1,size(variants)
                call move_alloc(candidates(i)%geometry,patches(i)%geometry)
            end do
        end if
    end procedure commit_native_patch_edits

    subroutine take_native_edit_candidates(kind,variants,patches,catalog,candidates,error)
        integer,intent(in) :: kind,variants(:)
        type(studio_native_patch),intent(inout) :: patches(:)
        type(studio_patch_catalog),intent(in) :: catalog
        type(patch_entry),allocatable,intent(out) :: candidates(:)
        character(:),allocatable,intent(out) :: error
        integer :: i,j

        error='The staged edit does not match the member patches.'
        if(kind<1.or.kind>3.or.size(variants)==0.or.size(patches)/=size(variants))return
        allocate(candidates(size(variants)))
        do i=1,size(variants)
            if(any(variants(:i-1)==variants(i)))return
            if(.not.allocated(patches(i)%geometry))return
            if(.not.load_candidate_metadata(catalog,kind,variants(i),candidates(i)))return
        end do
        do i=1,size(variants)
            call move_alloc(patches(i)%geometry,candidates(i)%geometry)
            error='ForCAD could not read the edited patch parameters.'
            if(refresh_patch_metadata(candidates(i)))cycle
            do j=1,i
                call move_alloc(candidates(j)%geometry,patches(j)%geometry)
            end do
            return
        end do
        error=''
    end subroutine take_native_edit_candidates

    logical function load_candidate_metadata(catalog,kind,id,candidate) result(found)
        type(studio_patch_catalog),intent(in) :: catalog
        integer,intent(in) :: kind,id
        type(patch_entry),intent(out) :: candidate

        found=.false.
        if(.not.catalog%patch_available(kind,id))return
        if(allocated(catalog%catalogs(kind)%entries))then
            associate(entry=>catalog%catalogs(kind)%entries(id))
                if(allocated(entry%geometry))then
                    candidate=patch_entry(name=entry%name,dimension=kind,patch_id=id,resolution=entry%resolution, &
                        revision=entry%revision,mesh_revision=entry%mesh_revision,lineage=entry%lineage,link=entry%link)
                    found=.true.
                    return
                end if
            end associate
        end if
        found=copy_patch_snapshot(kind,id,candidate,catalog)
    end function load_candidate_metadata

    subroutine choose_edit_roots(candidates,roots,error)
        type(patch_entry),intent(in) :: candidates(:)
        integer,allocatable,intent(out) :: roots(:)
        character(:),allocatable,intent(out) :: error
        logical :: root(size(candidates))
        integer :: i

        root=.true.
        do i=1,size(candidates)
            associate(candidate=>candidates(i))
                if(allocated(candidate%link%profiles))then
                    error='Edit the source profiles of a linked shape rather than its result.'
                    if(candidate%link%operation/=joined_face_operation.or.size(candidate%link%profiles)/=1)return
                    associate(ref=>candidate%link%profiles(1))
                        if(.not.any(candidates%dimension==ref%target%rank.and.candidates%patch_id==ref%target%id.and. &
                            candidates%lineage==ref%lineage))return
                    end associate
                    ! Assembly edits may supply a shared control on the generated side of a join.
                    ! Its source is authoritative; do not make that derived candidate a second root.
                    root(i)=.false.
                    cycle
                end if
                error='ForCAD could not sample the edited geometry.'
                if(.not.can_sample_patch(candidate))return
            end associate
        end do
        error='Choose an independent source to edit.'
        if(.not.any(root))return
        roots=pack([(i,i=1,size(candidates))],root)
        error=''
    end subroutine choose_edit_roots

    subroutine move_edit_roots(candidates,roots,staged)
        type(patch_entry),intent(inout) :: candidates(:)
        integer,intent(in) :: roots(:)
        type(patch_entry),allocatable,intent(out) :: staged(:)
        integer :: i

        allocate(staged(size(roots)))
        do i=1,size(roots)
            call move_patch_entry(candidates(roots(i)),staged(i))
        end do
    end subroutine move_edit_roots

    subroutine restore_edit_roots(candidates,roots,staged)
        type(patch_entry),intent(inout) :: candidates(:),staged(:)
        integer,intent(in) :: roots(:)
        integer :: i

        do i=1,size(roots)
            call move_patch_entry(staged(i),candidates(roots(i)))
        end do
    end subroutine restore_edit_roots

    subroutine check_staged_geometry(catalog,staged,validator,error)
        type(studio_patch_catalog),intent(in) :: catalog
        type(patch_entry),target,intent(in) :: staged(:)
        class(staged_patch_validator),intent(inout) :: validator
        character(:),allocatable,intent(out) :: error
        type(staged_patch_view),allocatable :: views(:)
        integer :: i

        allocate(views(size(staged)))
        do i=1,size(staged)
            views(i)%kind=staged(i)%dimension
            views(i)%id=staged(i)%patch_id
            views(i)%geometry=>staged(i)%geometry
        end do
        call validator%check(catalog,views,error)
    end subroutine check_staged_geometry

    subroutine publish_patch_set_edit(kind,variants,candidates,operation,changed,error,multipatch_id,catalog, &
        preserve_mesh,validator)
        integer, intent(in) :: kind,variants(:)
        type(patch_entry), intent(inout) :: candidates(:)
        character(*), intent(in) :: operation
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: error
        integer, intent(in), optional :: multipatch_id
        type(studio_patch_catalog), intent(inout), optional :: catalog
        logical, intent(in), optional :: preserve_mesh
        class(staged_patch_validator),optional,intent(inout) :: validator
        type(patch_edit) :: edit,stored
        type(patch_entry),allocatable,target :: staged(:)
        integer,allocatable :: targets(:,:),roots(:)
        integer :: i,rank,id
        integer(int64) :: mesh_revision
        logical :: keep_lattice

        changed=.false.
        call choose_edit_roots(candidates,roots,error)
        if(len(error)>0)return
        if(present(catalog))then
            call commit(catalog)
        else
            call commit(default_catalog)
        end if

    contains

        subroutine commit(owner)
            type(studio_patch_catalog), intent(inout) :: owner

            edit%kind=kind
            edit%operation=operation
            if(present(multipatch_id))edit%multipatch_id=multipatch_id
            edit%previous_selection=owner%selection(kind)
            keep_lattice=.false.
            if(present(preserve_mesh))keep_lattice=preserve_mesh
            call move_edit_roots(candidates,roots,staged)
            do i=1,size(staged)
                if(keep_lattice)then
                    mesh_revision=single_patch_mesh_revision(kind,variants(roots(i)),owner)
                    call advance_patch_revision(staged(i),mesh_revision)
                else
                    call advance_patch_revision(staged(i))
                end if
            end do
            call stage_linked_dependents(owner,staged,validator=validator,required_error=error)
            if(len(error)>0)then
                call restore_edit_roots(candidates,roots,staged)
                return
            end if
            if(present(validator))then
                call check_staged_geometry(owner,staged,validator,error)
                if(len(error)>0)then
                    call restore_edit_roots(candidates,roots,staged)
                    return
                end if
            end if
            allocate(targets(2,size(staged)))
            do i=1,size(staged)
                targets(:,i)=[staged(i)%dimension,staged(i)%patch_id]
            end do
            call prepare_patch_set_undo(edit,owner,targets,stored,error)
            if(len(error)>0)then
                call restore_edit_roots(candidates,roots,staged)
                return
            end if
            call append_patch_undo(owner,stored)
            do i=1,size(staged)
                rank=targets(1,i)
                id=targets(2,i)
                if(.not.allocated(owner%catalogs(rank)%entries))allocate(owner%catalogs(rank)%entries(builtin_samples))
                call move_patch_entry(staged(i),owner%catalogs(rank)%entries(id))
            end do
            changed=.true.
            error=''
        end subroutine commit

    end subroutine publish_patch_set_edit

    module procedure commit_scene_transforms
        ! Rows identify each distinct catalog entry as (kind, variant).
        type(patch_entry), allocatable :: candidates(:),previous(:),snapshot(:)
        integer,allocatable :: snapshot_targets(:,:)
        type(patch_edit) :: edit
        type(patch_edit), allocatable :: stored(:)
        logical, allocatable :: seen(:,:)
        type(affine_transform_t), allocatable :: transforms(:)
        real(c_double) :: angles(3)
        logical, allocatable :: active(:)
        integer :: i,j,k,axis,kind,variant,total
        character(12) :: step_number

        changed=.false.
        error='There is no geometry to transform.'
        total=size(targets,2)
        if(size(targets,1)/=2.or.total==0)return
        error='A scene transform needs at least one step and valid project units.'
        if(size(steps)==0.or..not.valid_unit_id(model_unit))return
        allocate(transforms(size(steps)),active(size(steps)),stored(size(steps)))
        active=.false.
        do j=1,size(steps)
            associate(step=>steps(j))
                axis=step%axis
                error='Every transform needs a finite value and an X, Y or Z axis.'
                if(axis<1.or.axis>3.or..not.ieee_is_finite(step%value))return
                select case(step%op)
                case(scene_rotate)
                    error='Specify rotation angles in degrees.'
                    if(step%unit/=unitless)return
                    angles=0.0_c_double
                    angles(axis)=modulo(step%value,360.0_c_double)
                    active(j)=angles(axis)/=0.0_c_double
                    transforms(j)%linear=rotation_matrix(angles)
                case(scene_translate)
                    error='The move has an invalid length or unit.'
                    if(.not.valid_unit_id(step%unit))return
                    transforms(j)%offset(axis)=model_length(step%value,model_unit,step%unit)
                    if(.not.ieee_is_finite(transforms(j)%offset(axis)))return
                    active(j)=transforms(j)%offset(axis)/=0.0_c_double
                case default
                    error='The scene transform contains an unknown operation.'
                    return
                end select
            end associate
        end do
        if(.not.any(active))then
            error=''
            return
        end if

        allocate(candidates(total))
        allocate(seen(maxval([(single_patch_count(kind,catalog),kind=1,3)]),3),source=.false.)
        do i=1,total
            kind=targets(1,i)
            variant=targets(2,i)
            error='An object in this transform no longer exists.'
            if(.not.single_patch_available(kind,variant,catalog))return
            error='An object was listed more than once in this transform.'
            if(seen(variant,kind))return
            seen(variant,kind)=.true.
            error='ForCAD could not load an object for the transform.'
            if(.not.copy_patch_snapshot(kind,variant,candidates(i),catalog))return
            if(allocated(candidates(i)%link%profiles))then
                error='Transform the source profiles of a linked shape rather than its result.'
                return
            end if
        end do

        do j=1,size(steps)
            if(.not.active(j))cycle
            edit%kind=targets(1,1)
            edit%operation='scene transform'
            if(steps(j)%op==scene_rotate)edit%operation='scene rotation'
            previous=candidates
            candidates=previous(:total)
            error=''
            do i=1,total
                if(.not.transform_patch(candidates(i)%geometry,transforms(j)))then
                    write(step_number,'(i0)')j
                    error='ForCAD could not apply step '//trim(step_number)//' to '//candidates(i)%name//'.'
                    exit
                end if
                if(.not.can_sample_patch(candidates(i)))then
                    write(step_number,'(i0)')j
                    error='ForCAD could not sample '//candidates(i)%name//' after step '//trim(step_number)//'.'
                    exit
                end if
                call advance_patch_revision(candidates(i))
            end do
            if(len(error)>0)exit
            if(present(catalog))then
                call stage_linked_dependents(catalog,candidates,required_error=error)
            else
                call stage_linked_dependents(default_catalog,candidates,required_error=error)
            end if
            if(len(error)>0)exit
            ! Preserve the last successful derived geometry when a later step cannot rebuild it.
            do i=total+1,size(previous)
                if(any(candidates%dimension==previous(i)%dimension.and.candidates%patch_id==previous(i)%patch_id))cycle
                candidates=[candidates,previous(i)]
            end do
            allocate(snapshot(size(candidates)),snapshot_targets(2,size(candidates)))
            do i=1,size(candidates)
                kind=candidates(i)%dimension
                variant=candidates(i)%patch_id
                snapshot_targets(:,i)=[kind,variant]
                do k=1,size(previous)
                    if(previous(k)%dimension==kind.and.previous(k)%patch_id==variant)exit
                end do
                if(k<=size(previous))then
                    snapshot(i)=previous(k)
                else if(.not.copy_patch_snapshot(kind,variant,snapshot(i),catalog))then
                    error='A linked result disappeared from the transform.'
                    exit
                end if
            end do
            if(len(error)>0)exit
            call prepare_patch_snapshot_undo(edit,snapshot,snapshot_targets,stored(j),error,catalog)
            deallocate(snapshot,snapshot_targets)
            if(len(error)>0)exit
        end do
        if(len(error)>0)then
            do k=1,j
                call release_patch_undo(stored(k))
            end do
            return
        end if

        if(present(catalog))then
            call commit(catalog)
        else
            call commit(default_catalog)
        end if

    contains

        subroutine commit(owner)
            type(studio_patch_catalog), intent(inout) :: owner

            do j=1,size(stored)
                if(active(j))call append_patch_undo(owner,stored(j))
            end do
            do i=1,size(candidates)
                kind=candidates(i)%dimension
                variant=candidates(i)%patch_id
                if(.not.allocated(owner%catalogs(kind)%entries))allocate(owner%catalogs(kind)%entries(builtin_samples))
                call move_patch_entry(candidates(i),owner%catalogs(kind)%entries(variant))
            end do
            changed=.true.
            error=''
        end subroutine commit
    end procedure commit_scene_transforms

end submodule studio_single_patch_transforms

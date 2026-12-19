submodule (studio_single_patch) studio_single_patch_transforms
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use studio_forcad, only: rotation_matrix, transform_patch, transform_assembly
    use studio_units, only: valid_unit_id, model_length
    implicit none(type, external)

contains

    module procedure commit_patch_transform
        type(patch_entry), allocatable :: candidates(:)
        type(studio_native_patch), allocatable :: members(:)
        type(affine_transform_t) :: identity
        type(debug) :: issue
        integer :: i,variant,id

        changed=.false.
        error='Select geometry to transform.'
        if(kind<1.or.kind>3.or.size(variants)==0)return
        if(all(transform%linear==identity%linear).and.all(transform%offset==0.0_c_double).and. &
            all(ieee_is_finite(transform%pivot)))then
            error=''
            return
        end if
        if(present(native_model))then
            ! Use the transformed members directly. The original catalog supplies Undo.
            allocate(members(size(variants)))
            if(.not.transform_assembly(native_model,kind,transform,members,issue))then
                call transform_failure(issue,error,diagnostic)
                return
            end if
            id=0
            if(present(multipatch_id))id=multipatch_id
            if(present(catalog))then
                call commit_native_patch_edits(kind,variants,members,id,changed,error,catalog,'multipatch transform')
            else
                call commit_native_patch_edits(kind,variants,members,id,changed,error,default_catalog,'multipatch transform')
            end if
            return
        end if

        error='An object in this transform is unavailable.'
        if(.not.distinct_targets(kind,variants,catalog))return
        allocate(candidates(size(variants)))
        do i=1,size(variants)
            variant=variants(i)
            if(.not.copy_patch_snapshot(kind,variant,candidates(i),catalog))return
            if(.not.transform_patch(candidates(i)%geometry,transform,issue))then
                call transform_failure(issue,error,diagnostic)
                return
            end if
        end do
        call publish_patch_set_edit(kind,variants,candidates,'transform',changed,error,multipatch_id,catalog)
    end procedure commit_patch_transform

    subroutine transform_failure(issue,error,diagnostic)
        type(debug), intent(in) :: issue
        character(:), allocatable, intent(out) :: error
        type(debug), optional, intent(out) :: diagnostic

        if(present(diagnostic))diagnostic=issue
        error='ForCAD could not apply the transformation.'
        if(.not.issue%ok)error=trim(issue%get_message())
    end subroutine

    pure logical function distinct_targets(kind,variants,catalog) result(valid)
        integer, intent(in) :: kind,variants(:)
        type(studio_patch_catalog), optional, intent(in) :: catalog
        logical, allocatable :: seen(:)
        integer :: i,first,last

        ! Single edits already check availability and need no catalog-sized scratch array.
        valid=.true.
        if(size(variants)<2)return
        valid=.false.
        first=minval(variants)
        last=maxval(variants)
        if(first<1.or.last>single_patch_count(kind,catalog))return
        allocate(seen(first:last),source=.false.)
        do i=1,size(variants)
            if(seen(variants(i)))return
            seen(variants(i))=.true.
        end do
        valid=.true.
    end function

    module procedure commit_native_patch_edits
        type(patch_entry), allocatable :: candidates(:)
        integer :: i

        changed=.false.
        error='The staged edit does not match the member patches.'
        if(kind<1.or.kind>3.or.size(variants)==0.or.size(patches)/=size(variants))return
        if(.not.distinct_targets(kind,variants,catalog))return
        allocate(candidates(size(variants)))
        do i=1,size(variants)
            if(.not.allocated(patches(i)%geometry))return
            if(.not.catalog%patch_available(kind,variants(i)))return
            ! Keep the catalog identity and sampling settings, without copying the displaced lattice.
            candidates(i)%dimension=kind
            candidates(i)%patch_id=variants(i)
            candidates(i)%name=catalog%patch_name(kind,variants(i))
            candidates(i)%resolution=studio_patch_resolution(kind,variants(i),catalog)
            call move_alloc(patches(i)%geometry,candidates(i)%geometry)
            error='ForCAD could not read the edited patch parameters.'
            if(.not.refresh_patch_metadata(candidates(i)))return
        end do
        call publish_patch_set_edit(kind,variants,candidates,operation,changed,error,multipatch_id,catalog,preserve_mesh)
    end procedure commit_native_patch_edits

    subroutine publish_patch_set_edit(kind,variants,candidates,operation,changed,error,multipatch_id,catalog,preserve_mesh)
        integer, intent(in) :: kind,variants(:)
        type(patch_entry), intent(inout) :: candidates(:)
        character(*), intent(in) :: operation
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: error
        integer, intent(in), optional :: multipatch_id
        type(studio_patch_catalog), intent(inout), optional :: catalog
        logical, intent(in), optional :: preserve_mesh
        type(patch_edit) :: edit,stored
        integer :: targets(2,size(variants)),i,variant
        integer(int64) :: mesh_revision
        logical :: keep_lattice

        changed=.false.
        error='ForCAD could not sample the edited geometry.'
        do i=1,size(candidates)
            if(.not.can_sample_patch(candidates(i)))return
            targets(:,i)=[kind,variants(i)]
        end do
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
            call prepare_patch_set_undo(edit,owner,targets,stored,error)
            if(len(error)>0)return
            call append_patch_undo(owner,stored)
            if(.not.allocated(owner%catalogs(kind)%entries))allocate(owner%catalogs(kind)%entries(builtin_samples))
            keep_lattice=.false.
            if(present(preserve_mesh))keep_lattice=preserve_mesh
            do i=1,size(candidates)
                variant=variants(i)
                if(keep_lattice)then
                    mesh_revision=single_patch_mesh_revision(kind,variant,owner)
                    call advance_patch_revision(candidates(i),mesh_revision)
                else
                    call advance_patch_revision(candidates(i))
                end if
                call move_patch_entry(candidates(i),owner%catalogs(kind)%entries(variant))
            end do
            changed=.true.
            error=''
        end subroutine commit
    end subroutine publish_patch_set_edit

    module procedure commit_scene_transforms
        ! Rows identify each distinct catalog entry as (kind, variant).
        type(patch_entry), allocatable :: candidates(:)
        type(patch_edit) :: edit
        type(patch_edit) :: stored
        logical, allocatable :: seen(:,:)
        type(affine_transform_t), allocatable :: transforms(:)
        real(c_double) :: angles(3),factors(3)
        logical, allocatable :: active(:)
        integer :: i,j,axis,kind,variant,total
        character(12) :: step_number
        type(debug) :: issue

        changed=.false.
        if(present(frame))then
            error='Choose a valid coordinate frame.'
            if(.not.frame%valid())return
        end if
        if(present(world_pivot))then
            error='Choose a finite transform pivot.'
            if(.not.all(ieee_is_finite(world_pivot)))return
        end if
        error='There is no geometry to transform.'
        total=size(targets,2)
        if(size(targets,1)/=2.or.total==0)return
        error='A scene transform needs at least one step and valid project units.'
        if(size(steps)==0.or..not.valid_unit_id(model_unit))return
        allocate(transforms(size(steps)),active(size(steps)))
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
                case(scene_scale)
                    error='Scene scale needs a dimensionless factor.'
                    if(step%unit/=unitless)return
                    factors=1.0_c_double
                    factors(axis)=step%value
                    call transforms(j)%set_scale(factors)
                    active(j)=step%value/=1.0_c_double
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
                if(present(frame))call transforms(j)%resolve_frame(frame)
                if(present(world_pivot))transforms(j)%pivot=world_pivot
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
        end do

        edit%kind=targets(1,1)
        edit%operation='scene transform'
        call prepare_patch_snapshot_undo(edit,candidates,targets,stored,error,catalog)
        if(len(error)>0)return
        do j=1,size(steps)
            if(.not.active(j))cycle
            do i=1,total
                if(.not.transform_patch(candidates(i)%geometry,transforms(j),issue))then
                    call transform_failure(issue,error,diagnostic)
                    write(step_number,'(i0)')j
                    error='Step '//trim(step_number)//' on '//candidates(i)%name//'. '//error
                    exit
                end if
            end do
            if(len(error)>0)exit
        end do
        ! Only the final geometry is displayed and published for this transaction.
        if(len(error)==0)then
            do i=1,total
                if(.not.can_sample_patch(candidates(i)))then
                    error='ForCAD could not sample '//candidates(i)%name//' after the transform.'
                    exit
                end if
                call advance_patch_revision(candidates(i))
            end do
        end if
        if(len(error)>0)then
            call release_patch_undo(stored)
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

            call append_patch_undo(owner,stored)
            do i=1,total
                kind=targets(1,i)
                variant=targets(2,i)
                if(.not.allocated(owner%catalogs(kind)%entries))allocate(owner%catalogs(kind)%entries(builtin_samples))
                call move_patch_entry(candidates(i),owner%catalogs(kind)%entries(variant))
            end do
            changed=.true.
            error=''
        end subroutine commit
    end procedure commit_scene_transforms

end submodule studio_single_patch_transforms

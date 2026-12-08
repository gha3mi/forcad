! A rebuildable recipe records the exact source objects, not a geometric guess.
module studio_linked_construction
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use studio_forcad, only: rk,studio_native_patch,extrude_operation,loft_operation
    use studio_single_patch, only: studio_patch_catalog,single_patch_lineage,single_patch_revision,publish_native_patches
    use studio_link_recipe_types, only: linked_profile_t,linked_recipe_t
    use studio_selection, only: selection_target_t,selection_patch
    use studio_construction, only: publish_selected_construction
    implicit none(type,external)
    private
    public :: linked_recipe_t,capture_linked_recipe,linked_recipe_status,stage_linked_result,publish_linked_result
    public :: linked_current,linked_changed,linked_missing,linked_replaced
    integer,parameter :: linked_current=0,linked_changed=1,linked_missing=2,linked_replaced=3

contains

    subroutine capture_linked_recipe(catalog,operation,targets,recipe,error,vector,degree)
        type(studio_patch_catalog),intent(in) :: catalog
        integer,intent(in) :: operation
        type(selection_target_t),intent(in) :: targets(:)
        type(linked_recipe_t),intent(out) :: recipe
        character(:),allocatable,intent(out) :: error
        real(rk),optional,intent(in) :: vector(3)
        integer,optional,intent(in) :: degree
        type(linked_profile_t),allocatable :: sources(:)
        integer :: i,rank

        error='Choose an extrusion or loft to link to its source profiles.'
        select case(operation)
        case(extrude_operation)
            error='Linked extrusion needs one editable profile and a finite nonzero vector.'
            if(size(targets)/=1.or..not.present(vector))return
            if(.not.all(ieee_is_finite(vector)))return
            if(.not.any(abs(vector)>0.0_rk))return
        case(loft_operation)
            error='Linked loft needs at least two distinct editable profiles and a valid loft degree.'
            if(size(targets)<2.or..not.present(degree))return
            if(degree<1.or.degree>=size(targets))return
        case default
            return
        end select

        rank=targets(1)%rank
        error='Link whole curves or surfaces of the same kind; subfeatures do not yet have stable identities.'
        if(rank<1.or.rank>2)return
        if(any(targets%category/=selection_patch).or.any(targets%rank/=rank))return
        if(any(targets%feature/=0).or.any(targets%item/=0))return
        allocate(sources(size(targets)))
        error='Choose distinct, editable profiles that still exist.'
        do i=1,size(targets)
            if(any(targets(:i-1)%id==targets(i)%id))return
            sources(i)%target=targets(i)
            sources(i)%lineage=single_patch_lineage(catalog,rank,targets(i)%id)
            if(sources(i)%lineage<=0_int64)return
            sources(i)%revision=single_patch_revision(rank,targets(i)%id,catalog)
        end do
        call move_alloc(sources,recipe%profiles)
        recipe%operation=operation
        if(present(vector))recipe%vector=vector
        if(present(degree))recipe%degree=degree
        error=''
    end subroutine capture_linked_recipe

    integer function linked_recipe_status(catalog,recipe) result(status)
        type(studio_patch_catalog),intent(in) :: catalog
        type(linked_recipe_t),intent(in) :: recipe
        integer :: i,rank,id
        integer(int64) :: lineage

        status=linked_missing
        if(.not.allocated(recipe%profiles))return
        if(size(recipe%profiles)==0)return
        status=linked_current
        do i=1,size(recipe%profiles)
            rank=recipe%profiles(i)%target%rank
            id=recipe%profiles(i)%target%id
            lineage=single_patch_lineage(catalog,rank,id)
            if(lineage<=0_int64)then
                status=linked_missing
                return
            end if
            if(lineage/=recipe%profiles(i)%lineage)then
                status=linked_replaced
                return
            end if
            if(single_patch_revision(rank,id,catalog)/=recipe%profiles(i)%revision)status=linked_changed
        end do
    end function linked_recipe_status

    subroutine stage_linked_result(catalog,recipe,name,candidate,kind,error)
        type(studio_patch_catalog),intent(inout) :: catalog
        type(linked_recipe_t),intent(in) :: recipe
        character(*),intent(in) :: name
        type(studio_native_patch),intent(out) :: candidate
        integer,intent(out) :: kind
        character(:),allocatable,intent(out) :: error

        kind=0
        select case(linked_recipe_status(catalog,recipe))
        case(linked_missing)
            error='A linked profile is missing. Relink it explicitly.'
            return
        case(linked_replaced)
            error='A linked profile was replaced or split. Relink it explicitly.'
            return
        case default
            continue
        end select
        if(recipe%operation==extrude_operation)then
            call publish_selected_construction(recipe%operation,recipe%profiles%target,name,kind,error, &
                vector=recipe%vector,catalog=catalog,candidate=candidate)
        else
            call publish_selected_construction(recipe%operation,recipe%profiles%target,name,kind,error, &
                degree=recipe%degree,catalog=catalog,candidate=candidate)
        end if
    end subroutine stage_linked_result

    subroutine publish_linked_result(catalog,recipe,name,output_kind,output_id,error)
        type(studio_patch_catalog),intent(inout) :: catalog
        type(linked_recipe_t),intent(in) :: recipe
        character(*),intent(in) :: name
        integer,intent(out) :: output_kind,output_id
        character(:),allocatable,intent(out) :: error
        type(studio_native_patch) :: output(1)
        type(linked_recipe_t) :: refreshed
        integer :: i
        output_id=0
        call stage_linked_result(catalog,recipe,name,output(1),output_kind,error)
        if(len(error)>0)return
        refreshed=recipe
        do i=1,size(refreshed%profiles)
            associate(target=>refreshed%profiles(i)%target)
                refreshed%profiles(i)%revision=single_patch_revision(target%rank,target%id,catalog)
            end associate
        end do
        call publish_native_patches(output,[name],output_kind,output_id,error,operation='linked construction', &
            catalog=catalog,link=refreshed)
    end subroutine publish_linked_result
end module studio_linked_construction

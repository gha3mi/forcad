! Value types shared by catalog history and the linked construction service.
module studio_link_recipe_types
    use, intrinsic :: iso_fortran_env, only: int64
    use studio_forcad, only: rk
    use studio_selection, only: selection_target_t
    implicit none(type,external)
    private
    public :: linked_profile_t,linked_recipe_t

    type :: linked_profile_t
        type(selection_target_t) :: target=selection_target_t()
        integer(int64) :: lineage=0_int64, revision=0_int64
    end type linked_profile_t

    type :: linked_recipe_t
        type(linked_profile_t),allocatable :: profiles(:)
        integer :: operation=0,degree=0
        real(rk) :: vector(3)=0.0_rk
    end type linked_recipe_t
end module studio_link_recipe_types

! Value types shared by catalog history and the linked construction service.
module studio_link_recipe_types
    use, intrinsic :: iso_fortran_env, only: int64
    use studio_forcad, only: rk
    use studio_selection, only: selection_target_t
    implicit none(type,external)
    private
    public :: linked_profile_t,linked_recipe_t,section_operation,linked_source_rank
    integer,parameter :: section_operation=-1
    integer,parameter,public :: joined_face_operation=-2
    integer,parameter,public :: linked_current=0,linked_changed=1,linked_missing=2,linked_replaced=3,linked_waiting=4
    public :: patch_link_health,patch_link_health_cache

    type :: patch_link_health
        integer :: state=linked_current,kind=0,id=0,slot=0
    end type patch_link_health

    type :: patch_link_memo
        type(patch_link_health) :: health
        integer :: visit=0
    end type patch_link_memo

    ! Scope this to a single catalog read or topologically ordered transaction.
    type :: patch_link_health_cache
        integer :: offsets(0:3)=0
        type(patch_link_memo),allocatable :: memo(:)
        integer,allocatable :: stack(:),slots(:)
    end type patch_link_health_cache

    type :: linked_profile_t
        type(selection_target_t) :: target=selection_target_t()
        integer(int64) :: lineage=0_int64, revision=0_int64
    end type linked_profile_t

    type :: linked_recipe_t
        type(linked_profile_t),allocatable :: profiles(:)
        integer :: operation=0,degree=0
        real(rk) :: vector(3)=0.0_rk
        integer :: section_axis=0,extension_side=0
        real(rk) :: section_parameter=0.0_rk
    end type linked_recipe_t
contains
    pure integer function linked_source_rank(operation,result_rank) result(rank)
        integer,intent(in) :: operation,result_rank
        rank=result_rank-1
        if(operation==section_operation)rank=result_rank+1
        if(operation==joined_face_operation)rank=result_rank
    end function linked_source_rank
end module studio_link_recipe_types

! Value types shared by catalog history and the linked construction service.
module studio_link_recipe_types
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad, only: nurbs_curve
    use studio_forcad, only: rk,studio_native_patch,native_patch_kind,stage_studio_construction,extract_native_slice, &
        extrude_operation,loft_operation,sweep_operation,revolve_operation
    use studio_selection, only: selection_target_t
    implicit none(type,external)
    private
    public :: linked_profile_t,linked_recipe_t,section_operation,linked_source_rank,stage_linked_geometry
    integer,parameter :: section_operation=-1
    integer,parameter,public :: joined_face_operation=-2,matched_loft_operation=-3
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
        real(rk) :: section_parameter=0.0_rk,revolve_angle=0.0_rk
        logical :: flip_last=.false.
    end type linked_recipe_t
contains

    pure integer function linked_source_rank(operation,result_rank,slot) result(rank)
        integer,intent(in) :: operation,result_rank
        integer,intent(in),optional :: slot
        rank=result_rank-1
        if(operation==section_operation)rank=result_rank+1
        if(operation==joined_face_operation)rank=result_rank
        if(present(slot))then
            if(slot==2.and.any(operation==[sweep_operation,revolve_operation]))rank=1
        end if
    end function linked_source_rank

    ! Fresh constructions, dependent rebuilds and source repair use the same native operation.
    subroutine stage_linked_geometry(recipe,profiles,result,error)
        type(linked_recipe_t),intent(in) :: recipe
        type(studio_native_patch),intent(in) :: profiles(:)
        type(studio_native_patch),intent(out) :: result
        character(:),allocatable,intent(out) :: error
        real(rk) :: origin(3),direction(3)
        integer,allocatable :: axes(:,:)
        integer :: rank
        logical :: straight

        error='The linked construction has incomplete source geometry.'
        if(size(profiles)<1)return
        select case(recipe%operation)
        case(extrude_operation)
            call stage_studio_construction(extrude_operation,profiles,result,error,vector=recipe%vector)
        case(loft_operation)
            call stage_studio_construction(loft_operation,profiles,result,error,degree=recipe%degree)
        case(matched_loft_operation)
            if(size(profiles)<2.or..not.allocated(profiles(1)%geometry))return
            rank=native_patch_kind(profiles(1)%geometry)
            if(rank<1.or.rank>2)return
            allocate(axes(rank,size(profiles)),source=1)
            if(rank==2)axes(2,:)=2
            if(recipe%flip_last)axes(1,size(profiles))=-1
            call stage_studio_construction(loft_operation,profiles,result,error,match_sections=.true.,orientations=axes)
        case(section_operation)
            if(size(profiles)/=1)return
            if(.not.allocated(profiles(1)%geometry))return
            call extract_native_slice(profiles(1)%geometry,recipe%section_axis,recipe%section_parameter,result%geometry,error)
        case(sweep_operation)
            if(size(profiles)/=2)return
            call stage_studio_construction(sweep_operation,profiles(:1),result,error,spine=profiles(2))
        case(revolve_operation)
            if(size(profiles)/=2)return
            error='The linked revolve axis must remain a straight curve.'
            if(.not.allocated(profiles(2)%geometry))return
            select type(axis=>profiles(2)%geometry)
            type is(nurbs_curve)
                call axis%line_axis(origin,direction,straight)
                if(.not.straight)return
            class default
                return
        case default
            return
            end select
            call stage_studio_construction(revolve_operation,profiles(:1),result,error, &
                axis_point=origin,vector=direction,angle_degrees=recipe%revolve_angle)
        end select
    end subroutine stage_linked_geometry
end module studio_link_recipe_types

module studio_forcad_assembly
    use, intrinsic :: iso_c_binding, only: c_double
    use fordebug, only: debug
    use forcad, only: continuity_control_correction,multipatch_connection
    use studio_system_memory, only: operation_memory_budget
    use forcad, only: rk, nurbs_curve, nurbs_surface, nurbs_volume, &
        nurbs_multipatch_curve, nurbs_multipatch_surface, nurbs_multipatch_volume
    use forcad_utils, only: boundary_axes
    implicit none(type, external)
    private

    public :: multipatch_join, multipatch_side_label, multipatch_join_directions
    public :: initialize_assembly, append_assembly_patch, append_assembly_join, inspect_native_assembly
    public :: native_boundary_match,stored_join_matches
    public :: native_assembly_control_map, native_assembly_control_correction

    type :: multipatch_join
        ! Patch identifiers are catalog variants, resolved to native ids when assembling.
        integer :: patch_a=0, side_a=0, patch_b=0, side_b=0, continuity=0
        logical :: reverse=.false., swap=.false., flip(2)=.false., geometric=.false.
        real(c_double), allocatable :: reparameterization(:)
    end type multipatch_join

contains

    pure subroutine multipatch_join_directions(kind,join,a,b)
        integer, intent(in) :: kind
        type(multipatch_join), intent(in) :: join
        integer, intent(out) :: a(3),b(3)

        a=boundary_axes(join%side_a)
        b=boundary_axes(join%side_b,join%swap,join%flip,join%reverse)
        if(kind<3)then
            a(kind:)=0
            b(kind:)=0
        end if
    end subroutine multipatch_join_directions

    subroutine inspect_native_assembly(group,valid,rational,controls,shared_controls,issue,selected,previous_rational)
        class(*), intent(in) :: group
        logical, intent(out) :: valid,rational
        integer, intent(out) :: controls,shared_controls
        type(debug), intent(out) :: issue
        integer, optional, intent(in) :: selected(:)
        logical, optional, intent(in) :: previous_rational
        integer, allocatable :: map(:)
        logical :: partial

        rational=.false.
        valid=.false.
        controls=0
        shared_controls=0
        select type(group)
        type is(nurbs_multipatch_curve)
            rational=group%is_rational()
        type is(nurbs_multipatch_surface)
            rational=group%is_rational()
        type is(nurbs_multipatch_volume)
            rational=group%is_rational()
        class default
            return
        end select
        ! Switching between ordinary and rational equations changes every denominator check.
        partial=present(selected).and.present(previous_rational)
        if(partial)partial=previous_rational.eqv.rational
        select type(group)
        type is(nurbs_multipatch_curve)
            if(partial)then
                call group%check_interfaces(issue,selected)
            else
                call group%check_interfaces(issue)
            end if
        type is(nurbs_multipatch_surface)
            if(partial)then
                call group%check_interfaces(issue,selected)
            else
                call group%check_interfaces(issue)
            end if
        type is(nurbs_multipatch_volume)
            if(partial)then
                call group%check_interfaces(issue,selected)
            else
                call group%check_interfaces(issue)
            end if
        end select
        valid=issue%ok
        if(.not.valid)return
        call native_assembly_control_map(group,map)
        if(allocated(map))then
            controls=size(map)
            if(size(map)>0)shared_controls=maxval(map)
        end if
    end subroutine inspect_native_assembly

    subroutine native_assembly_control_map(group,map,offsets)
        class(*), intent(in) :: group
        integer, allocatable, intent(out) :: map(:)
        integer, allocatable, optional, intent(out) :: offsets(:)

        select type(group)
        type is(nurbs_multipatch_curve)
            map=group%cmp_dof_map()
            if(present(offsets))offsets=group%cmp_dof_offsets()
        type is(nurbs_multipatch_surface)
            map=group%cmp_dof_map()
            if(present(offsets))offsets=group%cmp_dof_offsets()
        type is(nurbs_multipatch_volume)
            map=group%cmp_dof_map()
            if(present(offsets))offsets=group%cmp_dof_offsets()
        end select
    end subroutine native_assembly_control_map

    subroutine native_assembly_control_correction(group,map,points,weights,new_points,new_weights,pinned,delta,origin,error,diagnostic)
        class(*), intent(in) :: group
        integer, intent(in) :: map(:)
        real(rk), intent(in) :: points(:,:),weights(:),new_points(:,:),new_weights(:)
        logical, intent(in) :: pinned(:)
        real(rk), allocatable, intent(out) :: delta(:,:)
        real(rk), intent(out) :: origin(3)
        character(:), allocatable, intent(out) :: error
        type(debug), optional, intent(out) :: diagnostic
        type(debug) :: status
        integer, allocatable :: rowptr(:),columns(:)
        real(rk), allocatable :: coefficients(:)

        error='ForCAD could not assemble the continuity equations for this control edit.'
        select type(group)
        type is(nurbs_multipatch_curve)
            call group%cmp_dof_constraint(rowptr,columns,coefficients,field=.true.,err=status)
        type is(nurbs_multipatch_surface)
            call group%cmp_dof_constraint(rowptr,columns,coefficients,field=.true.,err=status)
        type is(nurbs_multipatch_volume)
            call group%cmp_dof_constraint(rowptr,columns,coefficients,field=.true.,err=status)
        class default
            return
        end select
        if(status%has_error())then
            if(present(diagnostic))diagnostic=status
            error=trim(status%get_message())
            return
        end if
        call continuity_control_correction(rowptr,columns,coefficients,map,points,weights,new_points,new_weights, &
            pinned,delta,origin,error,max_work_bytes=operation_memory_budget(),diagnostic=diagnostic)
    end subroutine native_assembly_control_correction

    pure function multipatch_side_label(kind,side) result(label)
        integer, intent(in) :: kind,side
        character(:), allocatable :: label
        character(5), parameter :: sides(6)=[character(5)::'u_min','u_max','v_min','v_max','w_min','w_max']

        label=''
        if(kind<1.or.kind>3.or.side<1.or.side>2*kind)return
        if(kind==1)then
            label='left'
            if(side==2)label='right'
        else
            label=sides(side)
        end if
    end function multipatch_side_label

    subroutine initialize_assembly(kind,group)
        integer, intent(in) :: kind
        class(*), allocatable, intent(out) :: group

        select case(kind)
        case(1)
            allocate(nurbs_multipatch_curve::group)
        case(2)
            allocate(nurbs_multipatch_surface::group)
        case(3)
            allocate(nurbs_multipatch_volume::group)
        case default
            return
        end select
    end subroutine initialize_assembly

    subroutine append_assembly_patch(group,patch,id)
        class(*), intent(inout) :: group
        class(*), intent(in) :: patch
        integer, intent(out) :: id

        id=0
        select type(group)
        type is(nurbs_multipatch_curve)
            select type(patch)
            type is(nurbs_curve)
                call group%add_patch(patch,id)
            end select
        type is(nurbs_multipatch_surface)
            select type(patch)
            type is(nurbs_surface)
                call group%add_patch(patch,id)
            end select
        type is(nurbs_multipatch_volume)
            select type(patch)
            type is(nurbs_volume)
                call group%add_patch(patch,id)
            end select
        end select
    end subroutine append_assembly_patch

    subroutine append_assembly_join(group,kind,spec,a,b,recorded,valid,issue,recheck)
        class(*), intent(inout) :: group
        integer, intent(in) :: kind,a,b
        type(multipatch_join), intent(in) :: spec
        logical, intent(out) :: recorded,valid
        type(debug), intent(out) :: issue
        logical, intent(in) :: recheck
        character(:), allocatable :: sa,sb
        real(rk), allocatable :: jet(:)

        recorded=.false.
        valid=.false.
        if(kind<3.and.(spec%swap.or.any(spec%flip)))then
            valid=native_boundary_match(group,a,b,spec,issue)
            return
        end if
        sa=multipatch_side_label(kind,spec%side_a)
        sb=multipatch_side_label(kind,spec%side_b)
        if(allocated(spec%reparameterization))jet=real(spec%reparameterization,rk)
        select type(group)
        type is(nurbs_multipatch_curve)
            call group%connect(a,sa,b,sb,spec%continuity,reverse=spec%reverse, &
                geometric=spec%geometric,reparameterization=jet)
            recorded=group%err%ok
            if(recorded)then
                if(recheck)call group%check_connection(group%get_nconnection(),issue)
            else
                issue=group%err
                call group%err%reset()
            end if
        type is(nurbs_multipatch_surface)
            call group%connect(a,sa,b,sb,spec%continuity,reverse=spec%reverse, &
                geometric=spec%geometric,reparameterization=jet)
            recorded=group%err%ok
            if(recorded)then
                if(recheck)call group%check_connection(group%get_nconnection(),issue)
            else
                issue=group%err
                call group%err%reset()
            end if
        type is(nurbs_multipatch_volume)
            call group%connect(a,sa,b,sb,spec%continuity,reverse=spec%reverse,swap=spec%swap,flip=spec%flip, &
                geometric=spec%geometric,reparameterization=jet)
            recorded=group%err%ok
            if(recorded)then
                if(recheck)call group%check_connection(group%get_nconnection(),issue)
            else
                issue=group%err
                call group%err%reset()
            end if
        end select
        valid=recorded.and.issue%ok
    end subroutine

    ! Compare the exact mapping before using a successful check from the same topology.
    logical function stored_join_matches(group,index,spec,members,a,b) result(matches)
        class(*), intent(in) :: group
        integer, intent(in) :: index,members(:)
        integer, intent(out) :: a,b
        type(multipatch_join), intent(in) :: spec
        type(multipatch_connection) :: join
        real(rk), allocatable :: jet(:)

        matches=.false.
        select type(group)
        type is(nurbs_multipatch_curve)
            join=group%get_connection(index)
        type is(nurbs_multipatch_surface)
            join=group%get_connection(index)
        type is(nurbs_multipatch_volume)
            join=group%get_connection(index)
        class default
            return
        end select
        a=join%get_patch_a()
        b=join%get_patch_b()
        if(min(a,b)<1.or.max(a,b)>size(members))return
        if(members(a)/=spec%patch_a.or.members(b)/=spec%patch_b)return
        if(join%get_side_a()/=spec%side_a.or.join%get_side_b()/=spec%side_b)return
        if(join%get_continuity()/=spec%continuity)return
        if(join%is_reversed().neqv.spec%reverse)return
        if(join%is_swapped().neqv.spec%swap)return
        if(any(join%is_flipped([1,2]).neqv.spec%flip))return
        if(join%is_geometric().neqv.spec%geometric)return
        if(spec%geometric.and.spec%continuity>0)then
            if(.not.allocated(spec%reparameterization))return
            jet=join%get_reparameterization()
            if(size(jet)/=size(spec%reparameterization))return
            if(any(jet/=real(spec%reparameterization,rk)))return
        end if
        matches=.true.
    end function

    logical function native_boundary_match(group,a,b,spec,issue) result(matches)
        class(*), intent(in) :: group
        integer, intent(in) :: a,b
        type(multipatch_join), intent(in) :: spec
        type(debug), intent(out) :: issue
        type(multipatch_connection) :: candidate
        real(rk), allocatable :: jet(:)

        if(allocated(spec%reparameterization))jet=real(spec%reparameterization,rk)
        call candidate%set(a,spec%side_a,b,spec%side_b,spec%continuity,reverse=spec%reverse, &
            swap=spec%swap,flip=spec%flip,geometric=spec%geometric,reparameterization=jet)
        select type(group)
        type is(nurbs_multipatch_curve)
            call group%check_connection(candidate,issue)
        type is(nurbs_multipatch_surface)
            call group%check_connection(candidate,issue)
        type is(nurbs_multipatch_volume)
            call group%check_connection(candidate,issue)
        class default
            matches=.false.
            return
        end select
        matches=issue%ok
    end function

end module studio_forcad_assembly

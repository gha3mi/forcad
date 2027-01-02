module forcad_studio_core_assembly
    use, intrinsic :: iso_c_binding, only: c_double
    use fordebug, only: debug
    use forcad_core, only: topology, connection_t => connection, rk, curve_t => curve, surface_t => surface, &
        volume_t => volume, multipatch_curve_t => multipatch_curve, multipatch_surface_t => multipatch_surface, &
        multipatch_volume_t => multipatch_volume
    use forcad_studio_system_memory, only: operation_memory_budget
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

        a=topology%boundary_axes(join%side_a)
        b=topology%boundary_axes(join%side_b,join%swap,join%flip,join%reverse)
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
        type is(multipatch_curve_t)
            rational=group%is_rational()
        type is(multipatch_surface_t)
            rational=group%is_rational()
        type is(multipatch_volume_t)
            rational=group%is_rational()
        class default
            return
        end select
        ! Switching between ordinary and rational equations changes every denominator check.
        partial=present(selected).and.present(previous_rational)
        if(partial)partial=previous_rational.eqv.rational
        select type(group)
        type is(multipatch_curve_t)
            if(partial)then
                call group%check_interfaces(issue,selected)
            else
                call group%check_interfaces(issue)
            end if
        type is(multipatch_surface_t)
            if(partial)then
                call group%check_interfaces(issue,selected)
            else
                call group%check_interfaces(issue)
            end if
        type is(multipatch_volume_t)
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
        type is(multipatch_curve_t)
            map=group%dof_map()
            if(present(offsets))offsets=group%dof_offsets()
        type is(multipatch_surface_t)
            map=group%dof_map()
            if(present(offsets))offsets=group%dof_offsets()
        type is(multipatch_volume_t)
            map=group%dof_map()
            if(present(offsets))offsets=group%dof_offsets()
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
        type is(multipatch_curve_t)
            call group%dof_constraint(rowptr,columns,coefficients,field=.true.,err=status)
        type is(multipatch_surface_t)
            call group%dof_constraint(rowptr,columns,coefficients,field=.true.,err=status)
        type is(multipatch_volume_t)
            call group%dof_constraint(rowptr,columns,coefficients,field=.true.,err=status)
        class default
            return
        end select
        if(status%has_error())then
            if(present(diagnostic))diagnostic=status
            error=trim(status%get_message())
            return
        end if
        call topology%control_correction(rowptr,columns,coefficients,map,points,weights,new_points,new_weights, &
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
            allocate(multipatch_curve_t::group)
        case(2)
            allocate(multipatch_surface_t::group)
        case(3)
            allocate(multipatch_volume_t::group)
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
        type is(multipatch_curve_t)
            select type(patch)
            type is(curve_t)
                call group%add_patch(patch,id)
            end select
        type is(multipatch_surface_t)
            select type(patch)
            type is(surface_t)
                call group%add_patch(patch,id)
            end select
        type is(multipatch_volume_t)
            select type(patch)
            type is(volume_t)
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
        type is(multipatch_curve_t)
            call group%connect(a,sa,b,sb,spec%continuity,reverse=spec%reverse, &
                geometric=spec%geometric,reparameterization=jet)
            recorded=group%err%ok
            if(recorded)then
                if(recheck)call group%check_connection(group%connection_count(),issue)
            else
                issue=group%err
                call group%err%reset()
            end if
        type is(multipatch_surface_t)
            call group%connect(a,sa,b,sb,spec%continuity,reverse=spec%reverse, &
                geometric=spec%geometric,reparameterization=jet)
            recorded=group%err%ok
            if(recorded)then
                if(recheck)call group%check_connection(group%connection_count(),issue)
            else
                issue=group%err
                call group%err%reset()
            end if
        type is(multipatch_volume_t)
            call group%connect(a,sa,b,sb,spec%continuity,reverse=spec%reverse,swap=spec%swap,flip=spec%flip, &
                geometric=spec%geometric,reparameterization=jet)
            recorded=group%err%ok
            if(recorded)then
                if(recheck)call group%check_connection(group%connection_count(),issue)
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
        type(connection_t) :: join
        real(rk), allocatable :: jet(:)

        matches=.false.
        select type(group)
        type is(multipatch_curve_t)
            join=group%connection(index)
        type is(multipatch_surface_t)
            join=group%connection(index)
        type is(multipatch_volume_t)
            join=group%connection(index)
        class default
            return
        end select
        a=join%patch_id_a()
        b=join%patch_id_b()
        if(min(a,b)<1.or.max(a,b)>size(members))return
        if(members(a)/=spec%patch_a.or.members(b)/=spec%patch_b)return
        if(join%side_id_a()/=spec%side_a.or.join%side_id_b()/=spec%side_b)return
        if(join%continuity()/=spec%continuity)return
        if(join%is_reversed().neqv.spec%reverse)return
        if(join%is_swapped().neqv.spec%swap)return
        if(any(join%is_flipped([1,2]).neqv.spec%flip))return
        if(join%is_geometric().neqv.spec%geometric)return
        if(spec%geometric.and.spec%continuity>0)then
            if(.not.allocated(spec%reparameterization))return
            jet=join%reparameterization()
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
        type(connection_t) :: candidate
        real(rk), allocatable :: jet(:)

        if(allocated(spec%reparameterization))jet=real(spec%reparameterization,rk)
        call candidate%define(a,spec%side_a,b,spec%side_b,spec%continuity,reverse=spec%reverse, &
            swap=spec%swap,flip=spec%flip,geometric=spec%geometric,reparameterization=jet)
        select type(group)
        type is(multipatch_curve_t)
            call group%check_connection(candidate,issue)
        type is(multipatch_surface_t)
            call group%check_connection(candidate,issue)
        type is(multipatch_volume_t)
            call group%check_connection(candidate,issue)
        class default
            matches=.false.
            return
        end select
        matches=issue%ok
    end function

end module forcad_studio_core_assembly

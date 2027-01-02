module forcad_studio_core_parameters
    use fordebug, only: debug,debug_error
    use forcad_core, only: rk, curve_t => curve, surface_t => surface, volume_t => volume
    implicit none(type, external)
    private

    public :: parameter_parts, extract_native_slice, extract_native_boundaries, extract_native_side

contains

    subroutine parameter_parts(geometry,axis,lo,hi,split,left,right,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        class(*), intent(in) :: geometry
        integer,intent(in) :: axis
        real(rk),intent(in) :: lo,hi
        logical,intent(in) :: split
        class(*), allocatable, intent(out) :: left,right
        type(curve_t) :: lower_curve,upper_curve
        type(surface_t) :: lower_surface,upper_surface
        type(volume_t) :: lower_volume,upper_volume

        select type(geometry)
        type is(curve_t)
            if(split)then
                call geometry%split(lo,lower_curve,upper_curve)
                allocate(left,source=lower_curve)
            else
                upper_curve=geometry%restrict(lo,hi)
            end if
            if (present(diagnostic)) diagnostic=upper_curve%err
            allocate(right,source=upper_curve)
        type is(surface_t)
            if(split)then
                call geometry%split(axis,lo,lower_surface,upper_surface)
                allocate(left,source=lower_surface)
            else
                upper_surface=geometry%restrict(axis,lo,hi)
            end if
            if (present(diagnostic)) diagnostic=upper_surface%err
            allocate(right,source=upper_surface)
        type is(volume_t)
            if(split)then
                call geometry%split(axis,lo,lower_volume,upper_volume)
                allocate(left,source=lower_volume)
            else
                upper_volume=geometry%restrict(axis,lo,hi)
            end if
            if (present(diagnostic)) diagnostic=upper_volume%err
            allocate(right,source=upper_volume)
        end select
    end subroutine parameter_parts

    subroutine extract_native_side(geometry,side,piece,error,diagnostic)
        class(*),intent(in) :: geometry
        integer,intent(in) :: side
        class(*),allocatable,intent(out) :: piece
        character(:),allocatable,intent(out) :: error
        type(debug),optional,intent(out) :: diagnostic
        integer :: axis
        real(rk) :: parameter

        if(side<1.or.side>6)then
            call boundary_error(error,diagnostic)
            return
        end if
        axis=(side+1)/2
        select type(g=>geometry)
        type is(surface_t)
            if(side>4)then
                call boundary_error(error,diagnostic)
                return
            end if
            parameter=g%knots(axis,merge(g%control_count(axis)+1,g%degree(axis)+1,mod(side,2)==0))
        type is(volume_t)
            parameter=g%knots(axis,merge(g%control_count(axis)+1,g%degree(axis)+1,mod(side,2)==0))
        class default
            call boundary_error(error,diagnostic)
            return
        end select
        call extract_native_slice(geometry,axis,parameter,piece,error,diagnostic)
    end subroutine extract_native_side

    subroutine extract_native_boundaries(geometry,sides,error,diagnostic)
        class(*), allocatable, intent(inout) :: geometry
        integer, intent(in) :: sides(:)
        character(:), allocatable, intent(out) :: error
        type(debug), optional, intent(out) :: diagnostic
        class(*), allocatable :: piece
        integer :: i,axis,remaining(3)

        remaining=[1,2,3]
        if(.not.allocated(geometry))then
            call boundary_error(error,diagnostic)
            return
        end if
        do i=1,size(sides)
            if(sides(i)==0)exit
            if(sides(i)<1.or.sides(i)>6)then
                call boundary_error(error,diagnostic)
                return
            end if
            axis=findloc(remaining,(sides(i)+1)/2,dim=1)
            if(axis==0)then
                call boundary_error(error,diagnostic)
                return
            end if
            call extract_native_side(geometry,2*axis-mod(sides(i),2),piece,error,diagnostic)
            if(len(error)>0)return
            call move_alloc(piece,geometry)
            remaining(axis:2)=remaining(axis+1:3)
            remaining(3)=0
        end do
        error=''
    end subroutine extract_native_boundaries

    subroutine extract_native_slice(geometry,axis,parameter,piece,error,diagnostic)
        class(*), intent(in) :: geometry
        integer, intent(in) :: axis
        real(rk), intent(in) :: parameter
        class(*), allocatable, intent(out) :: piece
        character(:), allocatable, intent(out) :: error
        type(debug), optional, intent(out) :: diagnostic
        type(curve_t) :: curve
        type(surface_t) :: surface

        ! Section picks use the literal trace, even on a wrapped upper seam.
        select type(geometry)
        type is(surface_t)
            curve=geometry%slice(axis,parameter,wrap=.false.)
            if(curve%err%has_error())then
                if(present(diagnostic))diagnostic=curve%err
                error=trim(curve%err%get_message())
                return
            end if
            allocate(piece,source=curve)
        type is(volume_t)
            surface=geometry%slice(axis,parameter,wrap=.false.)
            if(surface%err%has_error())then
                if(present(diagnostic))diagnostic=surface%err
                error=trim(surface%err%get_message())
                return
            end if
            allocate(piece,source=surface)
        class default
            call boundary_error(error,diagnostic)
            return
        end select
        error=''
    end subroutine extract_native_slice

    subroutine boundary_error(error,diagnostic)
        character(:),allocatable,intent(out) :: error
        type(debug),optional,intent(out) :: diagnostic
        type(debug) :: issue

        call issue%set(code=2014,category='workspace',location='extract_boundary', &
            message='The selected boundary is unavailable.', &
            suggestion='Select one boundary per direction on a surface or volume.',severity=debug_error)
        if(present(diagnostic))diagnostic=issue
        error=trim(issue%get_message())
    end subroutine boundary_error
end module forcad_studio_core_parameters

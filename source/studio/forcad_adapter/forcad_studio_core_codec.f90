module forcad_studio_core_codec
    use fordebug, only: debug
    use forcad_core, only: rk, curve_t => curve, surface_t => surface, volume_t => volume
    use forcad_studio_core_data, only: native_knot_axis
    implicit none(type, external)
    private


    type, public :: native_patch_data
        integer :: degree(3)=0, counts(3)=1
        logical :: wrap(3)=.false.
        type(native_knot_axis) :: axes(3)
        real(rk), allocatable :: points(:,:), weights(:)
        logical :: infer_degrees=.false.
    end type native_patch_data

    public :: collect_native_patch_data, restore_native_patch_data

contains

    logical function collect_native_patch_data(geometry,data) result(available)
        class(*), intent(in) :: geometry
        type(native_patch_data), intent(out) :: data
        integer :: axis

        available=.false.
        select type(geometry)
        type is(curve_t)
            data%degree(1)=geometry%degree()
            data%counts(1)=geometry%control_count()
            data%wrap(1)=geometry%parameter_wrapping()
            data%axes(1)%knots=geometry%knots()
            data%points=geometry%control_points()
            data%weights=geometry%stored_weights()
        type is(surface_t)
            data%degree(:2)=geometry%degree()
            data%counts(:2)=geometry%control_count()
            data%wrap(:2)=geometry%parameter_wrapping([1,2])
            do axis=1,2
                data%axes(axis)%knots=geometry%knots(axis)
            end do
            data%points=geometry%control_points()
            data%weights=geometry%stored_weights()
        type is(volume_t)
            data%degree=geometry%degree()
            data%counts=geometry%control_count()
            data%wrap=geometry%parameter_wrapping([1,2,3])
            do axis=1,3
                data%axes(axis)%knots=geometry%knots(axis)
            end do
            data%points=geometry%control_points()
            data%weights=geometry%stored_weights()
        class default
            return
        end select
        available=.true.
    end function collect_native_patch_data

    subroutine restore_native_patch_data(kind,data,geometry,diagnostic)
        integer, intent(in) :: kind
        type(native_patch_data), intent(in) :: data
        class(*), allocatable, intent(out) :: geometry
        type(debug), optional, intent(out) :: diagnostic
        integer :: axis

        if(kind<1.or.kind>size(data%axes).or..not.allocated(data%points))return
        do axis=1,kind
            if(.not.allocated(data%axes(axis)%knots))return
        end do
        select case(kind)
        case(1)
            allocate(curve_t::geometry)
            select type(geometry)
            type is(curve_t)
                if(data%infer_degrees)then
                    call geometry%define(data%axes(1)%knots,data%points,data%weights, &
                        wrap_parameters=data%wrap(1))
                else
                    call geometry%define(data%axes(1)%knots,data%points,data%weights, &
                        data%degree(1),data%wrap(1))
                end if
                if(present(diagnostic))diagnostic=geometry%err
            end select
        case(2)
            allocate(surface_t::geometry)
            select type(geometry)
            type is(surface_t)
                if(data%infer_degrees)then
                    call geometry%define(data%axes(1)%knots,data%axes(2)%knots,data%points,data%weights, &
                        wrap_parameters=data%wrap(:2))
                else
                    call geometry%define(data%axes(1)%knots,data%axes(2)%knots,data%points,data%weights, &
                        data%degree(:2),data%wrap(:2))
                end if
                if(present(diagnostic))diagnostic=geometry%err
            end select
        case(3)
            allocate(volume_t::geometry)
            select type(geometry)
            type is(volume_t)
                if(data%infer_degrees)then
                    call geometry%define(data%axes(1)%knots,data%axes(2)%knots,data%axes(3)%knots,data%points,data%weights, &
                        wrap_parameters=data%wrap)
                else
                    call geometry%define(data%axes(1)%knots,data%axes(2)%knots,data%axes(3)%knots,data%points,data%weights, &
                        data%degree,data%wrap)
                end if
                if(present(diagnostic))diagnostic=geometry%err
            end select
        case default
            return
        end select
    end subroutine restore_native_patch_data

end module forcad_studio_core_codec

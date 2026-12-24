module studio_forcad_measure
    use fordebug, only: debug,debug_error
    use forcad, only: rk, nurbs_curve, nurbs_surface, nurbs_volume
    implicit none(type, external)
    private
    public :: measure_native_patch
contains
    subroutine measure_native_patch(geometry,measure,diagnostic)
        class(*),intent(inout) :: geometry
        real(rk),intent(out) :: measure
        type(debug),intent(out) :: diagnostic

        select type(geometry)
        type is(nurbs_curve)
            call geometry%cmp_length(measure,err=diagnostic)
        type is(nurbs_surface)
            call geometry%cmp_area(measure,err=diagnostic)
        type is(nurbs_volume)
            call geometry%cmp_volume(measure,err=diagnostic,warn_reversed=.true.)
        class default
            measure=0.0_rk
            call diagnostic%set(code=2011,category='workspace',location='measure', &
                message='The selected object has no measurable geometry.', &
                suggestion='Select a curve, surface or volume.',severity=debug_error)
        end select
    end subroutine measure_native_patch
end module studio_forcad_measure

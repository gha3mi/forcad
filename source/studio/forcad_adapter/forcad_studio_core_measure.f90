module forcad_studio_core_measure
    use fordebug, only: debug,debug_error
    use forcad_core, only: rk, curve_t => curve, surface_t => surface, volume_t => volume
    implicit none(type, external)
    private
    public :: measure_native_patch
contains
    subroutine measure_native_patch(geometry,measure,diagnostic)
        class(*),intent(inout) :: geometry
        real(rk),intent(out) :: measure
        type(debug),intent(out) :: diagnostic

        select type(geometry)
        type is(curve_t)
            call geometry%length(measure,diagnostic=diagnostic)
        type is(surface_t)
            call geometry%area(measure,diagnostic=diagnostic)
        type is(volume_t)
            call geometry%volume(measure,diagnostic=diagnostic,warn_reversed=.true.)
        class default
            measure=0.0_rk
            call diagnostic%set(code=2011,category='workspace',location='measure', &
                message='The selected object has no measurable geometry.', &
                suggestion='Select a curve, surface or volume.',severity=debug_error)
        end select
    end subroutine measure_native_patch
end module forcad_studio_core_measure

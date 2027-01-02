!> Structured failure reporting belongs at operation boundaries, never in the sample loop.
module forcad_render_diagnostics

    use fordebug, only: debug, debug_error

    implicit none(type, external)
    private

    public :: debug, render_error

contains

    pure subroutine render_error(diagnostic, code, location, message, suggestion)
        type(debug), optional, intent(out) :: diagnostic
        integer, intent(in) :: code
        character(*), intent(in) :: location, message, suggestion
        if (present(diagnostic)) call diagnostic%set(debug_error, code, "render", message, location, suggestion)
    end subroutine render_error
end module forcad_render_diagnostics

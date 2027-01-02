module forcad_studio_timeline
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_core, only: analysis_data, rk
    use forcad_studio_fields, only: field_view_t
    implicit none(type, external)
    private

    ! The playhead belongs to the view. Neither seeking nor following a
    ! producer changes the saved document or its undo history.
    type, public :: timeline_state
        integer :: index=0, step=0
        real(rk) :: time=0, speed=1, origin=0
        integer(int64) :: started=0
        logical :: ready=.false., live=.false., incoming=.false., playing=.false., loop=.false.
        logical :: follow=.true., interpolate=.false., global_range=.false.
        type(analysis_data) :: frame, pending
        type(field_view_t) :: scratch
    contains
        procedure :: clear
    end type

contains

    subroutine clear(self)
        class(timeline_state), intent(out) :: self
        self%index=0
    end subroutine
end module forcad_studio_timeline

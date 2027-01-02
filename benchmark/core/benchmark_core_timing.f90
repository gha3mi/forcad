module benchmark_core_timing
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_core, only: rk
    implicit none(type, external)
    private
    public :: measurement, checked_abs

    type :: measurement
        integer(int64) :: begin_tick = 0, ticks = 0
        integer(int64) :: geometry_bytes = 0, scratch_bytes = 0, iterations = 0, subdivisions = 0
        integer :: work = 1, checks = 0
        real(real64) :: sum_squares = 0
        real(real64) :: error = 0, tolerance = 1.0e-10_real64
    contains
        procedure :: start, stop, check
    end type measurement
contains
    elemental real(rk) function checked_abs(value)
        real(rk), intent(in) :: value
        if (.not. ieee_is_finite(value)) error stop "Nonfinite benchmark result"
        checked_abs = abs(value)
    end function checked_abs

    subroutine start(this)
        class(measurement), intent(inout) :: this
        call system_clock(this%begin_tick)
    end subroutine start

    subroutine stop(this)
        class(measurement), intent(inout) :: this
        integer(int64) :: now
        call system_clock(now)
        this%ticks = this%ticks + now - this%begin_tick
    end subroutine stop

    subroutine check(this, difference)
        class(measurement), intent(inout) :: this
        real(real64), intent(in) :: difference
        if (.not. ieee_is_finite(difference)) error stop "Nonfinite benchmark result"
        this%checks = this%checks + 1
        this%sum_squares = this%sum_squares + difference**2
        this%error = max(this%error, abs(difference))
    end subroutine check
end module benchmark_core_timing

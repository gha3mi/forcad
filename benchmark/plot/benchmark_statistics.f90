!> Median and tail percentiles for benchmark timings.
module benchmark_statistics
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none(type, external)
    private
    public :: percentiles

contains

    ! Median and nearest-rank tail percentiles. Input order is not modified.
    function percentiles(values) result(latency)
        real(real64), intent(in) :: values(:)
        real(real64) :: latency(3), value
        real(real64), allocatable :: sorted(:)
        integer :: i, j, gap, n

        n = size(values)
        if (n == 0) error stop "No observations"
        sorted = values
        gap = n / 2
        do while (gap > 0)
            do i = gap + 1, n
                value = sorted(i)
                j = i
                do while (j > gap)
                    if (sorted(j - gap) <= value) exit
                    sorted(j) = sorted(j - gap)
                    j = j - gap
                end do
                sorted(j) = value
            end do
            gap = gap / 2
        end do
        latency = [0.5_real64 * (sorted((n + 1) / 2) + sorted(n / 2 + 1)), &
                   sorted(ceiling(0.95_real64 * n)), sorted(ceiling(0.99_real64 * n))]
    end function percentiles

end module benchmark_statistics

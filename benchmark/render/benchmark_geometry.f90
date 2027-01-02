!> Exact quarter-cylinder fixture for ray queries.
module benchmark_geometry
    use forcad_core, only: surface, dp => rk
    implicit none(type, external)
    private
    public :: canopy

contains

    ! Exact quarter cylinder with its axis along Y. The top satisfies x² + (z + 0.5)² = radius².
    subroutine canopy(panel, radius)
        type(surface), intent(out) :: panel
        real(dp), intent(in) :: radius
        real(dp), parameter :: c = sqrt(0.5_dp)
        real(dp) :: points(6, 3)
        integer :: row

        do row = 0, 3, 3
            points(row+1:row+3, 1) = radius*[-c, 0.0_dp, c]
            points(row+1:row+3, 2) = merge(-0.8_dp, 0.8_dp, row == 0)
            points(row+1:row+3, 3) = radius*[c, 2*c, c] - 0.5_dp
        end do
        call panel%define(counts=[3, 2], points=points, weights=[1.0_dp, c, 1.0_dp, 1.0_dp, c, 1.0_dp])
        if (.not. panel%err%ok) error stop panel%err%get_message()
    end subroutine canopy

end module benchmark_geometry

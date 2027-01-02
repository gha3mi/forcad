!> Compare polynomial and rational least-squares fits to a quarter of an annular cylinder.
program example_fit_volume
    use forcad_core, only: rk, volume, grid
    implicit none(type, external)

    type(volume) :: sector
    integer, parameter :: n(3) = [25, 5, 4]
    real(rk), parameter :: outer = 1.0_rk, inner = 0.5_rk, height = 1.0_rk
    real(rk), parameter :: quarter_turn = acos(-1.0_rk) / 2.0_rk
    real(rk), parameter :: bounds(2) = [0.0_rk, 1.0_rk]
    integer, parameter :: ends(2) = [-1, -1]
    real(rk) :: u(n(1)), v(n(2)), w(n(3)), points(product(n), 3), radius(product(n))
    real(rk), allocatable :: uvw(:, :)

    ! U follows the angle. V runs from the outer to the inner wall to keep a positive Jacobian.
    call grid%fill_uniform(0.0_rk, 1.0_rk, u)
    call grid%fill_uniform(0.0_rk, 1.0_rk, v)
    call grid%fill_uniform(0.0_rk, 1.0_rk, w)
    call grid%ndgrid(u, v, w, uvw)
    radius = outer - (outer - inner) * uvw(:, 2)
    points(:, 1) = radius * cos(quarter_turn * uvw(:, 1))
    points(:, 2) = radius * sin(quarter_turn * uvw(:, 1))
    points(:, 3) = height * uvw(:, 3)

    call sector%define(degree=[2, 1, 1], breaks_u=bounds, breaks_v=bounds, breaks_w=bounds, &
        continuity_u=ends, continuity_v=ends, continuity_w=ends)
    if (.not. sector%err%ok) error stop sector%err%get_message()

    call sector%fit_bspline(uvw, points, n)
    if (.not. sector%err%ok) error stop sector%err%get_message()
    call report("bspline")

    call sector%fit_nurbs(uvw, points, n, max_iterations=100)
    if (.not. sector%err%ok) error stop sector%err%get_message()
    call report("nurbs")

contains

    subroutine report(method)
        character(*), intent(in) :: method
        real(rk) :: distance(product(n), 1), capacity
        real(rk), parameter :: exact = quarter_turn * (outer**2 - inner**2) * height / 2

        ! Reject inverted parameterizations at the quadrature points.
        call sector%volume(capacity, quadrature_order=[8, 2, 2], strict=.true.)
        if (.not. sector%err%ok) error stop sector%err%get_message()
        print "(a,es12.5)", method // " relative volume error = ", abs(capacity / exact - 1)

        call sector%sample(u=u, v=v, w=w)
        if (.not. sector%err%ok) error stop sector%err%get_message()
        distance(:, 1) = norm2(sector%samples() - points, dim=2)
        print "(a,es12.5)", method // " RMS point error = ", norm2(distance) / sqrt(real(product(n), rk))

        call sector%export_samples("build/fit_volume_" // method // ".vtk", &
            point_data=distance, field_names=["distance"])
        if (.not. sector%err%ok) error stop sector%err%get_message()
    end subroutine report

end program example_fit_volume

!> Fit the upper surface of a symmetric airfoil to measured sections near its leading edge.
program example_fit_curve
    use forcad_core, only: rk, curve, grid
    implicit none(type, external)

    integer, parameter :: n = 41
    real(rk), parameter :: chord = 250, thickness = 0.12_rk, uncertainty = 0.02_rk  ! lengths in mm
    type(curve) :: profile
    real(rk) :: u(n), x(n), points(n, 2), residual(n, 1)

    ! Simulate a scan of a NACA 0012 section. Sampling in sqrt(x/chord) resolves the round nose.
    call grid%fill_uniform(0.0_rk, 1.0_rk, u)
    x = u**2
    points(:, 1) = chord * x
    points(:, 2) = 5 * thickness * chord * (0.2969_rk*u - 0.1260_rk*x - 0.3516_rk*x**2 + &
        0.2843_rk*x**3 - 0.1015_rk*x**4) + uncertainty * sin(75*u)

    ! Four cubic spans share tangent and curvature at the internal knots.
    call profile%define(degree=3, breaks_u=[0.0_rk, 0.25_rk, 0.5_rk, 0.75_rk, 1.0_rk], continuity_u=[-1, 2, 2, 2, -1])
    if (.not. profile%err%ok) error stop profile%err%get_message()
    call profile%fit_bspline(u, points, n)
    if (.not. profile%err%ok) error stop profile%err%get_message()
    call profile%sample(parameters=u)
    if (.not. profile%err%ok) error stop profile%err%get_message()

    residual(:, 1) = norm2(profile%samples() - points, dim=2)
    print "(a,f8.5,a)", "Maximum profile error = ", maxval(residual), " mm"
    call profile%export_samples("build/fit_curve.vtk", point_data=residual, field_names=["residual_mm"])
    if (.not. profile%err%ok) error stop profile%err%get_message()
end program example_fit_curve

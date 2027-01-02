!> Define an exact rational quarter circle and compare its IGES round trip with the original.
program example_curve
    use forcad_core, only: rk, curve, iges_reader, diagnostic
    implicit none(type, external)

    real(rk), parameter :: radius = 2.0_rk
    real(rk), parameter :: knots(6) = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
    real(rk), parameter :: weights(3) = [1.0_rk, sqrt(0.5_rk), 1.0_rk]
    character(*), parameter :: path = "build/curve.iges"
    real(rk) :: points(3, 3), midpoint(3), gap
    type(curve) :: arc, restored
    type(iges_reader) :: file
    type(diagnostic) :: issue
    logical :: ok

    ! Each row holds one XYZ point in inches. The middle weight makes this quadratic arc circular.
    points(1, :) = [radius, 0.0_rk, 0.0_rk]
    points(2, :) = [radius, radius, 0.0_rk]
    points(3, :) = [0.0_rk, radius, 0.0_rk]
    call arc%define(knots_u=knots, points=points, weights=weights)
    if (.not. arc%err%ok) error stop arc%err%get_message()

    midpoint = arc%evaluate(0.5_rk)
    print "(a,3f10.6)", "Midpoint (in) ", midpoint
    if (abs(norm2(midpoint) - radius) > 1.0e-12_rk * radius) error stop "Arc radius mismatch"

    ! IGES stores the spline. Read it back and check the influence of the middle weight.
    call arc%export_iges(path)
    if (.not. arc%err%ok) error stop arc%err%get_message()
    call file%open(path, issue)
    if (.not. issue%ok) error stop issue%get_message()
    call file%import(1, restored, ok, issue)
    if (.not. ok) error stop issue%get_message()
    gap = norm2(restored%evaluate(0.5_rk) - midpoint)
    print "(a,es12.4)", "IGES midpoint error (in) ", gap
    ! The text record rounds coordinates and weights to seven significant digits.
    if (gap > 1.0e-6_rk * radius) error stop "IGES midpoint changed"

    ! Open both VTK files together to compare the control polygon with the sampled arc.
    call arc%export_controls("build/curve_controls.vtk")
    if (.not. arc%err%ok) error stop arc%err%get_message()
    call arc%sample(counts=41)
    if (.not. arc%err%ok) error stop arc%err%get_message()
    call arc%export_samples("build/curve_samples.vtk")
    if (.not. arc%err%ok) error stop arc%err%get_message()
end program example_curve

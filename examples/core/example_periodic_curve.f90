!> Design a smooth cam with an adjustable nose and verify position and tangent continuity at its seam.
program example_periodic_curve
    use forcad_core, only: rk, curve
    implicit none(type, external)

    real(rk), parameter :: base = 20.0_rk, lift = 8.0_rk
    integer, parameter :: n = 8, degree = 2
    real(rk), parameter :: pi = acos(-1.0_rk), period = real(n, rk)
    type(curve) :: cam
    real(rk) :: controls(n + degree, 3), knots(n + 2 * degree + 1), angle, position_gap, tangent_gap
    integer :: i

    ! A uniform control octagon surrounds the shaft. Extend its first vertex along X (mm).
    do i = 1, n
        angle = 2 * pi * (i - 1) / n
        controls(i, :) = base * [cos(angle), sin(angle), 0.0_rk]
    end do
    controls(1, 1) = base + lift

    ! Repeat two controls and extend the uniform knot spacing outside the physical interval [0,n].
    controls(n + 1:, :) = controls(:degree, :)
    knots = [(real(i, rk), i=-degree, n + degree)]
    call cam%define(points=controls, knots_u=knots, degree=degree, wrap_parameters=.false.)
    if (.not. cam%err%ok) error stop cam%err%get_message()
    if (cam%parameter_topology() /= "periodic") error stop "Expected a periodic cam profile"

    ! With wrapping off, the two evaluations genuinely approach the join from opposite sides.
    position_gap = norm2(cam%evaluate(0.0_rk, side=1) - cam%evaluate(period, side=-1))
    tangent_gap = norm2(cam%evaluate(0.0_rk, order=1, side=1) - cam%evaluate(period, order=1, side=-1))
    print "(a,2es12.4)", "Position and tangent gaps ", position_gap, tangent_gap
    print "(a,*(1x,i0))", "Independent control IDs", cam%dof_map()
    if (max(position_gap, tangent_gap) > 1.0e-12_rk * base) error stop "Cam seam mismatch"

    call cam%sample(counts=16 * n + 1)
    if (.not. cam%err%ok) error stop cam%err%get_message()
    call cam%export_samples("build/periodic_curve.vtk")
    if (.not. cam%err%ok) error stop cam%err%get_message()
end program example_periodic_curve

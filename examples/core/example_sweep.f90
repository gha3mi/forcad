!> Fit a helical centerline and sweep an annular section along it.
program example_sweep
    use forcad_core, only: rk, curve, surface, volume, frame_t => frame, minimum_twist
    implicit none(type, external)

    integer, parameter :: turns = 3, spans = 16 * turns, samples = 4 * spans + 1
    real(rk), parameter :: pi = acos(-1.0_rk), radius = 1.0_rk, pitch = 1.5_rk
    real(rk), parameter :: inner = 0.1_rk, outer = 0.2_rk, tolerance = 0.001_rk
    real(rk), parameter :: origin(3) = 0.0_rk
    type(curve) :: path
    type(frame_t) :: section
    type(surface) :: annulus
    type(volume) :: coil
    real(rk) :: t(samples), xyz(samples, 3), breaks(spans + 1), start(3), finish(3), angle
    integer :: i
    logical :: ok

    ! Pitch measures the rise per turn. Fit a smooth cubic spline to the sampled helix.
    do i = 1, samples
        t(i) = real(i - 1, rk) / (samples - 1)
        angle = 2 * pi * turns * t(i)
        xyz(i, :) = [radius * cos(angle), radius * sin(angle), pitch * turns * t(i)]
    end do
    breaks = t(::4)
    call path%define(breaks_u=breaks, degree=3, continuity_u=[-1, (2, i=1, spans - 1), -1])
    if (.not. path%err%ok) error stop path%err%get_message()
    call path%fit_bspline(t, xyz, samples)
    if (.not. path%err%ok) error stop path%err%get_message()
    start = path%evaluate(0.0_rk)
    finish = path%evaluate(1.0_rk)
    print "(i0,a,f8.4,a,f8.4)", turns, " turns, rise (m) ", finish(3) - start(3), " expected ", pitch * turns

    if (abs(finish(3) - start(3) - pitch * turns) > 1.0e-9_rk) error stop "Helix rise mismatch"

    ! The ring runs counterclockwise, then outward. Point its frame normal back for a positive volume Jacobian.
    call section%from_normal(start, -path%evaluate(0.0_rk, order=1), ok)
    if (.not. ok) error stop "The helix needs a nonzero starting tangent"
    call annulus%ring(origin, radius1=inner, radius2=outer, frame=section)
    if (.not. annulus%err%ok) error stop annulus%err%get_message()
    call coil%sweep(annulus, path, transport=minimum_twist, tolerance=tolerance)
    if (.not. coil%err%ok) error stop coil%err%get_message()

    if (abs(norm2(coil%evaluate([0.0_rk, 1.0_rk, 1.0_rk]) - finish) - outer) > tolerance) then
        error stop "Sweep lost the outer radius at the outlet"
    end if

    call path%sample(counts=samples)
    if (.not. path%err%ok) error stop path%err%get_message()
    call path%export_samples("build/sweep_centerline.vtk")
    if (.not. path%err%ok) error stop path%err%get_message()
    call coil%sample(counts=[37, 3, samples])
    if (.not. coil%err%ok) error stop coil%err%get_message()
    call coil%export_samples("build/sweep_pipe.vtk")
    if (.not. coil%err%ok) error stop coil%err%get_message()
end program example_sweep

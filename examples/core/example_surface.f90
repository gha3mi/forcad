!> Refine an arched canopy and recover the original control-net size without changing its shape.
program example_surface
    use forcad_core, only: rk, surface
    implicit none(type, external)

    real(rk), parameter :: span = 4.0_rk, depth = 3.0_rk, rise(2) = [1.0_rk, 2.0_rk]
    real(rk), parameter :: new_knots(2) = [0.25_rk, 0.75_rk], tolerance = 1.0e-10_rk
    real(rk), parameter :: probes(3, 2) = reshape([0.16_rk, 0.50_rk, 0.82_rk, 0.20_rk, 0.50_rk, 0.63_rk], [3, 2])
    real(rk) :: points(6, 3), before(3, 3), gap, bound
    type(surface) :: canopy
    integer :: accepted

    ! U follows each quadratic arch. A middle control at twice the rise gives the requested crown.
    points(1:3, 1) = [0.0_rk, span / 2, span]
    points(4:6, 1) = points(1:3, 1)
    points(1:3, 2) = 0.0_rk
    points(4:6, 2) = depth
    points(:, 3) = 0.0_rk
    points(2:5:3, 3) = 2 * rise
    call canopy%define(counts=[3, 2], points=points)
    if (.not. canopy%err%ok) error stop canopy%err%get_message()
    before = canopy%evaluate(probes)

    ! Split U into three spans and raise V from linear to quadratic.
    call canopy%insert_knots(direction=1, knots=new_knots, multiplicity=[1, 1])
    if (.not. canopy%err%ok) error stop canopy%err%get_message()
    call canopy%elevate_degree(direction=2, degree_steps=1)
    if (.not. canopy%err%ok) error stop canopy%err%get_message()
    gap = maxval(abs(canopy%evaluate(probes) - before))
    print "(a,i0,a,i0,a,es12.4)", "Refined control net ", canopy%control_count(1), " x ", canopy%control_count(2), &
        ", maximum coordinate change (m) ", gap
    if (gap > tolerance) error stop "Refinement changed the canopy"

    call canopy%export_controls("build/surface_controls.vtk")
    if (.not. canopy%err%ok) error stop canopy%err%get_message()
    call canopy%export_mapped_parameters("build/surface_knot_lines.vtk")
    if (.not. canopy%err%ok) error stop canopy%err%get_message()
    call canopy%sample(counts=[41, 13])
    if (.not. canopy%err%ok) error stop canopy%err%get_message()
    call canopy%export_samples("build/surface_samples.vtk")
    if (.not. canopy%err%ok) error stop canopy%err%get_message()

    ! Coarsening can be partial. Check the accepted steps and the control counts.
    call canopy%remove_knots(1, new_knots, [1, 1])
    if (.not. canopy%err%ok) error stop canopy%err%get_message()
    call canopy%reduce_degree(2, 1, tolerance, accepted, bound)
    if (.not. canopy%err%ok) error stop canopy%err%get_message()
    if (accepted /= 1 .or. any(canopy%control_count() /= [3, 2])) error stop "Coarsening was incomplete"
    if (maxval(abs(canopy%evaluate(probes) - before)) > tolerance) error stop "Coarsening changed the canopy"
    print "(a,es12.4)", "Degree reduction error bound (m) ", bound
end program example_surface

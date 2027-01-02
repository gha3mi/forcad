!> Fit a C-shaped clamp to an inclined fixture and rotate it about its local spindle.
program example_working_frame
    use forcad_core, only: rk, curve, surface, volume, frame_t => frame, transform
    implicit none(type, external)

    real(rk), parameter :: center(3) = [25.0_rk, 0.0_rk, 0.0_rk]
    real(rk), parameter :: outer = 20.0_rk, inner = 15.0_rk, depth = 8.0_rk
    real(rk), parameter :: angle = acos(-1.0_rk) / 3, lift = 5.0_rk
    type(frame_t) :: fixture
    type(transform) :: turn
    type(curve) :: rim
    type(surface) :: base
    type(volume) :: clamp
    real(rk) :: edge(3), front(3), back(3), local(3)
    logical :: ok

    ! Pick three points in millimeters to establish the origin, X axis and XY plane.
    call fixture%from_points([30.0_rk, 0.0_rk, 10.0_rk], [40.0_rk, 0.0_rk, 10.0_rk], [30.0_rk, 4.0_rk, 13.0_rk], ok)
    if (.not. ok) error stop "The fixture points must be noncollinear"
    call rim%c_shape(center, outer, frame=fixture)
    if (.not. rim%err%ok) error stop rim%err%get_message()
    call base%c_shape(center, outer, inner, frame=fixture)
    if (.not. base%err%ok) error stop base%err%get_message()
    call clamp%c_shape(center, outer, inner, length=depth, frame=fixture)
    if (.not. clamp%err%ok) error stop clamp%err%get_message()

    edge = rim%evaluate(0.0_rk)
    front = base%evaluate([0.0_rk, 0.0_rk])
    back = clamp%evaluate([0.0_rk, 0.0_rk, 1.0_rk])
    if (norm2(front - edge) > 1.0e-10_rk) error stop "Rim and base do not meet"
    print "(a,3f8.3)", "Depth vector in world (mm) ", back - front
    print "(a,3f8.3)", "Depth vector in frame (mm) ", fixture%vector_to_local(back - front)

    ! Set the spindle, angle and lift in local coordinates. Resolve the whole edit once.
    turn%pivot = center
    turn%offset = [0.0_rk, 0.0_rk, lift]
    call turn%set_axis_rotation([0.0_rk, 0.0_rk, 1.0_rk], angle, ok)
    if (.not. ok) error stop "Invalid spindle"
    call turn%resolve_frame(fixture)
    call clamp%transform(turn)
    if (.not. clamp%err%ok) error stop clamp%err%get_message()
    local = fixture%point_to_local(clamp%evaluate([0.0_rk, 0.0_rk, 1.0_rk]))
    print "(a,3f8.3)", "Moved point in frame (mm)  ", local
    if (norm2(local - center - [outer * cos(angle), outer * sin(angle), depth + lift]) > 1.0e-10_rk) then
        error stop "Unexpected local position"
    end if

    call clamp%sample(counts=[65, 5, 9])
    if (.not. clamp%err%ok) error stop clamp%err%get_message()
    call clamp%export_samples("build/working_frame.vtk")
    if (.not. clamp%err%ok) error stop clamp%err%get_message()
end program example_working_frame

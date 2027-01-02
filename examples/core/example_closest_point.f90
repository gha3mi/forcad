!> Compare vertex snapping, surface and edge clearance and the projection into a solid.
program example_closest_point
    use forcad_core, only: rk, curve, surface, volume
    implicit none(type, external)

    real(rk), parameter :: lengths(3) = [4.0_rk, 2.0_rk, 3.0_rk]
    real(rk), parameter :: tolerance = sqrt(epsilon(1.0_rk))
    real(rk), parameter :: probe(3) = [3.0_rk, 0.5_rk, 4.0_rk]
    type(volume) :: block
    type(surface) :: face
    type(curve) :: edge
    real(rk) :: point(3), uv(2), u, uvw(3), clearance, interior(3)
    integer :: vertex

    call block%box(lengths, counts=[2, 2, 2])
    if (.not. block%err%ok) error stop block%err%get_message()
    face = block%slice(direction=3, parameter=1.0_rk)
    if (.not. face%err%ok) error stop face%err%get_message()

    ! Only the four corners are eligible for a vertex snap.
    call face%sample(counts=[2, 2])
    if (.not. face%err%ok) error stop face%err%get_message()
    call face%nearest_sample(point=probe, position=point, id=vertex)
    if (vertex == 0) error stop "No cached vertex found"
    print "(a,i0,a,f8.3)", "Vertex ", vertex, " distance (mm) ", norm2(probe - point)

    ! The closest point on the top face lies between these samples.
    call face%closest_point(probe, tolerance, max_iterations=30, parameters=uv, position=point)
    if (.not. face%err%ok) error stop face%err%get_message()
    clearance = norm2(probe - point)
    print "(a,2f8.3,a,f8.3)", "Surface UV ", uv, "  distance (mm) ", clearance
    if (abs(clearance - (probe(3) - lengths(3))) > tolerance) error stop "Incorrect face clearance"

    edge = face%slice(direction=2, parameter=0.0_rk)
    if (.not. edge%err%ok) error stop edge%err%get_message()
    call edge%closest_point(probe, tolerance, max_iterations=30, parameters=u, position=point)
    if (.not. edge%err%ok) error stop edge%err%get_message()
    print "(a,f8.3,a,f8.3)", "Edge U     ", u, "          distance (mm) ", norm2(probe - point)
    if (abs(norm2(probe - point) - hypot(clearance, probe(2))) > tolerance) error stop "Incorrect edge clearance"

    ! A volume search also accepts interior points. Move the probe to half the block height.
    call block%closest_point(probe, tolerance, max_iterations=30, parameters=uvw, position=point)
    if (.not. block%err%ok) error stop block%err%get_message()
    print "(a,3f8.3)", "Exterior probe projects to UVW ", uvw
    if (abs(norm2(probe - point) - clearance) > tolerance) error stop "Solid projection missed the top face"
    interior = [probe(:2), lengths(3) / 2]
    call block%closest_point(interior, tolerance, max_iterations=30, parameters=uvw, position=point)
    if (.not. block%err%ok) error stop block%err%get_message()
    print "(a,3f8.3)", "Interior probe has UVW         ", uvw
    if (norm2(point - interior) > tolerance) error stop "Interior point was not recovered"
end program example_closest_point

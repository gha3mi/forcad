!> Revolve a pipe section about a tilted axis and verify the material volume from the bend length.
program example_revolve
    use forcad_core, only: rk, surface, volume, frame_t => frame, plane_xz
    implicit none(type, external)

    real(rk), parameter :: pi = acos(-1.0_rk)
    real(rk), parameter :: radius = 150.0_rk, inner = 30.0_rk, outer = 35.0_rk
    real(rk), parameter :: angle = 90.0_rk * pi / 180
    real(rk), parameter :: pivot(3) = [25.0_rk, 10.0_rk, 0.0_rk], axis(3) = [0.0_rk, 0.6_rk, 0.8_rk]
    type(frame_t) :: bend
    type(surface) :: annulus
    type(volume) :: pipe
    real(rk) :: material, expected
    logical :: ok

    ! The inlet lies in local XZ with its center one bend radius from the axis.
    call bend%define(pivot, [1.0_rk, 0.0_rk, 0.0_rk], axis, ok)
    if (.not. ok) error stop "Cannot define the bend plane"
    call annulus%ring([radius, 0.0_rk, 0.0_rk], inner, outer, frame=bend%on_plane(plane_xz))
    if (.not. annulus%err%ok) error stop annulus%err%get_message()
    call pipe%revolve(annulus, pivot=pivot, axis=axis, angle=angle)
    if (.not. pipe%err%ok) error stop pipe%err%get_message()

    ! The centroid travels an arc of length radius * angle.
    call pipe%volume(material, quadrature_order=[14, 2, 12])
    if (.not. pipe%err%ok) error stop pipe%err%get_message()
    expected = pi * (outer**2 - inner**2) * radius * abs(angle)
    print "(a,f12.4,a,es12.4)", "Elbow volume (mm^3) ", material, " relative error ", abs(material / expected - 1)
    if (abs(material / expected - 1) > 1.0e-9_rk) error stop "Incorrect elbow volume"

    call pipe%sample(counts=[49, 3, 31])
    if (.not. pipe%err%ok) error stop pipe%err%get_message()
    call pipe%export_samples("build/revolve.vtk")
    if (.not. pipe%err%ok) error stop pipe%err%get_message()
end program example_revolve

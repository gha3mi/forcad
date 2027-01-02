!> Rotate and translate a tapered support, then extract a section and inspect the top face.
program example_volume
    use forcad_core, only: rk, volume, surface
    implicit none(type, external)

    real(rk), parameter :: base(2) = [4.0_rk, 2.0_rk], top_scale = 0.5_rk, height = 3.0_rk
    real(rk), parameter :: quarter_turn = acos(-1.0_rk) / 2, offset(3) = [5.0_rk, 0.0_rk, 1.0_rk]
    real(rk), parameter :: top_center(3) = [0.5_rk, 0.5_rk, 1.0_rk], cut = 0.5_rk
    real(rk) :: points(8, 3), area, expected
    type(volume) :: solid
    type(surface) :: section

    ! U varies fastest in each layer. Scale the upper rectangle about its center.
    points(:4, 1) = base(1) * [0, 1, 0, 1]
    points(:4, 2) = base(2) * [0, 0, 1, 1]
    points(:4, 3) = 0.0_rk
    points(5:, :2) = top_scale * points(:4, :2) + (1 - top_scale) * spread(base / 2, dim=1, ncopies=4)
    points(5:, 3) = height
    call solid%define(counts=[2, 2, 2], points=points)
    if (.not. solid%err%ok) error stop solid%err%get_message()
    call solid%sample(counts=[9, 5, 7])
    if (.not. solid%err%ok) error stop solid%err%get_message()

    ! A turn about Z (radians) followed by a translation also moves the cached samples.
    print "(a,3f8.3)", "Top center before (m) ", solid%evaluate(top_center)
    call solid%transform(angles=[0.0_rk, 0.0_rk, quarter_turn], offset=offset)
    if (.not. solid%err%ok) error stop solid%err%get_message()
    print "(a,3f8.3)", "Top center after (m)  ", solid%evaluate(top_center)
    print "(a,4i3)", "Top control IDs       ", solid%element_faces(elem=1, face=2)
    call solid%export_samples("build/volume_samples.vtk")
    if (.not. solid%err%ok) error stop solid%err%get_message()

    ! The section width and depth vary linearly with W. Its area varies quadratically.
    section = solid%slice(direction=3, parameter=cut)
    if (.not. section%err%ok) error stop section%err%get_message()
    call section%area(area)
    if (.not. section%err%ok) error stop section%err%get_message()
    expected = product(base) * (1 + cut * (top_scale - 1))**2
    if (abs(area - expected) > 1.0e-10_rk * expected) error stop "Incorrect section area"
    print "(a,f8.3)", "Section area (m^2)    ", area
end program example_volume

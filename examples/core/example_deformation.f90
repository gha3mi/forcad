!> Twist and extend a beam by editing a compact free-form deformation lattice in its local frame.
program example_deformation
    use forcad_core, only: rk, volume, lattice, frame_t => frame, transform
    implicit none(type, external)

    real(rk), parameter :: lengths(3) = [20.0_rk, 10.0_rk, 120.0_rk]
    real(rk), parameter :: angle = acos(-1.0_rk) / 4, extension = 5.0_rk
    type(frame_t) :: fixture
    type(volume) :: beam
    type(lattice) :: cage
    type(transform) :: twist
    real(rk), allocatable :: controls(:, :)
    real(rk) :: handle(3), corner(3), tip(3)
    integer :: id
    logical :: ok
    character(:), allocatable :: detail

    call fixture%define([10.0_rk, 0.0_rk, 0.0_rk], [1.0_rk, 0.0_rk, 0.0_rk], [0.0_rk, 0.6_rk, 0.8_rk], ok)
    if (.not. ok) error stop "Invalid fixture"
    call beam%box(lengths, counts=[2, 2, 3], frame=fixture)
    if (.not. beam%err%ok) error stop beam%err%get_message()
    call beam%refine(direction=3, divisions=12)
    if (.not. beam%err%ok) error stop beam%err%get_message()
    call cage%fit(beam%control_points(), detail, nc=[2, 2, 3], frame=fixture)
    if (len(detail) > 0) error stop detail

    ! U varies fastest. Rotate the last four handles about the free-end center.
    twist%pivot = [lengths(:2) / 2, lengths(3)]
    call twist%set_axis_rotation([0.0_rk, 0.0_rk, 1.0_rk], angle, ok)
    if (.not. ok) error stop "Invalid twist axis"
    do id = 9, 12
        handle = cage%handle_position(id, fixture)
        call cage%edit_handle(id, detail, position=twist%point(handle), frame=fixture)
        if (len(detail) > 0) error stop detail
    end do

    ! Move both U rows on the end face by 5 mm along local Z, leaving the root fixed.
    do id = 9, 11, 2
        call cage%edit_handle(id, detail, row=1, offset=[0.0_rk, 0.0_rk, extension], frame=fixture)
        if (len(detail) > 0) error stop detail
    end do
    call cage%evaluate(controls, detail)
    if (len(detail) > 0) error stop detail
    call beam%set_control_points(controls)
    if (.not. beam%err%ok) error stop beam%err%get_message()

    corner = fixture%point_to_local(beam%evaluate([0.0_rk, 0.0_rk, 0.0_rk]))
    tip = fixture%point_to_local(beam%evaluate([1.0_rk, 1.0_rk, 1.0_rk]))
    print "(a,3f10.4)", "Local tip corner (mm) ", tip
    if (norm2(corner) > 1.0e-10_rk) error stop "Clamped root moved"
    if (norm2(tip - twist%point(lengths) - [0.0_rk, 0.0_rk, extension]) > 1.0e-10_rk) error stop "Tip mismatch"

    call cage%volume%export_controls("build/deformation_lattice.vtk")
    if (.not. cage%volume%err%ok) error stop cage%volume%err%get_message()
    call beam%sample(counts=[9, 5, 49])
    if (.not. beam%err%ok) error stop beam%err%get_message()
    call beam%export_samples("build/deformation.vtk")
    if (.not. beam%err%ok) error stop beam%err%get_message()
end program example_deformation

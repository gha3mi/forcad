!> Loft a plate around an elliptical hole and extrude the full, half and quarter models.
program example_loft_extrude
    use forcad_core, only: rk, curve, surface, volume, transform, world_frame
    implicit none(type, external)

    real(rk), parameter :: pi = acos(-1.0_rk)
    real(rk), parameter :: a = 2.5_rk, b = 3.5_rk, half_side = 5.0_rk, thickness = 0.5_rk
    real(rk), parameter :: full_area = (2 * half_side)**2 - pi * a * b
    character(*), parameter :: prefix = "build/loft_extrude_"
    character(*), parameter :: names(*) = [character(7) :: "full", "half", "quarter"]
    type(curve) :: hole, rim
    type(transform) :: stretch
    type(surface) :: plate, face
    type(volume) :: solid
    character(:), allocatable :: detail
    real(rk) :: corners(5, 3), area, material
    integer :: i, parts, grid(2)

    ! Scaling the circle preserves the exact rational weights of its four quarter arcs.
    call hole%arc(world_frame, radius=1.0_rk, start=5 * pi / 4, sweep_angle=-2 * pi, error=detail)
    if (.not. hole%err%ok) error stop detail
    call stretch%set_scale([a, b, 1.0_rk])
    call hole%transform(stretch)
    if (.not. hole%err%ok) error stop hole%err%get_message()

    ! Both curves run clockwise from the lower left. Match each straight side to one arc.
    corners(:, 1) = half_side * [-1, -1, 1, 1, -1]
    corners(:, 2) = half_side * [-1, 1, 1, -1, -1]
    corners(:, 3) = 0.0_rk
    call rim%define(degree=1, counts=5, points=corners)
    if (.not. rim%err%ok) error stop rim%err%get_message()
    call plate%loft([hole, rim], match=.true.)
    if (.not. plate%err%ok) error stop plate%err%get_message()

    do i = 1, size(names)
        parts = 2**(i - 1)
        if (parts == 1) then
            face = plate
        else
            ! The left side meets the x-axis at u = 1/8. Each side spans 1/4 of the domain.
            face = plate%restrict(direction=1, a=0.125_rk, b=0.125_rk + 1.0_rk / parts)
            if (.not. face%err%ok) error stop face%err%get_message()
        end if
        call face%area(area, quadrature_order=[14, 10])
        if (.not. face%err%ok) error stop face%err%get_message()
        call solid%extrude(face, vector=[0.0_rk, 0.0_rk, thickness])
        if (.not. solid%err%ok) error stop solid%err%get_message()
        call solid%volume(material, quadrature_order=[14, 10, 2])
        if (.not. solid%err%ok) error stop solid%err%get_message()
        print "(a,2(a,f10.5),a,es10.3)", trim(names(i)), " area (mm^2) ", area, " volume (mm^3) ", material, &
            " area error ", abs(area - full_area / parts)

        if (abs(area * parts / full_area - 1) > 1.0e-9_rk) error stop "Plate area mismatch"
        if (abs(material / (area * thickness) - 1) > 1.0e-9_rk) error stop "Extrusion volume mismatch"
        grid = [96 / parts + 1, 11]
        call face%sample(counts=grid)
        if (.not. face%err%ok) error stop face%err%get_message()
        call face%export_samples(prefix // trim(names(i)) // "_surface.vtk")
        if (.not. face%err%ok) error stop face%err%get_message()
        call solid%sample(counts=[grid, 3])
        if (.not. solid%err%ok) error stop solid%err%get_message()
        call solid%export_samples(prefix // trim(names(i)) // "_volume.vtk")
        if (.not. solid%err%ok) error stop solid%err%get_message()
    end do
end program example_loft_extrude

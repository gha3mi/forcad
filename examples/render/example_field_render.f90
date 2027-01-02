!> Color native quadrilaterals by nodal temperature and save a PNG without Qt.
program example_field_render
    use, intrinsic :: iso_fortran_env, only: int32, real32, dp => real64
    use forcad_core, only: rk, surface, mesh, analysis_data, diagnostic, quad_perimeter
    use forcad_render, only: camera_t => camera, raster, image, render_settings, transfer_linear
    implicit none(type, external)

    integer, parameter :: width = 640, height = 320
    real(rk), parameter :: pi = acos(-1.0_rk)
    type(surface) :: plate
    type(mesh) :: grid
    type(analysis_data) :: data
    type(diagnostic) :: issue
    type(camera_t) :: lens
    type(raster) :: buffer
    type(image) :: output
    integer :: palette(3, 256), id, cell, corner, node, row, channel
    integer(int32) :: pixels(width)
    real(dp) :: points(3, 4), values(4)
    real(rk) :: limits(2)
    logical :: ok

    call plate%rectangle([2.0_rk, 1.0_rk], [2, 2])
    if (.not. plate%err%ok) error stop plate%err%get_message()
    call grid%generate(plate, [33, 17], ok, issue)
    if (.not. ok) error stop issue%get_message()
    call grid%analysis(data)
    if (.not. data%err%ok) error stop data%err%get_message()

    ! A sinusoidal temperature mode has cool edges and a hot center.
    associate (x => grid%points(:, 1), y => grid%points(:, 2))
        call data%add_field("Temperature", "node", 300 + 100*sin(pi*x/2)*sin(pi*y), "K")
    end associate
    if (.not. data%err%ok) error stop data%err%get_message()
    id = data%field_id("Temperature")
    call data%range(id, 1, limits(1), limits(2))
    if (any(abs(limits - [300, 400]) > 1e-10_rk)) error stop "Unexpected temperature range"

    ! Project the four corners in perimeter order. Render interpolates the
    ! scalar before applying the palette, even inside a single quad.
    lens%scale = height
    lens%screen = [0, height]
    call buffer%initialize(width, height)
    call buffer%field_palette("viridis", palette, ok)
    if (.not. ok) error stop "Unknown temperature palette"
    do cell = 1, size(grid%cells, 1)
        do corner = 1, 4
            node = grid%cells(cell, quad_perimeter(corner))
            points(:, corner) = lens%project(real(grid%points(node, :), dp))
            values(corner) = data%value(id, node, 1)
        end do
        call buffer%field(points, values, real(limits, dp), palette)
    end do

    ! The resolved palette already contains display colors. Pass them
    ! through the PNG writer without a second output transfer.
    allocate(output%rgb(3, width, height))
    do row = 1, height
        call buffer%resolve_row(row, pixels)
        do channel = 1, 3
            output%rgb(channel, :, row) = real(ibits(pixels, 8*(3-channel), 8), real32) / 255
        end do
    end do
    call output%save("build/temperature.png", ok, issue, render_settings(transfer=transfer_linear))
    if (.not. ok) error stop issue%get_message()
    print "(a)", "Saved build/temperature.png (300 to 400 K)"
end program example_field_render

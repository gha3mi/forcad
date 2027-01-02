module test_render_lighting
    use, intrinsic :: iso_fortran_env, only: dp => real64, int32, int64
    use forcad_render, only: default_raster, raster_t => raster, surface_sample, scene_t => scene, render_context, &
        raster_sample_counts, render_settings, light_t => light, light_point, light_spot, light_rectangle, &
        light_disk, texture_t => texture, texture_mapping_t => texture_mapping, material_t => material, &
        projection_triplanar, render_quad_t => render_quad
    use forunittest, only: unit_tests
    use test_render_fixtures, only: check_result, unit_grid

    implicit none(type, external)
    private
    public :: run_lighting_tests

    integer, parameter, public :: lighting_checks = 29
    character(*), parameter :: group = 'render_lighting'

contains

    subroutine run_lighting_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        call check_grid_lighting(ut, ti)
        call check_material_light(ut, ti)
        call check_project_lights(ut, ti)
        call check_point_light(ut, ti)
        call check_shadow_shading(ut, ti)
    end subroutine run_lighting_tests

    subroutine check_grid_lighting(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(render_context) :: lighting

        lighting = render_context(pixels_per_unit = 2.0_dp, base = [real(dp) :: 128, 90, 160], tint = [real(dp) :: 220, 195, &
            90], amount = 0.3_dp)
        call check_result(ut, ti, group, 'Lazy grid lighting matches across bands, subpixels and reuse', &
            matching_grid_shades(lighting))
        lighting%metallic = 0.8_dp
        lighting%roughness = 0.25_dp
        call check_result(ut, ti, group, 'Material grid shading matches at every sample count', &
            matching_grid_shades(lighting))
        lighting%direction = [real(dp) :: 3, -4, 0]/5
        lighting%exposure = -1.5_dp
        lighting%intensity = 2.5_dp
        call check_result(ut, ti, group, 'Custom lighting matches cached colors and depths on small cells', &
            matching_grid_shades(lighting))
        lighting%point = .true.
        lighting%position = [real(dp) :: 14, 12, 4]
        lighting%range = 3
        call check_result(ut, ti, group, 'Point lighting matches cached colors and depth across bands', &
            matching_grid_shades(lighting))
    end subroutine check_grid_lighting

    logical function matching_grid_shades(lighting) result(ok)
        type(render_context), intent(in) :: lighting
        integer(int64) :: ticks(2)
        type(raster_t) :: reference, band
        integer, parameter :: width = 257, height = 13
        real(dp) :: grid(3, width*height)
        real(dp), allocatable :: colors(:, :)
        integer(int32) :: pixels(12), expected(12)
        integer :: i, j, lane, x, y, step

        do j = 1, height
            do i = 1, width
                grid(:, i+(j-1)*width) = [4.0_dp+i/16.0_dp, 8.0_dp+j, &
                    sin(i*0.19_dp)*cos(j*0.4_dp)]
            end do
        end do
        call default_raster%shade_grid_colors(grid, [width, height], lighting, colors)
        ok = .true.
        do lane = 1, size(raster_sample_counts)
            do step = 1, 2
                call reference%initialize(12*step, 7*step, 5, 9, pixel_step = step, sample_count = raster_sample_counts(lane))
                call reference%cover_full_frame()
                call reference%shaded_grid(grid, colors, width)
                call band%initialize(12*step, 7*step, 5, 9, pixel_step = step, rows = [2, 5], &
                    sample_count = raster_sample_counts(lane))
                call band%cover_full_frame()
                if (step == 1) then
                    call band%draw_grid(grid, width, rows = [2, 5], lighting = lighting)
                else
                    ticks = [3_int64, 7_int64]
                    call band%draw_grid(grid, width, rows = [2, 5], lighting = lighting, ticks = ticks)
                    ok = ok .and. all(ticks >= [3_int64, 7_int64])
                end if
                do y = 2, 5
                    call reference%resolve_row(y, expected)
                    call band%resolve_row(y-1, pixels)
                    ok = ok .and. all(pixels == expected) .and. any(expected /= 0)
                    do x = 1, 12
                        ok = ok .and. reference%depth_at(5.5_dp+(x-1)*step, 9.5_dp+(y-1)*step) == &
                            band%depth_at(5.5_dp+(x-1)*step, 9.5_dp+(y-1)*step)
                    end do
                end do
            end do
        end do
    end function matching_grid_shades

    subroutine check_material_light(ut, ti)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(dp), parameter :: zero = 0.0_dp, one = 1.0_dp, front(3) = [zero, zero, one]
        real(dp), parameter :: base(3) = [real(dp) :: 1, 90, 160]
        type(render_settings) :: light
        type(render_context) :: lighting
        type(raster_t) :: buffer
        real(dp) :: grid(3, 4), radiance(0:3)
        real(dp), allocatable :: reference(:, :), colors(:, :)
        integer(int32) :: pixel(2)
        integer :: i
        logical :: ok

        ok = light%is_valid()
        light = render_settings(exposure = -8*one, direction = front, intensity = zero)
        ok = ok .and. light%is_valid()
        light%direction = huge(one)
        ok = ok .and. .not. light%is_valid()
        light = render_settings(exposure = 8*one, direction = -front, intensity = 8*one)
        ok = ok .and. light%is_valid()
        light%intensity = -one
        ok = ok .and. .not. light%is_valid()
        light = render_settings(exposure = 9*one)
        ok = ok .and. .not. light%is_valid()
        light = render_settings(intensity = ieee_value(one, ieee_quiet_nan))
        call check_result(ut, ti, group, 'Material lights require bounded settings and unit direction', &
            ok .and. .not. light%is_valid())

        grid(1, :) = [zero, one, zero, one]/2
        grid(2, :) = [zero, zero, one, one]/2
        grid(3, :) = 2
        lighting = render_context(pixels_per_unit = one, base = base, tint = base, amount = zero)
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, reference)
        call lighting%set_display(render_settings(exposure = 8*one, direction = front, intensity = 8*one))
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
        call check_result(ut, ti, group, 'Exposure and key light preserve unassigned CAD colors', &
            all(colors == reference))

        ! Recover linear radiance from the dark red channel below the sRGB knee.
        lighting%metallic = one
        lighting%roughness = one
        do i = 0, 3
            call lighting%set_display(render_settings(exposure = merge(one, zero, i == 3), direction = front, &
                intensity = real(min(i, 2), dp)))
            call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
            radiance(i) = colors(1, 1)/(255*12.92_dp-colors(1, 1))
        end do
        ok = radiance(0) > 0 .and. radiance(1) > radiance(0)
        ok = ok .and. abs(radiance(2)-2*radiance(1)+radiance(0)) < 1.0e-12_dp
        call check_result(ut, ti, group, 'Intensity affects the key and one stop doubles all linear light', &
            ok .and. abs(radiance(3)-2*radiance(2)) < 1.0e-12_dp)

        lighting%roughness = zero
        call lighting%set_display(render_settings(direction = front, intensity = zero))
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, reference)
        call lighting%set_display(render_settings(direction = -front, intensity = 8*one))
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
        call check_result(ut, ti, group, 'Rear light stays finite without a front-facing highlight', &
            all(ieee_is_finite(colors)) .and. all(colors == reference))

        ! A half-pixel square covers four of the sixteen samples in this pixel.
        ok = .true.
        do i = 1, 2
            if (i == 2) lighting%direction = front
            call buffer%initialize(1, 1, sample_count = 16)
            call buffer%draw_grid(grid, 2, lighting = lighting)
            call buffer%resolve_row(1, pixel(i:i))
            ok = ok .and. ibits(pixel(i), 24, 8) == 64 .and. buffer%depth_at(zero, zero) == 2
        end do
        call check_result(ut, ti, group, 'Subpixel mirror highlights preserve coverage and depth', &
            ok .and. ibits(pixel(2), 0, 8) == 64 .and. ibits(pixel(1), 0, 8) < 64)
    end subroutine check_material_light

    subroutine check_project_lights(ut, ti)
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(render_context) :: lighting
        type(light_t) :: sources(2)
        type(scene_t), target :: prepared_owner
        real(dp), parameter :: one = 1.0_dp, zero = 0.0_dp, tol = 1.0e-10_dp
        real(dp), parameter :: front(3) = [zero, zero, one], base(3) = [real(dp) :: 180, 180, 180]
        real(dp) :: grid(3, 4), single(3), point(3), warm(3)
        real(dp), allocatable :: reference(:, :), colors(:, :)
        integer, allocatable :: indices(:)
        integer :: kind
        logical :: valid, ok

        grid = unit_grid
        lighting = render_context(pixels_per_unit = one, base = base, tint = base, amount = zero)
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, reference)
        sources(1) = light_t(intensity = zero)
        sources(2) = light_t(visible = .false.)
        call prepared_owner%lights%prepare(sources, lighting%camera, one, valid)
        lighting%sources => prepared_owner%lights
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
        call check_result(ut, ti, group, 'Hidden and zero-power lights preserve CAD shading', &
            valid .and. prepared_owner%lights%count() == 0 .and. all(colors == reference))

        lighting%hdr = .true.
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, reference)
        sources = light_t(direction = -2*front, intensity = 20*one)
        call prepared_owner%lights%prepare(sources(:1), lighting%camera, one, valid)
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
        single = colors(:, 1)-reference(:, 1)
        ok = valid .and. all(single > one)
        call prepared_owner%lights%prepare(sources, lighting%camera, one, valid)
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
        call check_result(ut, ti, group, 'Project sources add in linear HDR before tone mapping', &
            ok .and. valid .and. maxval(abs(colors(:, 1)-reference(:, 1)-2*single)) < tol)

        sources(1) = light_t(kind = light_point, position = front, intensity = 20*one)
        call prepared_owner%lights%prepare(sources(:1), lighting%camera, one, valid)
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
        point = colors(:, 1)-reference(:, 1)
        ok = valid .and. maxval(abs(point-single)) < tol
        sources(1)%position = 2000*front
        call prepared_owner%lights%prepare(sources(:1), lighting%camera, 0.001_dp, valid)
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
        call check_result(ut, ti, group, 'Point source units agree at 1 m and irradiance quarters at 2 m', &
            ok .and. valid .and. maxval(abs(colors(:, 1)-reference(:, 1)-point/4)) < tol)

        sources(1) = light_t(kind = light_spot, position = front, inner_angle = acos(-one)/9, outer_angle = acos(-one)/6, &
            intensity = 20*one)
        call prepared_owner%lights%prepare(sources(:1), lighting%camera, one, valid)
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
        ok = valid .and. maxval(abs(colors(:, 1)-reference(:, 1)-point)) < tol .and. all(colors(:, 2:) == reference(:, 2:))
        sources(1)%outer_angle = 70*(acos(-one)/180)
        call prepared_owner%lights%prepare(sources(:1), lighting%camera, one, valid)
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
        call check_result(ut, ti, group, 'Spots illuminate their axes and fade between cone half angles', &
            ok .and. valid .and. all(colors(:, 2) > reference(:, 2)) .and. all(colors(:, 2) < colors(:, 1)))

        ok = .true.
        do kind = light_rectangle, light_disk
            sources(1) = light_t(kind = kind, position = front)
            call prepared_owner%lights%prepare(sources(:1), lighting%camera, one, valid)
            call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
            single = colors(:, 1)-reference(:, 1)
            ok = ok .and. valid .and. all(single > zero)
            sources(1)%position = 1000*front
            sources(1)%width = 1000
            sources(1)%height = 1000
            call prepared_owner%lights%prepare(sources(:1), lighting%camera, 0.001_dp, valid)
            call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
            ok = ok .and. valid .and. maxval(abs(colors(:, 1)-reference(:, 1)-single)) < tol
            sources(1)%direction = front
            call prepared_owner%lights%prepare(sources(:1), lighting%camera, one, valid)
            call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
            ok = ok .and. valid .and. all(colors == reference)
        end do
        call check_result(ut, ti, group, 'One-sided rectangles and disks preserve luminance across units', ok)

        sources(1) = light_t(temperature = 2500*one, color = [zero, zero, one])
        call prepared_owner%lights%prepare(sources(:1), lighting%camera, one, valid)
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
        warm = colors(:, 1)-reference(:, 1)
        ok = valid .and. warm(1) > warm(2) .and. warm(2) > warm(3)
        sources(1)%temperature = 0
        call prepared_owner%lights%prepare(sources(:1), lighting%camera, one, valid)
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
        ok = ok .and. valid .and. all(colors(1:2, :) == reference(1:2, :)) .and. all(colors(3, :) > reference(3, :))
        call check_result(ut, ti, group, 'Temperature overrides the linear RGB tint until cleared', ok)

        sources(1) = light_t(kind = light_point, position = front, cutoff = 2*one)
        sources(2) = sources(1)
        sources(2)%camera = .true.
        lighting%camera%center = [real(dp) :: 10, 0, 0]
        call prepared_owner%lights%prepare(sources, lighting%camera, one, valid)
        call prepared_owner%lights%candidates(grid, lighting%camera, indices)
        ok = valid .and. allocated(indices) .and. .not. sources(1)%matches(sources(2))
        if (ok) ok = size(indices) == 1 .and. all(indices == 2)
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
        ok = ok .and. all(colors(:, 1) > reference(:, 1))
        lighting%camera%center = 0
        call prepared_owner%lights%prepare(sources, lighting%camera, one, valid)
        single = colors(:, 1)-reference(:, 1)
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
        call check_result(ut, ti, group, 'World and camera lights diverge and reunite with target motion', &
            ok .and. valid .and. maxval(abs(colors(:, 1)-reference(:, 1)-2*single)) < tol)

        sources(1) = light_t(kind = light_rectangle, up = front)
        ok = .not. sources(1)%is_valid()
        sources(1) = light_t(kind = light_spot, inner_angle = acos(-one)/3)
        ok = ok .and. .not. sources(1)%is_valid()
        sources(1) = light_t(temperature = one)
        ok = ok .and. .not. sources(1)%is_valid()
        sources(1) = light_t(width = ieee_value(one, ieee_quiet_nan))
        call prepared_owner%lights%prepare(sources, lighting%camera, one, valid)
        ok = ok .and. .not. valid .and. prepared_owner%lights%count() == 0
        call prepared_owner%lights%prepare(sources(2:), lighting%camera, zero, valid)
        call check_result(ut, ti, group, 'Invalid lights and scales leave no partial lighting', &
            ok .and. .not. valid .and. prepared_owner%lights%count() == 0)

        sources(1) = light_t(kind = light_rectangle, width = 1.0e120_dp, height = 1.0e120_dp, intensity = 1.0e120_dp)
        ok = .not. sources(1)%is_valid()
        sources(1) = light_t(intensity = huge(one), color = base)
        ok = ok .and. .not. sources(1)%is_valid()
        sources(1) = light_t(kind = light_point, intensity = 1.0e37_dp)
        ok = ok .and. sources(1)%is_valid(one) .and. .not. sources(1)%is_valid(0.001_dp)
        call prepared_owner%lights%prepare(sources, lighting%camera, 0.001_dp, valid)
        call check_result(ut, ti, group, 'Lights reject overflowing color, area and scale products', &
            ok .and. .not. valid .and. prepared_owner%lights%count() == 0)
    end subroutine check_project_lights

    subroutine check_point_light(ut, ti)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(render_context) :: lighting
        type(render_settings) :: light
        real(dp), parameter :: zero = 0.0_dp, one = 1.0_dp, front(3) = [zero, zero, one], tol = 1.0e-10_dp
        real(dp), parameter :: base(3) = [real(dp) :: 135, 180, 90]
        real(dp) :: grid(3, 4)
        real(dp), allocatable :: reference(:, :), colors(:, :)
        logical :: ok

        light = render_settings(point = .true., position = 3*front)
        ok = light%is_valid()
        light%range = zero
        ok = ok .and. .not. light%is_valid()
        light%range = one
        light%position(1) = ieee_value(one, ieee_quiet_nan)
        call check_result(ut, ti, group, 'Point sources require finite coordinates and a positive range', &
            ok .and. .not. light%is_valid())

        grid(1, :) = [zero, one, zero, one]
        grid(2, :) = [zero, zero, one, one]
        grid(3, :) = 2
        lighting = render_context(pixels_per_unit = one, base = base, tint = base, amount = zero)
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, reference)
        light = render_settings(point = .true., position = 3*front)
        call lighting%set_display(light)
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
        call check_result(ut, ti, group, 'A point source leaves unassigned CAD shading unchanged', &
            all(colors == reference))

        lighting%roughness = 0.7_dp
        call lighting%set_display(render_settings(direction = front, intensity = 0.5_dp))
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, reference)
        call lighting%set_display(light)
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
        ok = all(abs(colors(:, 1)-reference(:, 1)) < tol) .and. all(colors(:, 1) > colors(:, 4))
        call check_result(ut, ti, group, 'Point at one range matches a half-strength directional light', ok)

        ! Zoom, translate the camera and move the light above the opposite corner.
        call move_alloc(colors, reference)
        lighting%pixels_per_unit = 8
        grid(:2, :) = 8*grid(:2, :)+20
        lighting%position = [real(dp) :: 28, 28, 3]
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
        call check_result(ut, ti, group, 'Point lighting follows model distances across zoom and pan', &
            all(abs(colors-reference(:, 4:1:-1)) < tol))

        call lighting%set_display(render_settings(intensity = zero))
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, reference)
        call lighting%set_display(render_settings(point = .true., position = grid(:, 1)))
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
        ok = all(ieee_is_finite(colors)) .and. all(colors == reference)
        lighting%position(3) = 3
        lighting%range = tiny(one)
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
        call check_result(ut, ti, group, 'Coincident and distant points retain finite ambient and fill', &
            ok .and. all(colors == reference))
    end subroutine check_point_light

    ! Exercise multiple winners per pixel, colliding cell IDs, repeated
    ! scanlines and a nonzero band origin. The immediate path is the oracle.
    logical function matching_textured_cells() result(ok)
        type(raster_t) :: work
        type(surface_sample) :: lookups(2)
        type(raster_t) :: grid, reference
        type(texture_t) :: image(1)
        type(material_t), target :: detail
        type(render_context) :: light
        integer, parameter :: n = 18, w = 32, h = 29, band(2) = [2, 27]
        integer :: i, j, k
        real(dp), parameter :: base(3) = [140, 150, 155]
        real(dp) :: points(3, n*n), x, y
        integer(int32) :: pixels(w), expected(w)

        ok = .false.
        image(1)%pixels = reshape([16711680, 65280, 255, 16777215], [2, 2])
        call image(1)%prepare()
        call image(1)%prepare_data()
        call lookups(1)%binding%bind(1, texture_mapping_t(projection = projection_triplanar), [n, n])
        detail%anisotropy = 0.25_dp
        detail%channel(1) = 1
        detail%channel(5) = 3
        light = render_context(pixels_per_unit = 1.0_dp, base = base, tint = base, amount = 0.0_dp, detail = detail)
        k = 0
        do j = 1, n
            do i = 1, n
                x = real(i-1, dp)/(n-1)
                y = real(j-1, dp)/(n-1)
                k = k+1
                points(:, k) = [w*x, h*y, 8*x*y]
            end do
        end do
        call reference%initialize(w, h, rows = band, sample_count = 4)
        call reference%cover_full_frame()
        call reference%draw_grid(points, n, band, lighting = light, texture = lookups(1)%binding, images = image)
        call grid%initialize(w, h, rows = band, sample_count = 4)
        call grid%cover_full_frame()
        call grid%prepare_order(work%order, band, 1)
        if (.not. allocated(work%order)) return
        work%order%index = 1
        call grid%draw_grid(points, n, band, work%order, light, texture = lookups(1)%binding, images = image)
        call default_raster%group_visible_samples(work%order)
        if (.not. work%order%pending(1)) return
        call grid%draw_grid(points, n, band, work%order, light, texture = lookups(1)%binding, images = image)
        if (work%order%pending(1)) return
        do j = band(1), band(2)
            call reference%resolve_row(j, expected)
            call grid%resolve_row(j, pixels)
            if (any(expected /= pixels)) return
        end do
        ok = .true.
    end function matching_textured_cells

    subroutine check_shadow_shading(ut, ti)
        type(raster_t) :: work
        type(surface_sample) :: lookups(2)
        type(unit_tests), intent(inout) :: ut
        type(texture_t) :: image(1)
        real(dp) :: cover(3, 4), hidden(3, 4)
        integer(int32) :: reference(9)
        integer, parameter :: band(2) = [4, 6]
        integer :: samples
        integer, intent(inout) :: ti
        type(raster_t) :: buffer
        type(scene_t), target :: scene
        type(render_quad_t), allocatable :: faces(:)
        type(scene_t), target :: sources_owner
        type(light_t) :: lamp
        type(render_context) :: lighting
        real(dp), parameter :: one = 1.0_dp, zero = 0.0_dp, base(3) = [real(dp) :: 140, 140, 140]
        real(dp) :: grid(3, 4), floor_light(3), blocked(3), color(3)
        real(dp), allocatable :: rgb(:, :)
        integer(int32) :: pixels(9)
        integer :: kind
        logical :: ok, valid

        grid(1, :) = [0, 9, 0, 9]
        grid(2, :) = [0, 0, 9, 9]
        grid(3, :) = 0
        allocate(faces(1))
        faces(1)%xyz(1, :) = [3, 6, 6, 3]
        faces(1)%xyz(2, :) = [-3, -3, -6, -6]
        faces(1)%xyz(3, :) = 1
        call scene%build(faces, ok)
        lamp = light_t(shadows = .true.)
        lighting = render_context(pixels_per_unit = one, base = base, tint = base, amount = zero, &
            sources = sources_owner%lights, visibility = scene)
        call sources_owner%lights%prepare([lamp], lighting%camera, one, valid)
        call buffer%initialize(9, 9, multisample = .false.)
        call buffer%draw_grid(grid, 2, lighting = lighting)
        call buffer%resolve_row(5, pixels)
        call check_result(ut, ti, group, 'Central shadow preserves lit corners and receiver depth', &
            ok .and. valid .and. pixels(2) == pixels(8) .and. pixels(2) /= pixels(5) .and. &
            buffer%depth_at(4.5_dp, 4.5_dp) == 0)

        ! The foreground hides the original lighting sample at x=3.25.
        ! Other samples of the same pixel still show the lower receiver.
        call scene%take_faces(faces)
        faces(1)%xyz(1, :) = [3.5_dp, 6*one, 6*one, 3.5_dp]
        call scene%build(faces, valid)
        cover = grid
        cover(1, [2, 4]) = 3.5_dp
        cover(3, :) = 2
        hidden = grid
        hidden(3, :) = -1
        image(1)%pixels = reshape([16711680, 65280, 255, 16777215], [2, 2])
        call image(1)%prepare()
        call lookups(1)%binding%bind(1, texture_mapping_t(), [2, 2])
        ok = valid
        do samples = 1, size(raster_sample_counts)
            call buffer%initialize(9, 9, rows = band, sample_count = raster_sample_counts(samples))
            call buffer%cover_full_frame()
            call buffer%draw_grid(hidden, 2, band, lighting = lighting)
            call buffer%draw_grid(grid, 2, band, lighting = lighting, texture = lookups(1)%binding, images = image)
            call buffer%draw_grid(cover, 2, band, lighting = lighting)
            call buffer%resolve_row(2, reference)
            call buffer%initialize(9, 9, rows = band, sample_count = raster_sample_counts(samples))
            call buffer%cover_full_frame()
            call buffer%prepare_order(work%order, band, 3)
            work%order%index = 1
            call buffer%draw_grid(hidden, 2, band, work%order, lighting)
            work%order%index = 2
            call buffer%draw_grid(grid, 2, band, work%order, lighting, texture = lookups(1)%binding, images = image)
            work%order%index = 3
            call buffer%draw_grid(cover, 2, band, work%order, lighting)
            call default_raster%group_visible_samples(work%order)
            ok = ok .and. .not. work%order%pending(1) .and. work%order%pending(2) .and. work%order%pending(3)
            work%order%index = 2
            call buffer%draw_grid(grid, 2, band, work%order, lighting, texture = lookups(1)%binding, images = image)
            work%order%index = 3
            call buffer%draw_grid(cover, 2, band, work%order, lighting)
            call buffer%resolve_row(2, pixels)
            ok = ok .and. all(pixels == reference) .and. .not. work%order%pending(2) .and. .not. work%order%pending(3)
            ok = ok .and. buffer%depth_at(2*one, 4*one) == 2 .and. buffer%depth_at(5*one, 4*one) == 0
        end do
        ok = ok .and. matching_textured_cells()
        call check_result(ut, ti, group, 'Deferred shadows retain coverage, texture and depth at all rates', ok)
        call scene%take_faces(faces)
        faces(1)%xyz(1, :) = [3, 6, 6, 3]
        call scene%build(faces, valid)

        grid(:2, :) = grid(:2, :)+4.5_dp
        lighting%hdr = .true.
        lamp = light_t(kind = light_point, position = [4.5_dp, -4.5_dp, 2*one], shadows = .true.)
        call sources_owner%lights%prepare([lamp], lighting%camera, one, valid)
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, rgb)
        floor_light = rgb(:, 1)
        lamp%casters = 2
        call sources_owner%lights%prepare([lamp], lighting%camera, one, valid)
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, rgb)
        ok = valid .and. all(rgb(:, 1) > floor_light)
        lamp%casters = 1
        lamp%receivers = 4
        call sources_owner%lights%prepare([lamp], lighting%camera, one, valid)
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, rgb)
        lighting%receiver = 4
        color = default_raster%mesh_shadow_color(grid(:, :1), base, lighting)
        call check_result(ut, ti, group, 'Caster and receiver masks independently control visibility', &
            ok .and. valid .and. all(rgb(:, 1) > floor_light) .and. all(color < base))

        lighting%receiver = 2
        lamp%receivers = 1
        do kind = light_rectangle, light_disk
            lamp%kind = kind
            lamp%samples = 256
            lamp%width = one
            call sources_owner%lights%prepare([lamp], lighting%camera, one, valid)
            call default_raster%shade_grid_colors(grid, [2, 2], lighting, rgb)
            ok = valid .and. all(rgb(:, 1) == floor_light)
            lamp%width = 10
            lamp%height = 10
            call sources_owner%lights%prepare([lamp], lighting%camera, one, valid)
            call default_raster%shade_grid_colors(grid, [2, 2], lighting, rgb)
            blocked = rgb(:, 1)
            nullify(lighting%visibility)
            call default_raster%shade_grid_colors(grid, [2, 2], lighting, rgb)
            lighting%visibility => scene
            call check_result(ut, ti, group, trim(merge('Rectangle', 'Disk     ', kind == &
                light_rectangle))//' softens hard shadows', &
                ok .and. valid .and. all(blocked > floor_light) .and. all(blocked < rgb(:, 1)))
        end do
        lamp%samples = 257
        ok = .not. lamp%is_valid()
        lamp%samples = 1
        lamp%tolerance = -one
        ok = ok .and. .not. lamp%is_valid()
        lamp%tolerance = zero
        lamp%casters = 8
        call check_result(ut, ti, group, 'Reject invalid shadow budgets, tolerances and masks', &
            ok .and. .not. lamp%is_valid())
    end subroutine check_shadow_shading

end module test_render_lighting

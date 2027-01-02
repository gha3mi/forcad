module test_render_environment
    use, intrinsic :: iso_fortran_env, only: dp => real64, real32, int8, int32, int64
    use forcad_render, only: default_mapping, default_raster, raster_t => raster, default_image, surface_sample, &
        scene_t => scene, render_context, render_settings, transfer_srgb, transfer_linear, &
        texture_t => texture, texture_mapping_t => texture_mapping, environment_t => environment
    use forunittest, only: unit_tests
    use test_render_fixtures, only: check_result, unit_grid

    implicit none(type, external)
    private
    public :: run_environment_tests

    integer, parameter, public :: environment_checks = 32
    character(*), parameter :: group = 'render_environment'

contains

    subroutine run_environment_tests(ut, ti, output_dir)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir

        call check_hdr_display(ut, ti)
        call check_hdr_raster(ut, ti)
        call check_rgbe(ut, ti, output_dir)
        call check_sky_shading(ut, ti)
        call check_environment(ut, ti)
    end subroutine run_environment_tests

    subroutine check_hdr_display(ut, ti)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(dp), parameter :: one = 1.0_dp, zero = 0.0_dp, tol = 1.0e-12_dp
        real(dp), parameter :: gray(3) = 0.18_dp, black(3) = zero, white(3) = 255*one
        type(render_settings) :: light
        type(render_context) :: lighting
        real(dp) :: input(3), grid(3, 4), nan, encoded(0:255)
        real(dp), allocatable :: reference(:, :), colors(:, :)
        integer :: i
        logical :: ok

        encoded = [(real(i, dp), i = 0, 255)]
        ok = maxval(abs(default_mapping%linear_to_srgb(default_mapping%srgb_to_linear(encoded))-encoded)) < tol
        ok = ok .and. abs(default_mapping%srgb_to_linear(127.5_dp)-0.214041140482233_dp) < tol
        light = render_settings(hdr = .true., transfer = transfer_srgb, compression = zero)
        ok = ok .and. all(default_raster%display_color(black, light) == zero)
        call check_result(ut, ti, group, 'sRGB round trips bytes and encodes 18 percent gray as 118', &
            ok .and. all(nint(default_raster%display_color(gray, light)) == 118))

        nan = ieee_value(one, ieee_quiet_nan)
        ok = all(ieee_is_finite(default_raster%display_color([nan, zero, one], light)))
        light%compression = nan
        ok = ok .and. .not. light%is_valid()
        light%compression = 2
        ok = ok .and. .not. light%is_valid()
        light%compression = one
        light%white_balance = [zero, one, 8*one]
        ok = ok .and. light%is_valid()
        light%white_balance(1) = nan
        ok = ok .and. .not. light%is_valid()
        light%white_balance(1) = -one
        ok = ok .and. .not. light%is_valid()
        light%white_balance(1) = 9
        ok = ok .and. .not. light%is_valid()
        light%white_balance = one
        light%transfer = -1
        call check_result(ut, ti, group, 'Display rejects invalid gains, compression, transfer and NaNs', &
            ok .and. .not. light%is_valid())

        light = render_settings(hdr = .true., white_balance = [one, one/2, 2*one], compression = 0.5_dp, &
            transfer = transfer_linear)
        input = default_raster%display_input(gray, light)
        ok = maxval(abs(input-gray*light%white_balance)) < tol
        light%exposure = one
        ok = ok .and. maxval(abs(default_raster%display_input(gray, light)-2*input)) < tol
        call check_result(ut, ti, group, 'One stop doubles white-balanced light before compression', &
            ok .and. maxval(abs(default_raster%display_color(gray, light)-510*input/(1+input))) < tol)

        grid = unit_grid
        grid(3, :) = 2
        lighting = render_context(pixels_per_unit = one, base = white, tint = black, amount = zero, metallic = one, &
            roughness = zero)
        call lighting%set_display(render_settings(hdr = .true., direction = [zero, zero, one]))
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, reference)
        lighting%amount = one
        light%direction = lighting%direction
        call lighting%set_display(light)
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
        ok = all(ieee_is_finite(colors)) .and. minval(colors) > one
        call check_result(ut, ti, group, 'HDR mirror radiance ignores UI tint and display settings', &
            ok .and. all(colors == reference))
    end subroutine check_hdr_display

    subroutine check_hdr_raster(ut, ti)
        type(raster_t) :: work
        type(surface_sample) :: lookups(2)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(dp), parameter :: one = 1.0_dp, zero = 0.0_dp, bright(3) = [real(dp) :: 4, 2, 1]
        type(raster_t) :: buffer
        type(render_settings) :: light
        type(render_context) :: lighting
        type(texture_t) :: image(1)
        real(dp) :: face(3, 4), colors(3, 4), sample(3)
        integer(int32) :: pixel(1), gradient(2)
        integer :: level
        logical :: ok

        allocate(work%pixels(1, 1))

        face(1, :) = [0, 1, 1, 0]
        face(2, :) = [0, 0, 1, 1]
        face(3, :) = 2
        colors = spread(bright, 2, 4)
        light = render_settings(hdr = .true., compression = zero, transfer = transfer_linear)
        call buffer%initialize(1, 1, sample_count = 1, display = light)
        call buffer%shaded_quad(face, colors, 255)
        call buffer%resolve_row(1, pixel, linear = work%pixels(:, 1))
        ok = ibits(pixel(1), 0, 24) == int(z'FFFFFF', int32) .and. buffer%depth_at(zero, zero) == 2
        light%exposure = -3
        call default_raster%display_row(work%pixels(:, 1), light, pixel)
        ok = ok .and. ibits(pixel(1), 0, 24) == int(z'804020', int32)
        light%exposure = zero
        call default_raster%display_row(work%pixels(:, 1), light, pixel)
        call check_result(ut, ti, group, 'Cached radiance recovers clipped highlights without reshading', &
            ok .and. ibits(pixel(1), 0, 24) == int(z'FFFFFF', int32))

        ! All four corners fit in the same integer bin, but their linear intensities differ.
        call buffer%initialize(2, 1, sample_count = 1, display = light)
        face(1, :) = [0, 2, 2, 0]
        colors = spread([one, 3*one, 3*one, one]/8, 1, 3)
        call buffer%shaded_quad(face, colors, 255)
        call buffer%resolve_row(1, gradient)
        ok = all(ibits(gradient, 0, 24) == [48, 80]*65793)

        ! Adjacent white and black halves form a single pixel of half intensity before sRGB encoding.
        light%transfer = transfer_srgb
        call buffer%initialize(1, 1, sample_count = 16, display = light)
        face(1, :) = [zero, one/2, one/2, zero]
        colors = one
        call buffer%shaded_quad(face, colors, 255)
        face(1, :) = face(1, :)+one/2
        colors = zero
        call buffer%shaded_quad(face, colors, 255)
        call buffer%resolve_row(1, pixel)
        ok = ok .and. ibits(pixel(1), 24, 8) == 255 .and. ibits(pixel(1), 0, 24) == 188*65793
        call check_result(ut, ti, group, 'Interpolation and antialiasing resolve before display conversion', ok)

        face(1, :) = [0, 3, 3, 0]
        face(2, :) = [0, 0, 3, 3]
        image(1)%pixels = reshape([0_int32, 16777215_int32], [2, 1])
        call image(1)%prepare()
        call lookups(1)%binding%bind(1, texture_mapping_t(), [2, 2], highlight = bright)
        call lookups(1)%binding%map_quad(image, face, 1, 1, lookups(1)%pattern, level)
        sample = lookups(1)%pattern%color(image(1)%pixels, [one/2, one/2], bright, linear_light = .true.)
        call check_result(ut, ti, group, 'Texture filtering keeps linear highlights separate from UI tint', &
            level == 0 .and. all(sample == bright/2))

        ! Sample the middle of the image with 50 percent opacity. A missing texture would encode white.
        face(:2, :) = face(:2, :)-1
        colors = one
        call lookups(1)%binding%bind(1, texture_mapping_t(), [2, 2])
        call buffer%initialize(1, 1, sample_count = 1, display = light)
        call buffer%shaded_quad(face, colors, 128, texture = lookups(1)%binding, base = 1, images = image)
        call buffer%resolve_row(1, pixel)
        ok = ibits(pixel(1), 24, 8) == 128 .and. ibits(pixel(1), 0, 24) == 94*65793
        call check_result(ut, ti, group, 'HDR textures premultiply opacity after display conversion', &
            ok .and. buffer%depth_at(zero, zero) < zero)

        ! A half-strength red selection is a display annotation, not a light.
        call buffer%initialize(1, 1, sample_count = 4, display = light)
        lighting = render_context(pixels_per_unit = one, base = [one, one, one], tint = [255*one, zero, zero], amount = one/2)
        call lighting%set_display(light)
        colors = 0
        call buffer%shaded_quad(face, colors, 255, lighting = lighting)
        call buffer%resolve_row(1, pixel, linear = work%pixels(:, 1))
        ok = pixel(1) == int(z'FF800000', int32)
        light%white_balance = 0
        light%exposure = 8
        call default_raster%display_row(work%pixels(:, 1), light, pixel)
        call check_result(ut, ti, group, 'Selection color ignores exposure and white balance', &
            ok .and. pixel(1) == int(z'FF800000', int32))

        ! Mix a translucent white layer over black before applying the output transfer.
        light = render_settings(hdr = .true.)
        call buffer%initialize(1, 1, sample_count = 1, display = light)
        call buffer%shaded_quad(face, colors, 255)
        face(3, :) = 3
        colors = 1
        call buffer%shaded_quad(face, colors, 128)
        call buffer%resolve_row(1, pixel)
        ok = pixel(1) == int(z'FFBCBCBC', int32) .and. buffer%depth_at(zero, zero) == 2
        call buffer%flat_quad(face, [17, 90, 201]*one, 255)
        call buffer%resolve_row(1, pixel, linear = work%pixels(:, 1))
        light%exposure = -8
        call default_raster%display_row(work%pixels(:, 1), light, pixel)
        call check_result(ut, ti, group, 'HDR blends before transfer and preserves opaque mesh ink', &
            ok .and. pixel(1) == int(z'FF115AC9', int32) .and. buffer%depth_at(zero, zero) == 3)
    end subroutine check_hdr_raster

    subroutine check_rgbe(ut, ti, output_dir)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        character(*), parameter :: lf = achar(10), header = '#?RADIANCE'//lf//'FORMAT=32-bit_rle_rgbe'//lf//lf
        real(real32), allocatable :: pixels(:, :, :)
        character(:), allocatable :: path, error
        integer(int64) :: needed
        integer :: unit, i, j, k
        logical :: ok

        ok = default_image%fits_hdr(4, 2, scale = 2, budget = 384_int64) .and. .not. default_image%fits_hdr(4, 2, scale = 2, &
            budget = 383_int64)
        ok = ok .and. .not. default_image%fits_hdr(huge(0), huge(0), scale = huge(0)) .and. &
            .not. default_image%fits_hdr(2, 2, scale = 0)
        call check_result(ut, ti, group, 'HDR scale and budget are checked before dimension products', ok)
        path = output_dir//'panorama.hdr'
        open(newunit = unit, file = path, status = 'replace', action = 'write', access = 'stream', form = 'unformatted')
        write(unit) header//'-Y 1 +X 8'//lf, int([2, 2, 0, 8, -120, -64, 8, 1, 2, 3, 4, 5, 6, 7, 8, -120, 0, -120, -126], &
            int8)
        close(unit)
        call default_image%read_hdr(path, pixels, error)
        ok = len(error) == 0 .and. allocated(pixels)
        if (ok) ok = default_image%valid_hdr(pixels) .and. all(shape(pixels) == [3, 8, 1])
        if (ok) ok = all(pixels(1, :, 1) == 192.5_real32/64) .and. pixels(2, 8, 1) == 8.5_real32/64
        call check_result(ut, ti, group, 'RGBE decodes literal and repeated channels above white', ok)
        open(newunit = unit, file = path, status = 'replace', action = 'write', access = 'stream', form = 'unformatted')
        write(unit) header//'+Y 1 -X 2'//achar(13)//lf, int([0, 0, 0, 0, -64, 0, 0, -126], int8)
        close(unit)
        call default_image%read_hdr(path, pixels, error)
        ok = len(error) == 0 .and. allocated(pixels)
        if (ok) ok = pixels(1, 1, 1) > 3 .and. all(pixels(:, 2, 1) == 0)
        call check_result(ut, ti, group, 'Flat RGBE honors reversed scanlines and black pixels', ok)
        open(newunit = unit, file = path, status = 'replace', action = 'write', access = 'stream', form = 'unformatted')
        write(unit) header//'-Y 16 +X 8192'//lf
        do i = 1, 16
            write(unit) repeat(achar(0), 4*8191), int([i, 0, 0, -126], int8)
        end do
        close(unit)
        call default_image%read_hdr(path, pixels, error)
        ok = len(error) == 0 .and. allocated(pixels)
        if (ok) ok = all(pixels(1, 8192, :) == [(real(i, real32)+0.5_real32, i = 1, 16)]/64)
        call check_result(ut, ti, group, 'Wide RGBE rows cross the input buffer without losing pixels', ok)
        open(newunit = unit, file = path, status = 'replace', action = 'write', access = 'stream', form = 'unformatted')
        write(unit) header//'-Y 4096 +X 8192'//lf
        do j = 1, 4096
            write(unit) int([2, 2, 32, 0], int8), ((-1_int8, 0_int8, k = 1, 64), -64_int8, 0_int8, i = 1, 4)
        end do
        close(unit)
        call default_image%read_hdr(path, pixels, error, max_work_bytes = 1024_int64**2, required_bytes = needed)
        call check_result(ut, ti, group, '8K RGBE checks decoded byte budget before allocation', &
            needed >= 384_int64*1024**2 .and. len(error) > 0 .and. .not. allocated(pixels))
        open(newunit = unit, file = path, status = 'replace', action = 'write', access = 'stream', form = 'unformatted')
        write(unit) header//'-Y 1 +X 8'//lf, int([2, 2, 0, 8, 8, 1, 2], int8)
        close(unit)
        call default_image%read_hdr(path, pixels, error)
        ok = len(error) > 0 .and. .not. allocated(pixels)
        open(newunit = unit, file = path, status = 'replace', action = 'write', access = 'stream', form = 'unformatted')
        write(unit) header//'-Y 1 +X 8'//lf, int([2, 2, 0, 8, -119, 0], int8)
        close(unit)
        call default_image%read_hdr(path, pixels, error)
        ok = ok .and. len(error) > 0 .and. .not. allocated(pixels)
        open(newunit = unit, file = path, status = 'replace', action = 'write', access = 'stream', form = 'unformatted')
        write(unit) header//'-Y 8192 +X 8192'//lf
        close(unit)
        call default_image%read_hdr(path, pixels, error)
        call check_result(ut, ti, group, 'Invalid or oversized HDR data leaves no partial pixels', &
            ok .and. len(error) > 0 .and. .not. allocated(pixels))

        ! The writer requires a new file, independent of the malformed input above.
        path = output_dir//'roundtrip.hdr'
        allocate(pixels(3, 8, 2), source = 0.0_real32)
        pixels(:, 2, 2) = [2.5_real32, 1.25_real32, 0.5_real32]
        call default_image%write_hdr(path, pixels, ok)
        call default_image%read_hdr(path, pixels, error)
        ok = ok .and. allocated(pixels) .and. len(error) == 0
        if (ok) ok = all(pixels(:, :, 1) == 0) .and. maxval(abs(pixels(:, 2, 2)-[2.5_real32, 1.25_real32, &
            0.5_real32])) < 0.01_real32
        call check_result(ut, ti, group, 'RGBE output retains highlights and black beyond display range', ok)
    end subroutine check_rgbe

    subroutine check_sky_shading(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(scene_t), target :: sky_owner
        type(environment_t) :: settings
        type(render_context) :: lighting
        real(dp) :: grid(3, 4)
        real(dp), allocatable :: reference(:, :), colors(:, :)
        integer(int32) :: row(4)
        logical :: ok

        grid = unit_grid
        lighting = render_context(pixels_per_unit = 1.0_dp, base = [255, 255, 255]*1.0_dp, tint = grid(:, 1), amount = 0.0_dp)
        lighting%hdr = .true.
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, reference)
        settings%enabled = .true.
        settings%background = .true.
        settings%zenith = [2, 0, 0]
        settings%ground = [0, 0, 1]
        call sky_owner%set_environment(settings, ok)
        lighting%environment => sky_owner%sky
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
        call default_raster%environment_row(sky_owner%sky, lighting%camera, lighting, 1, row)
        call check_result(ut, ti, group, 'Orthographic sky follows the camera without lighting surfaces', &
            ok .and. all(colors == reference) .and. all(row == int(z'ff0000ff', int32)))
        settings%background = .false.
        settings%diffuse = .true.
        call sky_owner%set_environment(settings, ok)
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
        call check_result(ut, ti, group, 'Hidden sky lights surfaces independently of the background', &
            ok .and. all(colors(1, :) > reference(1, :)) .and. all(colors(3, :) == reference(3, :)))
        settings%diffuse = .false.
        settings%specular = .true.
        call sky_owner%set_environment(settings, ok)
        lighting%roughness = 0
        nullify(lighting%environment)
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, reference)
        lighting%environment => sky_owner%sky
        call default_raster%shade_grid_colors(grid, [2, 2], lighting, colors)
        call check_result(ut, ti, group, 'Hidden sky reflects Fresnel without diffuse light', &
            ok .and. all(abs(colors(1, :)-reference(1, :)-0.08_dp) < 1e-10_dp) .and. &
            all(colors(2:, :) == reference(2:, :)))
    end subroutine check_sky_shading

    subroutine check_environment(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(scene_t), target :: cache_owner
        type(environment_t) :: settings
        real(dp), parameter :: x(3) = [1, 0, 0], y(3) = [0, 1, 0], z(3) = [0, 0, 1], tol = 1.0e-6_dp
        real(dp) :: direct(3), rough(3), diffuse(3)
        real(real32) :: pixels(3, 128, 64)
        real(real32), allocatable :: wide(:, :, :)
        integer(int64) :: generation
        logical :: ok, small_disc

        settings%enabled = .true.
        settings%zenith = [3, 6, 9]
        call cache_owner%set_environment(settings, ok)
        call check_result(ut, ti, group, 'Lambert sky integration preserves the zenith gradient', &
            ok .and. maxval(abs(cache_owner%sky%irradiance(z)-[2, 4, 6])) < tol .and. &
                maxval(abs(cache_owner%sky%irradiance(-z))) < tol)

        settings%zenith = 0
        settings%sun = .true.
        settings%direction = 2*x
        settings%solar_diameter = acos(-1.0_dp)/360
        settings%sun_intensity = 100000
        settings%azimuth = acos(-1.0_dp)/2
        call cache_owner%set_environment(settings, ok)
        direct = cache_owner%sky%sky(y)
        diffuse = cache_owner%sky%irradiance(y)
        small_disc = ok .and. all(direct > 99999) .and. all(diffuse > 1.90_dp) .and. all(diffuse < 1.91_dp) .and. &
            maxval(abs(cache_owner%sky%sky(x))) < tol .and. all(cache_owner%sky%irradiance(x) > 0)
        settings%solar_diameter = acos(-1.0_dp)
        call cache_owner%set_environment(settings, ok)
        call check_result(ut, ti, group, 'A rotating solar disc retains energy across the horizon', &
            ok .and. small_disc .and. maxval(abs(cache_owner%sky%irradiance(x)-50000)) < tol)

        settings%external_sun = .true.
        call cache_owner%set_environment(settings, ok)
        call check_result(ut, ti, group, 'Explicit sun keeps its disc without duplicate lighting', &
            ok .and. all(cache_owner%sky%sky(y) > 99999) .and. maxval(abs(cache_owner%sky%irradiance(y))) < tol .and. &
            maxval(abs(cache_owner%sky%reflection(y, 0.0_dp))) < tol)

        settings = environment_t(enabled = .true., intensity = 2.0_dp)
        pixels = 4.0_real32
        call cache_owner%set_environment(settings, ok, pixels(:, :1, :1), 1_int64)
        call check_result(ut, ti, group, 'Constant HDR radiance is preserved across roughness and poles', &
            ok .and. maxval(abs(cache_owner%sky%sky(-z)-8)) < tol .and. &
                maxval(abs(cache_owner%sky%irradiance(x)-8)) < tol .and. &
            maxval(abs(cache_owner%sky%reflection(z, 0.35_dp)-8)) < tol)

        pixels = 0.0_real32
        pixels(:, 59:70, 27:38) = 20.0_real32
        pixels(:, 1, :) = 2.0_real32
        pixels(:, 2:10, 1) = 3.0_real32
        call cache_owner%set_environment(settings, ok, pixels, 2_int64)
        generation = cache_owner%sky%generation
        direct = cache_owner%sky%reflection(x, 0.0_dp)
        rough = cache_owner%sky%reflection(x, 0.5_dp)
        diffuse = cache_owner%sky%irradiance(x)
        call check_result(ut, ti, group, 'Roughness broadens highlights on the illuminated hemisphere', &
            ok .and. all(direct > rough) .and. all(rough > diffuse) .and. all(diffuse > 0) .and. &
            all(diffuse > cache_owner%sky%irradiance(-x)))

        call check_result(ut, ti, group, 'Panorama wraps at the meridian and converges at the pole', &
            maxval(abs(cache_owner%sky%sky(-x+1.0e-10_dp*y)-cache_owner%sky%sky(-x-1.0e-10_dp*y))) < tol .and. &
            maxval(abs(cache_owner%sky%sky(z+1.0e-10_dp*x)-cache_owner%sky%sky(z-1.0e-10_dp*x))) < tol)

        settings%azimuth = acos(-1.0_dp)/2
        settings%intensity = 1
        settings%background = .true.
        call cache_owner%set_environment(settings, ok, pixels, 2_int64)
        call check_result(ut, ti, group, 'Rotation, gain and background visibility reuse filtered radiance', &
            ok .and. cache_owner%sky%generation == generation .and. maxval(abs(cache_owner%sky%sky(y)-direct/2)) < tol .and. &
            maxval(abs(cache_owner%sky%irradiance(y)-diffuse/2)) < tol)

        pixels(1, 1, 1) = -1.0_real32
        call cache_owner%set_environment(settings, ok, pixels, 3_int64)
        call check_result(ut, ti, group, 'Invalid replacement preserves the previous environment', &
            .not. ok .and. cache_owner%sky%generation == generation .and. cache_owner%sky%bytes() > 0)

        allocate(wide(3, 4096, 2), source = 0.0_real32)
        wide(:, 2048:2049, :) = 4.0_real32
        settings = environment_t(enabled = .true.)
        call cache_owner%set_environment(settings, ok, wide, 4_int64)
        call check_result(ut, ti, group, '4096-pixel panorama keeps narrow highlights at full resolution', &
            ok .and. maxval(abs(cache_owner%sky%sky(x)-4)) < tol)
        call cache_owner%set_environment(settings, ok, wide, 5_int64, max_work_bytes = 230000_int64)
        generation = cache_owner%sky%generation
        if (ok) ok = maxval(abs(cache_owner%sky%sky(x)-2)) < tol .and. cache_owner%sky%is_current(wide, 5_int64)
        if (ok) call cache_owner%set_environment(settings, ok, wide, 5_int64, max_work_bytes = 0_int64)
        call check_result(ut, ti, group, 'Limited memory preserves original pixels in one filter pass', &
            ok .and. cache_owner%sky%generation == generation .and. all(wide(:, 2048, 1) == 4))
        call cache_owner%set_environment(settings, ok, wide, 6_int64, max_work_bytes = 0_int64)
        call check_result(ut, ti, group, 'Insufficient filter memory preserves the previous panorama', &
            .not. ok .and. cache_owner%sky%is_current(wide, 5_int64) .and. cache_owner%sky%generation == generation)

        settings%enabled = .false.
        call cache_owner%set_environment(settings, ok)
        call check_result(ut, ti, group, 'Disabling the environment releases all cached pixels', &
            ok .and. cache_owner%sky%bytes() == 0)
    end subroutine check_environment

end module test_render_environment

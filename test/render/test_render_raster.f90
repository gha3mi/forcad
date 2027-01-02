module test_render_raster
    use, intrinsic :: iso_fortran_env, only: dp => real64, int8, int32
    use forcad_core, only: diagnostic
    use forcad_render, only: default_raster, raster_t => raster, scene_t => scene, surface_sample, render_context, &
        raster_sample_counts, light_t => light, light_point, camera_t => camera, texture_t => texture, &
        texture_mapping_t => texture_mapping, projection_planar
    use forunittest, only: unit_tests
    use test_render_fixtures, only: check_result

    implicit none(type, external)
    private
    public :: run_raster_tests

    integer, parameter, public :: raster_checks = 30
    character(*), parameter :: group = 'render_raster'
    real(dp), parameter :: color(3) = [180, 90, 45]

contains

    subroutine run_raster_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        call check_face_picking(ut, ti)
        call check_pixel_coverage(ut, ti)
        call check_initialization(ut, ti)
        call check_edge_depth(ut, ti)
        call check_shading_precision(ut, ti)
        call check_occlusion_order(ut, ti)
        call check_frame_bands(ut, ti)
        call check_overlay_visibility(ut, ti)
        call check_grid_strips(ut, ti)
        call check_band_geometry(ut, ti)
        call check_perspective(ut, ti)
    end subroutine run_raster_tests

    subroutine check_overlay_visibility(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(raster_t) :: band, tile
        real(dp), allocatable :: depth(:, :, :)
        real(dp) :: points(3, 4)
        integer(int32) :: pixels(8)
        integer :: samples
        logical :: behind, front, cleared

        behind = .true.
        front = .true.
        cleared = .true.
        points(1, :) = [6, 14, 6, 14]
        points(2, :) = [5, 5, 11, 11]
        do samples = 1, 4, 3
            allocate(depth(samples, 4, 2))
            call band%initialize(4, 6, 8, 5, rows = [3, 4], sample_count = samples)
            points(3, :) = 2
            call band%flat_grid(points, [2, 2], color, 255)
            call band%save_depth(depth)
            call band%clear_ink()
            call band%resolve_row(1, pixels(:4))
            cleared = cleared .and. all(pixels(:4) == 0) .and. all(abs(depth-2) < 1.0e-12_dp)

            ! A larger highlight straddles both edges of a published depth band.
            call tile%initialize(8, 6, 6, 5, rows = [2, 5], sample_count = samples)
            call tile%restore_depth(depth, [8, 7])
            points(3, :) = 1
            call tile%flat_grid(points, [2, 2], color, 160)
            call tile%resolve_row(2, pixels)
            behind = behind .and. all(pixels(3:6) == 0) .and. all(pixels([1, 2, 7, 8]) /= 0)
            call tile%resolve_row(1, pixels)
            behind = behind .and. all(pixels /= 0)
            points(3, :) = 3
            call tile%flat_grid(points, [2, 2], color, 160)
            call tile%resolve_row(3, pixels)
            front = front .and. all(pixels /= 0)
            deallocate(depth)
        end do
        call check_result(ut, ti, group, 'Unlit grid keeps all opaque depth samples when color is cleared', cleared)
        call check_result(ut, ti, group, 'Cropped depth hides only overlapping background highlights', behind)
        call check_result(ut, ti, group, 'Foreground highlights remain visible across a cropped band', front)
    end subroutine check_overlay_visibility

    subroutine check_face_picking(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(raster_t) :: buffer
        real(dp) :: face(3, 4), weights(4), sample(3), depth, section(3, 8), section_weights(8)
        logical :: hit, ok

        face(1, :) = [0, 5, 7, 0]
        face(2, :) = [0, 0, 6, 6]
        face(3, :) = [0, 0, 8, 0]
        sample = sum(face, dim = 2)/4
        call default_raster%projected_face_hit(face, sample(:2), weights, depth, hit)
        ok = hit .and. maxval(abs(weights-0.25_dp)) < 1.0e-12_dp .and. abs(depth-sample(3)) < 1.0e-12_dp
        face(1, :) = face(1, :)+0.5_dp
        face(2, :) = face(2, :)+0.5_dp
        call buffer%initialize(9, 8, multisample = .false.)
        call buffer%shaded_quad(face, spread(color, 2, 4), 255)
        call check_result(ut, ti, group, 'Warped four-node face draws and picks its bilinear midpoint', &
            ok .and. abs(buffer%depth_at(3.5_dp, 3.5_dp)-2) < 1.0e-12_dp)

        face(1, :) = [0, 4, 0, 0]
        face(2, :) = [0, 0, 0, 4]
        face(3, :) = [0, 1, 1, 0]
        call default_raster%projected_face_hit(face, [0.75_dp, 0.75_dp], weights, depth, hit)
        call check_result(ut, ti, group, 'Folded quad picks the nearer of its two intersections', &
            hit .and. abs(depth-0.75_dp) < 1.0e-12_dp)

        section(1, :) = [0, 6, 6, 4, 4, 2, 2, 0]
        section(2, :) = [0, 0, 5, 5, 2, 2, 5, 5]
        section(3, :) = 3
        call buffer%initialize(8, 7, multisample = .false.)
        call buffer%section_polygon(section, color)
        call default_raster%projected_face_hit(section, [3.5_dp, 3.5_dp], section_weights, depth, hit)
        ok = .not. hit .and. buffer%depth_at(3.5_dp, 3.5_dp) < 0
        call default_raster%projected_face_hit(section, [5.5_dp, 3.5_dp], section_weights, depth, hit)
        call check_result(ut, ti, group, 'Concave section spans agree for drawing and picking', &
            ok .and. hit .and. abs(depth-3) < 1.0e-12_dp .and. buffer%depth_at(5.5_dp, 3.5_dp) == 3)
    end subroutine check_face_picking

    subroutine check_pixel_coverage(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(raster_t) :: buffer
        real(dp) :: face(3, 4), weights(4), depth, xy(2), nearest_depth
        integer(int32) :: pixels(12)
        integer :: x, y, winding, level, lanes, side, lane, covered
        logical :: hit, ok

        ! A warped, cropped grid with a horizontal edge directly through
        ! sample centers. The top and bottom must have one owner at a join.
        face(1, :) = [-1, 12, 11, 0]
        face(2, :) = [0.25_dp, 0.25_dp, 4.25_dp, 4.25_dp]
        face(3, :) = [0, 2, 5, -1]
        ok = .true.
        do winding = 1, 2
            call buffer%initialize(12, 5, sample_count = 2)
            call buffer%cover_full_frame()
            call buffer%shaded_quad(face, spread(color, 2, 4), 255)
            do y = 1, 5
                call buffer%resolve_row(y, pixels)
                ok = ok .and. ibits(pixels(4), 24, 8) == merge(128, 255, y == 1 .or. y == 5)
            end do
            face = face(:, [1, 4, 3, 2])
        end do
        call check_result(ut, ti, group, 'Warped grid preserves sample ownership on horizontal edges', ok)

        face(1, :) = [0.0_dp, 0.5_dp, 0.5_dp, 0.0_dp]
        face(2, :) = [0, 0, 1, 1]
        face(3, :) = 1
        call buffer%initialize(12, 1, sample_count = 2)
        call buffer%cover_full_frame()
        call buffer%flat_quad(face, [0, 253, 254]*1.0_dp, 255)
        face(1, :) = face(1, :)+0.5_dp
        call buffer%flat_quad(face, [255, 254, 1]*1.0_dp, 255)
        call buffer%resolve_row(1, pixels)
        call check_result(ut, ti, group, 'Two opaque samples round odd channel sums up independently', &
            pixels(1) == int(z'FF80FE80', int32))

        face(1, :) = [0.13_dp, 10.81_dp, 11.63_dp, 0.41_dp]
        face(2, :) = [0.31_dp, 8.29_dp, 10.77_dp, 2.41_dp]
        face(3, :) = [0, 2, 5, -1]
        ok = .true.
        do level = 1, size(raster_sample_counts)
            lanes = raster_sample_counts(level)
            side = 1
            do while (side**2 < lanes)
                side = 2*side
            end do
            do winding = 1, 2
                call buffer%initialize(12, 12, sample_count = lanes)
                call buffer%cover_full_frame()
                call buffer%flat_quad(face, color, 255)
                do y = 1, 12
                    call buffer%resolve_row(y, pixels)
                    do x = 1, 12
                        covered = 0
                        nearest_depth = -huge(nearest_depth)
                        do lane = 0, side**2-1
                            if (lanes < side**2 .and. mod(lane+lane/side, 2) /= 0) cycle
                            xy = [x-1, y-1]+([mod(lane, side), lane/side]+0.5_dp)/side
                            call default_raster%projected_face_hit(face, xy, weights, depth, hit)
                            if (.not. hit) cycle
                            covered = covered+1
                            nearest_depth = max(nearest_depth, depth)
                        end do
                        ok = ok .and. ibits(pixels(x), 24, 8) == (255*covered+lanes/2)/lanes
                        if (covered > 0) ok = ok .and. abs(buffer%depth_at(x-0.5_dp, y-0.5_dp)-nearest_depth) < 1.0e-11_dp
                    end do
                end do
                face = face(:, [1, 4, 3, 2])
            end do
        end do
        call check_result(ut, ti, group, 'Oblique quad depth and coverage match hits at all sample counts', ok)

        ! With four samples the left edge passes through the first column
        ! of sample centers and the right edge through the second.
        face(1, :) = [5.25_dp, 5.75_dp, 5.75_dp, 5.25_dp]
        face(2, :) = [0, 0, 3, 3]
        face(3, :) = 2
        ok = .true.
        do winding = 1, 2
            call buffer%initialize(12, 3, sample_count = 4)
            call buffer%cover_full_frame()
            call buffer%flat_quad(face, color, 255)
            call buffer%resolve_row(2, pixels)
            ok = ok .and. ibits(pixels(6), 24, 8) == 128 .and. count(pixels /= 0) == 1
            face = face(:, [1, 4, 3, 2])
        end do
        call check_result(ut, ti, group, 'Single-column faces preserve half-open coverage in both windings', ok)
    end subroutine check_pixel_coverage

    subroutine check_initialization(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(raster_t) :: buffer
        type(diagnostic) :: issue
        logical :: ok

        call buffer%initialize(0, 4, diagnostic = issue)
        ok = issue%has_error() .and. issue%get_code() == 2450 .and. issue%get_category() == 'render' .and. &
            .not. buffer%is_ready()
        call buffer%initialize(12, 4, diagnostic = issue)
        ok = ok .and. buffer%is_ready() .and. .not. issue%has_error()
        call buffer%initialize(12, 4, sample_count = 3, diagnostic = issue)
        call check_result(ut, ti, group, 'Initialization reports invalid input and clears prior errors', &
            ok .and. issue%get_code() == 2450)
        call check_result(ut, ti, group, 'Unsupported raster sampling does not allocate a partial frame', &
            .not. (buffer%is_ready()))
    end subroutine check_initialization

    subroutine check_edge_depth(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(raster_t) :: buffer, band
        real(dp) :: face(3, 4), section(3, 4)
        integer(int32) :: pixels(12), band_pixels(12)
        integer :: level, lanes, step, y
        logical :: ok

        face(1, :) = [0, 12, 12, 0]
        face(2, :) = [0, 0, 4, 4]
        face(3, :) = 2
        call buffer%initialize(12, 4, multisample = .false.)
        call buffer%cover_full_frame()
        call buffer%flat_quad(face, [0, 0, 100]*1.0_dp, 255)
        call buffer%line([0.5_dp, 2.5_dp, 0.0_dp], [10.5_dp, 2.5_dp, 1.0_dp], &
            color, 255, 1.0_dp, bias = 1.5_dp)
        call buffer%resolve_row(3, pixels)
        call check_result(ut, ti, group, 'Depth culling keeps the visible end of a biased crossing edge', &
            ibits(pixels(1), 16, 8) == 0 .and. ibits(pixels(11), 16, 8) == 180)

        ! Compare the same short and oblique edges in raster coordinates and
        ! screen coordinates, including a point exactly on a sample boundary.
        ok = .true.
        face(1, :) = [0.0_dp, 1.5_dp, 10.5_dp, 10.5_dp]
        face(2, :) = [0.5_dp, 1.5_dp, 4.0_dp, 4.0_dp]
        face(3, :) = 1
        do level = 1, size(raster_sample_counts)
            lanes = raster_sample_counts(level)
            call buffer%initialize(12, 6, sample_count = lanes)
            call buffer%cover_full_frame()
            call buffer%polyline(face, color, 180, 1.0_dp, 0.0_dp)
            do step = 2, 3
                call band%initialize(12*step, 6*step, 5, 9, pixel_step = step, rows = [2, 5], sample_count = lanes)
                call band%cover_full_frame()
                section = face
                section(1, :) = 5+step*face(1, :)
                section(2, :) = 9+step*face(2, :)
                call band%polyline(section, color, 180, real(step, dp), 0.0_dp, [2, 5])
                do y = 2, 5
                    call buffer%resolve_row(y, pixels)
                    call band%resolve_row(y-1, band_pixels)
                    ok = ok .and. all(pixels == band_pixels)
                end do
            end do
        end do
        call check_result(ut, ti, group, 'Navigation strokes match full detail at the same sample centers', ok)
    end subroutine check_edge_depth

    subroutine check_shading_precision(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(raster_t) :: buffer
        real(dp) :: face(3, 4), shades(3, 4), xy(2), weights(4), depth
        integer(int32) :: pixels(12)
        integer :: winding, x, y
        logical :: ok, hit

        face(1, :) = [0, 12, 11, 0]
        face(2, :) = [0, 0, 4, 4]
        face(3, :) = 0.5_dp*face(1, :)-face(2, :)
        shades = spread(color, 2, 4)
        shades(1, :) = color(1)+[-0.42_dp, 0.12_dp, 0.39_dp, -0.27_dp]
        ok = .true.
        do winding = 1, 2
            call buffer%initialize(12, 4, multisample = .false.)
            call buffer%cover_full_frame()
            call buffer%shaded_quad(face, shades, 255)
            do y = 1, 4
                call buffer%resolve_row(y, pixels)
                do x = 1, 11
                    xy = [x-0.5_dp, y-0.5_dp]
                    call default_raster%projected_face_hit(face, xy, weights, depth, hit)
                    ok = ok .and. hit .and. ibits(pixels(x), 16, 8) == 180
                    ok = ok .and. abs(buffer%depth_at(xy(1), xy(2))-depth) < 1.0e-12_dp
                end do
            end do
            face(3, 3) = face(3, 3)+2.0_dp
        end do
        call check_result(ut, ti, group, 'Sub-channel shading preserves planar and warped quad depths', ok)

        face(1, :) = [0, 12, 12, 0]
        shades(1, :) = [0.49_dp, 0.51_dp, 0.51_dp, 0.49_dp]
        shades(2, :) = nearest(0.5_dp, -1.0_dp)
        shades(3, :) = 0.5_dp
        call buffer%initialize(12, 4, multisample = .false.)
        call buffer%cover_full_frame()
        call buffer%shaded_quad(face, shades, 255)
        call buffer%resolve_row(2, pixels)
        ok = all(ibits(pixels(:6), 16, 8) == 0) .and. all(ibits(pixels(7:), 16, 8) == 1)
        ok = ok .and. all(ibits(pixels, 8, 8) == 0) .and. all(ibits(pixels, 0, 8) == 1)
        call check_result(ut, ti, group, 'Gradients respect both sides of the rounding boundary', ok)

        face(1, :) = [0.13_dp, 11.81_dp, 11.63_dp, 0.41_dp]
        face(2, :) = [0.31_dp, 0.29_dp, 3.77_dp, 3.41_dp]
        face(3, :) = 0.63_dp*face(1, :)-0.43_dp*face(2, :)
        call buffer%initialize(12, 4, multisample = .false.)
        call buffer%cover_full_frame()
        shades = spread(color, 2, 4)
        shades(1, :) = shades(1, :)+[0.2_dp, 0.3_dp, -0.2_dp, 0.0_dp]
        call buffer%shaded_quad(face, shades, 255)
        shades(1, :) = 30
        shades(2, :) = [160, 200, 190, 185]
        call buffer%shaded_quad(face, shades, 255)
        ok = .true.
        do y = 1, 4
            call buffer%resolve_row(y, pixels)
            ok = ok .and. all(ibits(pixels, 16, 8) <= 30)
        end do
        call check_result(ut, ti, group, 'Coincident planar faces retain depth order when shading changes', ok)
    end subroutine check_shading_precision

    subroutine check_occlusion_order(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(raster_t) :: buffer, work
        real(dp) :: face(3, 4), shades(3, 4), lower(3), upper(3)
        integer(int32) :: pixels(12)
        logical :: ok

        face(1, :) = [0, 12, 12, 0]
        face(2, :) = [0, 0, 3, 3]
        face(3, :) = 3
        call buffer%initialize(12, 4, multisample = .true.)
        call buffer%cover_full_frame()
        call buffer%flat_quad(face, color, 255)
        lower = [0, 0, 1]
        upper = [12, 4, 2]
        ok = buffer%bounds_occluded(lower, upper, [1, 3]) .and. .not. buffer%bounds_occluded(lower, upper)
        upper = [12, 2, 3]
        ok = ok .and. .not. buffer%bounds_occluded(lower, upper)
        face(1, :) = [0.0_dp, 11.5_dp, 11.5_dp, 0.0_dp]
        face(2, :) = [0, 0, 4, 4]
        call buffer%flat_quad(face, color, 255)
        upper = [12, 4, 2]
        ok = ok .and. .not. buffer%bounds_occluded(lower, upper)
        call check_result(ut, ti, group, 'Opaque depth preserves ties and partially covered bounds', ok)

        face(1, :) = [0, 12, 0, 12]
        face(2, :) = [0, 0, 4, 4]
        face(3, :) = 2
        call buffer%initialize(12, 4, multisample = .true.)
        call buffer%cover_full_frame()
        call buffer%prepare_order(work%order, [2, 3])
        work%order%index = 2
        call buffer%shaded_grid(face, spread(color, 2, 4), 2, [2, 3], work%order)
        work%order%index = 1
        shades = spread(color, 2, 4)
        shades(1, :) = [40, 50, 60, 70]
        call buffer%shaded_grid(face, shades, 2, [2, 3], work%order)
        call buffer%resolve_row(2, pixels)
        ok = all(ibits(pixels, 16, 8) == 180)
        work%order%index = 3
        call buffer%shaded_grid(face, shades, 2, [2, 3], work%order)
        call buffer%resolve_row(3, pixels)
        ok = ok .and. all(ibits(pixels, 16, 8) <= 70) .and. all(ibits(pixels, 16, 8) >= 40)
        face(3, :) = [3, 3, 3, 4]
        work%order%index = 1
        call buffer%shaded_grid(face, spread(color, 2, 4), 2, [2, 3], work%order)
        call buffer%resolve_row(2, pixels)
        ok = ok .and. all(ibits(pixels, 16, 8) == 180)
        call buffer%resolve_row(1, pixels)
        call check_result(ut, ti, group, 'Grid order resolves only depth ties inside the active band', &
            ok .and. all(pixels == 0))
    end subroutine check_occlusion_order

    subroutine check_frame_bands(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(raster_t) :: buffer, band
        real(dp) :: xy(2)
        integer(int32) :: pixels(12), band_pixels(12)
        integer :: lane, first, last, step, origin(2), extent(2), x, y
        logical :: ok

        ok = .true.
        do lane = 1, 2
            call buffer%initialize(12*lane, 7*lane, 5, 9, lane == 1, lane)
            call buffer%cover_full_frame()
            call draw_test_faces(buffer)
            do first = 1, 7, 3
                last = min(7, first+2)
                call band%initialize(12*lane, 7*lane, 5, 9, lane == 1, lane, rows = [first, first+2])
                call band%cover_full_frame()
                call draw_test_faces(band)
                call band%image_bounds(origin, extent, step)
                ok = ok .and. all(origin == [5, 9+(first-1)*lane]) .and. all(extent == [12, last-first+1]) .and. step == lane
                do y = first, last
                    call buffer%resolve_row(y, pixels)
                    call band%resolve_row(y-first+1, band_pixels)
                    ok = ok .and. all(pixels == band_pixels)
                    do x = 1, 12
                        xy = [5, 9]+([x, y]-0.5_dp)*lane
                        ok = ok .and. band%depth_at(xy(1), xy(2)) == buffer%depth_at(xy(1), xy(2))
                    end do
                end do
                if (first > 1) ok = ok .and. band%depth_at(6.0_dp, 9.5_dp) < 0.0_dp
            end do
        end do
        call check_result(ut, ti, group, 'Raster bands match frame colors and depths at offsets and scales', ok)
        call band%initialize(12, 7, rows = [8, 9])
        call check_result(ut, ti, group, 'A band entirely outside the viewport has no pixel storage', &
            .not. (band%is_ready()))
    end subroutine check_frame_bands

    subroutine draw_test_faces(buffer)
        type(raster_t), intent(inout) :: buffer
        real(dp) :: quad(3, 4), cut(3, 5), rgb(3)

        rgb = [180, 90, 45]
        quad(1, :) = [3, 30, 31, 2]
        quad(2, :) = [6, 9, 24, 26]
        quad(3, :) = [1, 3, 7, 2]
        call buffer%flat_quad(quad, rgb, 255)
        cut(1, :) = [5, 10, 19, 17, 9]
        cut(2, :) = [9, 7, 12, 23, 21]
        cut(3, :) = 4
        call buffer%section_polygon(cut, 2*rgb)
        call buffer%line([4, 8, 7]*1.0_dp, [29, 24, 6]*1.0_dp, rgb, 185, 1.5_dp)
    end subroutine draw_test_faces

    subroutine check_grid_strips(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(raster_t) :: grid, reference
        integer, parameter :: width = 58
        real(dp) :: points(3, 2*width), colors(3, 2*width), front(3, 4)
        integer :: i, y, vertices(4)
        integer(int32) :: pixels(48), expected(48)
        logical :: ok

        do i = 1, width
            points(:, i) = [real(i-6, dp), 0.0_dp, 1.0_dp]
            points(:, i+width) = points(:, i)+[0, 8, 0]
            colors(:, i) = [60+i, 70, 80]
            colors(:, i+width) = [160, 120+i, 100]
        end do
        front(1, :) = [0, 24, 24, 0]
        front(2, :) = [0, 0, 8, 8]
        front(3, :) = 2
        call grid%initialize(48, 8, sample_count = 4)
        call reference%initialize(48, 8, sample_count = 4)
        call grid%shaded_quad(front, colors(:, :4), 255)
        call reference%shaded_quad(front, colors(:, :4), 255)
        call grid%draw_grid(points, width, colors = colors)
        do i = 1, width-1
            vertices = i+[0, 1, width+1, width]
            call reference%shaded_quad(points(:, vertices), colors(:, vertices), 255)
        end do
        ok = .true.
        do y = 1, 8
            call grid%resolve_row(y, pixels)
            call reference%resolve_row(y, expected)
            ok = ok .and. all(pixels == expected)
        end do
        call check_result(ut, ti, group, 'Occluded strips preserve visible samples through the last strip', ok)
    end subroutine check_grid_strips

    subroutine check_band_geometry(ut, ti)
        type(raster_t) :: work
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, parameter :: width = 73, height = 9, nodes = width*height
        real(dp), parameter :: ink(3) = [real(dp) :: 35, 164, 92], one = 1.0_dp
        type(raster_t) :: reference, indexed
        type(scene_t), target :: sources_owner
        type(render_context) :: lighting
        real(dp) :: points(3, nodes)
        integer(int8) :: edges(2, nodes)
        integer :: targets(2, nodes), i, j, node, rows(2), mode, y
        integer(int32) :: pixels(39), expected(39)
        logical :: valid, ok(2), covered(2)

        call work%prepare_batches(1, 0, 1)

        edges = 0
        targets = 0
        do j = 1, height
            do i = 1, width
                node = i+(j-1)*width
                points(:, node) = [(i-13)*0.75_dp, (j-2)*4.0_dp, 0.01_dp*i]
                if (i < width) edges(1, node) = 1
                if (j < height) edges(2, node) = 2
                targets(:, node) = [node+1, node+width]
            end do
        end do
        points(3, width+25) = 9.5_dp
        lighting = render_context(pixels_per_unit = one, base = ink, tint = ink, amount = 0.0_dp, &
            sources = sources_owner%lights)
        lighting%camera%distance = 10
        lighting%camera%near = 1
        call sources_owner%lights%prepare([light_t(kind = light_point, cutoff = 50.0_dp)], lighting%camera, one, valid)
        call work%prepare_grid(1, points, width, lighting, ok(1))
        call work%prepare_edges(1, points, edges, [1, width], targets)
        ok = [valid .and. ok(1), .true.]
        covered = .false.
        do mode = 1, 2
            do j = 1, 26, 3
                rows = [j, min(26, j+2)]
                call reference%initialize(39, 26, rows = rows, sample_count = 4, camera = lighting%camera)
                call indexed%initialize(39, 26, rows = rows, sample_count = 4, camera = lighting%camera)
                call reference%cover_full_frame()
                call indexed%cover_full_frame()
                if (mode == 1) then
                    call reference%draw_grid(points, width, rows, lighting = lighting)
                    call indexed%draw_grid(points, width, rows, lighting = lighting, workspace = work, batch = 1)
                else
                    call reference%grid_edges(points, edges, [1, width], ink, [68, 143], 1.7_dp, one, rows, targets)
                    call indexed%grid_edges(points, edges, [1, width], ink, [68, 143], 1.7_dp, one, rows, targets, work, 1)
                end if
                do y = rows(1), rows(2)
                    call reference%resolve_row(y-rows(1)+1, expected)
                    call indexed%resolve_row(y-rows(1)+1, pixels)
                    ok(mode) = ok(mode) .and. all(pixels == expected)
                    covered(mode) = covered(mode) .or. any(expected /= 0)
                    do i = 1, size(pixels)
                        ok(mode) = ok(mode) .and. reference%depth_at(i-0.5_dp, y-0.5_dp) == &
                            indexed%depth_at(i-0.5_dp, y-0.5_dp)
                    end do
                end do
            end do
        end do
        call check_result(ut, ti, group, 'Strip bounds retain clipped depth and bounded point lighting', &
            ok(1) .and. covered(1))
        call check_result(ut, ti, group, 'Shared edge alpha survives clipping across narrow bands', &
            ok(2) .and. covered(2))
    end subroutine check_band_geometry

    subroutine check_perspective(ut, ti)
        type(surface_sample) :: lookups(2)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(camera_t) :: camera
        type(raster_t) :: buffer
        type(render_context) :: lighting
        type(texture_t) :: image(1)
        type(texture_mapping_t) :: mapping
        real(dp), parameter :: mid = 6.5_dp, near = 2.5_dp, tol = 1.0e-11_dp, white(3) = [255, 255, 255]
        real(dp) :: view(3, 4), face(3, 4), section(3, 5), weight(4), w(5), depth, colors(3, 4)
        real(dp), allocatable :: lit(:, :)
        integer(int32) :: pixels(32)
        integer :: i, x, y, covered
        real(dp) :: xy(2)
        logical :: hit, ok

        ! At the face center the true u and v are both 1/2. Ignoring perspective
        ! would put the same sample one third of the way along its bottom edge.
        camera%screen = near
        camera%scale = 2
        camera%distance = 10
        camera%near = 2
        view(1, :) = [0, 3, 3, 0]
        view(2, :) = [0, 0, 3, 3]
        view(3, :) = [0, 5, 5, 0]
        do i = 1, 4
            face(:, i) = camera%project_view(view(:, i))
        end do
        call default_raster%projected_face_hit(face, [mid, mid], weight, depth, hit, camera)
        ok = hit .and. maxval(abs(weight-0.25_dp)) < tol .and. abs(depth-near) < tol
        call buffer%initialize(32, 32, 1, 1, sample_count = 1, camera = camera)
        call buffer%flat_quad(face, white, 255)
        call check_result(ut, ti, group, 'Perspective raster and picks agree on depth and weights', &
            ok .and. abs(buffer%depth_at(mid, mid)-near) < tol)

        image(1)%pixels = reshape([16711680, 65280, 255, 16777215], [2, 2])
        call image(1)%prepare()
        colors = 255
        ok = .true.
        do i = 1, 2
            if (i == 2) then
                mapping%projection = projection_planar
                mapping%scale = 3
                mapping%y = [0, -1, 0]
            end if
            call lookups(1)%binding%bind(1, mapping, [2, 2], camera = camera)
            call buffer%initialize(32, 32, 1, 1, sample_count = 1, camera = camera)
            call buffer%cover_full_frame()
            call buffer%draw_grid(face(:, [1, 2, 4, 3]), 2, colors = colors, texture = lookups(1)%binding, images = image)
            call buffer%resolve_row(6, pixels)
            ok = ok .and. pixels(6) == int(z'FFBCBCBC', int32)
        end do
        call check_result(ut, ti, group, 'Perspective UV and spatial filtering agree at the midpoint', ok)

        section(:, :4) = face
        section(:, 5) = 0.5_dp*(face(:, 1)+face(:, 4))
        call buffer%initialize(32, 32, sample_count = 1, camera = camera)
        call buffer%section_polygon(section, white)
        call default_raster%projected_face_hit(section, [mid, mid], w, depth, hit, camera)
        ok = hit .and. abs(depth-near) < tol .and. abs(buffer%depth_at(mid, mid)-depth) < tol
        call buffer%initialize(32, 32, sample_count = 1, camera = camera)
        call buffer%line(face(:, 1), face(:, 2), white, 255, 1.0_dp)
        call check_result(ut, ti, group, 'Sections and mesh edges preserve model-space perspective depth', &
            ok .and. abs(buffer%depth_at(mid, near)-near) < tol)

        ! Two vertices reach the eye plane. The clipped edge is at x=26.5.
        view(3, :) = [0, 10, 10, 0]
        do i = 1, 4
            face(:, i) = camera%project_view(view(:, i))
        end do
        call default_raster%projected_face_hit(face, [mid, mid], weight, depth, hit, camera)
        ok = hit .and. abs(depth-4) < tol
        call buffer%initialize(32, 32, sample_count = 1, camera = camera)
        call buffer%flat_quad(face, white, 255)
        call default_raster%projected_face_hit(face, [mid+21, mid], weight, depth, hit, camera)
        ok = ok .and. .not. hit .and. abs(buffer%depth_at(mid, mid)-4) < tol .and. buffer%depth_at(mid+21, mid) < 0
        call buffer%line(face(:, 1), face(:, 2), white, 255, 1.0_dp)
        call check_result(ut, ti, group, 'Near clipping removes hidden hits and strokes but keeps the quad', &
            ok .and. buffer%depth_at(mid+21, near) < 0 .and. abs(buffer%depth_at(mid, near)-4) < tol)

        view(3, :) = 0
        do i = 1, 4
            face(:, i) = camera%project_view(view(:, i))
        end do
        lighting = render_context(pixels_per_unit = camera%scale, base = white, tint = white, amount = 0.0_dp, &
            metallic = 1.0_dp, roughness = 0.1_dp, camera = camera)
        lighting%direction = [0, 0, 1]
        lighting%hdr = .true.
        call default_raster%shade_grid_colors(face(:, [1, 2, 4, 3]), [2, 2], lighting, lit)
        ok = all(lit(:, 1) > lit(:, 2))
        lighting%point = .true.
        lighting%position = camera%project_view([0.0_dp, 0.0_dp, 5.0_dp])
        call default_raster%shade_grid_colors(face(:, [1, 2, 4, 3]), [2, 2], lighting, lit)
        call check_result(ut, ti, group, 'Perspective highlights track the eye for point and distant light', &
            ok .and. all(lit(:, 1) > lit(:, 2)))

        ! A tilted, warped strip crossing the near plane. Compare every
        ! subsample of a cropped band with the independent native pick path.
        camera%near = 0.001_dp
        view(1, :) = [-6, 9, 10, -7]
        view(2, :) = [-2, 7, 9, -1]
        view(3, :) = [12, 0, 1, 11]
        do i = 1, 4
            face(:, i) = camera%project_view(view(:, i))
        end do
        call buffer%initialize(64, 48, 3, 5, pixel_step = 2, rows = [2, 18], sample_count = 1, camera = camera)
        call buffer%draw_grid(face(:, [1, 2, 4, 3]), 2, rows = [2, 18], colors = colors)
        ok = .true.
        covered = 0
        do y = 2, 18
            do x = 1, 32
                xy = [3+2*x-1, 5+2*y-1]
                call default_raster%projected_face_hit(face, xy, weight, depth, hit, camera)
                if (hit) then
                    covered = covered+1
                    ok = ok .and. abs(buffer%depth_at(xy(1), xy(2))-depth) < tol
                else
                    ok = ok .and. buffer%depth_at(xy(1), xy(2)) < 0
                end if
            end do
        end do
        call check_result(ut, ti, group, 'Near-clipped strips preserve exact hit coverage and depth', &
            ok .and. covered > 0 .and. covered < 32*17)
    end subroutine check_perspective

end module test_render_raster

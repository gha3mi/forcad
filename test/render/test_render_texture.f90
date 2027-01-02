module test_render_texture
    use, intrinsic :: iso_fortran_env, only: dp => real64, int32
    use forcad_core, only: frame_t => frame
    use forcad_render, only: default_mapping, raster_t => raster, surface_sample, texture_t => texture, &
        texture_mapping_t => texture_mapping, projection_planar, projection_uv, projection_cylindrical, &
        projection_spherical, projection_box, projection_triplanar, projection_uvw
    use forunittest, only: unit_tests
    use test_render_fixtures, only: check_result

    implicit none(type, external)
    private
    public :: run_texture_tests

    integer, parameter, public :: texture_checks = 27
    character(*), parameter :: group = 'render_texture'

contains

    subroutine run_texture_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        call check_texture(ut, ti)
        call check_projections(ut, ti)
        call check_patch_attachment(ut, ti)
        call check_shared_placement(ut, ti)
        call check_volume_projection(ut, ti)
    end subroutine run_texture_tests

    subroutine check_texture(ut, ti)
        type(surface_sample) :: lookups(2)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(raster_t) :: buffer
        type(texture_t) :: image(1)
        type(texture_t) :: input
        type(texture_mapping_t) :: mapping
        integer(int32), parameter :: red = 16711680, green = 65280, blue = 255, white = 16777215
        integer(int32) :: reference(6, 6), pixels(6)
        integer :: row, status
        real(dp) :: grid(3, 4), refined(3, 6), colors(3, 6), basis(3, 3), center(3)
        logical :: ok

        input%pixels = reshape([red, green, blue, white], [2, 2])
        call input%prepare(status)
        call input%move_to(image(1))
        ok = status == 0 .and. allocated(image(1)%mips) .and. .not. allocated(input%pixels) .and. mapping%is_valid()
        mapping%scale(1) = 0
        ok = ok .and. .not. mapping%is_valid()
        mapping = texture_mapping_t(projection = projection_planar)
        mapping%y = mapping%x
        call check_result(ut, ti, group, 'Texture mips transfer while invalid axes and scales fail', &
            ok .and. .not. mapping%is_valid())

        grid(1, :) = [0, 6, 0, 6]
        grid(2, :) = [0, 0, 6, 6]
        grid(3, :) = 0
        colors = 255
        mapping = texture_mapping_t(repeat = .false.)
        call draw_tile()
        do row = 1, 6
            call buffer%resolve_row(row, reference(:, row))
        end do
        ok = all(ibits(reference([2, 5], 2), 0, 24) == [blue, white]) .and. all(ibits(reference([2, 5], 5), 0, 24) == [red, &
            green])
        call check_result(ut, ti, group, 'Quad UV starts at lower left and samples within one face', &
            ok .and. buffer%depth_at(1.5_dp, 4.5_dp) == 0)

        ! Navigation has retained columns 1, 3 and 4 of a four-column source grid.
        refined(1, :) = [0, 4, 6, 0, 4, 6]
        refined(2, :) = [0, 0, 0, 6, 6, 6]
        refined(3, :) = 0
        call lookups(1)%binding%bind(1, mapping, [3, 2], [4, 2])
        call buffer%initialize(6, 6, sample_count = 1)
        call buffer%draw_grid(refined, 3, colors = colors, texture = lookups(1)%binding, images = image)
        ok = matches_reference()
        call check_result(ut, ti, group, 'Decimated grids preserve original UVs across edges', ok)

        mapping%projection = projection_planar
        mapping%origin = [7, 8, 9]
        mapping%x = [0.6_dp, 0.0_dp, 0.8_dp]
        mapping%scale = 3
        basis(1, :) = mapping%x
        basis(2, :) = mapping%y
        basis(3, :) = [-0.8_dp, 0.0_dp, 0.6_dp]
        center = mapping%origin+1.5_dp*(mapping%x+mapping%y)
        call lookups(1)%binding%bind(1, mapping, [2, 2], center = center, basis = basis, screen = [3, 3]*1.0_dp, &
            scale = 2.0_dp)
        call buffer%initialize(6, 6, sample_count = 1)
        call buffer%draw_grid(refined(:, [1, 2, 4, 5]), 2, colors = colors(:, :4), texture = lookups(1)%binding, &
            images = image)
        call buffer%draw_grid(refined(:, [6, 3, 5, 2]), 2, colors = colors(:, :4), texture = lookups(1)%binding, &
            images = image)
        ok = matches_reference()
        call check_result(ut, ti, group, 'Tilted textures agree across a swapped reversed join', ok)

        mapping = texture_mapping_t(offset = [0.5_dp, 0.0_dp])
        call draw_tile()
        call buffer%resolve_row(2, pixels)
        ok = ibits(pixels(2), 0, 24) == white
        mapping%repeat = .false.
        call draw_tile()
        call buffer%resolve_row(2, pixels)
        call check_result(ut, ti, group, 'Shifted negative coordinates repeat or clamp at the edge', &
            ok .and. ibits(pixels(2), 0, 24) == blue)

        mapping = texture_mapping_t(angle = acos(-1.0_dp)/2)
        call draw_tile()
        call buffer%resolve_row(2, pixels)
        call check_result(ut, ti, group, 'Counterclockwise texture rotation maps red to the lower left', &
            ibits(pixels(2), 0, 24) == red)

        call buffer%initialize(6, 6, sample_count = 1)
        call buffer%shaded_quad(grid(:, [1, 2, 4, 3]), colors(:, :4), 128, texture = lookups(1)%binding, base = 1, &
            images = image)
        call buffer%resolve_row(2, pixels)
        ok = ibits(pixels(2), 24, 8) == 128 .and. ibits(pixels(2), 0, 24) == shiftl(128, 16)
        call check_result(ut, ti, group, 'Translucent textures premultiply opacity and preserve depth', &
            ok .and. buffer%depth_at(1.5_dp, 1.5_dp) < 0)

        mapping = texture_mapping_t(scale = [0.01_dp, 0.01_dp])
        call draw_tile()
        call buffer%resolve_row(2, pixels)
        call check_result(ut, ti, group, 'Subpixel tiles converge to a stable mip average in linear light', &
            all(ibits(pixels, 0, 24) == 188*65793))

    contains

        subroutine draw_tile()
            call lookups(1)%binding%bind(1, mapping, [2, 2])
            call buffer%initialize(6, 6, sample_count = 1)
            call buffer%draw_grid(grid, 2, colors = colors(:, :4), texture = lookups(1)%binding, images = image)
        end subroutine draw_tile

        logical function matches_reference() result(same)
            integer :: y
            integer(int32) :: actual(6)

            same = .true.
            do y = 1, 6
                call buffer%resolve_row(y, actual)
                same = same .and. all(actual == reference(:, y))
            end do
        end function matches_reference

    end subroutine check_texture

    subroutine check_projections(ut, ti)
        type(surface_sample) :: lookups(2)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(raster_t) :: buffer
        type(texture_t) :: image(1)
        type(texture_mapping_t) :: mapping
        integer(int32) :: reference(6, 6), pixels(6)
        integer :: mode, row, level
        real(dp), parameter :: mid(2) = [0.5_dp, 0.5_dp], light(3) = [255, 255, 255]
        real(dp), parameter :: red(3) = [255, 0, 0], green(3) = [0, 255, 0], blue(3) = [0, 0, 255]
        real(dp) :: grid(3, 4), refined(3, 6), basis(3, 3), colors(3, 6)
        logical :: ok

        image(1)%pixels = reshape([16711680, 65280, 255, 16777215], [2, 2])
        call image(1)%prepare()
        mapping%projection = projection_uvw+1
        ok = .not. mapping%is_valid() .and. default_mapping%projection_code('custom') == -1 .and. &
            default_mapping%projection_name(-1) == ''
        do mode = projection_uv, projection_uvw
            ok = ok .and. default_mapping%projection_code(default_mapping%projection_name(mode)) == mode
            ok = ok .and. all(default_mapping%projection_lengths(mode) .eqv. [mode == projection_planar .or. &
                mode == projection_box .or. &
                mode == projection_triplanar, mode /= projection_uv .and. mode /= projection_spherical .and. &
                    mode /= projection_uvw])
        end do
        call check_result(ut, ti, group, 'Projection names round trip with units for physical axes only', ok)

        ! A narrow quad straddles the +X seam. Its angular width is much less than one texel.
        grid(1, :) = [1, 3, 3, 1]
        grid(2, :) = [-1, -1, 1, 1]*0.01_dp
        grid(3, :) = 0
        ok = .true.
        do mode = projection_cylindrical, projection_spherical
            mapping = texture_mapping_t(projection = mode, repeat = .false.)
            if (mode == projection_spherical) mapping%offset(2) = 0.5_dp
            call project()
            ok = ok .and. level == 0 .and. all(sample([0.5_dp, 0.25_dp]) == light) .and. &
                all(sample([0.5_dp, 0.75_dp]) == blue)
            mapping%repeat = .true.
            mapping%offset(2) = mapping%offset(2)-0.25_dp
            call project()
            ok = ok .and. level == 0 .and. all(sample(mid) == [188, 188, 255])
            mapping%scale(1) = 0.01_dp
            call project()
            ok = ok .and. level == 1
        end do
        call check_result(ut, ti, group, 'Longitude wraps at +X and filters the short arc across the seam', ok)

        mapping = texture_mapping_t(projection = projection_spherical, repeat = .false.)
        grid(1, :) = [-8, 8, 8, -8]
        grid(2, :) = [-8, -8, 8, 8]
        grid(3, :) = 4
        call project()
        ok = level == 0 .and. all(sample(mid) == red) .and. all(sample([0.5_dp, 0.25_dp]) == green) .and. &
            all(sample([0.5_dp, 0.75_dp]) == red)
        grid(3, :) = -4
        call project()
        ok = ok .and. all(sample(mid) == blue)
        grid(3, :) = 0
        call project()
        call check_result(ut, ti, group, 'Spherical coordinates are defined at the poles and origin', &
            ok .and. all(sample(mid) == [188, 0, 188]))

        ! The midpoint is at local (0,1,1). A quarter turn and a quarter height
        ! tile rotate to (0.25,-0.25), then translate to the blue texel center.
        mapping = texture_mapping_t(projection = projection_cylindrical, angle = acos(-1.0_dp)/2)
        mapping%origin = [7, 8, 9]
        mapping%x = [0.6_dp, 0.0_dp, 0.8_dp]
        mapping%scale = [1, 4]
        mapping%offset(2) = -0.5_dp
        basis(1, :) = mapping%y
        basis(2, :) = [-0.8_dp, 0.0_dp, 0.6_dp]
        basis(3, :) = mapping%x
        grid(1, :) = [0, 8, 8, 0]
        grid(2, :) = [0, 0, 8, 8]
        call lookups(1)%binding%bind(1, mapping, [2, 2], center = mapping%origin, basis = basis, screen = 0*mid, &
            scale = 4.0_dp)
        call lookups(1)%binding%map_quad(image, grid, 1, 1, lookups(1)%pattern, level)
        call check_result(ut, ti, group, 'Tilted cylinders rotate angles and heights in tile space', &
            level == 0 .and. all(sample(mid) == blue))

        ! Local midpoint (3,1,3) gives red on YZ, green on XZ and white on XY.
        mapping = texture_mapping_t(projection = projection_box)
        mapping%scale = 4
        grid(1, :) = [1, 5, 5, 1]
        grid(2, :) = [-1, -1, 3, 3]
        grid(3, :) = [0, 6, 6, 0]
        call project()
        ok = level == 0 .and. all(sample(mid) == red)
        call lookups(1)%binding%map_quad(image, grid(:, [3, 2, 1, 4]), 1, 1, lookups(1)%pattern, level)
        ok = ok .and. all(sample(mid) == red)
        grid(3, :) = [0, 0, 6, 6]
        call project()
        ok = ok .and. all(sample(mid) == green)
        grid(3, :) = 3
        call project()
        call check_result(ut, ti, group, 'Box mapping uses the dominant normal across reversed quads', &
            ok .and. all(sample(mid) == light))

        ! At the center all three squared normal components agree. At (1/4,1/4)
        ! the warped quad is horizontal, with local XY=(2,0).
        mapping%projection = projection_triplanar
        mapping%repeat = .false.
        grid(3, :) = [3, -1, 11, -1]
        call project()
        ok = level == 0 .and. all(sample(mid) == [213, 213, 156]) .and. all(sample(mid/2) == [188, 188, 255])
        ! The same face in units small enough to overflow an unscaled cross product.
        basis = 0
        basis(1, 1) = 1
        basis(2, 2) = 1
        basis(3, 3) = 1
        mapping%scale = 4.0e200_dp
        grid(3, :) = grid(3, :)*1.0e200_dp
        call lookups(1)%binding%bind(1, mapping, [2, 2], center = mapping%origin, basis = basis, screen = 0*mid, &
            scale = 1.0e-200_dp)
        call lookups(1)%binding%map_quad(image, grid, 1, 1, lookups(1)%pattern, level)
        ok = ok .and. level == 0 .and. all(sample(mid) == [213, 213, 156])
        call check_result(ut, ti, group, 'Triplanar filtering blends in linear light at the bilinear hit', ok)

        refined(1, :) = [0, 4, 6, 0, 4, 6]
        refined(2, :) = [0, 0, 0, 6, 6, 6]
        refined(3, :) = 0.5_dp*(refined(1, :)+refined(2, :))
        colors = 255
        ok = .true.
        do mode = projection_cylindrical, projection_triplanar
            mapping = texture_mapping_t(projection = mode)
            mapping%origin = [3, 3, 3]
            where (default_mapping%projection_lengths(mode)) mapping%scale = 4
            call lookups(1)%binding%bind(1, mapping, [2, 2])
            call buffer%initialize(6, 6, sample_count = 1)
            call buffer%draw_grid(refined(:, [1, 3, 4, 6]), 2, colors = colors(:, :4), texture = lookups(1)%binding, &
                images = image)
            do row = 1, 6
                call buffer%resolve_row(row, reference(:, row))
            end do
            call lookups(1)%binding%bind(1, mapping, [3, 2], [4, 2])
            call buffer%initialize(6, 6, sample_count = 1)
            call buffer%draw_grid(refined, 3, colors = colors, texture = lookups(1)%binding, images = image)
            do row = 1, 6
                call buffer%resolve_row(row, pixels)
                ok = ok .and. all(pixels == reference(:, row))
            end do
        end do
        call check_result(ut, ti, group, 'Frame projections agree across decimated axis-crossing quads', ok)
    contains
        subroutine project()
            call lookups(1)%binding%bind(1, mapping, [2, 2])
            call lookups(1)%binding%map_quad(image, grid, 1, 1, lookups(1)%pattern, level)
        end subroutine project

        pure function sample(uv) result(color)
            real(dp), intent(in) :: uv(2)
            real(dp) :: color(3)

            color = lookups(1)%pattern%color(image(1)%pixels, uv, light)
        end function sample
    end subroutine check_projections

    subroutine check_patch_attachment(ut, ti)
        type(surface_sample) :: lookups(2)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(frame_t) :: fixed, placed, dragged
        type(texture_mapping_t) :: mapping
        type(texture_t) :: image(1)
        real(dp) :: net(3, 8), moved(3, 8), rotation(3, 3), grid(3, 4), color(3), other(3)
        real(dp), parameter :: shift(3) = [13, -7, 11], light(3) = [255, 255, 255]
        integer :: level, mode
        logical :: ok, valid

        net(:, :4) = reshape([0, 0, 0, 4, 0, 0, 0, 4, 0, 4, 4, 0], [3, 4])
        net(:, 5:) = net(:, :4)+spread([0, 0, 3], 2, 4)
        rotation = reshape([0, 3, 4, -5, 0, 0, 0, -4, 3], [3, 3])/5.0_dp
        moved = matmul(rotation, net)+spread(shift, 2, 8)
        call default_mapping%patch_frame(net, [2, 2, 2], fixed, ok)
        call default_mapping%patch_frame(moved, [2, 2, 2], placed, valid)
        call check_result(ut, ti, group, 'Patch placement follows a translated and tilted volume', &
            ok .and. valid .and. maxval(abs(placed%axes-rotation)) < 1.0e-12_dp .and. all(placed%origin == shift))
        call default_mapping%patch_frame(net(:, :4), [2, 2, 1], dragged, ok, rotation)
        call check_result(ut, ti, group, 'Live and committed texture axes agree', &
            ok .and. maxval(abs(placed%axes-dragged%axes)) < 1.0e-12_dp)

        image(1)%pixels = reshape([16711680, 65280, 255, 16777215], [2, 2])
        call image(1)%prepare()
        mapping = texture_mapping_t(patch_local = .true.)
        call lookups(1)%binding%bind(1, mapping, [2, 2])
        ok = mapping%projection == projection_uv .and. .not. mapping%is_valid() .and. lookups(1)%binding%image == 0
        mapping%projection = projection_uvw
        mapping%repeat = .false.
        ok = ok .and. .not. mapping%is_valid()
        mapping%projection = projection_planar
        call lookups(1)%binding%bind(1, mapping, [2, 2])
        mapping%origin = shift
        call check_result(ut, ti, group, 'Patch attachment requires one frame and a spatial projection', &
            ok .and. lookups(1)%binding%image == 0 .and. .not. mapping%is_valid())
        mapping%origin = 0
        mapping%scale = 6
        ok = .true.
        do mode = projection_planar, projection_triplanar
            mapping%projection = mode
            grid = net(:, [5, 6, 8, 7])
            call lookups(1)%binding%bind(1, mapping, [2, 2], attachment = fixed)
            call lookups(1)%binding%map_quad(image, grid, 1, 1, lookups(1)%pattern, level)
            color = lookups(1)%pattern%color(image(1)%pixels, [0.25_dp, 0.65_dp], light)
            grid = moved(:, [5, 6, 8, 7])
            call lookups(1)%binding%bind(1, mapping, [2, 2], attachment = placed)
            call lookups(1)%binding%map_quad(image, grid, 1, 1, lookups(1)%pattern, level)
            other = lookups(1)%pattern%color(image(1)%pixels, [0.25_dp, 0.65_dp], light)
            ok = ok .and. lookups(1)%binding%image == 1 .and. maxval(abs(other-color)) < 1.0e-9_dp
        end do
        call check_result(ut, ti, group, 'Spatial projections preserve color under rigid motion', ok)
        net(:, 2) = net(:, 1)
        call default_mapping%patch_frame(net, [2, 2, 2], placed, ok)
        call default_mapping%patch_frame(net(:, :4), [2, 2, 1], fixed, valid)
        call check_result(ut, ti, group, 'Collapsed corners use the next independent directions', &
            ok .and. valid .and. placed%is_valid() .and. fixed%is_valid())
        net = 0
        call default_mapping%patch_frame(net, [2, 2, 2], placed, ok)
        call default_mapping%patch_frame(net, [2, 3, 2], fixed, valid)
        call check_result(ut, ti, group, 'Degenerate or incomplete nets cannot supply a patch frame', &
            .not. (ok .or. valid))
    end subroutine check_patch_attachment

    subroutine check_shared_placement(ut, ti)
        type(surface_sample) :: lookups(2)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(texture_t) :: image(1)
        type(frame_t) :: anchor
        type(texture_mapping_t) :: mapping
        real(dp) :: net(3, 6), values(3, 5), reference(3, 5), t, other(3)
        real(dp), parameter :: light(3) = [255, 255, 255]
        integer :: i, pass, level
        logical :: ok, valid
        character(:), allocatable :: error

        allocate(image(1)%pixels(16, 16))
        call image(1)%sample_field('(u+v)/2', image(1)%pixels, error)
        if (len(error) > 0) error stop error
        call image(1)%prepare()
        mapping = texture_mapping_t(projection = projection_planar, scale = [8.0_dp, 5.0_dp], patch_local = .true.)
        net = reshape([0, 0, 0, 4, 0, 0, 0, 4, 0, 4, 4, 0, 8, 4, 0, 8, 0, 0], [3, 6])
        ok = .true.
        do pass = 1, 2
            if (pass == 2) then
                net = matmul(reshape([0, 3, 4, -5, 0, 0, 0, -4, 3], [3, 3])/5.0_dp, net)+spread([13, -7, 11], 2, 6)
                ! Move only the far edge. The common edge and the shared anchor stay fixed.
                net(3, 5:6) = net(3, 5:6)+2
            end if
            call default_mapping%patch_frame(net(:, :4), [2, 2, 1], anchor, valid)
            call lookups(1)%binding%bind(1, mapping, [2, 2], attachment = anchor)
            ok = ok .and. valid .and. lookups(1)%binding%image == 1
            call lookups(1)%binding%map_quad(image, net(:, [1, 2, 4, 3]), 1, 1, lookups(1)%pattern, level)
            call lookups(1)%binding%map_quad(image, net(:, [4, 2, 6, 5]), 1, 1, lookups(2)%pattern, level)
            do i = 1, 5
                t = (i-1)/4.0_dp
                values(:, i) = lookups(1)%pattern%color(image(1)%pixels, [1.0_dp, t], light)
                other = lookups(2)%pattern%color(image(1)%pixels, [1-t, 0.0_dp], light)
                ok = ok .and. all(values(:, i) == other)
            end do
            if (pass == 1) reference = values
        end do
        call check_result(ut, ti, group, 'Projected field agrees on swapped and reversed patch edges', &
            ok .and. values(1, 1) < values(1, 5))
        call check_result(ut, ti, group, 'Shared tile survives rigid motion and remote deformation', &
            all(reference == values))
    end subroutine check_shared_placement

    subroutine check_volume_projection(ut, ti)
        type(surface_sample) :: lookups(2)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(texture_t) :: image(1)
        type(texture_mapping_t) :: mapping
        real(dp), parameter :: white(3) = [255, 255, 255], lo(2) = [0, 0], hi(2) = [1, 1]
        real(dp) :: grid(3, 4)
        integer :: side, col, row, level
        logical :: ok

        mapping = texture_mapping_t(projection = projection_uvw)
        ok = .not. mapping%is_valid() .and. default_mapping%valid_uvw_extent([12, 2]) .and. &
            default_mapping%valid_uvw_extent([6144, 1024]) .and. &
            .not. default_mapping%valid_uvw_extent([6, 1]) .and. .not. default_mapping%valid_uvw_extent([18, 3]) .and. &
                .not. default_mapping%valid_uvw_extent([25, 4])
        mapping%repeat = .false.
        mapping%offset(1) = 1
        ok = ok .and. .not. mapping%is_valid()
        mapping%offset = 0
        call lookups(1)%binding%bind(1, mapping, [2, 2], face = 7)
        ok = ok .and. lookups(1)%binding%image == 0
        grid(1, :) = [0, 6, 6, 0]
        grid(2, :) = [0, 0, 6, 6]
        grid(3, :) = 0
        call lookups(1)%binding%bind(1, mapping, [2, 2])
        allocate(image(1)%pixels(4, 4), source = 0_int32)
        call image(1)%prepare()
        call lookups(1)%binding%map_quad(image, grid, 1, 1, lookups(1)%pattern, level)
        call check_result(ut, ti, group, 'UVW checks unshifted clamped six-face tiles and face indices', &
            ok .and. level == -1)

        ! Red identifies the face. Green and blue encode its two varying coordinates.
        deallocate(image(1)%pixels)
        allocate(image(1)%pixels(24, 4))
        do side = 1, 6
            do row = 1, 4
                do col = 1, 4
                    image(1)%pixels((side-1)*4+col, row) = shiftl(side*40, 16)+shiftl((col-1)*85, 8)+(4-row)*85
                end do
            end do
        end do
        call image(1)%prepare()
        call lookups(1)%binding%map_quad(image, grid, 1, 1, lookups(1)%pattern, level)
        ok = level == 0 .and. all(lookups(1)%pattern%color(image(1)%pixels, lo, white) == [200, 0, 0])
        do side = 1, 6
            call lookups(1)%binding%bind(1, mapping, [2, 2], face = side)
            call lookups(1)%binding%map_quad(image, grid, 1, 1, lookups(1)%pattern, level)
            ok = ok .and. level == 0 .and. all(lookups(1)%pattern%color(image(1)%pixels, lo, white) == [40*side, 0, &
                0]) .and. &
                all(lookups(1)%pattern%color(image(1)%pixels, hi, white) == [40*side, 255, 255])
        end do
        call check_result(ut, ti, group, 'UVW reaches both ends and uses W minimum on surfaces', ok)

        call lookups(1)%binding%bind(1, mapping, [3, 2], [4, 2], face = 4)
        call lookups(1)%binding%map_quad(image, grid, 2, 1, lookups(1)%pattern, level)
        ok = level == 0 .and. all(lookups(1)%pattern%color(image(1)%pixels, [0.0_dp, 1.0_dp], white) == [160, 170, 255])
        call check_result(ut, ti, group, 'Decimation preserves volume column and face orientation', ok)

        ok = .true.
        do side = 1, 6
            call lookups(1)%binding%bind(1, mapping, [2, 2], face = side)
            call lookups(1)%binding%map_quad(image, grid, 1, 4, lookups(1)%pattern, level)
            ok = ok .and. level == 1 .and. nint(texture_color_red(1, lo)) == side*40 .and. nint(texture_color_red(1, hi)) == &
                side*40
            call lookups(1)%binding%map_quad(image, grid, 1, 64, lookups(1)%pattern, level)
            ok = ok .and. level == 2 .and. nint(texture_color_red(2, lo)) == side*40 .and. nint(texture_color_red(2, hi)) == &
                side*40
        end do
        call check_result(ut, ti, group, 'Filtered UVW levels isolate faces down to one texel', ok)
    contains
        pure real(dp) function texture_color_red(mip, uv)
            integer, intent(in) :: mip
            real(dp), intent(in) :: uv(2)
            real(dp) :: rgb(3)

            rgb = lookups(1)%pattern%color(image(1)%mips(mip)%pixels, uv, white)
            texture_color_red = rgb(1)
        end function texture_color_red
    end subroutine check_volume_projection

end module test_render_texture

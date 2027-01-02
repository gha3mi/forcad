module test_render_progressive
    use, intrinsic :: iso_fortran_env, only: dp => real64, real32, int32, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use forcad_core, only: diagnostic, volume, mesh, rk
    use forcad_render, only: image_t => image, render_settings, scene_t => scene, render_quad_t => render_quad, &
        render_statistics_t => render_statistics, light_t => light, light_rectangle, texture_t => texture, &
        environment_t => environment, default_camera, render_context, camera_t => camera, renderer, &
        material, ray_hit_t => ray_hit, texture_transfer, default_mapping, texture_mapping_t => texture_mapping
    use forunittest, only: unit_tests
    use test_render_fixtures, only: check_result, make_square_scene, finish_image

    implicit none(type, external)
    private
    public :: run_progressive_tests

    integer, parameter, public :: progressive_checks = 56
    character(*), parameter :: group = 'render_progressive'
    integer(int64), parameter :: budget = 4000000_int64

contains

    subroutine run_progressive_tests(ut, ti, output_dir)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir

        call check_render_job(ut, ti, output_dir)
        call check_connected_hexes(ut,ti)
        call check_invalid_inputs(ut, ti, output_dir)
        call check_adaptive_sampling(ut, ti)
        call check_texture_transfer(ut, ti)
        call check_indirect_transport(ut, ti)
    end subroutine run_progressive_tests

    subroutine check_connected_hexes(ut,ti)
        use forcad_core, only: connection
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(volume) :: box
        type(mesh) :: parts(2),grid
        type(scene_t) :: model
        type(connection) :: seam(1)
        type(ray_hit_t) :: hit
        type(diagnostic) :: issue
        logical :: ok

        call box%box([1.0_rk,1.0_rk,1.0_rk],[2,2,2])
        call parts(1)%generate(box,[2,2,2],ok)
        parts(2)=parts(1)
        parts(2)%points(:,1)=parts(2)%points(:,1)+1
        call model%build(parts,[material(),material()],ok,issue)
        call check_result(ut,ti,group,'Independent hexes retain both faces at their interface',ok.and.model%count()==12)
        call seam(1)%define(1,2,2,1)
        call grid%join(parts,seam,ok,issue)
        if(ok)call model%build(grid,material(),ok,issue)
        call check_result(ut,ti,group,'Shared hexes emit ten exterior quads from twelve nodes', &
            ok.and.model%count()==10.and.size(grid%points,1)==12)
        call model%pick([0.25_dp,0.5_dp,0.5_dp],[1.0_dp,0.0_dp,0.0_dp],3.0_dp,1.0e-10_dp,hit)
        call check_result(ut,ti,group,'An inside ray crosses the join and hits the second owner', &
            hit%cell==2.and.hit%face==2)
        grid%cells=grid%cells([1,2,2],:)
        call model%build(grid,material(),ok,issue)
        call check_result(ut,ti,group,'A third incident cell cannot replace a live exterior', &
            .not.ok.and.issue%has_error().and.model%count()==10)
        grid%cells=grid%cells(:2,:)
        grid%cells(1,1)=grid%cells(1,2)
        call model%build(grid,material(),ok,issue)
        call check_result(ut,ti,group,'A collapsed face cannot replace a live exterior', &
            .not.ok.and.issue%has_error().and.model%count()==10)
    end subroutine check_connected_hexes

    subroutine check_render_job(ut, ti, output_dir)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        type(diagnostic) :: issue
        logical :: ok
        type(volume) :: solid
        type(mesh) :: grid, parts(2)
        type(renderer) :: engine
        type(scene_t), target :: model, other
        type(camera_t) :: lens
        type(ray_hit_t) :: hit
        type(image_t) :: output
        real(real32), allocatable :: decoded(:, :, :)
        character(:), allocatable :: error
        character(4), parameter :: eight = repeat(char(0), 3)//char(8)
        character(26) :: header
        integer :: unit, status

        call solid%box([2, 3, 4]*1.0_rk, [2, 2, 2])
        call grid%generate(solid, [3, 4, 5], ok)
        call model%build(grid, material(), ok, issue)
        call check_result(ut, ti, group, 'Renderer indexes only exterior hex faces', &
            ok .and. model%count() == 52)
        call model%pick([0.25_dp, 0.25_dp, 5.0_dp], [0.0_dp, 0.0_dp, -1.0_dp], 9.0_dp, 1.0e-10_dp, hit)
        call check_result(ut, ti, group, 'Exact exterior hit carries source ID', &
            hit%kind == 3 .and. hit%face == 6 .and. hit%cell == 19)
        call engine%render(model, lens, output, render_settings(samples = 1, bounces = 0), 8, 8, budget, 1, ok, issue)
        call check_result(ut, ti, group, 'Headless render completes', &
            ok .and. output%finished .and. output%samples_taken == 64)
        call engine%begin(model, lens, render_settings(samples = 1, bounces = 0), 8, 8, budget, ok, issue)
        call other%build(grid, material(), ok, issue)
        call check_result(ut, ti, group, 'Independent scene with same revision', &
            ok .and. other%revision() == model%revision())
        call engine%advance(other, 16, 1, 0.0_dp, ok, issue)
        call check_result(ut, ti, group, 'Unrelated scene rejected before sampling', &
            .not. ok .and. engine%progress() == 0.0_dp)
        call engine%advance(model, 16, 1, 0.0_dp, ok, issue)
        call check_result(ut, ti, group, 'One packet completes one quarter of the image', &
            ok .and. engine%progress() == 0.25_dp .and. .not. engine%is_finished())
        call engine%cancel()
        call engine%advance(model, 48, 1, 0.0_dp, ok, issue)
        call check_result(ut, ti, group, 'Cancellation holds packet progress', &
            .not. ok .and. engine%progress() == 0.25_dp)
        call engine%begin(model, lens, render_settings(samples = 1, bounces = 0), 8, 8, budget, ok, issue)
        call model%build(grid, material(), ok, issue)
        call engine%advance(model, 64, 1, 0.0_dp, ok, issue)
        call check_result(ut, ti, group, 'Scene rebuild invalidates a job', &
            .not. ok .and. engine%progress() == 0.0_dp)
        call output%save(output_dir//'native.hdr', ok, issue)
        ok = ok .and. issue%ok
        if (ok) then
            call output%read_hdr(output_dir//'native.hdr', decoded, error)
            ok = len(error) == 0 .and. allocated(decoded)
            if (ok) ok = all(shape(decoded) == shape(output%rgb))
            ! RGBE stores an eight-bit mantissa with a shared exponent.
            if (ok) ok = maxval(abs(decoded-output%rgb)) <= maxval(output%rgb)/128
        end if
        call check_result(ut, ti, group, 'HDR preserves scene-linear data within RGBE precision', ok)
        call output%save(output_dir//'native.png', ok, issue)
        ok = ok .and. issue%ok
        if (ok) then
            open(newunit = unit, file = output_dir//'native.png', status = 'old', access = 'stream', form = 'unformatted', &
                action = 'read', iostat = status)
            if (status == 0) then
                read(unit, iostat = status) header
                close(unit)
            end if
            ok = status == 0
            if (ok) ok = header(:8) == char(137)//'PNG'//char(13)//char(10)//char(26)//char(10) .and. &
                header(13:16) == 'IHDR' .and. header(17:24) == repeat(eight, 2) .and. &
                header(25:26) == char(8)//char(2)
        end if
        call check_result(ut, ti, group, 'PNG has the expected signature and 8 by 8 RGB header', &
            ok .and. .not. allocated(output%alpha))
        call output%save(output_dir//'native.png', ok, issue)
        call check_result(ut, ti, group, 'PNG preserves existing output', &
            .not. ok .and. issue%has_error())
        ! Put the box halfway across boundary pixels so that coverage is fractional.
        lens%screen = [2.5_dp, 5.5_dp]
        call engine%render(model, lens, output, render_settings(samples = 16, stratified = .true., bounces = 0, &
            transparent_background = .true.), 8, 8, budget, 2, ok, issue)
        ok = ok .and. allocated(output%alpha) .and. output%settings%bytes_per_pixel() == 20
        if (ok) ok = output%alpha(1, 1) == 0 .and. all(output%rgb(:, 1, 1) == 0) .and. output%alpha(4, 4) == 1
        call check_result(ut, ti, group, 'Transparent film preserves solid and empty pixels', ok)
        if (ok) ok = output%alpha(3, 4) > 0 .and. output%alpha(3, 4) < 1
        call check_result(ut, ti, group, 'Subpixel coverage survives renderer handoff', ok)
        call output%save(output_dir//'native-rgba.png', ok, issue)
        if (ok) then
            open(newunit = unit, file = output_dir//'native-rgba.png', status = 'old', access = 'stream', &
                form = 'unformatted', action = 'read', iostat = status)
            if (status == 0) then
                read(unit, iostat = status) header
                close(unit)
            end if
            ok = status == 0 .and. header(25:26) == char(8)//char(6)
        end if
        call check_result(ut, ti, group, 'Transparent PNG has an 8-bit RGBA header', ok)
        if (allocated(output%alpha)) output%alpha(1, 1) = -1
        call output%save(output_dir//'invalid-alpha.png', ok, issue)
        call check_result(ut, ti, group, 'Invalid alpha rejected before publishing the PNG', &
            .not. ok .and. issue%has_error())
        parts(1) = grid
        parts(2) = grid
        parts(2)%points(:, 3) = parts(2)%points(:, 3)+5
        call model%build(parts, [material(), material(metallic = 0.8_dp)], ok, issue)
        call model%pick([0.25_dp, 0.25_dp, 10.0_dp], [0.0_dp, 0.0_dp, -1.0_dp], 11.0_dp, 1.0e-10_dp, hit)
        call check_result(ut, ti, group, 'Multi-part picking identifies the first visible part', &
            ok .and. hit%object == 2 .and. hit%cell == 19)
        call model%build(grid, material(opacity = 2.0_dp), ok, issue)
        call check_result(ut, ti, group, 'Invalid finish preserves multiple parts', &
            .not. ok .and. model%count() == 104)
        call model%build(grid, material(), ok, issue)
        grid%cells(1, 1) = 0
        call model%build(grid, material(), ok, issue)
        call check_result(ut, ti, group, 'Invalid mesh retains prior scene', &
            .not. ok .and. issue%has_error() .and. model%count() == 52)
    end subroutine check_render_job

    subroutine check_invalid_inputs(ut, ti, output_dir)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        type(image_t) :: image
        type(render_context) :: light
        type(render_settings) :: settings
        type(texture_t) :: texture
        type(diagnostic) :: issue
        type(scene_t) :: sources_owner, sky_owner
        real(real32), allocatable :: pixels(:, :, :)
        character(:), allocatable :: error
        logical :: ok
        integer :: status

        call image%advance(light, packet = 3, threads = 1, elapsed = 0.0_dp, diagnostic = issue)
        call check_result(ut, ti, group, 'Uninitialized packet is diagnosed', &
            issue%get_code() == 2473 .and. issue%has_error())
        settings = render_settings(samples = 1, bounces = 0)
        call image%initialize(settings, 64, 32, budget, ok, issue)
        call image%advance(light, packet = 3, threads = 1, elapsed = 0.0_dp, diagnostic = issue)
        call check_result(ut, ti, group, 'Missing index leaves sampling state intact', &
            issue%get_code() == 2474 .and. image%samples_taken == 0)
        call texture%prepare(status, issue)
        call check_result(ut, ti, group, 'Absent texture has one recoverable error', &
            status /= 0 .and. issue%get_code() == 2440)
        call sources_owner%lights%prepare([light_t(kind = light_rectangle, width = 0)], light%camera, 1.0_dp, ok, issue)
        call check_result(ut, ti, group, 'Invalid source has a structured diagnostic', &
            .not. ok .and. issue%get_code() == 2421)
        call sources_owner%lights%prepare([light_t()], light%camera, 1.0_dp, ok, issue)
        call check_result(ut, ti, group, 'Valid source clears caller diagnostic', &
            ok .and. issue%ok)
        allocate(pixels(3, 8, 2), source = 0.25_real32)
        call sky_owner%set_environment(environment_t(enabled = .true.), ok, pixels, max_work_bytes = 0_int64, &
            diagnostic = issue)
        call check_result(ut, ti, group, 'Rejected panorama budget', &
            .not. ok .and. issue%get_code() == 2432)
        pixels(1, 1, 1) = ieee_value(0.0_real32, ieee_quiet_nan)
        call image%write_hdr(output_dir//'invalid.hdr', pixels, ok, issue)
        call check_result(ut, ti, group, 'Nonfinite radiance is rejected', &
            .not. ok .and. issue%get_code() == 2461)
        call image%read_hdr(output_dir//'invalid.hdr', pixels, error, diagnostic = issue)
        call check_result(ut, ti, group, 'Missing file preserves the I/O message', &
            len(error) > 0 .and. issue%get_code() == 2462)
    end subroutine check_invalid_inputs

    subroutine check_adaptive_sampling(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(scene_t), target :: tree, scene, sky_owner
        type(render_context) :: light
        type(render_settings) :: settings
        type(image_t) :: image, paused
        type(render_statistics_t) :: stats
        type(diagnostic) :: issue
        real(dp) :: distance, uv(2), rms
        integer :: i, j, bins(4, 4), target_sum
        logical :: ok

        call sky_owner%set_environment(environment_t(enabled = .true., background = .true., zenith = [0.6_dp, 0.2_dp, &
            0.1_dp]), ok, diagnostic = issue)
        light%environment => sky_owner%sky
        call make_square_scene(tree)
        settings = render_settings(samples = 1, bounces = 0)
        call scene%prepare_materials([2], [1], ok)
        light%bounces = 0
        light%visibility => tree
        light%scene => scene
        light%camera%screen = [32.25_dp, 16.75_dp]
        light%camera%scale = 7
        call default_camera%pose([3.0_dp, -5.0_dp, 7.0_dp], [0.0_dp, 0.0_dp, 0.0_dp], [0.0_dp, 1.0_dp, 0.0_dp], &
            light%camera%basis, distance, ok)
        if (.not. ok .or. distance < 1) error stop 'Invalid tilted camera fixture'
        call compare_full_rays('Tilted orthographic root clipping keeps sky and boundaries')
        call image%measure(settings, light, 64, 32, stats, ok)
        call check_result(ut, ti, group, 'Clipping avoids guaranteed primary misses only', &
            ok .and. stats%primary == 2048 .and. &
            stats%rays%nearest < 1024 .and. stats%rays%hits > 0)
        light%camera%screen = [1.0_dp, 31.0_dp]
        call compare_full_rays('Partially visible root on a viewport edge')
        light%camera%screen = [32.25_dp, 16.75_dp]
        light%camera%distance = 6
        light%camera%near = 0.01_dp
        call compare_full_rays('Perspective retains full primary traversal')
        call image%measure(settings, light, 64, 32, stats, ok)
        call check_result(ut, ti, group, 'Perspective replay counts all camera rays', &
            ok .and. stats%rays%nearest == 2048)
        settings = render_settings(samples = 16, pilot = 4, tolerance = 0.03_dp, stratified = .true., guides = .true.)
        call image%initialize(settings, 64, 32, budget, ok)
        call image%advance(light, packet = 11, threads = 1, elapsed = 0.0_dp)
        call check_result(ut, ti, group, 'Pilot suppresses publication and unresolved targets', &
            image%is_estimating() .and. image%ready_rows() == 0 .and. &
            image%sample_target(1, 1) == 0 .and. image%uncertainty(1, 1) == 0)
        call image%handoff(paused)
        call paused%handoff(image)
        call finish_image(image, light, 241, 2)
        target_sum = 0
        rms = 0
        do j = 1, 32
            do i = 1, 64
                target_sum = target_sum+image%sample_target(i, j)
                rms = rms+image%uncertainty(i, j)**2
            end do
        end do
        call check_result(ut, ti, group, 'Adaptive RMS uses retained counts after a mid-pilot handoff', &
            image%finished .and. rms > 0 .and. &
            abs(image%error-sqrt(rms/2048)) < 1.0e-12_dp .and. image%samples_taken == 8192+target_sum)
        ! Hold the final pilot pixel back to supply two equal-peak colors
        ! on either side of a tile boundary. The first tile is uniform.
        call image%initialize(settings, 16, 4, budget, ok)
        do i = 1, settings%pilot-1
            call image%advance(light, packet = 64, threads = 1, elapsed = 0.0_dp)
        end do
        call image%advance(light, packet = 63, threads = 1, elapsed = 0.0_dp)
        image%rgb(:, :12, :) = 0
        image%rgb(1, :8, :) = 100
        image%rgb(2, 9:12, :) = 100
        call image%advance(light, packet = 1, threads = 1, elapsed = 0.0_dp)
        do j = 1, 4
            if (any(image%sample_target([(i, i = 1, 4)], j) /= settings%pilot)) ok = .false.
            if (any(image%sample_target([(i, i = 5, 12)], j) /= settings%samples)) ok = .false.
        end do
        call check_result(ut, ti, group, 'A color transition between tiles keeps both sides at full budget', ok)
        bins = 0
        settings = render_settings(samples = 16, seed = 47, stratified = .true.)
        do i = 0, 15
            call settings%sample_pair(i+1, uv)
            bins(1+int(4*uv(1)), 1+int(4*uv(2))) = bins(1+int(4*uv(1)), 1+int(4*uv(2)))+1
        end do
        call check_result(ut, ti, group, 'Square budgets visit each joint stratum once', &
            all(bins == 1))
    contains
        subroutine compare_full_rays(label)
            character(*), intent(in) :: label
            integer :: x, y
            logical :: same, unsupported
            real(dp) :: front, ray(3), origin(3), value(3)
            call image%initialize(settings, 64, 32, budget, ok)
            call finish_image(image, light, 233, 2)
            same = ok .and. image%finished
            front = tree%front_distance(light%camera%center, light%camera%basis(3, :))
            unsupported = .false.
            do y = 1, 32
                do x = 1, 64
                    call light%camera%output_ray([x-0.5_dp, y-0.5_dp], front, [0.0_dp, 0.0_dp], 0.0_dp, origin, ray)
                    call light%trace(origin, ray, 8, rgb = value, unsupported = unsupported, sample = 1)
                    same = same .and. all(real(value, real32) == image%rgb(:, x, y))
                end do
            end do
            call check_result(ut, ti, group, label, &
                same .and. .not. unsupported)
        end subroutine compare_full_rays
    end subroutine check_adaptive_sampling

    subroutine check_texture_transfer(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(scene_t) :: scene
        integer :: i
        logical :: ok, bound(2)
        type(texture_transfer) :: stage
        type(texture_t), allocatable :: images(:)

        call scene%prepare_materials([2, 2], [1, 2], ok)
        do i = 1, 2
            call scene%set_material(2, i, 1, [255, 255, 255]*1.0_dp, ok, binding = i)
        end do
        do i = 1, 2
            call scene%bind_texture(2, i, 1, 2, default_mapping, [2, 2], ok)
            bound(i) = ok
        end do
        call check_result(ut, ti, group, 'Both objects bind the same texture', &
            all(bound))
        allocate(images(2))
        allocate(images(1)%pixels(1, 1), images(2)%pixels(8, 9), images(2)%mips(1))
        images(2)%pixels = 7
        images(2)%pixels(:, 9) = 21
        allocate(images(2)%mips(1)%pixels(4, 5), source = 37)
        allocate(images(2)%mips(1)%data(4, 5), source = 83)
        stage%remaining = 8192
        call stage%advance(scene, images, ok, 256_int64)
        call check_result(ut, ti, group, 'Trace texture yields before its final row', &
            ok .and. stage%pending())
        do i = 1, 4
            if (.not. ok .or. .not. stage%pending()) exit
            call stage%advance(scene, images, ok, 256_int64)
        end do
        ok = ok .and. .not. stage%pending()
        if (ok) ok = .not. allocated(stage%images(1)%pixels) .and. all(stage%images(2)%pixels == images(2)%pixels) .and. &
            all(stage%images(2)%mips(1)%pixels == 37) .and. all(stage%images(2)%mips(1)%data == 83)
        call check_result(ut, ti, group, 'Shared bindings transfer one image with color and data levels', ok)
        stage = texture_transfer()
        stage%remaining = 1
        call stage%advance(scene, images, ok)
        call check_result(ut, ti, group, 'Constrained trace rejects a copy before reserving its pixels', &
            .not. ok)
    end subroutine check_texture_transfer

    subroutine check_indirect_transport(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(scene_t), target :: index
        type(render_quad_t), allocatable :: walls(:)
        type(scene_t), target :: scene
        type(material), allocatable, target :: details(:)
        type(render_context) :: light
        type(image_t) :: image
        type(render_settings) :: settings
        type(texture_t) :: images(1)
        type(camera_t) :: camera
        real(dp) :: origin(3), ray(3), rgb(3), zero, axis(3)
        real(real32) :: reference(3, 24, 16), direct(3), short(3, 4, 2), bleed(4, 2)
        integer :: status
        logical :: ok, issue

        zero = 0
        axis = [0, 0, 1]
        light%visibility => index
        light%scene => scene
        allocate(walls(2))
        walls%kind = 2
        walls%face = 1
        walls%cell = 1
        walls%object = [1, 2]
        walls(1)%xyz(1, :) = [-1, 6, 6, -1]
        walls(1)%xyz(2, :) = [-4, -4, 2, 2]
        walls(2)%xyz(1, :) = -1
        walls(2)%xyz(2, :) = [-20, 20, 20, -20]
        walls(2)%xyz(3, :) = [0, 0, 20, 20]
        call index%build(walls, ok)
        if (ok) call scene%prepare_materials([2, 2], [1, 2], ok)
        if (ok) call scene%set_material(2, 2, 1, [zero, zero, zero], ok, detail = 1, binding = 1)
        allocate(details(1))
        details(1)%channel(4) = 5
        details(1)%specular = 0
        call scene%take_details(details)
        allocate(images(1)%pixels(1, 1), source = int(z'ff0000', int32))
        call images(1)%prepare(status)
        if (ok) call scene%bind_texture(2, 2, 1, 1, texture_mapping_t(), [2, 2], ok)
        call check_result(ut, ti, group, 'Two native walls and an emissive image', &
            ok .and. status == 0)
        settings = render_settings(samples = 1, bounces = 0)
        call render(3)
        direct = image%rgb(:, 1, 1)
        issue = .false.
        call light%trace([0.5_dp, -0.5_dp, 1.0_dp], -axis, 8, images, rgb, issue)
        call check_result(ut, ti, group, 'Zero diffuse bounces preserve direct lighting', &
            .not. issue .and. maxval(abs(rgb-direct)) < 1.0e-6_dp)
        settings = render_settings(samples = 256, seed = 192)
        call render(8)
        short = image%rgb
        allocate(details(1))
        details(1)%specular = 0
        call scene%take_details(details)
        call render(8)
        call check_result(ut, ti, group, 'Only the red emitter bleeds onto the white floor', &
            short(1, 1, 1) > image%rgb(1, 1, 1)+0.1 .and. &
            all(short(2:, :, :) == image%rgb(2:, :, :)))
        bleed = short(1, :, :)-image%rgb(1, :, :)
        light%intensity = 4
        call render(8)
        bleed = bleed+image%rgb(1, :, :)
        allocate(details(1))
        details(1)%channel(4) = 5
        details(1)%specular = 0
        call scene%take_details(details)
        call render(8)
        call check_result(ut, ti, group, 'Key light intensity does not scale reflected emission', &
            maxval(abs(bleed-image%rgb(1, :, :))) < 1.0e-5)
        light%intensity = 1
        call render(3)
        call check_result(ut, ti, group, 'Changing packet boundaries preserves each sample', &
            all(short == image%rgb))
        settings%samples = 4096
        call render(8)
        call check_result(ut, ti, group, 'Indirect light approaches a longer reference', &
            maxval(abs(short-image%rgb)) < 0.09)
        settings = render_settings(bounces = 0, tolerance = 0.01_dp, scale = 2)
        call render(9)
        call check_result(ut, ti, group, 'A uniform floor converges at double resolution', &
            image%passes == 4 .and. size(image%rgb, 2) == 8)
        settings%seconds = 1
        call image%initialize(settings, 4, 2, 2048_int64, ok)
        call image%advance(light, images, 3, 1, zero)
        call image%advance(light, images, 3, 1, 2.0_dp)
        call check_result(ut, ti, group, 'A time limit stops between tiles', &
            image%finished .and. .not. image%is_complete() .and. &
            image%samples_taken == 3 .and. image%ready_rows() == 0)
        call image%initialize(settings, huge(0), huge(0), 2048_int64, ok)
        call check_result(ut, ti, group, 'An oversized restart releases the old image', &
            .not. ok .and. .not. allocated(image%rgb))
        settings%occlusion = 1
        settings%bounces = 1
        call check_result(ut, ti, group, 'Ambient occlusion and diffuse transport are separate', &
            .not. settings%is_valid())
        camera%distance = 10.0_dp
        camera%near = 0.01_dp
        call camera%output_ray([zero, zero], zero, [0.2_dp, zero], 5.0_dp, origin, ray)
        call check_result(ut, ti, group, 'Aperture rays meet at the requested focus distance', &
            norm2(origin+(5-origin(3))/ray(3)*ray-5*axis) < 1.0e-10_dp)

        ! Exercise the OpenMP route (packet >= 128) with a partial final packet.
        settings = render_settings(samples = 5, bounces = 1, seed = 192)
        light%camera%scale = 4
        light%camera%screen = [6, 5]
        call image%initialize(settings, 24, 16, 65536_int64, ok)
        if (.not. ok) error stop 'Serial reference allocation failed'
        call finish_image(image, light, 384, 1, images)
        reference = image%rgb
        call image%initialize(settings, 24, 16, 65536_int64, ok)
        if (.not. ok) error stop 'Threaded image allocation failed'
        call finish_image(image, light, 137, 2, images)
        call check_result(ut, ti, group, 'Thread scheduling and packet tails preserve every RGB sample', &
            all(image%rgb == reference) .and. image%passes == settings%samples .and. .not. image%unsupported)

    contains
        subroutine render(packet)
            integer, intent(in) :: packet
            call image%initialize(settings, 4, 2, 2048_int64, ok)
            if (.not. ok) error stop 'Progressive test image allocation failed'
            call finish_image(image, light, packet, 1, images)
        end subroutine render
    end subroutine check_indirect_transport

end module test_render_progressive

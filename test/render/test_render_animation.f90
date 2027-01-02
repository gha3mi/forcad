module test_render_animation
    use, intrinsic :: iso_fortran_env, only: dp => real64, real32, int64
    use forcad_core, only: diagnostic
    use forcad_render, only: frame_plan, renderer_t => renderer, image_t => image, render_settings, &
        camera_t => camera, render_statistics_t => render_statistics, render_quad_t => render_quad, &
        scene_t => scene, light_t => light, light_rectangle, render_context, material
    use forunittest, only: unit_tests
    use test_render_fixtures, only: check_result, make_square_scene, finish_image

    implicit none(type, external)
    private
    public :: run_animation_tests

    integer, parameter, public :: animation_checks = 21
    character(*), parameter :: group = 'render_animation'

contains

    subroutine run_animation_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        call check_frame_plan(ut, ti)
        call check_frame_status(ut, ti)
        call check_temporal_filter(ut, ti)
    end subroutine run_animation_tests

    subroutine check_frame_plan(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(frame_plan) :: motion
        type(camera_t) :: camera, view
        type(render_quad_t) :: original, moved
        type(diagnostic) :: issue
        logical :: ok

        motion = frame_plan(frames = 4, include_endpoint = .false., rotation = 2*acos(-1.0_dp))
        call motion%camera_at(camera, 3, view, ok)
        call check_result(ut, ti, group, 'A cyclic frame plan excludes the duplicate endpoint', &
            ok .and. abs(view%basis(1, 1)) < 1.0e-6_dp .and. abs(view%basis(1, 2)+1) < 1.0e-6_dp)
        motion = frame_plan(frames = 3, numerator = 30000, denominator = 1001, rotation = acos(-1.0_dp), &
            translation = [0, 0, 2])
        original%object = 19
        original%cell = 3
        original%xyz(:, 1) = [1, 0, 0]
        call motion%face_at(original, 1, moved, ok)
        call check_result(ut, ti, group, 'Rigid midpoint preserves native identity', &
            ok .and. moved%object == 19 .and. moved%cell == 3 .and. &
            maxval(abs(moved%xyz(:, 1)-[0, 1, 1])) < 1.0e-6_dp)
        call motion%camera_at(camera, 2, view, ok)
        call check_result(ut, ti, group, 'Absolute camera endpoint and rational time', &
            ok .and. all(view%center == [0, 0, 2]) .and. &
            abs(view%basis(1, 1)+1) < 1.0e-6_dp .and. motion%seconds(2) == 2002.0_dp/30000)
        call motion%camera_at(camera, 0, view, ok)
        call check_result(ut, ti, group, 'Identity at frame zero', &
            ok .and. all(camera%basis == view%basis) .and. motion%seconds(3) < 0)
        call check_result(ut, ti, group, 'Sequence sizing checks integer overflow', &
            motion%disk_bytes(2, 2) > 48 .and. motion%disk_bytes(huge(1), huge(1)) < 0)
        call view%perspective(-1.0_dp, 32.0_dp, 36.0_dp, 50.0_dp, ok, diagnostic = issue)
        call check_result(ut, ti, group, 'Invalid camera reports Render diagnostic', &
            .not. ok .and. issue%get_code() == 2400)
    end subroutine check_frame_plan

    subroutine check_frame_status(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(renderer_t) :: job
        type(render_settings) :: settings
        type(image_t) :: image
        type(diagnostic) :: issue
        integer(int64), parameter :: budget = 1048576
        logical :: ok

        call job%begin_frame(settings, 8, 8, budget, 1_int64, 0_int64, ok, issue)
        call check_result(ut, ti, group, 'Reject stale scene', &
            .not. ok .and. issue%get_code() == 2480 .and. .not. allocated(job%image%rgb))
        job%paused = .true.
        call job%begin_frame(settings, 8, 8, budget, 0_int64, 0_int64, ok)
        call check_result(ut, ti, group, 'Pause prevents sampling', &
            .not. ok)
        job%paused = .false.
        job%cancelled = .true.
        call check_result(ut, ti, group, 'Cancelled frame cannot be published', &
            .not. job%is_current(0_int64, 0_int64))
        settings%guides = .true.
        call image%initialize(settings, 8, 8, 1024_int64, ok, issue)
        call check_result(ut, ti, group, 'Guide bytes are reserved', &
            .not. ok .and. issue%get_code() == 2472)
    end subroutine check_frame_status

    subroutine check_temporal_filter(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(scene_t), target :: index
        type(scene_t), target :: materials
        type(render_context) :: light
        type(scene_t), target :: lights_owner
        type(render_settings) :: settings
        type(image_t) :: image, reference
        type(render_statistics_t) :: stats
        type(diagnostic) :: issue
        integer(int64), parameter :: budget = 1048576
        real(dp), parameter :: origin(3) = [0, 0, 1], down(3) = [0, 0, -1]
        real(dp) :: rgb(3), total(3), expected(3), uv(2)
        real(real32), allocatable :: filtered(:, :, :), saved(:, :, :)
        integer :: i, j, bins(15, 2), targets(8, 8)
        logical :: ok, unsupported, used_history

        call make_square_scene(index)
        block
            type(material), allocatable, target :: details(:)
            call materials%prepare_materials([2], [1], ok)
            allocate(details(1))
            details(1)%clearcoat = 2
            call materials%take_details(details)
            call materials%freeze(ok, issue)
            call check_result(ut, ti, group, 'Freeze validates material data', &
                .not. ok .and. issue%get_code() == 2453)
            allocate(details(1))
            call materials%take_details(details)
            call materials%set_material(2, 1, 1, [135, 124, 202]*1.0_dp, ok)
        end block
        light%visibility => index
        light%scene => materials
        light%camera%scale = 6
        light%camera%screen = 4
        call lights_owner%lights%prepare([light_t(kind = light_rectangle, position = [0.6_dp, 0.5_dp, 1.5_dp], &
            samples = 7, shadows = .true.)], light%camera, 1.0_dp, ok)
        light%sources => lights_owner%lights
        unsupported = .false.
        light%bounces = 0
        call light%trace(origin, down, 0, rgb = expected, unsupported = unsupported, sample = 1)
        call materials%freeze(ok, issue)
        call light%trace(origin, down, 0, rgb = rgb, unsupported = unsupported, sample = 1)
        call check_result(ut, ti, group, 'Frozen and dynamic colors agree', &
            ok .and. .not. unsupported .and. all(rgb == expected))
        light%area_budget = 3
        total = 0
        do i = 0, 6
            call light%trace(origin, down, 0, rgb = rgb, unsupported = unsupported, sample = i+1, stats = stats)
            total = total+rgb
        end do
        call check_result(ut, ti, group, 'Three of seven emitter draws reproduce the full cycle', &
            stats%light_samples == 21 .and. &
            maxval(abs(total/7-expected)) < 1.0e-12_dp)
        bins = 0
        settings = render_settings(samples = 15, stratified = .true.)
        do i = 0, 14
            call settings%sample_pair(i+1, uv)
            bins(1+int(15*uv(1)), 1) = bins(1+int(15*uv(1)), 1)+1
            bins(1+int(15*uv(2)), 2) = bins(1+int(15*uv(2)), 2)+1
        end do
        call check_result(ut, ti, group, 'Every stratum is used once per dimension', &
            all(bins == 1))
        settings = render_settings(samples = 12, bounces = 0, seed = 12, area_budget = 2, stratified = .true., &
            guides = .true.)
        call image%measure(settings, light, 8, 8, stats, ok)
        call check_result(ut, ti, group, 'Diagnostic replay accounts for every primary sample', &
            ok .and. stats%primary == 768 .and. &
            stats%rays%nearest == 768 .and. stats%light_samples == 1536)
        settings%pilot = 4
        settings%tolerance = 1
        call render(image, 11, 1)
        call render(reference, 256, 2)
        do j = 1, 8
            targets(:, j) = image%sample_target([(i, i = 1, 8)], j)
        end do
        call check_result(ut, ti, group, 'Independent pilot work and tile counts reconcile', &
            image%samples_taken == 256+sum(targets) .and. &
            all(targets >= 4) .and. all(targets <= 12))
        call check_result(ut, ti, group, 'Packet size does not change adaptive output', &
            all(image%rgb == reference%rgb))
        saved = image%rgb
        call image%reconstruct(light%camera, filtered, ok, used_history=used_history)
        call check_result(ut, ti, group, 'First spatial reconstruction preserves raw samples', &
            ok .and. .not. used_history .and. all(image%rgb == saved) .and. all(filtered >= 0))
        ! A background corner has no hit guide. Render it through the public
        ! camera path and let the filter decide whether history is usable.
        light%camera%scale = 3
        call render(image, 11, 1)
        image%rgb(:, 1, 1) = 100
        reference%rgb(:, 1, 1) = 0
        call image%reconstruct(light%camera, filtered, ok, reference, light%camera, .true., used_history=used_history)
        call check_result(ut, ti, group, 'Excluded highlights survive temporal filtering', &
            ok .and. used_history .and. all(filtered(:, 1, 1) == 100))
        ! Move the previous view off the object so no previous identity matches.
        light%camera%screen = 32
        call render(reference, 256, 2)
        light%camera%screen = 4
        call image%reconstruct(light%camera, saved, ok, reference, light%camera, .true.)
        call image%reconstruct(light%camera, filtered, ok)
        call check_result(ut, ti, group, 'Disocclusion discards history', &
            ok .and. all(saved == filtered))
        image%finished = .false.
        call image%reconstruct(light%camera, filtered, ok, diagnostic = issue)
        call check_result(ut, ti, group, 'Partial frame rejected by filter', &
            .not. ok .and. issue%get_code() == 2481)
    contains
        subroutine render(output, packet, threads)
            type(image_t), intent(out) :: output
            integer, intent(in) :: packet, threads
            call output%initialize(settings, 8, 8, budget, ok)
            if (.not. ok) error stop 'render fixture failed'
            call finish_image(output, light, packet, threads)
        end subroutine render
    end subroutine check_temporal_filter

end module test_render_animation

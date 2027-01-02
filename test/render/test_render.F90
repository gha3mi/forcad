program test_render

    use test_render_camera, only: run_camera_tests, camera_checks
    use test_render_visibility, only: run_visibility_tests, visibility_checks
    use test_render_patches, only: run_patch_tests, patch_checks
    use test_render_raster, only: run_raster_tests, raster_checks
    use test_render_results, only: run_results_tests, results_checks
    use test_render_fields, only: run_fields_tests, fields_checks
    use test_render_texture, only: run_texture_tests, texture_checks
    use test_render_material, only: run_material_tests, material_checks
    use test_render_lighting, only: run_lighting_tests, lighting_checks
    use test_render_environment, only: run_environment_tests, environment_checks
    use test_render_progressive, only: run_progressive_tests, progressive_checks
    use test_render_animation, only: run_animation_tests, animation_checks
    use forunittest, only: unit_tests
    use, intrinsic :: iso_fortran_env, only: int64

    implicit none(type, external)

    integer, parameter :: ntests = camera_checks + visibility_checks + raster_checks + results_checks + &
        fields_checks + texture_checks + &
        material_checks + lighting_checks + environment_checks + progressive_checks + animation_checks + patch_checks
    type(unit_tests) :: ut
    integer :: first, ti, status
    integer(int64) :: stamp
    character(16) :: suffix
    character(:), allocatable :: export_directory

    call system_clock(count=stamp)
    write(suffix, '(z16.16)') stamp
    export_directory = 'build/test/run-render-'//suffix
#ifdef _WIN32
    ! cmd creates missing parents. Fail if this particular run already exists.
    call execute_command_line('mkdir "'//export_directory//'"', exitstat=status)
#else
    call execute_command_line('mkdir -p build/test && mkdir "'//export_directory//'"', exitstat=status)
#endif
    if (status /= 0) error stop 'Could not create the Render test output directory'
    export_directory = export_directory//'/'

    call ut%initialize(n = ntests)
    ti = 1
    first = ti

    call run_camera_tests(ut, ti)
    call finish_topic(camera_checks, 'camera')
    call run_visibility_tests(ut, ti)
    call finish_topic(visibility_checks, 'visibility')
    call run_patch_tests(ut, ti)
    call finish_topic(patch_checks, 'patches')
    call run_raster_tests(ut, ti)
    call finish_topic(raster_checks, 'raster')
    call run_results_tests(ut, ti)
    call finish_topic(results_checks, 'results')
    call run_fields_tests(ut, ti)
    call finish_topic(fields_checks, 'fields')
    call run_texture_tests(ut, ti)
    call finish_topic(texture_checks, 'texture')
    call run_material_tests(ut, ti)
    call finish_topic(material_checks, 'material')
    call run_lighting_tests(ut, ti)
    call finish_topic(lighting_checks, 'lighting')
    call run_environment_tests(ut, ti, export_directory)
    call finish_topic(environment_checks, 'environment')
    call run_progressive_tests(ut, ti, export_directory)
    call finish_topic(progressive_checks, 'progressive')
    call run_animation_tests(ut, ti)
    call finish_topic(animation_checks, 'animation')

    if (ti /= ntests + 1) error stop "test-render: incorrect test count"
    call ut%summary(verbose = 3, required_score = 100.0, stop_fail = .true.)

    ! Preserve exports when a check fails.
#ifdef _WIN32
    call execute_command_line('rmdir /s /q "'//export_directory//'"', exitstat=status)
#else
    call execute_command_line('rm -f '//export_directory//'*.hdr '//export_directory//'*.png && rmdir '//export_directory, &
        exitstat=status)
#endif
    if (status /= 0) error stop 'Could not clean up the Render test output directory'

contains

    subroutine finish_topic(count, topic)
        integer, intent(in) :: count
        character(*), intent(in) :: topic

        if (ti > first + count) error stop "Too many checks in "//topic
        ! A failed prerequisite can leave the rest of a case unexecuted.
        do while (ti < first + count)
            call ut%test(ti)%check(group="render_"//topic, name="Check did not run", &
                res=.false., expected=.true., msg="Check prerequisites and the registered count")
            ti = ti + 1
        end do
        first = ti
    end subroutine finish_topic

end program test_render

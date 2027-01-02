program test_core

    use test_core_objects, only: run_objects_tests, objects_checks
    use test_core_api, only: run_api_tests, api_checks
    use test_core_model, only: run_model_tests, model_checks
    use test_core_construction, only: run_construction_tests, construction_checks
    use test_core_multipatch, only: run_multipatch_tests, multipatch_checks
    use test_core_multipatch_curve, only: run_multipatch_curve_tests, multipatch_curve_checks
    use test_core_multipatch_surface, only: run_multipatch_surface_tests, multipatch_surface_checks
    use test_core_multipatch_volume, only: run_multipatch_volume_tests, multipatch_volume_checks
    use test_core_curve, only: run_curve_tests, curve_checks
    use test_core_surface, only: run_surface_tests, surface_checks
    use test_core_rays, only: run_ray_tests, ray_checks
    use test_core_volume, only: run_volume_tests, volume_checks
    use test_core_fields, only: run_fields_tests, fields_checks
    use test_core_analysis, only: run_analysis_tests, analysis_checks
    use test_core_simulation, only: run_simulation_tests, simulation_checks
    use test_core_numerics, only: run_numerics_tests, numerics_checks
    use forunittest, only: unit_tests
    use, intrinsic :: iso_fortran_env, only: int64

    implicit none(type, external)

    integer, parameter :: ntests = objects_checks + api_checks + model_checks + construction_checks + &
        multipatch_checks + multipatch_curve_checks + multipatch_surface_checks + multipatch_volume_checks + &
        curve_checks + surface_checks + ray_checks + volume_checks + fields_checks + numerics_checks + analysis_checks + &
        simulation_checks
    type(unit_tests) :: ut
    integer :: first, ti, status
    integer(int64) :: stamp
    character(16) :: suffix
    character(:), allocatable :: export_directory

    call system_clock(count=stamp)
    write(suffix, '(z16.16)') stamp
    export_directory = 'build/test/run-core-'//suffix
#ifdef _WIN32
    ! cmd creates missing parents. Fail if this particular run already exists.
    call execute_command_line('mkdir "'//export_directory//'"', exitstat=status)
#else
    call execute_command_line('mkdir -p build/test && mkdir "'//export_directory//'"', exitstat=status)
#endif
    if (status /= 0) error stop 'Could not create the Core test output directory'
    export_directory = export_directory//'/'

    call ut%initialize(n=ntests)
    ti = 1
    first = ti

    call run_objects_tests(ut, ti, export_directory)
    call finish_topic(objects_checks, 'objects')
    call run_api_tests(ut, ti)
    call finish_topic(api_checks, 'api')
    call run_model_tests(ut, ti)
    call finish_topic(model_checks, 'model')
    call run_fields_tests(ut, ti)
    call finish_topic(fields_checks, 'fields')
    call run_analysis_tests(ut, ti, export_directory)
    call finish_topic(analysis_checks, 'analysis')
    call run_simulation_tests(ut, ti)
    call finish_topic(simulation_checks, 'simulation')
    call run_construction_tests(ut, ti)
    call finish_topic(construction_checks, 'construction')
    call run_multipatch_tests(ut, ti)
    call finish_topic(multipatch_checks, 'multipatch')
    call run_multipatch_curve_tests(ut, ti, export_directory)
    call finish_topic(multipatch_curve_checks, 'multipatch_curve')
    call run_multipatch_surface_tests(ut, ti, export_directory)
    call finish_topic(multipatch_surface_checks, 'multipatch_surface')
    call run_multipatch_volume_tests(ut, ti, export_directory)
    call finish_topic(multipatch_volume_checks, 'multipatch_volume')
    call run_curve_tests(ut, ti, export_directory)
    call finish_topic(curve_checks, 'curve')
    call run_surface_tests(ut, ti, export_directory)
    call finish_topic(surface_checks, 'surface')
    call run_ray_tests(ut, ti)
    call finish_topic(ray_checks, 'rays')
    call run_volume_tests(ut, ti, export_directory)
    call finish_topic(volume_checks, 'volume')
    call run_numerics_tests(ut, ti, export_directory)
    call finish_topic(numerics_checks, 'numerics')

    if (ti /= ntests + 1) error stop "test-core: incorrect test count"
    call ut%summary(verbose=3, required_score=100.0, stop_fail=.true.)

    ! Preserve exports when a check fails.
#ifdef _WIN32
    call execute_command_line('rmdir /s /q "'//export_directory//'"', exitstat=status)
#else
    call execute_command_line('rm -f '//export_directory//'*.vtk '//export_directory//'*.iges '// &
        '&& rmdir '//export_directory, exitstat=status)
#endif
    if (status /= 0) error stop 'Could not clean up the Core test output directory'

contains

    subroutine finish_topic(count, topic)
        integer, intent(in) :: count
        character(*), intent(in) :: topic

        if (ti > first + count) error stop "Too many checks in "//topic
        ! A failed prerequisite can leave the rest of a case unexecuted.
        do while (ti < first + count)
            call ut%test(ti)%check(group="core_"//topic, name="Check did not run", &
                res=.false., expected=.true., msg="Check prerequisites and the registered count")
            ti = ti + 1
        end do
        first = ti
    end subroutine finish_topic

end program test_core

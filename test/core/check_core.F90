program check_core

    use forcad_test_facade, only: run_facade_tests
    use forcad_test_model, only: run_model_tests
    use forcad_test_nurbs_construction, only: run_nurbs_construction_tests
    use forcad_test_kinds, only: run_kinds_tests
    use forcad_test_multipatch, only: run_multipatch_tests
    use forcad_test_multipatch_curve, only: run_multipatch_curve_tests
    use forcad_test_multipatch_surface, only: run_multipatch_surface_tests
    use forcad_test_multipatch_volume, only: run_multipatch_volume_tests
    use forcad_test_nurbs_curve, only: run_nurbs_curve_tests
    use forcad_test_nurbs_surface, only: run_nurbs_surface_tests
    use forcad_test_nurbs_volume, only: run_nurbs_volume_tests
    use forcad_test_camera, only: run_camera_tests
    use forcad_test_raster, only: run_raster_tests
    use forcad_test_fields, only: run_field_tests
    use forcad_test_utils, only: run_utils_tests
    use forunittest, only: unit_tests
    use, intrinsic :: iso_fortran_env, only: int64

    implicit none

    integer, parameter :: ntests = 2386
    type(unit_tests) :: ut
    integer :: ti, status
    integer(int64) :: stamp
    character(16) :: suffix
    character(:), allocatable :: export_directory

    call system_clock(count=stamp)
    write(suffix, '(z16.16)') stamp
    export_directory = 'test/output/run-core-'//suffix
    call execute_command_line('mkdir "'//export_directory//'"', exitstat=status)
    if (status /= 0) error stop 'Could not create the Core test output directory'
    export_directory = export_directory//'/'

    call ut%initialize(n=ntests)
    ti = 1

    call run_facade_tests(ut, ti)
    call run_model_tests(ut, ti)
    call run_camera_tests(ut, ti)
    call run_raster_tests(ut, ti, export_directory)
    call run_field_tests(ut, ti)
    call run_nurbs_construction_tests(ut, ti)
    call run_kinds_tests(ut, ti)
    call run_multipatch_tests(ut, ti)
    call run_multipatch_curve_tests(ut, ti, export_directory)
    call run_multipatch_surface_tests(ut, ti, export_directory)
    call run_multipatch_volume_tests(ut, ti, export_directory)
    call run_nurbs_curve_tests(ut, ti, export_directory)
    call run_nurbs_surface_tests(ut, ti, export_directory)
    call run_nurbs_volume_tests(ut, ti, export_directory)
    call run_utils_tests(ut, ti, export_directory)

#ifdef _WIN32
    call execute_command_line('rmdir /s /q "'//export_directory//'"', exitstat=status)
#else
    call execute_command_line('rm -f '//export_directory//'*.vtk '//export_directory//'*.iges '// &
        export_directory//'*.hdr && rmdir '//export_directory, exitstat=status)
#endif
    if (status /= 0) error stop 'Could not clean up the Core test output directory'
    if (ti /= ntests + 1) error stop "check_core: incorrect test count"
    call ut%summary(verbose=3, required_score=100.0, stop_fail=.true.)

end program check_core

program check

    use forcad_test_facade, only: run_facade_tests
    use forcad_test_nurbs_construction, only: run_nurbs_construction_tests
    use forcad_test_kinds, only: run_kinds_tests
    use forcad_test_multipatch, only: run_multipatch_tests
    use forcad_test_multipatch_curve, only: run_multipatch_curve_tests
    use forcad_test_multipatch_surface, only: run_multipatch_surface_tests
    use forcad_test_multipatch_volume, only: run_multipatch_volume_tests
    use forcad_test_nurbs_curve, only: run_nurbs_curve_tests
    use forcad_test_nurbs_surface, only: run_nurbs_surface_tests
    use forcad_test_nurbs_volume, only: run_nurbs_volume_tests
    use forcad_test_utils, only: run_utils_tests
    use forunittest, only: unit_tests
    use qt_core_classes, only: QTemporaryDir, QDir_currentPath, QDir_exists

    implicit none

    integer, parameter :: ntests = 1729

    type(QTemporaryDir) :: directory
    character(:), allocatable :: export_directory
    type(unit_tests) :: ut
    integer :: ti

    if (QDir_exists('test/output')) then
        directory = QTemporaryDir(QDir_currentPath()//'/test/output/run-core-XXXXXX')
    else
        directory = QTemporaryDir()
    end if
    if (.not. directory%isValid()) error stop 'Could not create the test output directory'
    export_directory = directory%path()//'/'
    call ut%initialize(n=ntests)
    ti = 1

    call run_facade_tests(ut, ti)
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

    call directory%delete()
    if (ti /= ntests + 1) error stop "check: incorrect test count"
    call ut%summary(verbose=3, required_score=100.0, stop_fail=.true.)

end program check

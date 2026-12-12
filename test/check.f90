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
    use forcad_test_raster, only: run_raster_tests
    use forcad_test_utils, only: run_utils_tests
    use forcad_test_studio_assembly_edits, only: run_studio_assembly_edits_tests
    use forcad_test_studio_selection, only: run_studio_selection_tests
    use forcad_test_studio_measurements, only: run_studio_measurements_tests
    use forcad_test_studio_sampling, only: run_studio_sampling_tests
    use forcad_test_studio_mesh, only: run_studio_mesh_tests
    use forcad_test_studio_mesh_section, only: run_studio_mesh_section_tests
    use forcad_test_studio_model_plan, only: run_studio_model_plan_tests
    use forcad_test_studio_interfaces, only: run_studio_interface_tests
    use forcad_test_studio_patch, only: run_studio_patch_tests
    use forcad_test_studio_multipatch_refinement, only: run_studio_multipatch_refinement_tests
    use forcad_test_studio_project_file, only: run_studio_project_file_tests
    use forcad_test_studio_assistant_actions, only: run_studio_assistant_actions_tests
    use forcad_test_studio_chat_history, only: run_studio_chat_history_tests
    use forcad_test_studio_widgets, only: run_studio_widgets_tests
    use forcad_test_studio_edit_history, only: run_studio_edit_history_tests
    use forcad_test_studio_attachments, only: run_studio_attachments_tests
    use forcad_test_studio_diagnostics, only: run_studio_diagnostics_tests
    use studio_assistant_system, only: set_process_environment
    use studio_history_storage, only: finish_history_storage
    use studio_platform_files, only: resolved_file_path
    use studio_storage_paths, only: studio_application_directory
    use forunittest, only: unit_tests
    use qt, only: QApplication
    use qt_core_classes, only: QTemporaryDir, QDir_currentPath, QDir_exists

    implicit none

    integer, parameter :: ntests = 2656

    type(QTemporaryDir) :: directory
    type(QApplication) :: app
    character(:), allocatable :: export_directory, config_directory, storage_directory
    type(unit_tests) :: ut
    integer :: ti

    if (QDir_exists('test/output')) then
        directory = QTemporaryDir(QDir_currentPath()//'/test/output/run-XXXXXX')
    else
        directory = QTemporaryDir()
    end if
    if (.not. directory%isValid()) error stop 'Could not create the test output directory'
    export_directory = directory%path()//'/'
    call ut%initialize(n=ntests)
    ti = 1

    call run_facade_tests(ut, ti)
    call run_raster_tests(ut, ti)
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

    config_directory = export_directory//'studio-config'
    if (set_process_environment('FORCAD_STUDIO_CONFIG_DIR', config_directory) /= 0) then
        error stop 'Could not isolate Studio storage for the tests'
    end if
    storage_directory = studio_application_directory()
    if (len(storage_directory) == 0 .or. storage_directory /= resolved_file_path(config_directory)) then
        error stop 'Studio could not open its private test storage directory'
    end if
    call run_studio_selection_tests(ut, ti)
    call run_studio_measurements_tests(ut, ti)
    call run_studio_sampling_tests(ut, ti)
    call run_studio_mesh_tests(ut, ti)
    call run_studio_mesh_section_tests(ut, ti)
    call run_studio_model_plan_tests(ut, ti)
    call run_studio_patch_tests(ut, ti)
    call run_studio_interface_tests(ut, ti)
    call run_studio_multipatch_refinement_tests(ut, ti)
    call run_studio_project_file_tests(ut, ti, export_directory)
    call run_studio_assistant_actions_tests(ut, ti)
    call run_studio_chat_history_tests(ut, ti, export_directory)
    call run_studio_edit_history_tests(ut, ti, export_directory)
    call run_studio_attachments_tests(ut, ti, export_directory)
    call run_studio_diagnostics_tests(ut, ti)
    if (set_process_environment('QT_QPA_PLATFORM', 'offscreen') /= 0) error stop 'Cannot initialize the offscreen Qt test platform'
    app = QApplication()
    call run_studio_assembly_edits_tests(ut, ti, export_directory)
    call run_studio_widgets_tests(ut, ti, export_directory)
    call app%delete()

    call finish_history_storage()
    call directory%delete()
    if (ti /= ntests + 1) error stop "check: incorrect test count"
    call ut%summary(verbose=3, required_score=100.0, stop_fail=.true.)

end program check

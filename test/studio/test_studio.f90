program test_studio

    use test_studio_guidance, only: run_guidance_tests, guidance_checks
    use test_studio_assistant_schema, only: run_assistant_schema_tests, assistant_schema_checks
    use test_studio_appearance_api, only: run_appearance_api_tests, appearance_api_checks
    use test_studio_direct_view, only: run_direct_view_tests, direct_view_checks
    use test_studio_simulation_api, only: run_simulation_api_tests, simulation_api_checks
    use test_studio_viewport_api, only: run_viewport_api_tests, viewport_api_checks
    use test_studio_document_api, only: run_document_api_tests, document_api_checks
    use test_studio_assembly_edits, only: run_assembly_edits_tests, assembly_edits_checks
    use test_studio_selection, only: run_selection_tests, selection_checks
    use test_studio_measurements, only: run_measurements_tests, measurements_checks
    use test_studio_sampling, only: run_sampling_tests, sampling_checks
    use test_studio_mesh, only: run_mesh_tests, mesh_checks, &
        run_mesh_update_tests, mesh_update_checks
    use test_studio_mesh_section, only: run_mesh_section_tests, mesh_section_checks
    use test_studio_model_plan, only: run_model_plan_tests, model_plan_checks
    use test_studio_interfaces, only: run_interfaces_tests, interfaces_checks
    use test_studio_patch, only: run_patch_tests, patch_checks
    use test_studio_multipatch_refine, only: run_multipatch_refine_tests, multipatch_refine_checks
    use test_studio_textures, only: run_textures_tests, textures_checks
    use test_studio_source_export, only: run_source_export_tests, source_export_checks
    use test_studio_project_file, only: run_project_file_tests, project_file_checks
    use test_studio_ai_actions, only: run_ai_actions_tests, ai_actions_checks
    use test_studio_gallery, only: run_gallery_tests, gallery_checks
    use test_studio_assistant_panel, only: run_assistant_panel_tests, assistant_panel_checks
    use test_studio_registry, only: run_registry_tests, registry_checks
    use test_studio_chat_history, only: run_chat_history_tests, chat_history_checks
    use test_studio_widgets, only: run_widgets_tests, widgets_checks
    use test_studio_edit_history, only: run_edit_history_tests, edit_history_checks
    use test_studio_attachments, only: run_attachments_tests, attachments_checks, &
        run_composer_tests, composer_checks
    use test_studio_diagnostics, only: run_diagnostics_tests, diagnostics_checks
    use forcad_studio_ai_system, only: set_process_environment
    use forcad_studio_history_storage, only: finish_history_storage
    use forcad_studio_platform_files, only: resolved_file_path
    use forcad_studio_storage_paths, only: studio_application_directory
    use forunittest, only: unit_tests
    use qt, only: QApplication
    use qt_core_classes, only: QTemporaryDir, QDir_currentPath, QDir_mkpath

    use test_studio_field_tools, only: run_field_tool_tests,field_tool_checks
    use test_studio_fields, only: run_field_tests,field_checks
    implicit none(type, external)

    integer, parameter :: ntests = field_tool_checks + field_checks + simulation_api_checks + &
        appearance_api_checks + viewport_api_checks + document_api_checks + direct_view_checks + &
        assembly_edits_checks + selection_checks + measurements_checks + sampling_checks + mesh_checks + &
        mesh_update_checks + mesh_section_checks + model_plan_checks + interfaces_checks + patch_checks + &
        multipatch_refine_checks + textures_checks + project_file_checks + source_export_checks + ai_actions_checks + &
        assistant_panel_checks + registry_checks + chat_history_checks + widgets_checks + edit_history_checks + &
        attachments_checks + composer_checks + diagnostics_checks + assistant_schema_checks + gallery_checks + guidance_checks

    type(QTemporaryDir) :: directory
    type(QApplication) :: app
    character(:), allocatable :: export_directory, config_directory, storage_directory
    type(unit_tests) :: ut
    integer :: first, ti

    if (.not. QDir_mkpath("build/test")) error stop "Could not create build/test"
    directory = QTemporaryDir(QDir_currentPath()//"/build/test/run-studio-XXXXXX")
    if (.not. directory%isValid()) error stop 'Could not create the test output directory'
    export_directory = directory%path()//'/'
    call ut%initialize(n=ntests)
    ti = 1
    first = ti

    config_directory = export_directory//'studio-config'
    if (set_process_environment('FORCAD_STUDIO_CONFIG_DIR', config_directory) /= 0) then
        error stop 'Could not isolate Studio storage for the tests'
    end if
    storage_directory = studio_application_directory()
    if (len(storage_directory) == 0 .or. storage_directory /= resolved_file_path(config_directory)) then
        error stop 'Studio could not open its private test storage directory'
    end if
    call run_selection_tests(ut, ti)
    call finish_topic(selection_checks, 'selection')
    call run_measurements_tests(ut, ti)
    call finish_topic(measurements_checks, 'measurements')
    call run_sampling_tests(ut, ti)
    call finish_topic(sampling_checks, 'sampling')
    call run_mesh_tests(ut, ti)
    call finish_topic(mesh_checks, 'mesh')
    call run_mesh_section_tests(ut, ti)
    call finish_topic(mesh_section_checks, 'mesh_section')
    call run_model_plan_tests(ut, ti)
    call finish_topic(model_plan_checks, 'model_plan')
    call run_patch_tests(ut, ti)
    call finish_topic(patch_checks, 'patch')
    call run_interfaces_tests(ut, ti)
    call finish_topic(interfaces_checks, 'interfaces')
    call run_multipatch_refine_tests(ut, ti)
    call finish_topic(multipatch_refine_checks, 'multipatch_refine')
    call run_project_file_tests(ut, ti, export_directory)
    call finish_topic(project_file_checks, 'project_file')
    call run_source_export_tests(ut, ti, export_directory)
    call finish_topic(source_export_checks, 'source_export')
    call run_ai_actions_tests(ut, ti)
    call finish_topic(ai_actions_checks, 'ai_actions')
    call run_chat_history_tests(ut, ti, export_directory)
    call finish_topic(chat_history_checks, 'chat_history')
    call run_edit_history_tests(ut, ti, export_directory)
    call finish_topic(edit_history_checks, 'edit_history')
    call run_attachments_tests(ut, ti, export_directory)
    call finish_topic(attachments_checks, 'attachments')
    call run_diagnostics_tests(ut, ti)
    call finish_topic(diagnostics_checks, 'diagnostics')
    if (set_process_environment('QT_QPA_PLATFORM', 'offscreen') /= 0) error stop 'Cannot initialize the offscreen Qt test platform'
    app = QApplication()
    call run_assistant_panel_tests(ut, ti)
    call finish_topic(assistant_panel_checks, 'assistant_panel')
    call run_textures_tests(ut, ti, export_directory)
    call finish_topic(textures_checks, 'textures')
    call run_composer_tests(ut, ti, export_directory)
    call finish_topic(composer_checks, 'composer')
    call run_mesh_update_tests(ut, ti, export_directory)
    call finish_topic(mesh_update_checks, 'mesh_update')
    call run_guidance_tests(ut, ti, export_directory)
    call finish_topic(guidance_checks, 'guidance')
    call run_assistant_schema_tests(ut, ti)
    call finish_topic(assistant_schema_checks, 'assistant_schema')
    call run_assembly_edits_tests(ut, ti, export_directory)
    call finish_topic(assembly_edits_checks, 'assembly_edits')
    call run_gallery_tests(ut, ti, export_directory)
    call finish_topic(gallery_checks, 'gallery')
    call run_widgets_tests(ut, ti, export_directory)
    call finish_topic(widgets_checks, 'widgets')
    call run_registry_tests(ut, ti, export_directory)
    call finish_topic(registry_checks, 'registry')
    call run_field_tests(ut,ti,export_directory)
    call finish_topic(field_checks,'fields')
    call run_field_tool_tests(ut,ti,export_directory)
    call finish_topic(field_tool_checks,'field_tools')
    call run_document_api_tests(ut, ti, export_directory)
    call finish_topic(document_api_checks, 'document_api')
    call run_appearance_api_tests(ut, ti)
    call finish_topic(appearance_api_checks, 'appearance_api')
    call run_simulation_api_tests(ut, ti, export_directory)
    call finish_topic(simulation_api_checks, 'simulation_api')
    call run_viewport_api_tests(ut, ti)
    call finish_topic(viewport_api_checks, 'viewport_api')
    call run_direct_view_tests(ut, ti)
    call finish_topic(direct_view_checks, 'direct_view')
    call app%delete()

    call finish_history_storage()
    call directory%delete()
    if (ti /= ntests + 1) error stop "test-studio: incorrect test count"
    call ut%summary(verbose=3, required_score=100.0, stop_fail=.true.)

contains

    subroutine finish_topic(count, topic)
        integer, intent(in) :: count
        character(*), intent(in) :: topic

        if (ti > first + count) error stop "Too many checks in "//topic
        ! A failed prerequisite can leave the rest of a case unexecuted.
        do while (ti < first + count)
            call ut%test(ti)%check(group="studio_"//topic, name="Check did not run", &
                res=.false., expected=.true., msg="Check prerequisites and the registered count")
            ti = ti + 1
        end do
        first = ti
    end subroutine finish_topic

end program test_studio

module forcad_test_studio_assistant_actions
    use forunittest, only: unit_tests
    use studio_assistant_actions, only: assistant_action_context, assistant_action, resolve_assistant_action, &
        available_assistant_actions
    use qt, only: QJsonObject
    use studio_assistant_local_http, only: valid_local_model_name,local_model_metadata
    use studio_assistant_session, only: assistant_session_t, agent_selection
    use studio_mcp_mailbox, only: mcp_mailbox, read_mcp_response, mcp_response_pending
    use studio_commands, only: fit_scene_command, basis_w_command, validate_multipatch_command, interface_guides_command, generate_mesh_command, &
        patch_colors_command,interface_issues_command
    implicit none
    private
    public :: run_studio_assistant_actions_tests, run_assistant_panel_tests

contains

    subroutine run_assistant_panel_tests(ut, ti)
        use qt, only: QApplication_processEvents, QWidget, QMainWindow, QToolButton, QRect, Qt_RightDockWidgetArea
        use studio_assistant_panel, only: assistant_panel_t, build_assistant_panel
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(assistant_panel_t), target :: panel
        type(QWidget) :: parent, overlay, content
        type(QMainWindow) :: host
        type(QToolButton) :: files, selection, view

        parent = QWidget()
        call parent%resize(318, 530)
        call build_assistant_panel(parent, overlay, panel, host, content)
        call overlay%setGeometry(QRect(0, 0, 318, 530))
        call panel%dock%setWidget(content)
        call host%addDockWidget(Qt_RightDockWidgetArea, panel%dock)
        call panel%sync(.true., .true.)
        call panel%prompt%setPlainText('Next request')
        call panel%show_request('ForCAD Studio approval', 'Move 5 mm', 'Tool arguments', .true.)
        call parent%show()
        call panel%dock%show()
        call QApplication_processEvents()
        call panel%dock%findChild('studioAssistantAttachButton', files)
        call panel%dock%findChild('studioAssistantAttachSelectionButton', selection)
        call panel%dock%findChild('studioAssistantAttachViewButton', view)
        call ut%test(ti)%check(name="Attachment controls have separate hit areas at compact width", group="studio_assistant_panel", &
            res=files%width()>0 .and. files%x()+files%width()<=selection%x() .and. &
            selection%x()+selection%width()<=view%x(), expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="A follow-up can be drafted while the approval is open", group="studio_assistant_panel", &
            res=panel%prompt%isEnabled() .and. panel%stop%isVisible() .and. panel%locate_request%isVisible() .and. &
            panel%permission_summary%toPlainText()=='Move 5 mm', expected=.true.)
        ti = ti + 1
        call panel%permission_details%click()
        call ut%test(ti)%check(name="Technical details are available on request", group="studio_assistant_panel", &
            res=panel%permission_summary%toPlainText()=='Tool arguments', expected=.true.)
        ti = ti + 1
        call panel%show_request('Agent permission', 'Read file', '', .false.)
        call ut%test(ti)%check(name="A new permission clears previous details and targets", group="studio_assistant_panel", &
            res=panel%permission_summary%toPlainText()=='Read file' .and. .not.panel%permission_details%isVisible() .and. &
            .not.panel%locate_request%isVisible(), expected=.true.)
        ti = ti + 1
        call panel%permission_box%hide()
        call panel%sync(.false., .false.)
        call ut%test(ti)%check(name="Switching to idle preserves the draft and hides unsupported effort", group="studio_assistant_panel", &
            res=panel%ask%isVisible() .and. .not.panel%effort_row%isVisible() .and. &
            panel%prompt%toPlainText()=='Next request', expected=.true.)
        ti = ti + 1
        call parent%delete()
    end subroutine run_assistant_panel_tests

    subroutine run_studio_assistant_actions_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(assistant_action_context) :: context
        type(assistant_action), allocatable :: actions(:)
        character(:), allocatable :: label
        type(mcp_mailbox) :: mailbox
        character(:), allocatable :: response
        integer :: command, response_status

        response = read_mcp_response(mailbox, response_status)
        call ut%test(ti)%check(name="An unanswered Assistant request returns an empty response", group="studio_assistant_actions", &
            res=response_status==mcp_response_pending .and. len(response)==0, expected=.true.)
        ti = ti + 1

        call resolve_assistant_action('camera.fit', 2, command, label)
        call ut%test(ti)%check(name="Camera action resolves to the ribbon command", group="studio_assistant_actions", &
            res=command, expected=fit_scene_command)
        ti = ti + 1
        call resolve_assistant_action('basis.w', 2, command, label)
        call ut%test(ti)%check(name="A surface has no W basis", group="studio_assistant_actions", &
            res=command, expected=0)
        ti = ti + 1
        call resolve_assistant_action('basis.w', 3, command, label)
        call ut%test(ti)%check(name="Volume exposes its W basis", group="studio_assistant_actions", &
            res=command, expected=basis_w_command)
        ti = ti + 1
        call resolve_assistant_action('multipatch.validate', 2, command, label)
        call ut%test(ti)%check(name="Single patch cannot validate an assembly", group="studio_assistant_actions", &
            res=command, expected=0)
        ti = ti + 1
        call resolve_assistant_action('multipatch.interfaces', 0, command, label)
        call ut%test(ti)%check(name="Assistant can toggle joined boundaries",group="studio_assistant_actions", &
            res=command,expected=interface_guides_command)
        ti = ti + 1
        call resolve_assistant_action('multipatch.colors', 0, command, label)
        call ut%test(ti)%check(name="Assistant can toggle patch colors",group="studio_assistant_actions", &
            res=command,expected=patch_colors_command)
        ti = ti + 1
        call resolve_assistant_action('multipatch.issues', 0, command, label)
        call ut%test(ti)%check(name="Assistant can highlight interface issues",group="studio_assistant_actions", &
            res=command,expected=interface_issues_command)
        ti = ti + 1
        call resolve_assistant_action('multipatch.validate', 0, command, label)
        call ut%test(ti)%check(name="Multipatch validation resolves in assembly context", group="studio_assistant_actions", &
            res=command, expected=validate_multipatch_command)
        ti = ti + 1
        call resolve_assistant_action('mesh.generate', 0, command, label, mesh_available=.false.)
        call ut%test(ti)%check(name="No mesh action on empty selection", group="studio_assistant_actions", &
            res=command, expected=0)
        ti = ti + 1
        call resolve_assistant_action('mesh.generate', 0, command, label, mesh_available=.true.)
        call ut%test(ti)%check(name="Mesh action resolves on an eligible source", group="studio_assistant_actions", &
            res=command, expected=generate_mesh_command)
        ti = ti + 1
        context%can_edit = .true.
        context%can_extract_patch = .true.
        actions = available_assistant_actions(3, context=context)
        call ut%test(ti)%check(name="Face extraction is identified as a dialog action", group="studio_assistant_actions", &
            res=any(actions%key=='model.extract-face' .and. .not.actions%dialog_free), expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Grid toggle is available without a dialog", group="studio_assistant_actions", &
            res=any(actions%key=='display.ground-grid' .and. actions%dialog_free), expected=.true.)
        ti = ti + 1
        call check_local_models(ut, ti)
        call check_opencode_model_selection(ut, ti)
    end subroutine run_studio_assistant_actions_tests

    subroutine check_local_models(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), parameter :: group = 'studio_assistant_models'
        type(QJsonObject) :: info

        call ut%test(ti)%check(name="An installed model can use a namespace and tag", group=group, &
            res=valid_local_model_name('library/example:small'), expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="A cloud-tagged model is excluded", group=group, &
            res=valid_local_model_name('example:cloud'), expected=.false.)
        ti = ti + 1
        info = QJsonObject()
        call ut%test(ti)%check(name="Local model metadata can omit remote fields", group=group, &
            res=local_model_metadata(info), expected=.true.)
        ti = ti + 1
        call info%insert('remote_model', 'hosted-example')
        call ut%test(ti)%check(name="A local alias for a remote model is excluded", group=group, &
            res=local_model_metadata(info), expected=.false.)
        ti = ti + 1
        call info%remove('remote_model')
        call info%insert('remote_host', 'example.invalid')
        call ut%test(ti)%check(name="A model served by a remote host is excluded", group=group, &
            res=local_model_metadata(info), expected=.false.)
        ti = ti + 1
        call info%delete()
    end subroutine check_local_models

    subroutine check_opencode_model_selection(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(assistant_session_t) :: session
        integer :: selected
        character(*), parameter :: provider = 'OpenCode CLI', group = 'studio_assistant_models'

        session%model_request%agent_catalog = '{"OpenCode CLI":[{"id":"local/example","label":"Example"}]}'
        call session%remember_model_catalog()
        call session%select_agent_models(provider, selected)
        call ut%test(ti)%check(name="OpenCode defaults to letting the provider choose", group=group, &
            res=selected==0 .and. session%agent_models(selected)%id=='' &
                .and. session%agent_models(selected)%label=='Provider default', expected=.true.)
        ti = ti + 1
        call session%remember_agent_selection(provider, agent_selection('local/example',''))
        call session%select_agent_models(provider, selected)
        call ut%test(ti)%check(name="OpenCode keeps an explicit model selection after refresh", group=group, &
            res=session%agent_models(selected)%id=='local/example', expected=.true.)
        ti = ti + 1
        session%model_request%agent_catalog = '{}'
        call session%remember_model_catalog()
        call session%select_agent_models(provider, selected)
        call ut%test(ti)%check(name="An empty OpenCode catalog still offers its default once", group=group, &
            res=size(session%agent_models)==1 .and. session%agent_models(selected)%id=='', expected=.true.)
        ti = ti + 1
    end subroutine check_opencode_model_selection

end module forcad_test_studio_assistant_actions

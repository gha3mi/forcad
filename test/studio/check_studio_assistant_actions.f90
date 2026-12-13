module forcad_test_studio_assistant_actions
    use forunittest, only: unit_tests
    use studio_command_registry, only: command_entry, direct_command, command_context, command_index, command_enabled, command_requires_approval, &
        search_commands, command_route_error, local_only, commands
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

        type(command_context) :: context
        type(mcp_mailbox) :: mailbox
        character(:), allocatable :: response
        integer :: i, response_status
        logical :: unique
        integer, allocatable :: camera(:),fill(:)

        response = read_mcp_response(mailbox, response_status)
        call ut%test(ti)%check(name="An unanswered Assistant request returns an empty response", group="studio_assistant_actions", &
            res=response_status==mcp_response_pending .and. len(response)==0, expected=.true.)
        ti = ti + 1

        context%entity_kind=2
        context%can_edit=.true.
        context%has_visible_geometry=.true.
        call check('Camera action resolves to the ribbon command',commands(command_index('camera.fit'))%id==fit_scene_command)
        call check('A surface has no W basis',.not.command_enabled(basis_w_command,context))
        context%entity_kind=3
        call check('Volume exposes its W basis',command_enabled(basis_w_command,context))
        call check('Single patch cannot validate an assembly',.not.command_enabled(validate_multipatch_command,context))
        context=command_context(has_multipatch=.true.)
        call check('Assistant can toggle joined boundaries',command_enabled(interface_guides_command,context))
        call check('Assistant can toggle patch colors',command_enabled(patch_colors_command,context))
        call check('Assistant can highlight interface issues',command_enabled(interface_issues_command,context))
        call check('Multipatch validation resolves in assembly context',command_enabled(validate_multipatch_command,context))
        call check('No mesh action on an invalid source',.not.command_enabled(generate_mesh_command,context))
        context%can_mesh=.true.
        call check('Mesh action resolves on an eligible source',command_enabled(generate_mesh_command,context))
        i=command_index('model.extract-face')
        call check('Face extraction routes to the patch tool',commands(i)%route=='edit_patch'.and.commands(i)%op=='extract_face')
        call check('Grid toggle is available without a dialog',direct_command(commands(command_index('display.ground-grid'))))
        unique=.true.
        do i=1,size(commands)
            unique=unique.and.command_index(commands(i)%key)==i.and.count(commands%id==commands(i)%id)==1
        end do
        call check('Each Studio operation has a unique key and GUI command',unique)
        context=command_context(can_fit_selection=.true.,has_curve=.true.)
        camera=search_commands(context,'shift+F')
        fill=search_commands(context,'Coons')
        call check('Search ranks shortcuts and matches keywords',findloc(camera,command_index('camera.fit-selection'),dim=1)==1.and. &
            any(fill==command_index('model.fill-surface')))
        call check('Review is required for edits and unknown keys',command_requires_approval('model.duplicate').and. &
            command_requires_approval('unknown.key').and..not.command_requires_approval('camera.fit'))
        call check('Typed and local commands cannot bypass their routes',len(command_route_error('project.folder'))>0.and. &
            index(command_route_error('model.mirror'),'pattern_selection')>0.and.len(command_route_error('camera.fit'))==0)
        call check('Every tool and operation in the registry has a matching MCP schema',valid_registry_routes())
        call check_local_models(ut, ti)
        call check_opencode_model_selection(ut, ti)
    contains
        subroutine check(name,passed)
            character(*),intent(in) :: name
            logical,intent(in) :: passed
            call ut%test(ti)%check(name=name,group='studio_assistant_actions',res=passed,expected=.true.)
            ti=ti+1
        end subroutine check
    end subroutine run_studio_assistant_actions_tests

    logical function valid_registry_routes() result(valid)
        use studio_mcp_schema, only: studio_mcp_catalog, studio_mcp_tool_schema
        use qt, only: QJsonArray
        type(QJsonArray) :: catalog,choices
        type(QJsonObject) :: schema,fields,steps,item,operation
        type(command_entry) :: entry
        integer :: i,j
        logical :: found

        catalog=studio_mcp_catalog()
        valid=.true.
        do i=1,size(commands)
            entry=commands(i)
            if(direct_command(entry).or.entry%route==local_only)cycle
            schema=studio_mcp_tool_schema(catalog,trim(entry%route))
            valid=valid.and..not.schema%isEmpty()
            if(len_trim(entry%op)>0)then
                fields=schema%objectValue('properties')
                if(entry%route=='build_model')then
                    steps=fields%objectValue('steps')
                    item=steps%objectValue('items')
                    call fields%delete()
                    fields=item%objectValue('properties')
                    call steps%delete()
                    call item%delete()
                end if
                operation=fields%objectValue('op')
                choices=operation%arrayValue('enum')
                found=.false.
                do j=0,choices%size()-1
                    if(choices%stringAt(j)==entry%op)found=.true.
                end do
                valid=valid.and.found
                call choices%delete()
                call operation%delete()
                call fields%delete()
            end if
            call schema%delete()
        end do
        call catalog%delete()
    end function valid_registry_routes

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

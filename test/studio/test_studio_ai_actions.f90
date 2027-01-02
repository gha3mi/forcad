module test_studio_ai_actions
    use test_studio_checks, only: check_result
    use forunittest, only: unit_tests
    use forcad_studio_command_registry, only: command_entry, direct_command, command_context, command_index, &
        command_enabled, command_requires_approval, search_commands, operation_records_edit, local_only, commands
    use qt, only: QJsonObject
    use forcad_studio_ai_local_http, only: valid_local_model_name, local_model_metadata
    use forcad_studio_ai_session, only: assistant_session_t, agent_selection
    use forcad_studio_mcp_mailbox, only: mcp_mailbox, read_mcp_response, mcp_response_pending
    use forcad_studio_commands, only: fit_scene_command, basis_w_command, validate_multipatch_command, &
        interface_guides_command, generate_mesh_command, patch_colors_command, interface_issues_command
    implicit none(type, external)
    private

    integer, parameter, public :: ai_actions_checks = 31
    public :: run_ai_actions_tests

    character(*), parameter :: check_group = 'studio_ai_actions'

contains

    subroutine run_ai_actions_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(command_context) :: context
        type(mcp_mailbox) :: mailbox
        character(:), allocatable :: response
        integer :: i, response_status
        logical :: unique
        integer, allocatable :: camera(:),fill(:)

        call read_mcp_response(mailbox, response, response_status)
        call ut%test(ti)%check(name="An unanswered Assistant request returns an empty response", group=check_group, &
            res=response_status==mcp_response_pending .and. len(response)==0, expected=.true.)
        ti = ti + 1

        context%has_shape=.true.
        call check_result(ut, ti, check_group, 'Command search finds the output settings by HDR and highlight compression', &
            any(search_commands(context,'HDR compression')==command_index('display.output')))
        context%can_transform_gizmo=.true.
        i=command_index('model.move')
        call check_result(ut,ti,check_group,'The finder combines move controls while the Assistant discovers exact move', &
            .not.any(search_commands(context,'move')==i).and.any(search_commands(context,'move',assistant=.true.)==i))
        context%can_transform_gizmo=.false.
        context%entity_kind=2
        context%can_edit=.true.
        context%domain_knots_active=.true.
        i=command_index('knots.insert-tool')
        call check_result(ut,ti,check_group,'The ruler tool is distinct from inserting a knot by value for the Assistant', &
            .not.any(search_commands(context,'insert')==i).and.any(search_commands(context,'insert',assistant=.true.)==i))
        context%has_visible_geometry=.true.
        call check_result(ut, ti, check_group, &
            'Camera action resolves to the ribbon command',commands(command_index('camera.fit'))%id==fit_scene_command)
        call check_result(ut, ti, check_group, 'A surface has no W basis',.not.command_enabled(basis_w_command,context))
        context%entity_kind=3
        call check_result(ut, ti, check_group, 'Volume exposes its W basis',command_enabled(basis_w_command,context))
        call check_result(ut, ti, check_group, &
            'Single patch cannot validate an assembly',.not.command_enabled(validate_multipatch_command,context))
        context=command_context(has_multipatch=.true.)
        call check_result(ut, ti, check_group, &
            'Assistant can toggle joined boundaries',command_enabled(interface_guides_command,context))
        call check_result(ut, ti, check_group, &
            'Assistant can toggle patch colors',command_enabled(patch_colors_command,context))
        call check_result(ut, ti, check_group, &
            'Assistant can highlight interface issues',command_enabled(interface_issues_command,context))
        call check_result(ut, ti, check_group, &
            'Multipatch validation resolves in assembly context',command_enabled(validate_multipatch_command,context))
        call check_result(ut, ti, check_group, &
            'No mesh action on an invalid source',.not.command_enabled(generate_mesh_command,context))
        context%can_mesh=.true.
        call check_result(ut, ti, check_group, &
            'Mesh action resolves on an eligible source',command_enabled(generate_mesh_command,context))
        i=command_index('model.extract-face')
        call check_result(ut, ti, check_group, &
            'Face extraction routes to the patch tool',commands(i)%route=='edit_patch'.and.commands(i)%op=='extract_face')
        call check_result(ut, ti, check_group, &
            'Grid toggle is available without a dialog',direct_command(commands(command_index('display.ground-grid'))))
        unique=.true.
        do i=1,size(commands)
            unique=unique.and.command_index(commands(i)%key)==i.and.count(commands%id==commands(i)%id)==1
        end do
        call check_result(ut, ti, check_group, 'Each Studio operation has a unique key and GUI command',unique)
        call check_result(ut, ti, check_group, 'Every searchable command declares an icon',all(commands%glyph>0))
        context=command_context(can_fit_selection=.true.,has_curve=.true.)
        camera=search_commands(context,'shift+F')
        fill=search_commands(context,'Coons')
        call check_result(ut, ti, check_group, &
            'Fill needs a complete set of boundaries',.not.any(fill==command_index('model.fill-surface')))
        context%can_fill(1)=.true.
        fill=search_commands(context,'Coons')
        call check_result(ut, ti, check_group, &
            'Search ranks shortcuts and matches keywords',findloc(camera,command_index('camera.fit-selection'),dim=1)==1.and. &
            any(fill==command_index('model.fill-surface')))
        call check_result(ut, ti, check_group, &
            'Review is required for edits and unknown keys',command_requires_approval('model.duplicate').and. &
            command_requires_approval('unknown.key').and..not.command_requires_approval('camera.fit'))
        call check_result(ut, ti, check_group, &
            'Local controls and view changes have no edit history', &
            commands(command_index('project.folder'))%route==local_only.and. &
            .not.operation_records_edit('set_workspace').and.operation_records_edit('mesh').and..not.operation_records_edit('undo'))
        call check_result(ut, ti, check_group, &
            'Every registered tool and operation has an MCP schema',valid_registry_routes())
        call check_local_models(ut, ti)
        call check_opencode_model_selection(ut, ti)
    end subroutine run_ai_actions_tests

    logical function valid_registry_routes() result(valid)
        use forcad_studio_mcp_schema, only: studio_mcp_catalog, studio_mcp_tool_schema,command_input_schema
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
            if(entry%route==local_only)cycle
            schema=command_input_schema(catalog,entry)
            fields=schema%objectValue('properties')
            choices=schema%arrayValue('required')
            valid=valid.and.schema%stringValue('type')=='object'.and..not.schema%boolValue('additionalProperties',.true.)
            if(entry%switch)valid=valid.and.fields%contains('enabled')
            if(len_trim(entry%op)>0)valid=valid.and..not.fields%contains(trim(entry%selector))
            do j=0,choices%size()-1
                valid=valid.and.fields%contains(choices%stringAt(j))
            end do
            call choices%delete()
            call fields%delete()
            call schema%delete()
            if(direct_command(entry))cycle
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
                operation=fields%objectValue(trim(entry%selector))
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

end module test_studio_ai_actions

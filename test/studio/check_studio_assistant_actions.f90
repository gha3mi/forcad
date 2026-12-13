module forcad_test_studio_assistant_actions
    use forunittest, only: unit_tests
    use studio_command_registry, only: command_entry, direct_command, command_context, command_index, command_enabled, command_requires_approval, &
        search_commands, operation_records_edit, local_only, commands
    use qt, only: QJsonObject
    use studio_assistant_local_http, only: valid_local_model_name,local_model_metadata
    use studio_assistant_session, only: assistant_session_t, agent_selection
    use studio_mcp_mailbox, only: mcp_mailbox, read_mcp_response, mcp_response_pending
    use studio_commands, only: fit_scene_command, basis_w_command, validate_multipatch_command, interface_guides_command, generate_mesh_command, &
        patch_colors_command,interface_issues_command
    implicit none
    private
    public :: run_studio_assistant_actions_tests, run_assistant_panel_tests, run_registered_operations_tests

contains

    subroutine run_registered_operations_tests(ut,ti,directory)
        use, intrinsic :: iso_fortran_env, only: int64
        use qt, only: QJsonDocument,QJsonDocument_fromJson,QApplication_processEvents,QThread_msleep
        use studio_assistant, only: append_studio_assistant_mcp_event
        use studio_mcp_bridge, only: bind_studio_mcp,start_studio_mcp,finish_studio_mcp, &
            pending_studio_mcp_approval,decide_studio_mcp_approval
        use studio_mcp_mailbox, only: submit_mcp_request,close_mcp_mailbox,mcp_response_valid
        use studio_state, only: studio_t,initialize_state
        use studio_ui, only: build_ui
        use studio_operations, only: activate_command,execute_operation,prepare_operation,requires_approval
        use studio_document, only: set_document_project_directory
        use studio_edit_history, only: document_undo_stamp
        use studio_single_patch, only: single_patch_count,active_patch_id
        use studio_commands, only: undo_patch_command,geometry_edges_command
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        character(*),parameter :: rectangle='{"command":"model.rectangle","arguments":{"name":"Panel","origin":[0,0,0],"values":[20,40,0]}}'
        type(studio_t),target :: w
        type(QJsonObject) :: args,result
        type(mcp_mailbox) :: mailbox
        character(:),allocatable :: name,error,session,review
        integer(int64) :: before,created
        integer :: initial

        call initialize_state(w)
        call build_ui(w,empty_document=.true.)
        call set_document_project_directory(w%document,directory)
        call w%window%resize(1180,740)
        call w%window%show()
        call QApplication_processEvents()
        before=document_undo_stamp(w%document)
        initial=single_patch_count(2,w%document%patches)

        call issue('{"command":"display.edges","arguments":{"enabled":false}}')
        call check('An explicit switch state reaches the viewport',result%boolValue('ok').and..not.w%geometry_edges)
        call result%delete()
        call issue('{"command":"display.edges","arguments":{"enabled":false}}')
        call check('Repeating a switch is idempotent',result%boolValue('ok').and..not.w%geometry_edges.and..not.result%boolValue('changed',.true.))
        call result%delete()
        args=object('{"enabled":true}')
        call activate_command(w,geometry_edges_command,args,result)
        call check('A native command can set the same state without a history entry',result%boolValue('ok').and.w%geometry_edges.and. &
            document_undo_stamp(w%document)==before)
        call args%delete()
        call result%delete()
        call issue('{"command":"display.edges","arguments":{"enabled":"false"}}')
        call check('Switch inputs must be booleans',.not.result%boolValue('ok').and.w%geometry_edges.and.index(result%stringValue('error'),'enabled')>0)
        call result%delete()
        call issue('{"command":"project.folder"}')
        call check('A local dialog cannot be invoked by name',.not.result%boolValue('ok'))
        call result%delete()
        call issue('{"command":"model.rectangle","arguments":{"op":"box","name":"Panel","origin":[0,0,0],"values":[20,40,5]}}')
        call check('A named operation cannot be overridden by another operation',.not.result%boolValue('ok').and. &
            index(result%stringValue('error'),'op')>0.and.document_undo_stamp(w%document)==before)
        call result%delete()

        name='execute'
        args=object(rectangle)
        call prepare_operation(w,name,args,error)
        call check('Approval receives a validated model step before construction',len(error)==0.and.name=='build_model'.and. &
            args%contains('steps').and.requires_approval(name,args).and.document_undo_stamp(w%document)==before)
        call args%delete()
        call issue(rectangle)
        created=document_undo_stamp(w%document)
        call check('Named rectangle creates one surface',result%boolValue('ok').and.created/=before.and. &
            single_patch_count(2,w%document%patches)==initial+1)
        call result%delete()
        name='execute'
        args=object('{"command":"model.mirror","arguments":{"plane":"XY","preview":true}}')
        call prepare_operation(w,name,args,error)
        call check('A read-only pattern check uses the native approval policy',len(error)==0.and.name=='pattern_selection'.and. &
            .not.requires_approval(name,args))
        call args%delete()
        call issue('{"command":"model.move","arguments":{"offset":[0,0,5]}}')
        call check('Move uses the selected geometry',result%boolValue('ok').and.document_undo_stamp(w%document)/=created)
        call result%delete()
        call activate_command(w,undo_patch_command)
        call check('Native Undo reverts just the named move',document_undo_stamp(w%document)==created)
        call issue('{"command":"knots.insert","arguments":{"axis":"U","value":0.5}}')
        call check('A named knot edit uses the patch handler',result%boolValue('ok').and.document_undo_stamp(w%document)/=created)
        call result%delete()
        call issue('{"command":"model.undo"}')
        call check('One named Undo restores the original surface',result%boolValue('ok').and.document_undo_stamp(w%document)==created)
        call result%delete()
        call issue('{"command":"mesh.generate","arguments":{"cells":[3,4]}}')
        call check('A named mesh operation accepts sizing',result%boolValue('ok').and.document_undo_stamp(w%document)/=created)
        call result%delete()
        args=QJsonObject()
        call args%insert('kind','surface')
        call args%insert('id',active_patch_id(2,w%document%patches))
        call execute_operation(w,'select',args,result)
        call check('Select the meshed surface for export',result%boolValue('ok').and.w%selected_mesh==0)
        call args%delete()
        call result%delete()
        call issue('{"command":"mesh.export","arguments":{"path":"registered-mesh.vtk"}}')
        if(.not.result%boolValue('ok'))error stop 'Mesh export failed: '//result%stringValue('error')
        if(result%stringValue('source')/='mesh')error stop 'Mesh export used the wrong source'
        call check('Export from the source writes the twelve generated quads',exported_quads(directory//'registered-mesh.vtk'))
        call result%delete()
        call issue('{"command":"model.undo"}')
        call check('One Undo removes the mesh',result%boolValue('ok').and.document_undo_stamp(w%document)==created)
        call result%delete()
        call issue('{"command":"model.undo"}')
        call check('One Undo removes the original surface',result%boolValue('ok').and.document_undo_stamp(w%document)==before.and. &
            single_patch_count(2,w%document%patches)==initial)
        call result%delete()
        call bind_studio_mcp(w,append_studio_assistant_mcp_event)
        session=start_studio_mcp(for_assistant=.true.,require_approval=.true.)
        call submit('{"command":"model.rectangle","arguments":{"name":"Incomplete"}}')
        call receive()
        call check('An invalid command is rejected before approval',.not.result%boolValue('ok').and. &
            len(result%stringValue('error'))>0.and.document_undo_stamp(w%document)==before)
        call result%delete()
        call submit(rectangle)
        call wait_for_review()
        call check('Manual review describes the actual construction and keeps the model unchanged', &
            index(review,'Panel')>0.and.document_undo_stamp(w%document)==before)
        call decide_studio_mcp_approval(.false.)
        call receive()
        call check('Denying a named action leaves the document unchanged',result%boolValue('denied').and.document_undo_stamp(w%document)==before)
        call result%delete()
        call submit(rectangle)
        call wait_for_review()
        call decide_studio_mcp_approval(.true.)
        call receive()
        call check('The approved operation commits exactly once',result%boolValue('ok').and. &
            single_patch_count(2,w%document%patches)==initial+1)
        call result%delete()
        call submit('{"command":"model.move","arguments":{"offset":[0,0,5]}}')
        call wait_for_review()
        call activate_command(w,undo_patch_command)
        call decide_studio_mcp_approval(.true.)
        call receive()
        call check('Undo invalidates a pending transform approval',result%boolValue('approval_invalidated').and. &
            document_undo_stamp(w%document)==before)
        call result%delete()
        session=start_studio_mcp(for_assistant=.true.,require_approval=.false.)
        call submit(rectangle)
        call receive()
        call check('Automatic approval performs the same construction',result%boolValue('ok').and. &
            single_patch_count(2,w%document%patches)==initial+1)
        call result%delete()
        call submit('{"command":"model.undo"}')
        call receive()
        call check('Automatically approved edits undo as one step',result%boolValue('ok').and.document_undo_stamp(w%document)==before)
        call result%delete()
        call finish_studio_mcp()
        call w%window%delete()

    contains

        subroutine check(label,passed)
            character(*),intent(in) :: label
            logical,intent(in) :: passed

            call ut%test(ti)%check(name=label,group='studio_operations',res=passed,expected=.true.)
            ti=ti+1
        end subroutine check

        logical function exported_quads(path) result(valid)
            character(*),intent(in) :: path
            character(96) :: line
            character(16) :: keyword
            integer :: unit,ios,cr,count,entries,cells(5,12),types(12)

            open(newunit=unit,file=path,status='old',action='read',iostat=ios)
            if(ios/=0)error stop 'Cannot open the exported mesh'
            do
                read(unit,'(a)',iostat=ios)line
                if(ios/=0)error stop 'Missing VTK CELLS header'
                if(index(line,'CELLS ')==1)exit
            end do
            cr=index(line,achar(13))
            if(cr>0)line(cr:)=' '
            read(line,*,iostat=ios)keyword,count,entries
            if(ios/=0)error stop 'Invalid VTK CELLS header'
            valid=keyword=='CELLS'.and.count==12.and.entries==60
            if(valid)then
                read(unit,*,iostat=ios)cells
                if(ios/=0)error stop 'Missing VTK connectivity'
                read(unit,*,iostat=ios)keyword,count
                if(ios/=0)error stop 'Missing VTK CELL_TYPES header'
                if(keyword/='CELL_TYPES'.or.count/=12)error stop 'Invalid VTK CELL_TYPES header'
                read(unit,*,iostat=ios)types
                if(ios/=0)error stop 'Missing VTK cell types'
                valid=all(cells(1,:)==4).and.all(types==9)
            end if
            close(unit,status='delete')
        end function exported_quads

        function object(json) result(item)
            character(*),intent(in) :: json
            type(QJsonObject) :: item
            type(QJsonDocument) :: doc

            doc=QJsonDocument_fromJson(json)
            item=doc%object()
            call doc%delete()
        end function object

        subroutine submit(json)
            character(*),intent(in) :: json

            error=submit_mcp_request(mailbox,session,'{"tool":"execute","arguments":'//json//'}')
            if(len(error)>0)error stop error
        end subroutine submit

        subroutine wait_for_review()
            integer :: i

            do i=1,500
                call QApplication_processEvents()
                review=pending_studio_mcp_approval()
                if(len(review)>0)return
                call QThread_msleep(10)
            end do
            error stop 'No operation review received'
        end subroutine wait_for_review

        subroutine receive()
            character(:),allocatable :: response
            integer :: i,status

            do i=1,500
                call QApplication_processEvents()
                response=read_mcp_response(mailbox,status)
                if(status/=mcp_response_pending)exit
                call QThread_msleep(10)
            end do
            call close_mcp_mailbox(mailbox)
            if(status/=mcp_response_valid)error stop 'No operation response received'
            result=object(response)
        end subroutine receive

        subroutine issue(json)
            character(*),intent(in) :: json

            args=object(json)
            call execute_operation(w,'execute',args,result)
            call args%delete()
        end subroutine issue
    end subroutine run_registered_operations_tests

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
        call check('Local controls and view changes have no edit history',commands(command_index('project.folder'))%route==local_only.and. &
            .not.operation_records_edit('set_workspace').and.operation_records_edit('mesh').and..not.operation_records_edit('undo'))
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
        use studio_mcp_schema, only: studio_mcp_catalog, studio_mcp_tool_schema,command_input_schema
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
            if(len_trim(entry%op)>0)valid=valid.and..not.fields%contains('op')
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

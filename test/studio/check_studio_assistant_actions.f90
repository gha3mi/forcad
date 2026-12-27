module test_actions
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
    public :: run_studio_assistant_actions_tests, run_assistant_panel_tests, run_registry_tests

contains

    subroutine run_registry_tests(ut,ti,directory)
        use, intrinsic :: iso_fortran_env, only: int64
        use forcad,only: rk
        use qt, only: QJsonDocument,QJsonDocument_fromJson,QApplication_processEvents,QThread_msleep
        use studio_assistant, only: append_studio_assistant_mcp_event
        use studio_mcp_bridge, only: bind_studio_mcp,start_studio_mcp,finish_studio_mcp, &
            pending_studio_mcp_approval,decide_studio_mcp_approval
        use studio_mcp_mailbox, only: submit_mcp_request,close_mcp_mailbox,mcp_response_valid
        use studio_mcp_inspection, only: design_revision
        use studio_state, only: studio_t,initialize_state
        use studio_ui, only: build_ui,invoke_command
        use studio_commands, only: inspect_design_command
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
        type(QJsonObject) :: args,result,reason
        type(mcp_mailbox) :: mailbox
        character(:),allocatable :: name,error,session,review,previous_revision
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
        call mailbox_tests()
        call lighting_operations()
        call source_operations()
        call submit('{"command":"model.rectangle","arguments":{"name":"Incomplete"}}')
        call receive()
        reason=result%objectValue('diagnostic')
        call check('An invalid command is rejected before approval',reason%intValue('code')==2101.and. &
            .not.result%boolValue('ok').and. &
            len(result%stringValue('error'))>0.and.document_undo_stamp(w%document)==before)
        call reason%delete()
        call result%delete()
        call submit(rectangle)
        call wait_for_review()
        call check('Manual review describes the actual construction and keeps the model unchanged', &
            index(review,'Panel')>0.and.document_undo_stamp(w%document)==before)
        call decide_studio_mcp_approval(.false.)
        call receive()
        reason=result%objectValue('diagnostic')
        call check('Denying a named action leaves the document unchanged',reason%intValue('code')==2103.and. &
            result%boolValue('denied').and.document_undo_stamp(w%document)==before)
        call reason%delete()
        call result%delete()
        previous_revision=design_revision(w)
        call submit('{"if_revision":"'//previous_revision//'",'//rectangle(2:))
        call wait_for_review()
        call decide_studio_mcp_approval(.true.)
        call receive()
        call check('The approved operation commits exactly once',result%boolValue('ok').and. &
            result%stringValue('design_revision')==design_revision(w).and. &
            single_patch_count(2,w%document%patches)==initial+1)
        call result%delete()
        args=QJsonObject()
        call args%insert('if_revision',previous_revision)
        call execute_operation(w,'inspect_view',args,result)
        call check('A fresh view of the same project reports the intervening edit',result%boolValue('ok').and. &
            result%boolValue('revision_changed').and.result%stringValue('design_revision')==design_revision(w))
        call result%delete()
        call args%insert('light_offset',1)
        call execute_operation(w,'inspect_view',args,result)
        call check('An outdated lighting page cannot mix revisions',.not.result%boolValue('ok'))
        call result%delete()
        call args%remove('light_offset')
        call args%insert('zoom',2)
        call execute_operation(w,'set_camera',args,result)
        call check('An outdated camera edit is still rejected',.not.result%boolValue('ok'))
        call result%delete()
        call args%delete()
        call check_capture(.true.)
        call material_operations()
        call submit('{"command":"model.move","arguments":{"offset":[0,0,5]}}')
        call wait_for_review()
        call activate_command(w,undo_patch_command)
        call decide_studio_mcp_approval(.true.)
        call receive()
        reason=result%objectValue('diagnostic')
        call check('Undo invalidates a pending transform approval',reason%intValue('code')==2102.and. &
            result%boolValue('approval_invalidated').and. &
            document_undo_stamp(w%document)==before)
        call reason%delete()
        call result%delete()
        session=start_studio_mcp(for_assistant=.true.,require_approval=.false.)
        call submit(rectangle)
        call receive()
        call check('Automatic approval performs the same construction',result%boolValue('ok').and. &
            single_patch_count(2,w%document%patches)==initial+1)
        call result%delete()
        call check_capture(.false.)
        call submit('{"command":"model.undo"}')
        call receive()
        call check('Automatically approved edits undo as one step',result%boolValue('ok').and.document_undo_stamp(w%document)==before)
        call result%delete()
        call linked_operations()
        call lens_operations()
        call project_sessions()
        call finish_studio_mcp()
        call w%window%delete()

    contains

        subroutine check(label,passed)
            character(*),intent(in) :: label
            logical,intent(in) :: passed

            call ut%test(ti)%check(name=label,group='studio_operations',res=passed,expected=.true.)
            ti=ti+1
        end subroutine check

        subroutine mailbox_tests()
            use studio_mcp_mailbox, only: max_mcp_request_bytes,max_mcp_response_bytes,read_request,publish_response, &
                request_file,retract_mcp_request,mcp_request_claimed
            character(*),parameter :: prefix='{"tool":"inspect","arguments":{"value":"é',suffix='"}}'
            character(*),parameter :: escaped='é"'
            character(:),allocatable :: payload,response,detail
            type(QJsonObject) :: report
            integer :: delta,length,status
            logical :: valid

            valid=.true.
            do delta=-1,1
                length=max_mcp_request_bytes+delta
                ! Fill the JSON string in place without multi-megabyte stack temporaries.
                allocate(character(length)::payload)
                payload(:)=prefix
                payload(length-len(suffix)+1:)=suffix
                error=submit_mcp_request(mailbox,session,payload)
                if(delta>0)then
                    valid=valid.and.len(error)>0.and.mailbox%directory_fd<0
                else
                    if(len(error)>0)error stop error
                    call read_request(mailbox%directory_fd,request_file,response)
                    valid=valid.and.len(response)==length.and.response==payload
                end if
                deallocate(payload)
                call close_mcp_mailbox(mailbox)
            end do
            call check('Tool requests respect the 4 MiB byte boundary including UTF-8',valid)

            error=submit_mcp_request(mailbox,session,'{}'//achar(0)//'{}')
            call check('Embedded NUL cannot hide part of a tool request',len(error)>0.and.mailbox%directory_fd<0)
            call close_mcp_mailbox(mailbox)

            ! Reuse one padded string for all reply sizes, including the oversized denial.
            allocate(character(max_mcp_response_bytes+1)::detail)
            detail(:)=escaped
            valid=.true.
            do delta=-1,1
                call submit(rectangle)
                report=QJsonObject()
                call report%insert('ok',.true.)
                call report%insert('design_revision','1/2/3/mm')
                call report%insert('text',escaped)
                length=max_mcp_response_bytes+delta
                response=report%toJson(.true.)
                call report%insert('text',detail(:len(escaped)+length-len(response)))
                call publish_response(mailbox%directory_fd,report,.true.)
                call read_mcp_response(mailbox,response,status)
                call close_mcp_mailbox(mailbox)
                if(status/=mcp_response_valid)error stop 'No bounded tool reply received'
                if(delta<=0)then
                    valid=valid.and.len(response)==length.and.response==report%toJson(.true.)
                else
                    result=object(response)
                    valid=valid.and.len(response)<length.and.result%boolValue('ok').and.result%boolValue('committed').and. &
                        result%boolValue('details_omitted').and.result%stringValue('design_revision')=='1/2/3/mm'.and. &
                        index(result%stringValue('message'),'Do not repeat')>0.and..not.result%contains('text')
                    call result%delete()
                end if
                call report%delete()
            end do
            call check('An escaped reply over 256 KiB keeps the committed edit and revision without partial JSON',valid)

            call submit(rectangle)
            report=QJsonObject()
            call report%insert('ok',.false.)
            call report%insert('denied',.true.)
            call report%insert('error',detail)
            call publish_response(mailbox%directory_fd,report,.false.)
            call report%delete()
            call read_mcp_response(mailbox,response,status)
            call close_mcp_mailbox(mailbox)
            result=object(response)
            call check('A large error remains a denial with a bounded message',status==mcp_response_valid.and. &
                .not.result%boolValue('ok').and.result%boolValue('denied').and.result%boolValue('details_omitted').and. &
                len(result%stringValue('error'))>0.and.len(response)<max_mcp_response_bytes)
            call result%delete()

            call submit(rectangle)
            call retract_mcp_request(mailbox)
            call QThread_msleep(100)
            call QApplication_processEvents()
            call check('A cancelled queued request cannot reach the design',.not.mcp_request_claimed(mailbox).and. &
                document_undo_stamp(w%document)==before.and.len(pending_studio_mcp_approval())==0)
            call close_mcp_mailbox(mailbox)
            call submit(rectangle)
            call wait_for_review()
            call retract_mcp_request(mailbox)
            call decide_studio_mcp_approval(.true.)
            call wait_for_revocation()
            call check('Cancelling a review before the decision leaves no pending edit', &
                len(pending_studio_mcp_approval())==0.and.document_undo_stamp(w%document)==before)
        end subroutine mailbox_tests

        subroutine project_sessions()
            use studio_ui, only: activate_project_tab,new_studio_project
            use studio_platform_files, only: temporary_private_directory,replace_file,create_private_directory, &
                studio_platform,platform_windows
            use studio_mcp_mailbox, only: mcp_request_waiting
            type(mcp_mailbox) :: queued
            character(:),allocatable :: folder,prior_session,replacement
            integer(int64) :: original,blank,old_ticket,ticket
            integer :: first_tab,new_tab

            call new_studio_project(w,directory)
            first_tab=w%project_tabs%active
            if(first_tab<1)error stop 'No active tab in the Assistant fixture'
            original=document_undo_stamp(w%document)
            session=start_studio_mcp(for_assistant=.true.,require_approval=.true.)
            call submit('{"command":"project.new","arguments":{"new_tab":true}}')
            call wait_for_review()
            error=submit_mcp_request(queued,session,'{"tool":"execute","arguments":'//rectangle//'}')
            if(len(error)>0)error stop error
            call decide_studio_mcp_approval(.true.)
            call receive()
            new_tab=w%project_tabs%active
            blank=document_undo_stamp(w%document)
            call check('An approved new tab in the assigned folder keeps the turn active',result%boolValue('ok').and. &
                result%boolValue('assistant_session_current').and.new_tab/=first_tab)
            call result%delete()
            call receive_response(queued)
            call check('A request queued before the tab change cannot edit the new project',.not.result%boolValue('ok').and. &
                index(result%stringValue('error'),'queued')>0.and.document_undo_stamp(w%document)==blank)
            call result%delete()

            call submit(rectangle)
            call wait_for_review()
            call decide_studio_mcp_approval(.true.)
            call activate_project_tab(w,first_tab)
            if(w%project_tabs%active/=first_tab.or.first_tab==new_tab)error stop 'The Assistant fixture did not switch tabs'
            call wait_for_revocation()
            call check('A manual tab change revokes an approved edit before dispatch',w%project_tabs%active==first_tab.and. &
                document_undo_stamp(w%document)==original)

            call activate_project_tab(w,new_tab)
            folder=temporary_private_directory(directory,'project.')
            if(len(folder)==0)error stop 'Could not create an isolated project folder'
            call set_document_project_directory(w%document,folder)
            session=start_studio_mcp(for_assistant=.true.,require_approval=.true.)
            call submit(rectangle)
            call wait_for_review()
            review=pending_studio_mcp_approval(old_ticket)
            call decide_studio_mcp_approval(.true.,old_ticket)
            ! Keep the live mailbox and document intact while changing the project folder.
            if(studio_platform()==platform_windows)then
                ! Windows prevents moving a directory with open child handles.
                replacement=temporary_private_directory(directory,'project.')
                if(len(replacement)==0.or.replacement==folder)error stop 'Could not create a second project folder'
                call set_document_project_directory(w%document,replacement)
            else
                if(replace_file(folder,folder//'-old')/=0)error stop 'Could not move the original project folder'
                if(.not.create_private_directory(folder))error stop 'Could not replace the project folder'
                if(replace_file(folder//'-old/.forcad',folder//'/.forcad')/=0)error stop 'Could not preserve the mailbox'
            end if
            if(.not.mcp_request_waiting(mailbox))error stop 'The folder change lost the pending mailbox'
            call wait_for_revocation()
            call check('Changing the assigned project folder invalidates approval',document_undo_stamp(w%document)==blank)

            session=start_studio_mcp(for_assistant=.true.,require_approval=.true.)
            call submit(rectangle)
            call wait_for_review()
            call decide_studio_mcp_approval(.true.,old_ticket)
            review=pending_studio_mcp_approval(ticket)
            call check('An old approval ticket cannot authorize a new request',ticket/=old_ticket.and.ticket>0.and.len(review)>0)
            prior_session=session
            session=start_studio_mcp(for_assistant=.true.,require_approval=.false.)
            if(mcp_request_waiting(mailbox))error stop 'The previous approval is still pending'
            call close_mcp_mailbox(mailbox)
            call submit('{"command":"design.inspect"}')
            call receive()
            call check('A new automatic turn cannot inherit an earlier request',session/=prior_session.and. &
                result%boolValue('ok').and.document_undo_stamp(w%document)==blank)
            call result%delete()
        end subroutine project_sessions

        subroutine wait_for_revocation()
            use studio_mcp_mailbox, only: mcp_request_waiting,mcp_request_claimed
            integer :: i

            do i=1,500
                call QApplication_processEvents()
                if(.not.mcp_request_waiting(mailbox))exit
                call QThread_msleep(10)
            end do
            if(mcp_request_waiting(mailbox).or.mcp_request_claimed(mailbox))error stop 'An obsolete approval was not revoked'
            call close_mcp_mailbox(mailbox)
        end subroutine wait_for_revocation


        subroutine check_capture(reviewed)
            use, intrinsic :: iso_c_binding, only: c_int
            use studio_platform_files, only: current_directory,remove_child
            use studio_mcp_mailbox, only: mcp_request_waiting,capture_file,mcp_request_claimed,retract_mcp_request
            logical,intent(in) :: reviewed
            character(:),allocatable :: path
            logical :: exists,held,removed
            integer(int64) :: stamp

            stamp=document_undo_stamp(w%document)
            path=directory//'settled.png'
            ! Hold the refinement timer across one mailbox poll, independent of CPU speed.
            if(reviewed)then
                call submit('{"command":"project.screenshot","arguments":{"path":"settled.png"}}')
                call wait_for_review()
                call decide_studio_mcp_approval(.true.)
            else
                error=submit_mcp_request(mailbox,session,'{"tool":"export_file","arguments":{"path":"settled.png"}}')
                if(len(error)>0)error stop error
            end if
            call w%display_cache%timer%start(60000)
            call QThread_msleep(100)
            call QApplication_processEvents()
            inquire(file=path,exist=exists)
            held=mcp_request_waiting(mailbox,capture_file).and..not.mcp_request_claimed(mailbox)
            call w%display_cache%timer%stop()
            call receive()
            call check(trim(merge('Reviewed ','Automatic',reviewed))//' capture waits for refinement and leaves Undo unchanged', &
                held.and..not.exists.and.result%boolValue('ok').and.document_undo_stamp(w%document)==stamp)
            call result%delete()
            if(remove_child(current_directory,path,0_c_int)/=0)error stop 'Could not remove the test screenshot'

            if(reviewed)return
            call w%display_cache%timer%start(60000)
            error=submit_mcp_request(mailbox,session,'{"tool":"export_file","arguments":{"path":"settled.png"}}')
            if(len(error)>0)error stop error
            call QThread_msleep(100)
            call QApplication_processEvents()
            held=mcp_request_waiting(mailbox,capture_file)
            call retract_mcp_request(mailbox,removed)
            call close_mcp_mailbox(mailbox)
            call w%display_cache%timer%stop()
            call QThread_msleep(100)
            call QApplication_processEvents()
            inquire(file=path,exist=exists)
            call check('Cancelling a capture waiting for a frame prevents a late export',held.and.removed.and..not.exists)
        end subroutine check_capture

        subroutine source_operations()
            use qt,only: QJsonArray
            use studio_lights,only: light_count
            character(*),parameter :: prefix='{"command":"display.lighting","arguments":'
            type(QJsonArray) :: page
            type(QJsonObject) :: report,source,expressions
            integer(int64) :: stamp
            logical :: valid

            call submit(prefix//'{"action":"create","name":"Panel","kind":"spot","inner":40,"outer":10}}')
            call receive()
            call check('An invalid spot cone is rejected before approval',.not.result%boolValue('ok').and. &
                len(result%stringValue('error'))>0.and.document_undo_stamp(w%document)==before)
            call result%delete()
            call submit(prefix//'{"action":"create","name":"Panel","kind":"rectangle","camera_relative":true,'// &
                '"shadows":true,"samples":9,"casters":"surfaces+meshes","receivers":"volumes","tolerance":"1 / 100",'// &
                '"intensity":"2 * 5","temperature":3200,"width":20,"height":40,"z":5}}')
            call wait_for_review()
            call check('Review names the emitter and its requested expression before applying it', &
                index(review,'Panel')>0.and.index(review,'2 * 5')>0.and.light_count(w%document%scene%lights)==0)
            call check('Review shows shadow controls before applying them',index(review,'Samples 9')>0.and. &
                index(review,'surfaces+meshes')>0.and.index(review,'Tolerance')>0)
            call decide_studio_mcp_approval(.true.)
            call receive()
            stamp=document_undo_stamp(w%document)
            source=result%objectValue('source')
            expressions=source%objectValue('expressions')
            call check('Assistant returns the shadow budget, masks and tolerance expression',source%boolValue('shadows').and. &
                source%intValue('samples')==9.and.source%stringValue('casters')=='surfaces+meshes'.and. &
                source%stringValue('receivers')=='volumes'.and.expressions%stringValue('tolerance')=='1 / 100'.and. &
                abs(source%doubleValue('tolerance')-0.01_rk)<1e-10_rk)
            call check('A source edit returns the original expression and evaluated intensity',result%boolValue('ok').and. &
                result%boolValue('changed').and.result%intValue('id')==1.and.stamp/=before.and.source%boolValue('camera_relative') &
                .and.expressions%stringValue('intensity')=='2 * 5'.and.abs(source%doubleValue('intensity')-10)<1e-10_rk)
            call expressions%delete()
            call source%delete()
            call result%delete()
            call issue(prefix//'{"action":"edit","id":1,"temperature":400}}')
            call check('Invalid Kelvin leaves the previous lighting and history intact', &
                .not.result%boolValue('ok').and.document_undo_stamp(w%document)==stamp)
            call result%delete()
            call submit(prefix//'{"action":"edit","id":1,"samples":257}}')
            call receive()
            call check('A shadow budget beyond 256 is rejected before approval',.not.result%boolValue('ok').and. &
                len(result%stringValue('error'))>0.and.document_undo_stamp(w%document)==stamp)
            call result%delete()
            call issue(prefix//'{"action":"edit","id":1,"r":0.2,"intensity":6,"visible":false,"tolerance":0}}')
            source=result%objectValue('source')
            call check('Literal source fields replace linked values and RGB switches off temperature', &
                result%boolValue('ok').and..not.source%boolValue('visible').and..not.source%contains('expressions') &
                .and.source%doubleValue('temperature')==0.and.source%doubleValue('intensity')==6)
            call source%delete()
            call result%delete()
            call issue(prefix//'{"action":"create","name":"Beam","kind":"spot","outer":55}}')
            valid=result%boolValue('ok')
            call result%delete()
            args=object('{"light_offset":1,"light_limit":1}')
            call execute_operation(w,'inspect_view',args,result)
            report=result%objectValue('lighting')
            page=report%arrayValue('sources')
            source=page%objectAt(0)
            call check('Inspect view pages through the project light sources',valid.and.result%boolValue('ok').and. &
                page%size()==1.and.source%stringValue('name')=='Beam'.and.report%intValue('source_count')==2)
            call source%delete()
            call page%delete()
            call report%delete()
            call result%delete()
            call args%delete()
            call issue(prefix//'{"action":"remove","id":1}}')
            call check('Removing an emitter preserves other project lights',result%boolValue('ok').and. &
                light_count(w%document%scene%lights)==1)
            call result%delete()
            call activate_command(w,undo_patch_command)
            valid=light_count(w%document%scene%lights)==2
            call activate_command(w,undo_patch_command)
            call activate_command(w,undo_patch_command)
            valid=valid.and.document_undo_stamp(w%document)==stamp
            call activate_command(w,undo_patch_command)
            call check('One Undo per source edit restores the exact starting state',valid.and. &
                document_undo_stamp(w%document)==before.and.light_count(w%document%scene%lights)==0)
            call submit(prefix//'{"action":"environment","image":42}}')
            call receive()
            call check('An unavailable panorama is rejected before approval',.not.result%boolValue('ok').and. &
                document_undo_stamp(w%document)==before)
            call result%delete()
            call submit(prefix//'{"action":"environment","enabled":true,"background":true,"specular":true,"image":0,'// &
                '"sun":true,"external_sun":true,"diameter":0.5,"sun_intensity":100,"zenith_b":"1/2","rotation":25}}')
            call wait_for_review()
            call check('Review shows sky parameters before approval',index(review,'environment')>0.and. &
                index(review,'1/2')>0.and.document_undo_stamp(w%document)==before)
            call decide_studio_mcp_approval(.true.)
            call receive()
            source=result%objectValue('environment')
            expressions=source%objectValue('expressions')
            call check('Assistant returns evaluated sky settings and links',result%boolValue('ok').and. &
                result%boolValue('changed').and.expressions%stringValue('zenith_b')=='1/2'.and. &
                abs(source%doubleValue('zenith_b')-0.5_rk)<1e-10_rk.and.source%boolValue('external_sun'))
            call expressions%delete()
            call source%delete()
            call result%delete()
            args=object('{}')
            call execute_operation(w,'inspect_view',args,result)
            report=result%objectValue('lighting')
            source=report%objectValue('environment')
            call check('Environment inspection separates background and lighting without file data', &
                source%boolValue('background').and.source%boolValue('specular').and..not.source%boolValue('diffuse').and. &
                source%contains('available_image').and..not.source%contains('path').and..not.source%contains('pixels'))
            call source%delete()
            call report%delete()
            call result%delete()
            call args%delete()
            call activate_command(w,undo_patch_command)
            call check('One Undo restores all environment controls',document_undo_stamp(w%document)==before.and. &
                .not.w%document%scene%lights%environment%value%enabled)
        end subroutine

        subroutine lens_operations()
            use studio_progressive, only: output_active
            use studio_mcp_arguments, only: vector_arg
            use studio_state, only: dp
            character(76),parameter :: invalid(*)=[character(76)::'{"focal_length_mm":24,"fov_degrees":60}', &
                '{"eye":[1,2,3]}','{"sensor_width_mm":0}','{"fov_degrees":180}', &
                '{"samples":9,"projection":"perspective"}','{"bounces":1,"occlusion_radius":1}', &
                '{"trace":"start","samples":0}','{"trace":"start","bounces":1,"occlusion_radius":1}', &
                '{"trace":"start","projection":"orthographic"}','{"trace":"stop","seed":1}', &
                '{"eye":[0,0,3],"target":[0,0,1],"up":[0,0,2]}']
            type(QJsonObject) :: camera
            real(dp) :: eye(3),target(3),up(3)
            integer(int64) :: stamp
            integer :: i
            logical :: valid,render

            stamp=document_undo_stamp(w%document)
            call issue('{"command":"camera.lens","arguments":{"projection":"perspective","sensor_width_mm":36,'// &
                '"fov_degrees":90,"eye":[10,20,60],"target":[10,20,0],"up":[0,1,0]}}')
            camera=result%objectValue('camera')
            call check('The camera command sets projection and derives focal length from the horizontal angle', &
                result%boolValue('ok').and.camera%stringValue('projection')=='perspective'.and. &
                abs(camera%doubleValue('focal_length_mm')-18)<1e-10_dp)
            call camera%delete()
            call result%delete()
            args=QJsonObject()
            call execute_operation(w,'inspect_view',args,result)
            call args%delete()
            camera=result%objectValue('camera')
            valid=vector_arg(camera,'eye',eye)
            valid=vector_arg(camera,'target',target).and.valid
            valid=vector_arg(camera,'up',up).and.valid
            call check('Inspect view reports the same World eye, target and normalized up vector',valid.and. &
                norm2(eye-[10,20,60])<1e-10_dp.and.norm2(target-[10,20,0])<1e-10_dp.and.norm2(up-[0,1,0])<1e-10_dp)
            call camera%delete()
            call result%delete()
            valid=.true.
            do i=1,size(invalid)
                call issue('{"command":"camera.lens","arguments":'//trim(invalid(i))//'}')
                valid=valid.and..not.result%boolValue('ok')
                call result%delete()
            end do
            call check('Invalid camera poses and conflicting lens inputs leave the viewport intact', &
                valid.and.w%lens%perspective.and.abs(w%lens%focal-18)<1e-10_dp.and.norm2(w%lens%target-[10,20,0])<1e-10_dp)
            call issue('{"command":"camera.lens","arguments":{"focal_length_mm":36}}')
            camera=result%objectValue('camera')
            call check('Changing focal length retains the sensor width and recalculates the field of view', &
                result%boolValue('ok').and.abs(camera%doubleValue('sensor_width_mm')-36)<1e-10_dp.and. &
                abs(camera%doubleValue('fov_degrees')-53.130102354156_dp)<1e-10_dp)
            call camera%delete()
            call result%delete()
            render=w%display%render
            w%display%render=.false.
            call issue('{"command":"camera.lens","arguments":{"trace":"start"}}')
            call check('Assistant tracing respects the Render toggle',.not.result%boolValue('ok').and..not.output_active(w))
            call result%delete()
            w%display%render=.true.
            call issue('{"command":"camera.lens","arguments":{"samples":3,"seed":51}}')
            camera=result%objectValue('camera')
            call check('Still image settings can change without starting a render',result%boolValue('ok').and. &
                .not.output_active(w).and.camera%intValue('samples')==3.and.camera%intValue('seed')==51)
            call camera%delete()
            call result%delete()
            call issue('{"command":"camera.lens","arguments":{"trace":"start","bounces":2}}')
            camera=result%objectValue('camera')
            call check('Assistant schedules the same still image as Camera lens',result%boolValue('ok').and. &
                camera%stringValue('trace_state')=='preparing'.and.camera%intValue('seed')==51.and.w%output_settings%bounces==2)
            call camera%delete()
            call result%delete()
            call issue('{"command":"camera.lens","arguments":{"trace":"stop"}}')
            camera=result%objectValue('camera')
            call check('Assistant stop cancels pending output',result%boolValue('ok').and.camera%stringValue('trace_state')=='idle')
            call camera%delete()
            call result%delete()
            w%display%render=render
            call issue('{"command":"camera.lens","arguments":{"projection":"orthographic"}}')
            call check('Camera edits and projection changes stay out of Undo', &
                result%boolValue('ok').and..not.w%lens%perspective.and.document_undo_stamp(w%document)==stamp)
            call result%delete()
        end subroutine

        subroutine lighting_operations()
            use studio_mcp_arguments, only: vector_arg
            use studio_state, only: dp
            use studio_display_cache, only: viewport_light_cache
            use forcad_raster, only: raster_light
            character(*),parameter :: update='{"command":"display.color","arguments":'// &
                '{"action":"lighting","direction":[0,3,4],"intensity":0.5,"exposure":-1.25,'// &
                '"hdr":true,"transfer":"linear","white_balance":[1.25,1,0.5],"compression":0.4}}'
            character(96),parameter :: invalid(*)=[character(96)::'{"action":"lighting"}','{"direction":[0,1,0]}', &
                '{"action":"lighting","light_type":"camera","range":1}','{"action":"lighting","unit":"mm","exposure":1}', &
                '{"action":"lighting","light_type":"point","direction":[1,0,0]}','{"action":"lighting","range":0}', &
                '{"action":"lighting","direction":[1,0,0],"range":1}','{"action":"lighting","position":[1,2]}', &
                '{"action":"lighting","direction":[0,1]}','{"action":"lighting","exposure":9}', &
                '{"action":"lighting","compression":1.1}','{"action":"lighting","hdr":false,"transfer":"linear"}', &
                '{"action":"lighting","transfer":"off"}','{"action":"lighting","white_balance":[1,-1,1]}', &
                '{"action":"lighting","hdr":true,"reset":true}','{"action":"lighting","white_balance":[1,1]}', &
                '{"action":"lighting","intensity":-0.1}','{"action":"lighting","reset":true,"intensity":1}', &
                '{"action":"lighting","exposure":1,"name":"Body"}','{"action":"lighting","face":2,"reset":true}', &
                '{"action":"lighting","intensity":1,"opacity":0}','{"action":"assign","name":"Panel","reset":true}']
            type(QJsonObject) :: lighting,warnings
            type(viewport_light_cache),allocatable :: previous
            type(raster_light) :: defaults
            integer(int64) :: stamp
            real(dp) :: direction(3)
            integer :: i
            logical :: refused,valid

            refused=.true.
            do i=1,size(invalid)
                name='set_material'
                args=object(trim(invalid(i)))
                call prepare_operation(w,name,args,error)
                refused=refused.and.len(error)>0
                call args%delete()
            end do
            call check('Mixed or out-of-range lighting inputs fail before approval',refused)
            call submit(update)
            call wait_for_review()
            call check('Project lighting requires approval even with no geometry selected',index(review,'Project lighting')>0.and. &
                index(review,'-1.25')>0.and.index(review,'HDR')>0.and.document_undo_stamp(w%document)==before)
            call decide_studio_mcp_approval(.true.)
            call receive()
            stamp=document_undo_stamp(w%document)
            lighting=result%objectValue('lighting')
            valid=vector_arg(lighting,'direction',direction)
            call check('One lighting edit resolves the camera-space direction',result%boolValue('ok').and.stamp/=before.and. &
                valid.and.maxval(abs(direction-[0.0_dp,0.6_dp,0.8_dp]))<1e-10_dp)
            call lighting%delete()
            call result%delete()
            args=QJsonObject()
            call move_alloc(w%display_cache%lights,previous)
            allocate(w%display_cache%lights)
            w%display_cache%lights%unsupported_boundary=.true.
            call execute_operation(w,'inspect_view',args,result)
            call move_alloc(previous,w%display_cache%lights)
            warnings=result%objectValue('last_frame_warnings')
            lighting=result%objectValue('lighting')
            call check('Inspect view reports exposure, light strength and the last frame boundary warning', &
                result%boolValue('ok').and.warnings%contains('boundary').and..not.warnings%contains('visibility').and. &
                abs(lighting%doubleValue('exposure')+1.25_dp)<1e-10_dp.and.abs(lighting%doubleValue('intensity')-0.5_dp)<1e-10_dp)
            call warnings%delete()
            valid=vector_arg(lighting,'white_balance',direction)
            call check('Inspect view reports project HDR output',valid.and.lighting%boolValue('hdr').and. &
                lighting%stringValue('transfer')=='linear'.and.abs(lighting%doubleValue('compression')-0.4_dp)<1e-10_dp.and. &
                maxval(abs(direction-[1.25_dp,1.0_dp,0.5_dp]))<1e-10_dp)
            call args%delete()
            call lighting%delete()
            call result%delete()
            call issue('{"command":"display.color","arguments":{"action":"lighting","direction":[0,0,0]}}')
            call check('A zero light direction leaves the project unchanged',.not.result%boolValue('ok').and. &
                document_undo_stamp(w%document)==stamp)
            call result%delete()
            args=object('{"action":"lighting","reset":true}')
            call execute_operation(w,'set_material',args,result)
            lighting=result%objectValue('lighting')
            valid=vector_arg(lighting,'direction',direction)
            call check('Lighting reset is independent of material overrides',result%boolValue('ok').and.valid.and. &
                maxval(abs(direction-defaults%direction))<1e-10_dp.and.abs(lighting%doubleValue('exposure')-defaults%exposure)<1e-10_dp)
            call lighting%delete()
            call args%delete()
            call result%delete()
            call activate_command(w,undo_patch_command)
            valid=document_undo_stamp(w%document)==stamp.and.abs(w%document%scene%light%exposure+1.25_dp)<1e-10_dp.and. &
                w%document%scene%light%hdr.and.abs(w%document%scene%light%compression-0.4_dp)<1e-10_dp
            call activate_command(w,undo_patch_command)
            call check('Lighting and its reset each take one Undo',valid.and.document_undo_stamp(w%document)==before)
            call issue('{"command":"display.color","arguments":{"action":"lighting","position":[1,2,3],"range":5,'// &
                '"frame":{"origin":[10,20,30],"x_direction":[1,0,0],"z_direction":[0,-1,0]}}}')
            lighting=result%objectValue('lighting')
            valid=vector_arg(lighting,'position',direction)
            call check('A point light resolves the supplied frame into world coordinates',result%boolValue('ok').and.valid.and. &
                lighting%stringValue('light_type')=='point'.and.abs(lighting%doubleValue('range')-5)<1e-10_dp.and. &
                maxval(abs(direction-[11,17,32]))<1e-10_dp)
            call lighting%delete()
            call result%delete()
            call activate_command(w,undo_patch_command)
            call check('Undo restores camera lighting',document_undo_stamp(w%document)==before.and..not.w%document%scene%light%point)
        end subroutine lighting_operations

        subroutine material_operations()
            use studio_scene,only: get_studio_material
            character(*),parameter :: finish='{"command":"display.color","arguments":'// &
                '{"rgb":[45,92,107],"opacity":192,"metallic":100,"roughness":25}}'
            character(90),parameter :: invalid(*)=[character(90)::'{}','{"metallic":-1}','{"roughness":101}', &
                '{"metallic":2.5}','{"reset":false}','{"reset":true,"roughness":20}','{"reset":true,"face":7}', &
                '{"action":"create"}','{"action":"edit","name":"Panel"}','{"action":"detach","opacity":0}', &
                '{"action":"assign","name":"Panel","roughness":15}','{"face":1,"opacity":255}', &
                '{"specular":80}','{"action":"assign","name":"Panel","albedo":false}', &
                '{"action":"edit","name":"Panel","anisotropy":-1}','{"action":"create","name":"Panel","clearcoat":101}', &
                '{"reflection":100}','{"action":"assign","name":"Panel","transmission":1}', &
                '{"action":"edit","name":"Panel","reflection":101}','{"action":"edit","name":"Panel","transmission":-1}', &
                '{"action":"edit","name":"Panel","ior":0.99}','{"action":"create","name":"Panel","ior":4.1}', &
                '{"action":"edit","name":"Panel","absorption_distance":-1}','{"action":"edit","name":"P","tint_red":101}', &
                '{"action":"edit","name":"Panel","absorption_distance":1e13}','{"action":"edit","name":"P","tint_blue":-1}', &
                '{"action":"edit","name":"Panel","boundary":"open"}','{"action":"edit","name":"Panel","ray_depth":1.5}', &
                '{"action":"edit","name":"Panel","ray_depth":0}','{"action":"edit","name":"Panel","ray_depth":9}', &
                '{"action":"bind","name":"Panel","channel":"ray_depth","parameter":1}', &
                '{"action":"edit","name":"Panel","height_scale":-1}','{"action":"edit","name":"Panel","opacity_scale":100.1}', &
                '{"action":"edit","name":"Panel","normal_channel":"red"}','{"action":"edit","name":"P","roughness_channel":"rgb"}', &
                '{"action":"edit","name":"Panel","emission_channel":"alpha"}','{"action":"edit","name":"P","albedo":1}', &
                '{"action":"bind","name":"Panel","channel":"normal_channel","parameter":1}', &
                '{"action":"rename","name":"Panel"}','{"action":"rename","name":"Panel","new_name":""}', &
                '{"action":"rename","name":"Panel","new_name":"Body","face":4}','{"action":"create","name":"A","new_name":"B"}', &
                '{"action":"texture","name":"Panel","field":"u","texture_id":1}', &
                '{"action":"texture","name":"Panel","texture_id":0,"repeat":false}', &
                '{"action":"texture","name":"Panel","projection":"uv","frame":"World"}', &
                '{"action":"texture","name":"Panel","projection":"uvw","field":"w","repeat":false}', &
                '{"action":"texture","name":"Panel","projection":"uvw","scale":[1,1]}', &
                '{"action":"texture","name":"Panel","projection":"uvw","texture_id":1}', &
                '{"action":"texture","name":"Panel","projection":"uvw","working_frame":true}', &
                '{"action":"texture","name":"A","projection":"uv","patch_local":true}', &
                '{"action":"texture","name":"A","projection":"uvw","patch_local":false}', &
                '{"action":"texture","name":"A","projection":"box","patch_local":true,"frame":"World"}', &
                '{"action":"texture","name":"A","projection":"box","patch_local":true,"working_frame":true}', &
                '{"action":"texture","name":"A","projection":"box","anchor_patch":3}', &
                '{"action":"texture","name":"A","projection":"uv","multipatch_id":1}', &
                '{"action":"texture","name":"A","projection":"box","multipatch_id":1,"patch_local":true}', &
                '{"action":"texture","name":"A","projection":"box","multipatch_id":1,"frame":"World"}', &
                '{"action":"bind","name":"Panel","channel":"roughness"}', &
                '{"action":"bind","name":"Panel","channel":"rgb","parameter":1}']
            type(QJsonObject) :: selection
            integer(int64) :: initial_stamp,finish_stamp,partial_stamp
            integer :: i,id,rgb(3),opacity,metallic,roughness
            logical :: refused

            id=active_patch_id(2,w%document%patches)
            initial_stamp=document_undo_stamp(w%document)
            refused=.true.
            do i=1,size(invalid)
                name='set_material'
                args=object(trim(invalid(i)))
                call prepare_operation(w,name,args,error)
                refused=refused.and.len(error)>0
                call args%delete()
            end do
            call check('An invalid material action or field fails before review',refused)
            name='set_material'
            args=object('{"retry_of":0,"opacity":192}')
            call prepare_operation(w,name,args,error)
            call check('A correction requires a positive result reference',len(error)>0.and.index(error,'retry_of')>0)
            call args%delete()
            call submit('{"retry_of":1,'//finish(2:))
            call wait_for_review()
            call check('Review shows finish percentages before the edit',index(review,'100%')>0.and.index(review,'25%')>0.and. &
                document_undo_stamp(w%document)==initial_stamp)
            call decide_studio_mcp_approval(.true.)
            call receive()
            finish_stamp=document_undo_stamp(w%document)
            selection=result%objectValue('selection')
            call check('Approved edits expose finish percentages',result%boolValue('ok').and.result%boolValue('changed').and. &
                finish_stamp/=initial_stamp.and.selection%intValue('metallic')==100.and.selection%intValue('roughness')==25)
            call selection%delete()
            call result%delete()
            call issue(finish)
            call check('Repeating a finish adds no Undo',result%boolValue('ok').and..not.result%boolValue('changed',.true.).and. &
                document_undo_stamp(w%document)==finish_stamp)
            call result%delete()
            args=object('{"roughness":0}')
            call execute_operation(w,'set_material',args,result)
            call args%delete()
            partial_stamp=document_undo_stamp(w%document)
            call get_studio_material(w%document%scene,2,id,rgb,opacity,metallic,roughness)
            call check('Roughness preserves omitted fields',result%boolValue('ok').and.partial_stamp/=finish_stamp.and. &
                roughness==0.and.metallic==100.and.opacity==192.and.all(rgb==[45,92,107]))
            call result%delete()
            call issue('{"command":"display.color","arguments":{"reset":true}}')
            selection=result%objectValue('selection')
            call check('Reset removes finish overrides',result%boolValue('ok').and.result%boolValue('changed').and. &
                selection%intValue('opacity')==255.and..not.selection%contains('metallic').and..not.selection%contains('roughness'))
            call selection%delete()
            call result%delete()
            call activate_command(w,undo_patch_command)
            call get_studio_material(w%document%scene,2,id,rgb,opacity,metallic,roughness)
            call check('Undo restores color, opacity and finish',document_undo_stamp(w%document)==partial_stamp.and. &
                roughness==0.and.metallic==100.and.opacity==192.and.all(rgb==[45,92,107]))
            call activate_command(w,undo_patch_command)
            call activate_command(w,undo_patch_command)
            call check('Undo of both edits returns to the original surface',document_undo_stamp(w%document)==initial_stamp)
        end subroutine material_operations

        subroutine parameter_operations()
            use studio_document, only: studio_document_t
            use studio_project_file, only: save_project_document,open_project_document
            use qt, only: QTableWidgetItem,QHeaderView,QLineEdit,QKeyEvent,QEvent_KeyPress,Qt_Key_Return,Qt_Key_Tab,QCoreApplication_sendEvent
            type(QLineEdit) :: field
            type(QKeyEvent) :: event
            logical :: delivered
            type(QHeaderView) :: header
            type(studio_document_t) :: loaded
            type(QTableWidgetItem) :: cell
            character(:),allocatable :: revision,path,formula
            character(*),parameter :: start='{"command":"design.edit","arguments":{"design_revision":"'
            real(rk) :: x
            integer(int64) :: stamp,initial_stamp
            integer :: i

            call invoke_command(w,inspect_design_command)
            call QApplication_processEvents()
            stamp=document_undo_stamp(w%document)
            initial_stamp=stamp
            associate(v=>w%parameters,c=>w%document%patches)
                call check('Model parameters are available before geometry',v%page%isVisible().and.v%creating)
                cell=v%table%item(0,0)
                call cell%setText('Pitch')
                call v%fx%setCurrentIndex(1)
                call QApplication_processEvents()
                call v%table%findChild('studioExpression',field)
                if(field%isNull())error stop 'Expected a new expression cell'
                call check('Function picker inserts a call at the cursor',field%text()=='sin()'.and. &
                    field%intProperty('cursorPosition')==4)
                call field%setText('12')
                event=QKeyEvent(QEvent_KeyPress,Qt_Key_Return)
                delivered=QCoreApplication_sendEvent(field,event)
                call event%delete()
                call QApplication_processEvents()
                call check('New driving length is a single document edit',delivered.and..not.v%creating.and. &
                    v%table%rowCount()==1.and.document_undo_stamp(w%document)/=stamp)
                stamp=document_undo_stamp(w%document)
                call v%add%click()
                call QApplication_processEvents()
                call v%table%findChild('studioParameterName',field)
                if(field%isNull())error stop 'Expected an inline name editor'
                call field%setText('Pitch')
                event=QKeyEvent(QEvent_KeyPress,Qt_Key_Tab)
                delivered=QCoreApplication_sendEvent(field,event)
                call event%delete()
                call QApplication_processEvents()
                call v%table%findChild('studioExpression',field)
                if(field%isNull())error stop 'Tab must open an expression cell'
                cell=v%table%item(1,0)
                if(.not.delivered.or.v%table%currentColumn()/=1.or.cell%text()/='Pitch')then
                    error stop 'Tab must transfer the draft name and select its expression'
                end if
                call field%setText('2*')
                event=QKeyEvent(QEvent_KeyPress,ichar('P'),text='P')
                delivered=QCoreApplication_sendEvent(field,event)
                call event%delete()
                call check('Tab opens the same editor with completion after an operator',delivered.and.v%completion%currentCompletion()=='2*Pitch')
                call field%setText('6')
                call v%save%setFocus()
                call QApplication_processEvents()
                call v%save%click()
                call check('A duplicate name keeps the draft intact without changing history', &
                    v%creating.and.v%table%rowCount()==2.and.document_undo_stamp(w%document)==stamp)
                call v%table%setCurrentCell(0,0)
                call check('Selecting the original row discards the draft without an edit', &
                    .not.v%creating.and.v%table%rowCount()==1.and.document_undo_stamp(w%document)==stamp)
                call issue('{"command":"design.inspect"}')
                revision=result%stringValue('design_revision')
                call result%delete()
                call issue(start//revision//'","action":"create","name":"Half","quantity":"length","input":{"expression":"Pitch/2"}}}')
                call check('Assistant and Parameters use the same project graph',result%boolValue('ok').and.v%table%rowCount()==2)
                call result%delete()
                header=v%table%verticalHeader()
                call v%scope%setCurrentIndex(2)
                call check('Derived filter shows just the linked expression',v%selected==2.and.header%isSectionHidden(0).and..not.header%isSectionHidden(1))
                call v%scope%setCurrentIndex(0)
                call v%search%setText('hAlF')
                call check('Search ignores case',v%selected==2.and.header%isSectionHidden(0).and..not.header%isSectionHidden(1))
                call v%search%clear()
                if(v%table%rowCount()/=2)error stop 'Expected two project parameters.'
                cell=v%table%item(0,0)
                call cell%setText('Spacing')
                call c%design%model%get_parameter('Half',x,formula)
                call check('Rename rewrites references without changing values',formula=='Spacing/2'.and.x==6)
                stamp=document_undo_stamp(w%document)
                cell=v%table%item(0,1)
                call cell%setText('Half')
                cell=v%table%item(1,1)
                call cell%setText('3 deg')
                call check('Cycle and incompatible unit edits leave history untouched',document_undo_stamp(w%document)==stamp)
                call v%table%setCurrentCell(1,0)
                call v%copy%click()
                cell=v%table%item(2,1)
                call check('Duplicate preserves the original expression',v%table%rowCount()==3.and.cell%text()=='Spacing/2')
                call issue('{"command":"design.inspect"}')
                revision=result%stringValue('design_revision')
                call result%delete()
                call issue(start//revision//'","action":"delete","parameter":"Spacing"}}')
                call check('A used driver cannot be deleted',.not.result%boolValue('ok').and.c%design%model%id('Spacing')==1)
                call result%delete()
                call issue(start//revision//'","action":"delete","parameter":"Half"}}')
                call check('Removing an unused middle parameter preserves later IDs',result%boolValue('ok').and. &
                    c%design%local_handle(2)==0.and.c%design%model%id('Half_copy')==3)
                call result%delete()
                call issue('{"command":"design.inspect"}')
                call check('Retired parameters are excluded from inspection',result%intValue('total')==2)
                call result%delete()
                call issue('{"command":"design.inspect"}')
                revision=result%stringValue('design_revision')
                call result%delete()
                call issue(start//revision//'","action":"create","name":"Slope","quantity":"angle","input":{"value":30}}}')
                if(.not.result%boolValue('ok'))error stop result%stringValue('error')
                revision=result%stringValue('design_revision')
                call result%delete()
                call issue(start//revision//'","action":"create","name":"Ratio","quantity":"number","input":{"expression":"sin(Slope)"}}}')
                call check('A unitless parameter can follow an angle in degrees',result%boolValue('ok').and.v%table%rowCount()==4)
                revision=result%stringValue('design_revision')
                call result%delete()
                call issue(start//revision//'","action":"duplicate","parameter":"Ratio","name":"Factor"}}')
                call check('Assistant duplicates expressions as project parameters',result%boolValue('ok').and.v%table%rowCount()==5)
                revision=result%stringValue('design_revision')
                call result%delete()
                call issue(start//revision//'","action":"rename","parameter":"Slope","name":"Inclination"}}')
                call check('Assistant renames a driver and updates both formulas',result%boolValue('ok').and.v%table%rowCount()==5)
                call result%delete()
                path=directory//'parameters.fcad'
                call save_project_document(w%document,path,error,remember_path=.false.)
                if(len(error)>0)error stop error
                call open_project_document(loaded,path,error)
                if(len(error)>0)error stop error
                call loaded%patches%design%model%get_parameter('Half_copy',x,formula)
                call check('An empty geometry project keeps named inputs and sparse IDs',x==6.and.formula=='Spacing/2'.and. &
                    loaded%patches%design%local_handle(3)==2)
                call loaded%patches%design%model%get_parameter('Factor',x,formula)
                call check('Project file preserves units and renamed dependencies',abs(x-0.5_rk)<100*epsilon(x).and. &
                    formula=='sin(Inclination)'.and.loaded%patches%design%links(3)%angle.and.loaded%patches%design%links(5)%number)
                do i=1,4
                    call issue('{"command":"model.undo"}')
                    if(.not.result%boolValue('ok'))error stop result%stringValue('error')
                    call result%delete()
                end do
                call issue('{"command":"model.undo"}')
                call check('Undo restores a removed parameter to its original handle',c%design%model%id('Half')==2.and.v%table%rowCount()==3)
                call result%delete()
                call issue('{"command":"model.redo"}')
                call check('Redo removes exactly the restored parameter',c%design%model%id('Half')==0.and.v%table%rowCount()==2)
                call result%delete()
                do while(document_undo_stamp(w%document)/=initial_stamp)
                    call issue('{"command":"model.undo"}')
                    if(.not.result%boolValue('ok'))error stop result%stringValue('error')
                    call result%delete()
                end do
                call check('Undo of create and rename leaves a clean project',v%creating.and.size(v%ids)==0)
                call v%inspect%click()
            end associate
        end subroutine

        subroutine linked_operations()
            use qt, only: QJsonArray,QTableWidgetItem
            use forcad, only: coordinate_frame,make_coordinate_frame,parametric_model,nurbs_volume
            use studio_units, only: unit_mm
            use studio_presentation_text, only: integer_text
            type(QJsonObject) :: item
            type(coordinate_frame) :: frame
            type(parametric_model) :: design
            type(nurbs_volume) :: reference
            type(QTableWidgetItem) :: cell
            logical :: valid
            real(rk) :: corner(3),volume
            integer :: line_id,i
            type(QJsonArray) :: nodes
            character(:),allocatable :: revision,profile_stamp,driver,profile,solid,edit,first
            integer(int64) :: original,extruded,updated
            real(rk),parameter :: tol=1.0e-8_rk

            w%document%model_unit=unit_mm
            w%document%display_unit=unit_mm
            call parameter_operations()
            original=document_undo_stamp(w%document)
            session=start_studio_mcp(for_assistant=.true.,require_approval=.true.)
            call submit('{"command":"design.inspect"}')
            call receive()
            revision=result%stringValue('design_revision')
            call check('An empty design can be queried without approval',result%boolValue('ok').and.len(revision)>0.and. &
                result%intValue('total',-1)==0.and.document_undo_stamp(w%document)==original)
            call result%delete()
            call submit('{"command":"model.rectangle","arguments":{"name":"Profile","origin":[0,0,0],"design_revision":"'//revision// &
                '","frame":{"origin":[10,20,30],"x_direction":[1,0,0],"z_direction":[0,-1,1]},'// &
                '"dimensions":[{"name":"Width","value":20},{"name":"Length","expression":"2*Width"}]}}')
            call wait_for_review()
            call check('Review shows the named driver and the formula before creation',index(review,'Width = 20')>0.and. &
                index(review,'Length = 2*Width')>0.and.document_undo_stamp(w%document)==original)
            call decide_studio_mcp_approval(.true.)
            call receive()
            if(.not.result%boolValue('ok'))error stop 'Linked rectangle: '//result%stringValue('error')
            item=result%objectValue('feature')
            call check('A linked rectangle returns its feature and a new revision',item%stringValue('op')=='rectangle'.and. &
                item%intValue('inputs_count')==2.and.result%stringValue('design_revision')/=revision)
            call item%delete()
            profile=integer_text(active_patch_id(2,w%document%patches))
            profile_stamp=result%stringValue('design_revision')
            call result%delete()
            call issue('{"command":"model.extrude","arguments":{"name":"Pad","kind":"surface","profiles":['//profile// &
                '],"distance":{"name":"Depth","value":5},"design_revision":"'//profile_stamp//'"}}')
            if(.not.result%boolValue('ok'))error stop 'Linked extrude: '//result%stringValue('error')
            revision=result%stringValue('design_revision')
            solid=integer_text(active_patch_id(3,w%document%patches))
            extruded=document_undo_stamp(w%document)
            call w%inspector%edit_parameters%click()
            call check('The shared editor shows all three inputs of the Assistant extrusion', &
                abs(solid_volume()-4000)<tol.and.w%parameters%feature>0.and.count(w%parameters%inputs)==3)
            call w%parameters%inspect%click()
            call result%delete()
            call issue('{"command":"design.inspect","arguments":{"target":{"kind":"volume","id":'//solid//'},"scope":"parameters","limit":1}}')
            call check('Feature parameters include inherited inputs and support paging',result%intValue('total')==3.and.result%intValue('next_offset')==1)
            call result%delete()
            call issue('{"command":"design.inspect","arguments":{"node":"Width"}}')
            nodes=result%arrayValue('definitions')
            item=nodes%objectAt(0)
            driver=integer_text(item%intValue('id'))
            call check('Width is a driving parameter shared by the length and profile',item%boolValue('driving').and. &
                item%intValue('users_count')==2.and.item%stringValue('unit')=='mm')
            call item%delete()
            call nodes%delete()
            call result%delete()
            call issue('{"command":"design.inspect","arguments":{"node":'//driver//',"scope":"users","offset":1}}')
            nodes=result%arrayValue('definitions')
            call check('A numeric design id resolves its direct users',nodes%size()==1.and.result%intValue('total')==2)
            call nodes%delete()
            call result%delete()
            edit='{"command":"design.edit","arguments":{"parameter":'//driver//',"design_revision":"'
            first=edit//revision//'","input":{"value":30}}}'
            call issue(edit//profile_stamp//'","input":{"value":30}}}')
            call check('A stale dimension edit is rejected',.not.result%boolValue('ok').and.index(result%stringValue('error'),'stale')>0)
            call result%delete()
            call issue(edit//revision//'","input":{"expression":"Length"}}}')
            call check('A cycle is rejected before any feature is changed',.not.result%boolValue('ok').and.abs(solid_volume()-4000)<tol)
            call result%delete()
            call issue(edit//revision//'","input":{"expression":"10 deg"}}}')
            call check('An angle cannot replace a length',.not.result%boolValue('ok'))
            call result%delete()
            call issue(edit//revision//'","input":{"value":20,"parameter":"Length"}}}')
            call check('An ambiguous typed input is rejected',.not.result%boolValue('ok'))
            call result%delete()
            call issue('{"command":"design.edit","arguments":{"parameter":"Length","design_revision":"'//revision//'","input":{"value":41}}}')
            call check('Linked formulas cannot be overwritten implicitly',.not.result%boolValue('ok').and. &
                index(result%stringValue('error'),'replace_expression')>0.and.document_undo_stamp(w%document)==extruded)
            call result%delete()
            call submit(first)
            call wait_for_review()
            call check('The approval names the dimension and holds the original model',index(review,'Width')>0.and.abs(solid_volume()-4000)<tol)
            call decide_studio_mcp_approval(.true.)
            call receive()
            updated=document_undo_stamp(w%document)
            call check('Approved driver edit reports both changed features',result%boolValue('ok').and.result%boolValue('changed').and. &
                result%intValue('updated_count')==2.and.updated/=extruded.and.abs(solid_volume()-9000)<tol)
            call check('The change summary identifies the driver and units',index(result%stringValue('summary'),'Width = 30 mm')>0)
            call make_coordinate_frame([10,20,30]*1.0_rk,[1,0,0]*1.0_rk,[0,-1,1]*1.0_rk,frame,valid)
            call design%set_length_unit('mm')
            call design%set_parameter('Width','20 mm')
            call design%set_parameter('Length','2*Width')
            call design%rectangle('Face','Width','Length',frame)
            call design%extrude('Solid','Face',5)
            call design%set_parameter('Width','30 mm')
            call design%get_volume('Solid',reference)
            volume=solid_volume(corner)
            call check('Fortran and Assistant edits give the same corner on the tilted working plane',valid.and.design%err%ok.and. &
                norm2(corner-reference%cmp_Xg([1,1,1]*1.0_rk))<tol.and.norm2(frame%point_to_local(corner)-[30,60,5])<tol)
            revision=result%stringValue('design_revision')
            call result%delete()
            call issue(edit//revision//'","input":{"value":30}}}')
            call check('An identical dimension edit leaves history alone',result%boolValue('ok').and..not.result%boolValue('changed',.true.).and. &
                document_undo_stamp(w%document)==updated)
            call result%delete()
            call issue('{"command":"model.undo"}')
            call check('One Undo restores the profile and extrusion',document_undo_stamp(w%document)==extruded.and.abs(solid_volume()-4000)<tol)
            call result%delete()
            call issue('{"command":"model.redo"}')
            call check('Redo replays the driver change',abs(solid_volume()-9000)<tol)
            call result%delete()
            call issue('{"command":"design.inspect","arguments":{"node":"Length"}}')
            revision=result%stringValue('design_revision')
            nodes=result%arrayValue('definitions')
            item=nodes%objectAt(0)
            call check('A dependent formula survives the edit and Redo',item%stringValue('expression')=='2*Width'.and.item%intValue('value')==60)
            call item%delete()
            call nodes%delete()
            call result%delete()
            call issue('{"command":"design.edit","arguments":{"parameter":"Length","design_revision":"'//revision// &
                '","replace_expression":true,"input":{"parameter":'//driver//'}}}')
            call check('Explicit replacement can link to another parameter by id',result%boolValue('ok').and.abs(solid_volume()-4500)<tol)
            revision=result%stringValue('design_revision')
            call result%delete()
            call issue('{"command":"model.circle","arguments":{"name":"Disk","origin":[0,0,0],"design_revision":"'//revision// &
                '","dimensions":[{"parameter":"Width"}]}}')
            call check('A new linked primitive can reference an existing driver',result%boolValue('ok').and.active_patch_id(1,w%document%patches)>0)
            revision=result%stringValue('design_revision')
            call result%delete()
            call issue('{"command":"model.line","arguments":{"name":"Axis profile","origin":[10,0,0],"design_revision":"'//revision// &
                '","dimensions":[{"value":10},{"value":0},{"parameter":"Depth"}]}}')
            if(.not.result%boolValue('ok'))error stop 'Linked line: '//result%stringValue('error')
            line_id=active_patch_id(1,w%document%patches)
            revision=result%stringValue('design_revision')
            call result%delete()
            call issue('{"command":"model.revolve","arguments":{"name":"Wall","kind":"curve","profiles":['//integer_text(line_id)// &
                '],"axis_point":[0,0,0],"vector":[0,0,1],"angle_degrees":{"name":"Turn","value":90},"design_revision":"'//revision//'"}}')
            if(.not.result%boolValue('ok'))error stop 'Linked revolution: '//result%stringValue('error')
            revision=result%stringValue('design_revision')
            call result%delete()
            call issue('{"command":"design.inspect","arguments":{"node":"Turn"}}')
            nodes=result%arrayValue('definitions')
            item=nodes%objectAt(0)
            call check('Revolution reports its driving angle in degrees',item%stringValue('unit')=='deg'.and. &
                abs(item%doubleValue('value')-90)<tol)
            call item%delete()
            call nodes%delete()
            call result%delete()
            call issue('{"command":"design.edit","arguments":{"parameter":"Turn","target":{"kind":"volume","id":'//solid// &
                '},"input":{"value":180},"design_revision":"'//revision//'"}}')
            call check('Dimension edit rejects a target on another branch',.not.result%boolValue('ok'))
            call result%delete()
            session=start_studio_mcp(for_assistant=.true.,require_approval=.false.)
            call submit('{"command":"design.edit","arguments":{"parameter":"Turn","input":{"value":180},"design_revision":"'//revision//'"}}')
            call receive()
            call check('Automatic approval updates only the driven revolution',result%boolValue('ok').and.result%intValue('updated_count')==1.and. &
                abs(solid_volume()-4500)<tol)
            call result%delete()
            call issue('{"command":"design.inspect","arguments":{"scope":"features","offset":2147483647}}')
            nodes=result%arrayValue('definitions')
            call check('Paging past the last linked feature returns an empty page',result%intValue('total')==5.and.nodes%size()==0)
            call nodes%delete()
            call result%delete()

            call issue('{"command":"design.inspect","arguments":{"node":"Width"}}')
            revision=result%stringValue('design_revision')
            call result%delete()
            do i=1,9
                args=object('{"steps":[{"op":"circle","name":"Rim '//integer_text(i)//'","origin":[0,0,'//integer_text(i)// &
                    '],"dimensions":[{"parameter":"Width"}],"design_revision":"'//revision//'"}]}')
                call execute_operation(w,'build_model',args,result)
                call args%delete()
                if(.not.result%boolValue('ok'))error stop result%stringValue('error')
                revision=result%stringValue('design_revision')
                call result%delete()
            end do
            call issue('{"command":"design.inspect","arguments":{"node":"Width"}}')
            nodes=result%arrayValue('definitions')
            item=nodes%objectAt(0)
            call nodes%delete()
            nodes=item%arrayValue('users')
            call check('A widely shared dimension returns a bounded dependency summary',nodes%size()==8.and.item%intValue('users_count')==12)
            call nodes%delete()
            call item%delete()
            call result%delete()
            call issue('{"command":"design.inspect","arguments":{"node":"Width","scope":"users","offset":8}}')
            nodes=result%arrayValue('definitions')
            call check('The remaining dependencies are available without geometry',nodes%size()==4.and..not.result%boolValue('has_more'))
            call nodes%delete()
            call result%delete()
            call issue(edit//revision//'","input":{"value":25}}}')
            nodes=result%arrayValue('updated')
            call check('A shared edit counts every changed feature but limits the returned list',result%intValue('updated_count')==12.and. &
                result%boolValue('updated_truncated').and.nodes%size()==8.and.abs(solid_volume()-3125)<tol)
            call nodes%delete()
            call result%delete()
            call issue('{"command":"model.undo"}')
            call check('One Undo restores all branches of a widely shared dimension',result%boolValue('ok').and.abs(solid_volume()-4500)<tol)
            call result%delete()
            call invoke_command(w,inspect_design_command)
            associate(tree=>w%widgets%project_browser)
                valid=.false.
                do i=1,tree%row_count
                    if(tree%rows(i)%key/='features')cycle
                    valid=tree%rows(i)%item%childCount()==14
                end do
                call check('Scene lists all linked features in the design',valid)
            end associate
            cell=w%parameters%table%item(0,1)
            call cell%setText('25')
            call check('Table edit rebuilds dependent volume from the same driver',abs(solid_volume()-3125)<tol)
            call issue('{"command":"model.undo"}')
            call check('One Undo restores geometry changed in the parameter table',abs(solid_volume()-4500)<tol)
            call result%delete()
            call w%parameters%table%setCurrentCell(0,0)
            call w%parameters%highlight%click()
            call check('Select dependents follows all branches once',w%selection%count()==12)
            call w%parameters%inspect%click()
            call named_material_operations(solid)
        end subroutine

        subroutine named_material_operations(solid)
            use forcad_raster, only: raster_texture
            use studio_ui, only: set_workspace_texture
            use qt, only: QJsonArray
            use studio_presentation_text, only: integer_text
            type(raster_texture) :: image
            character(:),allocatable :: problem
            logical :: updated
            character(*),intent(in) :: solid
            character(*),parameter :: start='{"command":"display.color","arguments":{'
            character(:),allocatable :: revision
            type(QJsonObject) :: item,links,inputs
            type(QJsonArray) :: entries
            integer,allocatable :: faces(:)
            integer :: id,driver,cap,volume_id,path_length
            integer(int64) :: stamp,volume_stamp

            call issue('{"command":"design.inspect"}')
            revision=result%stringValue('design_revision')
            call result%delete()
            call issue('{"command":"design.edit","arguments":{"design_revision":"'//revision// &
                '","action":"create","name":"Finish","quantity":"number","input":{"value":75}}}')
            if(.not.result%boolValue('ok'))error stop result%stringValue('error')
            item=result%objectValue('parameter')
            driver=item%intValue('id')
            call item%delete()
            revision=result%stringValue('design_revision')
            call result%delete()
            call issue('{"command":"design.edit","arguments":{"design_revision":"'//revision// &
                '","action":"create","name":"GlassPath","quantity":"length","input":{"value":30}}}')
            if(.not.result%boolValue('ok'))error stop result%stringValue('error')
            item=result%objectValue('parameter')
            path_length=item%intValue('id')
            call item%delete()
            call result%delete()
            args=object('{"kind":"volume","id":'//solid//'}')
            call execute_operation(w,'select',args,result)
            call args%delete()
            if(.not.result%boolValue('ok'))error stop result%stringValue('error')
            call result%delete()
            call issue(start//'"action":"create","name":"Base","metallic":35}}')
            item=result%objectValue('selection')
            id=item%intValue('material_id')
            call check('A new named material is assigned to the selected volume',result%boolValue('ok').and.id>0.and. &
                item%intValue('metallic')==35)
            call item%delete()
            call result%delete()
            stamp=document_undo_stamp(w%document)
            call issue(start//'"metallic":15}}')
            call check('A local edit cannot silently change a shared material',.not.result%boolValue('ok').and. &
                document_undo_stamp(w%document)==stamp)
            call result%delete()
            session=start_studio_mcp(for_assistant=.true.,require_approval=.true.)
            call submit(start//'"action":"edit","name":"Base","metallic":50}}')
            call wait_for_review()
            call check('Shared material approval describes all affected patches',index(review,'Base')>0.and. &
                index(review,'1 patch')>0.and.index(review,'50%')>0.and.document_undo_stamp(w%document)==stamp)
            call decide_studio_mcp_approval(.true.)
            call receive()
            item=result%objectValue('material')
            call check('Approval updates the named definition',result%boolValue('ok').and.item%intValue('metallic')==50)
            call item%delete()
            call result%delete()
            call activate_command(w,undo_patch_command)
            call check('One Undo reverts a shared material edit',document_undo_stamp(w%document)==stamp)
            call ray_operations(start,id,path_length)
            call issue(start//'"action":"create","name":"Cap","face":6,"roughness":10}}')
            if(.not.result%boolValue('ok'))error stop result%stringValue('error')
            call result%delete()
            call issue(start//'"action":"bind","name":"Cap","channel":"roughness","parameter":'//integer_text(driver)//'}}')
            item=result%objectValue('material')
            call check('Binding uses a persistent Number ID to resolve the finish',result%boolValue('ok').and. &
                driver>0.and.item%intValue('roughness')==75)
            call item%delete()
            call result%delete()
            args=object('{"scope":"materials","offset":1,"limit":1}')
            call execute_operation(w,'inspect',args,result)
            call args%delete()
            entries=result%arrayValue('materials')
            item=entries%objectAt(0)
            links=item%objectValue('bindings')
            cap=item%intValue('id')
            call check('Material inspection pages definitions with their bindings',result%intValue('material_count')==2.and. &
                entries%size()==1.and.item%stringValue('name')=='Cap'.and.links%intValue('roughness')==driver)
            call links%delete()
            call item%delete()
            call entries%delete()
            call result%delete()
            allocate(image%pixels(2,3),source=127)
            call set_workspace_texture(w,updated,problem,'Base',image=image)
            if(.not.updated)error stop problem
            stamp=document_undo_stamp(w%document)
            call issue(start//'"action":"edit","name":"Cap","boundary":"closed","transmission":80}}')
            call check('Closed transmission on one face rejects both fields without history',.not.result%boolValue('ok').and. &
                w%document%scene%library%items(cap)%detail%boundary==0.and.document_undo_stamp(w%document)==stamp)
            call result%delete()
            call issue(start//'"action":"edit","name":"Cap","height_channel":"red","specular":40}}')
            call check('A missing texture rejects the entire detail edit',.not.result%boolValue('ok').and. &
                w%document%scene%library%items(cap)%detail%specular==1.and.document_undo_stamp(w%document)==stamp)
            call result%delete()
            call issue(start//'"action":"texture","name":"Cap","path":"arbitrary.png"}}')
            call check('Texture edits cannot open paths',.not.result%boolValue('ok').and.document_undo_stamp(w%document)==stamp)
            call result%delete()
            call issue(start//'"action":"texture","name":"Cap","projection":"uv","frame":"World"}}')
            call check('UV projection rejects conflicting frame arguments',.not.result%boolValue('ok'))
            call result%delete()
            call submit(start//'"action":"texture","name":"Cap","texture_id":1,"scale":[2,4],"projection":"planar",'// &
                '"frame":"World","rotation":25,"offset":[0.5,0],"repeat":false}}')
            call wait_for_review()
            call check('Texture approval names the shared definition and projection before changing it', &
                index(review,'Cap')>0.and.index(review,'planar')>0.and.document_undo_stamp(w%document)==stamp)
            call decide_studio_mcp_approval(.true.)
            call receive()
            item=result%objectValue('material')
            links=item%objectValue('texture')
            call check('Texture metadata reports image dimensions and mapped values only',result%boolValue('ok').and. &
                links%intValue('width')==2.and.links%intValue('height')==3.and.links%intValue('id')==1.and. &
                links%intValue('rotation')==25.and..not.links%boolValue('repeat').and.links%stringValue('projection')=='planar'.and. &
                .not.links%contains('path').and..not.links%contains('pixels'))
            call links%delete()
            call item%delete()
            call result%delete()
            call detail_operations(start,cap,driver)
            call activate_command(w,undo_patch_command)
            call check('One Undo restores the prior shared texture assignment',document_undo_stamp(w%document)==stamp.and. &
                w%document%scene%library%items(cap)%texture==0)
            call issue(start//'"action":"texture","name":"Base","projection":"cylindrical","scale":[0.5,2],'// &
                '"frame":{"origin":[10,20,30],"x_direction":[1,0,0],"z_direction":[0,-1,1]}}}')
            call check('Assistant accepts a tilted cylindrical mapping',result%boolValue('ok'))
            call result%delete()
            call issue(start//'"action":"texture","name":"Base","projection":"spherical"}}')
            item=result%objectValue('material')
            links=item%objectValue('texture')
            call check('Switching projection keeps the original tilted frame',links%stringValue('projection')=='spherical'.and. &
                all(abs(w%document%scene%library%items(1)%mapping%origin-[10,20,30])<1.0d-10))
            call links%delete()
            call item%delete()
            call result%delete()
            stamp=document_undo_stamp(w%document)
            call submit(start//'"action":"texture","name":"Base","projection":"box","patch_local":true}}')
            call wait_for_review()
            call check('Patch attachment is visible before approval',index(review,'Patch local')>0.and. &
                document_undo_stamp(w%document)==stamp)
            call decide_studio_mcp_approval(.true.)
            call receive()
            item=result%objectValue('material')
            links=item%objectValue('texture')
            call check('Per-patch projection inspection omits the former world placement',result%boolValue('ok').and. &
                links%boolValue('patch_local').and..not.links%contains('origin').and..not.links%contains('x_direction'))
            call links%delete()
            call item%delete()
            call result%delete()
            call activate_command(w,undo_patch_command)
            call check('Undo recovers the captured frame before per-patch mapping',document_undo_stamp(w%document)==stamp.and. &
                .not.w%document%scene%library%items(1)%mapping%patch_local.and. &
                all(abs(w%document%scene%library%items(1)%mapping%origin-[10,20,30])<1.0d-10))
            call issue(start//'"action":"texture","name":"Base","projection":"box","frame":"World"}}')
            call check('The Assistant can replace a captured frame on a box map',result%boolValue('ok').and. &
                all(abs(w%document%scene%library%items(1)%mapping%origin)<=0))
            call result%delete()
            call issue(start//'"action":"texture","name":"Base","projection":"triplanar","working_frame":true}}')
            call check('Triplanar accepts the Studio working frame',result%boolValue('ok'))
            call result%delete()
            stamp=document_undo_stamp(w%document)
            call issue(start//'"action":"texture","name":"Base","projection":"unknown"}}')
            call check('Unknown projections do not write history',.not.result%boolValue('ok').and.document_undo_stamp(w%document)==stamp)
            call result%delete()
            call submit(start//'"action":"texture","name":"Base","field":"mix(u,v,0.5)","projection":"box"}}')
            call wait_for_review()
            call check('A generated texture shows its expression before approval',index(review,'mix(u,v,0.5)')>0.and. &
                document_undo_stamp(w%document)==stamp)
            call decide_studio_mcp_approval(.true.)
            call receive()
            item=result%objectValue('material')
            links=item%objectValue('texture')
            call check('A field and projection update together',result%boolValue('ok').and.links%intValue('width')==256.and. &
                links%stringValue('field')=='mix(u,v,0.5)'.and.links%stringValue('projection')=='box')
            call links%delete()
            call item%delete()
            call result%delete()
            call activate_command(w,undo_patch_command)
            call check('Undo restores both the imported image and projection',document_undo_stamp(w%document)==stamp.and. &
                w%document%scene%library%items(1)%texture==1.and.len_trim(w%document%scene%library%items(1)%field)==0)
            call issue(start//'"action":"texture","name":"Base","projection":"uvw"}}')
            call check('UVW needs a field instead of an imported image',.not.result%boolValue('ok').and. &
                document_undo_stamp(w%document)==stamp)
            call result%delete()
            call submit(start//'"action":"texture","name":"Base","field":"w*Finish/100","field_resolution":64,"projection":"uvw"}}')
            call wait_for_review()
            call check('Volume field approval shows its expression and projection',index(review,'w*Finish/100')>0.and. &
                index(review,'uvw')>0.and.index(review,'64')>0.and.document_undo_stamp(w%document)==stamp)
            call decide_studio_mcp_approval(.true.)
            call receive()
            item=result%objectValue('material')
            links=item%objectValue('texture')
            inputs=links%objectValue('parameters')
            volume_id=links%intValue('id')
            volume_stamp=document_undo_stamp(w%document)
            call check('UVW inspection exposes the driving Number and omits tile and frame settings', &
                result%boolValue('ok').and.links%stringValue('projection')=='uvw'.and.inputs%intValue('Finish')==driver.and. &
                links%intValue('field_resolution')==64.and.links%intValue('width')==384.and. &
                .not.links%contains('scale').and..not.links%contains('repeat').and..not.links%contains('origin'))
            call inputs%delete()
            call links%delete()
            call item%delete()
            call result%delete()
            call issue(start//'"action":"texture","name":"Base","texture_id":'//integer_text(volume_id)//'}}')
            call check('Reapplying a volume texture ID preserves W and creates no Undo',result%boolValue('ok').and. &
                .not.result%boolValue('changed').and.document_undo_stamp(w%document)==volume_stamp.and. &
                w%document%scene%library%items(1)%texture==volume_id)
            call result%delete()
            call issue(start//'"action":"texture","name":"Base","offset":[1,0]}}')
            call check('Omitting projection cannot apply a tile transform to a volume field',.not.result%boolValue('ok'))
            call result%delete()
            call activate_command(w,undo_patch_command)
            call check('One Undo restores the image and frame after a volume field',document_undo_stamp(w%document)==stamp.and. &
                w%document%scene%library%items(1)%texture==1.and.w%document%scene%library%items(1)%field=='')
            call issue(start//'"action":"texture","name":"Base","field":"u+2"}}')
            call check('Invalid fields do not write history',.not.result%boolValue('ok').and.document_undo_stamp(w%document)==stamp)
            call result%delete()
            call issue(start//'"action":"texture","name":"Base","field":"mix(u,v,Finish/100)"}}')
            if(.not.result%boolValue('ok'))error stop result%stringValue('error')
            call result%delete()
            args=object('{"scope":"materials","limit":1}')
            call execute_operation(w,'inspect',args,result)
            call args%delete()
            entries=result%arrayValue('materials')
            item=entries%objectAt(0)
            links=item%objectValue('texture')
            inputs=links%objectValue('parameters')
            call check('Material inspection reports only the field inputs by persistent ID',result%boolValue('ok').and. &
                inputs%size()==1.and.inputs%intValue('Finish')==driver.and..not.links%contains('pixels'))
            call inputs%delete()
            call links%delete()
            call item%delete()
            call entries%delete()
            call result%delete()
            call activate_command(w,undo_patch_command)
            call issue(start//'"action":"texture","name":"Base","field":"UnknownNumber*u"}}')
            call check('An unknown field input leaves the imported image and Undo history intact',.not.result%boolValue('ok').and. &
                document_undo_stamp(w%document)==stamp.and.w%document%scene%library%items(1)%texture==1)
            call result%delete()
            call issue(start//'"action":"texture","name":"Base","texture_id":0}}')
            if(.not.result%boolValue('ok'))error stop result%stringValue('error')
            call result%delete()
            call issue(start//'"action":"texture","name":"Cap","texture_id":1}}')
            call check('An Assistant cannot reattach a texture retained only for Undo',.not.result%boolValue('ok'))
            call result%delete()
            stamp=document_undo_stamp(w%document)
            call issue(start//'"action":"rename","name":"Cap","new_name":"Base"}}')
            call check('An Assistant rename cannot replace an existing material',.not.result%boolValue('ok').and. &
                document_undo_stamp(w%document)==stamp)
            call result%delete()
            call submit(start//'"action":"rename","name":"Cap","new_name":"Rim"}}')
            call wait_for_review()
            call check('A material rename shows both names before approval',index(review,'Cap')>0.and. &
                index(review,'Rim')>0.and.document_undo_stamp(w%document)==stamp)
            call decide_studio_mcp_approval(.true.)
            call receive()
            item=result%objectValue('material')
            links=item%objectValue('bindings')
            call check('A material rename keeps its ID and driver',result%boolValue('ok').and.cap>0.and. &
                item%intValue('id')==cap.and.item%stringValue('name')=='Rim'.and.links%intValue('roughness')==driver)
            call links%delete()
            call item%delete()
            call result%delete()
            call activate_command(w,undo_patch_command)
            call issue(start//'"action":"edit","name":"Cap","roughness":30}}')
            item=result%objectValue('material')
            call check('Setting a literal removes the channel binding',result%boolValue('ok').and. &
                item%intValue('roughness')==30.and..not.item%contains('bindings'))
            call item%delete()
            call result%delete()
            call issue(start//'"action":"assign","name":"Cap","face":1}}')
            item=result%objectValue('selection')
            entries=item%arrayValue('face_material_ids')
            faces=entries%toInts()
            if(size(faces)/=6)error stop 'Expected six volume face IDs'
            call check('Face assignment preserves the base material and other overrides',item%intValue('material_id')==id.and. &
                faces(1)>0.and.faces(1)==faces(6).and.all(faces(2:5)==0))
            call entries%delete()
            call item%delete()
            call result%delete()
            stamp=document_undo_stamp(w%document)
            args=object('{"kind":"volume","id":'//solid//',"name":"Panel copy"}')
            call execute_operation(w,'copy_patch',args,result)
            call args%delete()
            item=result%objectValue('created')
            entries=item%arrayValue('face_material_ids')
            call check('An Assistant copy shares the source finish and its face links',item%intValue('material_id')==id.and. &
                entries%size()==6.and.all(entries%toInts()==faces))
            call entries%delete()
            call item%delete()
            call result%delete()
            call activate_command(w,undo_patch_command)
            call check('Copying an assigned patch records a single edit',document_undo_stamp(w%document)==stamp)
            args=object('{"kind":"volume","id":'//solid//'}')
            call execute_operation(w,'select',args,result)
            call args%delete()
            call result%delete()
            call issue(start//'"action":"remove","name":"Cap"}}')
            call check('Face references prevent deletion of a material',.not.result%boolValue('ok'))
            call result%delete()
            call issue(start//'"reset":true,"face":1}}')
            call result%delete()
            call issue(start//'"reset":true,"face":6}}')
            item=result%objectValue('selection')
            call check('Face reset restores inheritance without unlinking the volume',result%boolValue('ok').and. &
                .not.item%contains('face_material_ids').and.item%intValue('material_id')==id)
            call item%delete()
            call result%delete()
            call issue(start//'"action":"remove","name":"Cap"}}')
            call check('A released material can be removed',result%boolValue('ok').and.result%boolValue('changed'))
            call result%delete()
            call issue(start//'"action":"detach"}}')
            item=result%objectValue('selection')
            call check('Detach keeps the resolved finish as a local value',result%boolValue('ok').and. &
                .not.item%contains('material_id').and.item%intValue('metallic')==35)
            call item%delete()
            call result%delete()
        end subroutine named_material_operations

        subroutine ray_operations(start,id,path_length)
            use studio_presentation_text, only: integer_text
            character(*),intent(in) :: start
            integer,intent(in) :: id,path_length
            type(QJsonObject) :: item,links
            integer(int64) :: stamp,edited

            stamp=document_undo_stamp(w%document)
            call submit(start//'"action":"edit","name":"Base","reflection":12.5,"transmission":75,"ior":1.25,'// &
                '"absorption_distance":8,"tint_red":50,"tint_green":75,"tint_blue":25,"boundary":"closed","ray_depth":3}}')
            call wait_for_review()
            call check('Approval shows mirror and glass percentages, index, length and ray choices', &
                index(review,'12.5%')>0.and.index(review,'75%')>0.and.index(review,'IOR')>0.and.index(review,'1.25')>0.and. &
                index(review,'8 mm')>0.and.index(review,'closed')>0.and.index(review,'Ray depth')>0.and. &
                document_undo_stamp(w%document)==stamp)
            call decide_studio_mcp_approval(.true.)
            call receive()
            if(.not.result%boolValue('ok'))error stop result%stringValue('error')
            item=result%objectValue('material')
            call check('Optics round trip through the named material command',result%boolValue('ok').and. &
                item%doubleValue('reflection')==12.5_rk.and.item%doubleValue('transmission')==75.and. &
                item%doubleValue('ior')==1.25_rk.and.item%doubleValue('absorption_distance')==8.and. &
                item%doubleValue('tint_red')==50.and.item%doubleValue('tint_green')==75.and.item%doubleValue('tint_blue')==25.and. &
                item%stringValue('boundary')=='closed'.and.item%intValue('ray_depth')==3)
            call item%delete()
            call result%delete()
            edited=document_undo_stamp(w%document)
            call submit(start//'"action":"bind","name":"Base","channel":"absorption_distance","parameter":'// &
                integer_text(path_length)//'}}')
            call wait_for_review()
            call check('A length binding names the driver and its model unit',index(review,'GlassPath')>0.and.index(review,'mm')>0)
            call decide_studio_mcp_approval(.true.)
            call receive()
            if(.not.result%boolValue('ok'))error stop result%stringValue('error')
            item=result%objectValue('material')
            links=item%objectValue('bindings')
            call check('A length binding updates the distance and keeps transmission',result%boolValue('ok').and. &
                links%intValue('absorption_distance')==path_length.and.item%doubleValue('absorption_distance')==30.and. &
                item%doubleValue('transmission')==75)
            call links%delete()
            call item%delete()
            call result%delete()
            call activate_command(w,undo_patch_command)
            if(document_undo_stamp(w%document)/=edited)error stop 'Undo did not restore the optical edit'
            call activate_command(w,undo_patch_command)
            if(document_undo_stamp(w%document)/=stamp)error stop 'Undo did not restore the base material'
            call check('One Undo per optical edit restores the original material',document_undo_stamp(w%document)==stamp.and. &
                .not.w%document%scene%library%items(id)%detail%active())
        end subroutine ray_operations

        subroutine detail_operations(start,cap,driver)
            use studio_presentation_text, only: integer_text
            character(*),intent(in) :: start
            integer,intent(in) :: cap,driver
            type(QJsonObject) :: item,links
            integer(int64) :: stamp
            character(*),parameter :: edit='"action":"edit","name":"Cap",'

            stamp=document_undo_stamp(w%document)
            call submit(start//edit//'"specular":62.5,"anisotropy":25,"clearcoat":50,"albedo":false,'// &
                '"roughness_channel":"green","metallic_channel":"blue","opacity_channel":"red","height_channel":"luminance",'// &
                '"normal_channel":"rgb","emission_channel":"rgb","emission_scale":1.5}}')
            call wait_for_review()
            call check('Map approval shows channels, multipliers and percentages before the shared edit', &
                index(review,'Roughness channel')>0.and.index(review,'green')>0.and.index(review,'62.5%')>0.and. &
                index(review,'Emission scale')>0.and.index(review,'1.5')>0.and.document_undo_stamp(w%document)==stamp)
            call decide_studio_mcp_approval(.true.)
            call receive()
            item=result%objectValue('material')
            links=item%objectValue('bindings')
            call check('Inspection returns all packed channels and preserves the base property driver',result%boolValue('ok').and. &
                all(w%document%scene%library%items(cap)%detail%channel==[2,3,1,5,4,5]).and.links%intValue('roughness')==driver.and. &
                item%stringValue('normal_channel')=='rgb'.and.item%stringValue('height_channel')=='luminance'.and. &
                item%doubleValue('specular')==62.5_rk.and.item%doubleValue('anisotropy')==25.and.item%doubleValue('clearcoat')==50.and. &
                item%doubleValue('emission_scale')==1.5_rk.and..not.item%boolValue('albedo',.true.))
            call links%delete()
            call item%delete()
            call result%delete()
            call issue(start//'"action":"bind","name":"Cap","channel":"emission_scale","parameter":'//integer_text(driver)//'}}')
            item=result%objectValue('material')
            links=item%objectValue('bindings')
            call check('Scale links use a Number directly as a multiplier',result%boolValue('ok').and. &
                links%intValue('emission_scale')==driver.and.item%doubleValue('emission_scale')==75)
            call links%delete()
            call item%delete()
            call result%delete()
            call submit(start//edit//'"emission_scale":0.5}}')
            call wait_for_review()
            call check('Review warns when a map literal will remove its link',index(review,'Unbind emission_scale')>0)
            call decide_studio_mcp_approval(.true.)
            call receive()
            item=result%objectValue('material')
            links=item%objectValue('bindings')
            call check('A literal removes only the requested scale link',result%boolValue('ok').and. &
                .not.links%contains('emission_scale').and.links%intValue('roughness')==driver.and. &
                item%doubleValue('emission_scale')==0.5_rk.and.item%stringValue('emission_channel')=='rgb')
            call links%delete()
            call item%delete()
            call result%delete()
            call activate_command(w,undo_patch_command)
            call activate_command(w,undo_patch_command)
            call activate_command(w,undo_patch_command)
            call check('Each Assistant material edit adds one Undo and leaves the shared image assigned', &
                document_undo_stamp(w%document)==stamp.and..not.w%document%scene%library%items(cap)%detail%active().and. &
                w%document%scene%library%items(cap)%texture==1)
        end subroutine detail_operations

        real(rk) function solid_volume(corner) result(value)
            use studio_single_patch,only: copy_single_patch_geometry
            use forcad,only: nurbs_volume
            real(rk),optional,intent(out) :: corner(3)
            class(*),allocatable :: geometry
            call copy_single_patch_geometry(3,active_patch_id(3,w%document%patches),geometry,w%document%patches)
            value=-1
            select type(geometry)
            type is(nurbs_volume)
                call geometry%cmp_volume(value)
                if(present(corner))corner=geometry%cmp_Xg([1,1,1]*1.0_rk)
            end select
        end function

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
            call receive()
            error stop 'No operation review received. '//result%stringValue('error')
        end subroutine wait_for_review

        subroutine receive()
            call receive_response(mailbox)
        end subroutine receive

        subroutine receive_response(source)
            type(mcp_mailbox),intent(inout) :: source
            character(:),allocatable :: response
            integer :: i,status

            do i=1,500
                call QApplication_processEvents()
                call read_mcp_response(source,response,status)
                if(status/=mcp_response_pending)exit
                call QThread_msleep(10)
            end do
            call close_mcp_mailbox(source)
            if(status/=mcp_response_valid)error stop 'No operation response received'
            result=object(response)
        end subroutine receive_response

        subroutine issue(json)
            character(*),intent(in) :: json

            args=object(json)
            call execute_operation(w,'execute',args,result)
            call args%delete()
        end subroutine issue
    end subroutine run_registry_tests

    subroutine run_assistant_panel_tests(ut, ti)
        use qt, only: QApplication_processEvents, QWidget, QMainWindow, QToolButton, QRect, QPoint, Qt_RightDockWidgetArea
        use studio_assistant_panel, only: assistant_panel_t, build_assistant_panel
        use studio_theme, only: apply_studio_theme
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(assistant_panel_t), target :: panel
        type(QWidget) :: parent, overlay, content
        type(QMainWindow) :: host
        type(QToolButton) :: files, selection, view
        type(QPoint) :: footer, approval
        character(*), parameter :: draft = repeat('Adjust the width and height. ', 8)

        parent = QWidget()
        call apply_studio_theme(parent)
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
        call ut%test(ti)%check(name="Chat menu actions describe saving, copying and exporting", group="studio_assistant_panel", &
            res=index(panel%save_button%stringProperty('statusTip'),'folder')>0.and. &
            index(panel%copy_chat%stringProperty('statusTip'),'clipboard')>0.and. &
            index(panel%export_chat%stringProperty('statusTip'),'file')>0, expected=.true.)
        ti = ti + 1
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
        call panel%model%addItem('Test agent')
        call panel%agent_model%addItem('Test model')
        call panel%team_mode%setChecked(.true.)
        call panel%team_settings%show()
        call panel%attachment_list%addItem('drawing.igs')
        call panel%attachment_list%addItem('reference.png')
        call panel%attachment_bar%show()
        call panel%context_bar%show()
        call panel%prompt%setPlainText(draft)
        call panel%sync(.true., .true.)
        call panel%show_request('ForCAD Studio approval', 'Move 5 mm', 'Tool arguments', .true.)
        call panel%permission_details%click()
        call overlay%resize(318, 357)
        call QApplication_processEvents()
        footer = panel%stop%mapTo(overlay, QPoint(0, panel%stop%height()))
        approval = panel%allow_once%mapTo(overlay, QPoint(panel%allow_once%width(), panel%allow_once%height()))
        if(footer%y>357.or.approval%x>overlay%width())write(*,*) 'Assistant bounds (width, height, approval, Stop):', &
            overlay%width(),overlay%height(),approval%x,approval%y,footer%y
        call ut%test(ti)%check(name="Short Assistant keeps approvals and Stop within reach", group="studio_assistant_panel", &
            res=panel%stop%isVisible() .and. panel%allow_once%isVisible() .and. panel%active_model%isVisible() .and. &
            approval%x<=overlay%width() .and. approval%y<footer%y .and. footer%y<=357 .and. panel%transcript%height()>0, expected=.true.)
        ti = ti + 1
        call panel%permission_box%hide()
        call panel%sync(.false., .true.)
        call panel%continue_scene%show()
        call panel%jump_to_latest%show()
        call QApplication_processEvents()
        footer = panel%ask%mapTo(overlay, QPoint(panel%ask%width(), panel%ask%height()))
        call ut%test(ti)%check(name="Idle Assistant restores controls above the draft and Send", group="studio_assistant_panel", &
            res=panel%ask%isVisible() .and. panel%team_settings%isVisible() .and. panel%agent_model%isVisible() .and. &
            footer%y<=357 .and. footer%x<=overlay%width() .and. panel%prompt%toPlainText()==draft .and. &
            panel%attachment_list%count()==2, expected=.true.)
        ti = ti + 1
        call panel%continue_scene%hide()
        call panel%sync(.true., .true.)
        call overlay%resize(318, 530)
        call QApplication_processEvents()
        call ut%test(ti)%check(name="Growing Assistant restores model options without losing context", group="studio_assistant_panel", &
            res=panel%agent_model%isVisible() .and. .not.panel%active_model%isVisible() .and. panel%context_bar%isVisible() .and. &
            panel%prompt%toPlainText()==draft .and. panel%team_mode%isChecked(), expected=.true.)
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

        call read_mcp_response(mailbox, response, response_status)
        call ut%test(ti)%check(name="An unanswered Assistant request returns an empty response", group="studio_assistant_actions", &
            res=response_status==mcp_response_pending .and. len(response)==0, expected=.true.)
        ti = ti + 1

        context%has_shape=.true.
        call check('Command search finds Lighting by HDR and highlight compression', &
            any(search_commands(context,'HDR compression')==command_index('display.lighting')))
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
        call check('Every searchable command declares an icon',all(commands%glyph>0))
        context=command_context(can_fit_selection=.true.,has_curve=.true.)
        camera=search_commands(context,'shift+F')
        fill=search_commands(context,'Coons')
        call check('Fill needs a complete set of boundaries',.not.any(fill==command_index('model.fill-surface')))
        context%can_fill(1)=.true.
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

end module test_actions

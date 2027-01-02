module test_studio_assistant_mailbox
    use test_studio_checks, only: check_result, require_result, setup_failed
    use forunittest, only: unit_tests
    use qt, only: QJsonObject, QApplication_processEvents, QThread_msleep
    use forcad_studio_mcp_mailbox, only: mcp_mailbox, read_mcp_response, submit_mcp_request, close_mcp_mailbox, &
        mcp_response_valid
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_mcp_bridge, only: studio_bridge
    use forcad_studio_state, only: studio_t
    use forcad_studio_edit_history, only: document_undo_stamp
    use test_studio_assistant_requests, only: object, submit, wait_for_review, receive_response, rectangle
    implicit none(type, external)
    private

    public :: check_mailbox_limits, check_project_sessions, check_capture

    character(*), parameter :: check_group = 'studio_assistant_mailbox'

contains

    subroutine check_mailbox_limits(ut, ti, w, bridge, session, before)
        use forcad_studio_mcp_mailbox, only: max_mcp_request_bytes,max_mcp_response_bytes,read_request,publish_response, &
            request_file,retract_mcp_request,mcp_request_claimed
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(studio_bridge), target, intent(inout) :: bridge
        character(*), intent(in) :: session
        type(mcp_mailbox) :: mailbox
        character(:), allocatable :: review
        integer(int64), intent(in) :: before
        character(:), allocatable :: error
        type(QJsonObject) :: result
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
                if (setup_failed(ut, ti, check_group, error)) return
                call read_request(mailbox%directory_fd,request_file,response)
                valid=valid.and.len(response)==length.and.response==payload
            end if
            deallocate(payload)
            call close_mcp_mailbox(mailbox)
        end do
        call check_result(ut, ti, check_group, 'Tool requests respect the 4 MiB byte boundary including UTF-8',valid)

        error=submit_mcp_request(mailbox,session,'{}'//achar(0)//'{}')
        call check_result(ut, ti, check_group, &
            'Embedded NUL cannot hide part of a tool request',len(error)>0.and.mailbox%directory_fd<0)
        call close_mcp_mailbox(mailbox)

        ! Reuse one padded string for all reply sizes, including the oversized denial.
        allocate(character(max_mcp_response_bytes+1)::detail)
        detail(:)=escaped
        valid=.true.
        do delta=-1,1
            if (.not. submit(ut, ti, mailbox, session, rectangle)) return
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
            if (.not. require_result(ut, ti, check_group, 'Bounded tool reply is valid', &
                status == mcp_response_valid)) return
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
        call check_result(ut, ti, check_group, &
            'Escaped replies over 256 KiB keep commit and revision as JSON',valid)

        if (.not. submit(ut, ti, mailbox, session, rectangle)) return
        report=QJsonObject()
        call report%insert('ok',.false.)
        call report%insert('denied',.true.)
        call report%insert('error',detail)
        call publish_response(mailbox%directory_fd,report,.false.)
        call report%delete()
        call read_mcp_response(mailbox,response,status)
        call close_mcp_mailbox(mailbox)
        result=object(response)
        call check_result(ut, ti, check_group, &
            'A large error remains a denial with a bounded message',status==mcp_response_valid.and. &
            .not.result%boolValue('ok').and.result%boolValue('denied').and.result%boolValue('details_omitted').and. &
            len(result%stringValue('error'))>0.and.len(response)<max_mcp_response_bytes)
        call result%delete()

        if (.not. submit(ut, ti, mailbox, session, rectangle)) return
        call retract_mcp_request(mailbox)
        call QThread_msleep(100)
        call QApplication_processEvents()
        call check_result(ut, ti, check_group, &
            'A cancelled queued request cannot reach the design',.not.mcp_request_claimed(mailbox).and. &
            document_undo_stamp(w%document)==before.and.len(bridge%pending_approval())==0)
        call close_mcp_mailbox(mailbox)
        if (.not. submit(ut, ti, mailbox, session, rectangle)) return
        if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
        call retract_mcp_request(mailbox)
        call bridge%decide(.true.)
        call wait_for_revocation(ut, ti, mailbox)
        call check_result(ut, ti, check_group, 'Cancelling a review before the decision leaves no pending edit', &
            len(bridge%pending_approval())==0.and.document_undo_stamp(w%document)==before)
    end subroutine check_mailbox_limits

    subroutine check_project_sessions(ut, ti, w, bridge, directory)
        use forcad_studio_ui, only: activate_project_tab,new_studio_project
        use forcad_studio_platform_files, only: temporary_private_directory,replace_file,create_private_directory, &
            studio_platform,platform_windows
        use forcad_studio_mcp_mailbox, only: mcp_request_waiting
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(studio_bridge), target, intent(inout) :: bridge
        character(:), allocatable :: session
        type(mcp_mailbox) :: mailbox
        character(:), allocatable :: review
        character(*), intent(in) :: directory
        character(:), allocatable :: error
        type(QJsonObject) :: result
        type(mcp_mailbox) :: queued
        character(:),allocatable :: folder,prior_session,replacement
        integer(int64) :: original,blank,old_ticket,ticket
        integer :: first_tab,new_tab
        logical :: replaced

        call new_studio_project(w,directory)
        first_tab=w%project_tabs%active
        if (.not. require_result(ut, ti, check_group, 'Find active tab in the Assistant fixture', &
            first_tab >= 1)) return
        original=document_undo_stamp(w%document)
        session=bridge%start(for_assistant=.true.,require_approval=.true.)
        if (.not. submit(ut, ti, mailbox, session, '{"command":"project.new","arguments":{"new_tab":true}}')) return
        if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
        error=submit_mcp_request(queued,session,'{"tool":"execute","arguments":'//rectangle//'}')
        if (setup_failed(ut, ti, check_group, error)) return
        call bridge%decide(.true.)
        if (.not. receive_response(ut, ti, result, mailbox)) return
        new_tab=w%project_tabs%active
        blank=document_undo_stamp(w%document)
        call check_result(ut, ti, check_group, &
            'An approved new tab in the assigned folder keeps the turn active',result%boolValue('ok').and. &
            result%boolValue('assistant_session_current').and.new_tab/=first_tab)
        call result%delete()
        if (.not. receive_response(ut, ti, result, queued)) return
        call check_result(ut, ti, check_group, &
            'Requests queued before a tab switch cannot edit the new project',.not.result%boolValue('ok').and. &
            index(result%stringValue('error'),'queued')>0.and.document_undo_stamp(w%document)==blank)
        call result%delete()

        if (.not. submit(ut, ti, mailbox, session, rectangle)) return
        if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
        call bridge%decide(.true.)
        call activate_project_tab(w,first_tab)
        if (.not. require_result(ut, ti, check_group, 'Assistant switches back to the original tab', &
            w%project_tabs%active == first_tab .and. first_tab /= new_tab)) return
        call wait_for_revocation(ut, ti, mailbox)
        call check_result(ut, ti, check_group, &
            'A manual tab change revokes an approved edit before dispatch',w%project_tabs%active==first_tab.and. &
            document_undo_stamp(w%document)==original)

        call activate_project_tab(w,new_tab)
        folder=temporary_private_directory(directory,'project.')
        if (.not. require_result(ut, ti, check_group, 'Create an isolated project folder', &
            len(folder) > 0)) return
        call w%document%set_directory(folder)
        session=bridge%start(for_assistant=.true.,require_approval=.true.)
        if (.not. submit(ut, ti, mailbox, session, rectangle)) return
        if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
        review=bridge%pending_approval(old_ticket)
        call bridge%decide(.true.,old_ticket)
        ! Keep the live mailbox and document intact while changing the project folder.
        if (studio_platform() == platform_windows) then
            ! Windows prevents moving a directory with open child handles.
            replacement = temporary_private_directory(directory, 'project.')
            replaced = len(replacement) > 0 .and. replacement /= folder
            if (replaced) call w%document%set_directory(replacement)
        else
            replaced = replace_file(folder, folder//'-old') == 0
            if (replaced) replaced = create_private_directory(folder)
            if (replaced) replaced = replace_file(folder//'-old/.forcad', folder//'/.forcad') == 0
        end if
        if (.not. require_result(ut, ti, check_group, 'Replace project folder while retaining mailbox', replaced)) return
        if (.not. require_result(ut, ti, check_group, 'Folder change retains the pending request', &
            mcp_request_waiting(mailbox))) return
        call wait_for_revocation(ut, ti, mailbox)
        call check_result(ut, ti, check_group, &
            'Changing the assigned project folder invalidates approval',document_undo_stamp(w%document)==blank)

        session=bridge%start(for_assistant=.true.,require_approval=.true.)
        if (.not. submit(ut, ti, mailbox, session, rectangle)) return
        if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
        call bridge%decide(.true.,old_ticket)
        review=bridge%pending_approval(ticket)
        call check_result(ut, ti, check_group, &
            'An old approval ticket cannot authorize a new request',ticket/=old_ticket.and.ticket>0.and.len(review)>0)
        prior_session=session
        session=bridge%start(for_assistant=.true.,require_approval=.false.)
        if (.not. require_result(ut, ti, check_group, 'Previous approval is cleared', &
            .not. mcp_request_waiting(mailbox))) return
        call close_mcp_mailbox(mailbox)
        if (.not. submit(ut, ti, mailbox, session, '{"command":"design.inspect"}')) return
        if (.not. receive_response(ut, ti, result, mailbox)) return
        call check_result(ut, ti, check_group, &
            'A new automatic turn cannot inherit an earlier request',session/=prior_session.and. &
            result%boolValue('ok').and.document_undo_stamp(w%document)==blank)
        call result%delete()
    end subroutine check_project_sessions

    subroutine wait_for_revocation(ut, ti, mailbox)
        use forcad_studio_mcp_mailbox, only: mcp_request_waiting,mcp_request_claimed
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(mcp_mailbox), intent(inout) :: mailbox
        integer :: i

        do i=1,500
            call QApplication_processEvents()
            if(.not.mcp_request_waiting(mailbox))exit
            call QThread_msleep(10)
        end do
        if (.not. require_result(ut, ti, check_group, 'Revocation clears waiting and claimed requests', &
            .not. mcp_request_waiting(mailbox) .and. .not. mcp_request_claimed(mailbox))) return
        call close_mcp_mailbox(mailbox)
    end subroutine wait_for_revocation

    subroutine check_capture(ut, ti, w, bridge, session, directory, reviewed)
        use, intrinsic :: iso_c_binding, only: c_int
        use forcad_studio_platform_files, only: current_directory,remove_child
        use forcad_studio_mcp_mailbox, only: mcp_request_waiting,capture_file,mcp_request_claimed,retract_mcp_request
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(studio_bridge), target, intent(inout) :: bridge
        character(*), intent(in) :: session
        type(mcp_mailbox) :: mailbox
        character(:), allocatable :: review
        character(*), intent(in) :: directory
        character(:), allocatable :: error
        type(QJsonObject) :: result
        logical,intent(in) :: reviewed
        character(:),allocatable :: path
        logical :: exists,held,removed
        integer(int64) :: stamp

        stamp=document_undo_stamp(w%document)
        path=directory//'settled.png'
        ! Hold the refinement timer across one mailbox poll, independent of CPU speed.
        if(reviewed)then
            if (.not. submit(ut, ti, mailbox, session, &
                '{"command":"project.screenshot","arguments":{"path":"settled.png"}}')) return
            if (.not. wait_for_review(ut, ti, bridge, mailbox, review)) return
            call bridge%decide(.true.)
        else
            error=submit_mcp_request(mailbox,session,'{"tool":"export_file","arguments":{"path":"settled.png"}}')
            if (setup_failed(ut, ti, check_group, error)) return
        end if
        call w%display_cache%timer%start(60000)
        call QThread_msleep(100)
        call QApplication_processEvents()
        inquire(file=path,exist=exists)
        held=mcp_request_waiting(mailbox,capture_file).and..not.mcp_request_claimed(mailbox)
        call w%display_cache%timer%stop()
        if (.not. receive_response(ut, ti, result, mailbox)) return
        call check_result(ut, ti, check_group, &
            trim(merge('Reviewed ','Automatic',reviewed))//' capture waits for refinement and leaves Undo unchanged', &
            held.and..not.exists.and.result%boolValue('ok').and.document_undo_stamp(w%document)==stamp)
        call result%delete()
        if (.not. require_result(ut, ti, check_group, 'Remove the test screenshot', &
            remove_child(current_directory,path,0_c_int) == 0)) return

        if(reviewed)then
            call check_frame_folder(ut,ti,w,bridge,session,directory)
            return
        end if
        call w%display_cache%timer%start(60000)
        error=submit_mcp_request(mailbox,session,'{"tool":"export_file","arguments":{"path":"settled.png"}}')
        if (setup_failed(ut, ti, check_group, error)) return
        call QThread_msleep(100)
        call QApplication_processEvents()
        held=mcp_request_waiting(mailbox,capture_file)
        call retract_mcp_request(mailbox,removed)
        call close_mcp_mailbox(mailbox)
        call w%display_cache%timer%stop()
        call QThread_msleep(100)
        call QApplication_processEvents()
        inquire(file=path,exist=exists)
        call check_result(ut, ti, check_group, &
            'Cancelling a capture waiting for a frame prevents a late export',held.and.removed.and..not.exists)
    end subroutine check_capture

    subroutine check_frame_folder(ut,ti,w,bridge,session,directory)
        use forcad_studio_progressive, only: output_active,output_filter,stop_output
        use forcad_studio_operations, only: execute_operation
        use qt, only: QDir_exists
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),target,intent(inout) :: w
        type(studio_bridge),target,intent(inout) :: bridge
        character(*),intent(in) :: session,directory
        character(*),parameter :: job='{"path":"orbit.frames","frames":2,"fps":30000,"fps_denominator":1001,'// &
            '"rotation_degrees":30,"axis":[1,2,3],"pivot":[4,5,6],"translation":[1,0,0],"include_endpoint":false,"filter":"temporal"}'
        type(mcp_mailbox) :: mailbox
        type(QJsonObject) :: result,args
        character(:),allocatable :: review,error,path
        logical :: ready,render

        path=directory//'orbit.frames'
        render=w%display%render
        w%display%render=.true.
        error=submit_mcp_request(mailbox,session,'{"tool":"export_file","arguments":'//job//'}')
        if(setup_failed(ut,ti,check_group,error))return
        if(.not.wait_for_review(ut,ti,bridge,mailbox,review))return
        ready=index(review,'orbit.frames')>0.and..not.QDir_exists(path)
        call bridge%decide(.false.)
        if(.not.receive_response(ut,ti,result,mailbox))return
        call check_result(ut,ti,check_group,'Refusing a frame export leaves no directory or trace', &
            ready.and..not.result%boolValue('ok').and..not.QDir_exists(path).and..not.output_active(w))
        call result%delete()
        error=submit_mcp_request(mailbox,session,'{"tool":"export_file","arguments":'//job//'}')
        if(setup_failed(ut,ti,check_group,error))return
        if(.not.wait_for_review(ut,ti,bridge,mailbox,review))return
        call bridge%decide(.true.)
        if(.not.receive_response(ut,ti,result,mailbox))return
        ready=result%boolValue('ok').and.QDir_exists(path).and.output_filter(w)=='temporal'
        call result%delete()
        args=object(job)
        call execute_operation(w,'export_file',args,result)
        ready=ready.and..not.result%boolValue('ok').and.output_active(w).and..not.w%orbit_relative.and. &
            w%orbit%denominator==1001.and.all(w%orbit%axis==[1,2,3]).and..not.w%orbit%include_endpoint
        call result%delete()
        call stop_output(w)
        ready=ready.and..not.QDir_exists(path)
        call execute_operation(w,'export_file',args,result)
        call check_result(ut,ti,check_group,'An approved export reserves once and an empty cancelled folder can be retried', &
            ready.and.result%boolValue('ok').and.output_active(w))
        call args%delete()
        call result%delete()
        call stop_output(w)
        w%display%render=render
    end subroutine check_frame_folder

end module test_studio_assistant_mailbox

module test_studio_assistant_requests
    use test_studio_checks, only: setup_failed, fail_case
    use forunittest, only: unit_tests
    use qt, only: QJsonObject, QJsonDocument, QJsonDocument_fromJson, QApplication_processEvents, QThread_msleep
    use forcad_studio_mcp_mailbox, only: mcp_mailbox, read_mcp_response, mcp_response_pending, submit_mcp_request, &
        close_mcp_mailbox, mcp_response_valid
    use forcad_studio_mcp_bridge, only: studio_bridge
    use forcad_studio_state, only: studio_t
    use forcad_studio_operations, only: execute_operation
    implicit none(type, external)
    private
    character(*), parameter :: check_group = 'studio_assistant_requests'

    public :: object, submit, wait_for_review, receive_response, issue, rectangle

    character(*),parameter :: rectangle='{"command":"model.rectangle",'// &
        '"arguments":{"name":"Panel","origin":[0,0,0],"values":[20,40,0]}}'

contains

    function object(json) result(item)
        character(*),intent(in) :: json
        type(QJsonObject) :: item
        type(QJsonDocument) :: doc

        doc=QJsonDocument_fromJson(json)
        item=doc%object()
        call doc%delete()
    end function object

    logical function submit(ut, ti, mailbox, session, json) result(sent)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(mcp_mailbox), intent(inout) :: mailbox
        character(*), intent(in) :: session
        character(:), allocatable :: error
        character(*),intent(in) :: json

        error=submit_mcp_request(mailbox,session,'{"tool":"execute","arguments":'//json//'}')
        sent = .not. setup_failed(ut, ti, check_group, error)
    end function submit

    logical function wait_for_review(ut, ti, bridge, mailbox, review) result(ready)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_bridge), target, intent(inout) :: bridge
        type(mcp_mailbox), intent(inout) :: mailbox
        character(:), allocatable, intent(out) :: review
        type(QJsonObject) :: result
        integer :: i

        do i=1,500
            call QApplication_processEvents()
            review=bridge%pending_approval()
            ready = len(review) > 0
            if (ready) return
            call QThread_msleep(10)
        end do
        if (.not. receive_response(ut, ti, result, mailbox)) return
        call fail_case(ut, ti, check_group, 'No operation review received. '//result%stringValue('error'))
        call result%delete()
    end function wait_for_review

    logical function receive_response(ut, ti, result, source) result(received)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(QJsonObject), intent(out) :: result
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
        received = status == mcp_response_valid
        if (received) then
            result = object(response)
        else if (status == mcp_response_pending) then
            call fail_case(ut, ti, check_group, 'Timed out waiting for an Assistant response')
        else
            call fail_case(ut, ti, check_group, 'Invalid Assistant response')
        end if
    end function receive_response

    subroutine issue(w, result, json)
        type(studio_t), target, intent(inout) :: w
        type(QJsonObject), intent(out) :: result
        type(QJsonObject) :: args
        character(*),intent(in) :: json

        args=object(json)
        call execute_operation(w,'execute',args,result)
        call args%delete()
    end subroutine issue

end module test_studio_assistant_requests

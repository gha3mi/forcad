module forcad_studio_mcp_mailbox
    use, intrinsic :: iso_c_binding, only: c_char,c_int,c_int64_t,c_null_char,c_size_t
    use qt, only: QJsonObject
    use forcad_studio_platform_files, only: file_metadata,current_directory,open_directory,open_regular,close_file, &
        inspect_file,inspect_entry,is_regular_file,same_file,create_private_file,rename_child,remove_child, &
        read_file,write_file,make_private_child
    use forcad_studio_project_folder, only: canonical_project_folder
    implicit none(type, external)
    private
    public :: mcp_mailbox, submit_mcp_request, read_mcp_response, close_mcp_mailbox
    public :: mcp_mailbox_exists, mcp_request_waiting, mcp_request_claimed, retract_mcp_request
    public :: mcp_response_pending, mcp_response_valid, mcp_response_invalid
    public :: read_request, publish_response, request_file, running_file, approval_file, capture_file, mark_capture_wait
    public :: max_mcp_request_bytes, max_mcp_response_bytes, max_mcp_frame_bytes
    public :: mcp_queue_seconds, mcp_approval_seconds, mcp_review_seconds, mcp_running_seconds, mcp_tool_timeout_seconds

    integer, parameter :: max_mcp_request_bytes=4*1024*1024, max_mcp_response_bytes=256*1024
    ! JSON-RPC also wraps the tool catalog, request ID and escaped text alongside structured content.
    integer, parameter :: max_mcp_frame_bytes=16*1024*1024
    integer, parameter :: mcp_queue_seconds=30, mcp_approval_seconds=120, mcp_review_seconds=mcp_approval_seconds+15
    integer, parameter :: mcp_running_seconds=420
    integer, parameter :: mcp_tool_timeout_seconds=mcp_queue_seconds+mcp_review_seconds+mcp_running_seconds+15
    integer, parameter :: mcp_response_pending=0, mcp_response_valid=1, mcp_response_invalid=2
    character(*), parameter :: request_file='request.json', temporary_file='.request.tmp', running_file='running.json', &
        approval_file='awaiting-approval', capture_file='awaiting-frame', response_file='response.json', reply_tmp='.response.tmp'

    type :: mcp_mailbox
        integer(c_int) :: root_fd=-1, directory_fd=-1
        type(file_metadata) :: identity=file_metadata(0,0,0,0,0_c_int64_t,0_c_int64_t,0_c_int64_t)
        character(:), allocatable :: name
    end type mcp_mailbox

contains

    function submit_mcp_request(mailbox,session,payload) result(problem)
        type(mcp_mailbox), intent(out) :: mailbox
        character(*), intent(in) :: session,payload
        character(:), allocatable :: problem,canonical
        type(file_metadata) :: metadata
        integer(c_int) :: status,file
        logical :: written

        if(len(payload)>max_mcp_request_bytes)then
            problem='The ForCAD Studio tool request exceeds 4 MiB. Break the edit into smaller requests.'
            return
        end if
        if(len(payload)==0.or.index(payload,c_null_char)>0)then
            problem='Send a complete ForCAD Studio tool request as JSON.'
            return
        end if
        problem='ForCAD Studio MCP is unavailable. Send a new Assistant message with tools enabled, '// &
            'or reconnect an external client to a live session.'
        if(len(session)<=1)return
        if(index(session,c_null_char)>0)return
        canonical=canonical_project_folder(session)
        if(len(canonical)/=len(session).or.canonical/=session)return

        mailbox%root_fd=open_directory(current_directory,session)
        if(mailbox%root_fd<0)return
        status=inspect_file(mailbox%root_fd,metadata)
        if(status/=0.or.metadata%is_private/=1)then
            call close_mcp_mailbox(mailbox)
            return
        end if

        problem='Could not open a ForCAD Studio mailbox. Check whether the session is still active.'
        mailbox%name=make_private_child(mailbox%root_fd,'mcp-')
        if(len(mailbox%name)==0)then
            call close_mcp_mailbox(mailbox)
            return
        end if
        mailbox%directory_fd=open_directory(mailbox%root_fd,mailbox%name)
        status=inspect_file(mailbox%directory_fd,mailbox%identity)
        if(status/=0.or.mailbox%identity%is_private/=1)then
            ! Do not unlink files in a directory whose identity we could not verify.
            if(mailbox%directory_fd>=0)status=close_file(mailbox%directory_fd)
            mailbox%directory_fd=-1
            call close_mcp_mailbox(mailbox)
            return
        end if

        file=create_private_file(mailbox%directory_fd,temporary_file)
        if(file<0)then
            problem='Could not create the private request file in the ForCAD Studio mailbox.'
            call close_mcp_mailbox(mailbox)
            return
        end if
        written=write_payload(file,payload)
        status=close_file(file)
        if(.not.written.or.status/=0)then
            problem='Could not write the ForCAD Studio request file.'
        else
            status=rename_child(mailbox%directory_fd,temporary_file,mailbox%directory_fd,request_file,0_c_int)
            if(status==0)then
                problem=''
                return
            end if
            problem='Could not publish the request in the ForCAD Studio mailbox.'
        end if
        call close_mcp_mailbox(mailbox)
    end function submit_mcp_request

    logical function write_payload(descriptor,payload) result(written)
        integer(c_int), intent(in) :: descriptor
        character(kind=c_char,len=*), intent(in) :: payload
        integer(c_size_t) :: offset,length
        integer(c_int64_t) :: count

        offset=0
        length=len(payload,kind=c_size_t)
        do while(offset<length)
            count=write_file(descriptor,payload(offset+1:),length-offset)
            if(count<=0)exit
            offset=offset+count
        end do
        written=offset==length
    end function write_payload

    logical function mcp_mailbox_exists(mailbox) result(exists)
        type(mcp_mailbox), intent(in) :: mailbox
        type(file_metadata) :: metadata

        exists=.false.
        if(mailbox%directory_fd<0)return
        if(inspect_entry(mailbox%root_fd,mailbox%name,metadata)/=0)return
        exists=metadata%is_private==1.and.same_file(metadata,mailbox%identity)
    end function mcp_mailbox_exists

    subroutine mark_capture_wait(directory)
        integer(c_int),intent(in) :: directory
        integer(c_int) :: marker,status

        ! Leave request.json retractable until the actual export. Avoid a
        ! write on every paint tick while refinement or tracing continues.
        if(file_present(directory,capture_file))return
        marker=create_private_file(directory,capture_file)
        if(marker>=0)status=close_file(marker)
    end subroutine

    logical function mcp_request_waiting(mailbox,marker) result(waiting)
        character(*),optional,intent(in) :: marker
        type(mcp_mailbox), intent(in) :: mailbox
        type(file_metadata) :: metadata

        waiting=.false.
        if(mailbox%directory_fd<0)return
        if(present(marker))then
            if(inspect_entry(mailbox%directory_fd,marker,metadata)/=0)return
        else
            if(inspect_entry(mailbox%directory_fd,approval_file,metadata)/=0)return
        end if
        waiting=is_regular_file(metadata).and.metadata%is_private==1.and.metadata%links==1.and.metadata%bytes==0
    end function mcp_request_waiting

    logical function file_present(directory,name) result(present)
        integer(c_int), intent(in) :: directory
        character(*), intent(in) :: name
        type(file_metadata) :: metadata

        present=inspect_entry(directory,name,metadata)==0
    end function file_present

    logical function mcp_request_claimed(mailbox) result(claimed)
        type(mcp_mailbox), intent(in) :: mailbox

        claimed=file_present(mailbox%directory_fd,running_file)
        if(.not.claimed)claimed=file_present(mailbox%directory_fd,response_file)
    end function mcp_request_claimed

    subroutine read_mcp_response(mailbox,response,response_status)
        type(mcp_mailbox), intent(in) :: mailbox
        character(kind=c_char,len=:), allocatable, intent(out) :: response
        integer, intent(out) :: response_status

        if(.not.file_present(mailbox%directory_fd,response_file))then
            response=''
            response_status=mcp_response_pending
            return
        end if
        call read_payload(mailbox%directory_fd,response_file,max_mcp_response_bytes,response)
        response_status=merge(mcp_response_valid,mcp_response_invalid,len(response)>0)
    end subroutine read_mcp_response

    subroutine read_request(directory,name,payload)
        integer(c_int), intent(in) :: directory
        character(*), intent(in) :: name
        character(kind=c_char,len=:), allocatable, intent(out) :: payload

        call read_payload(directory,name,max_mcp_request_bytes,payload)
    end subroutine read_request

    ! Transfer the validated buffer directly to the caller. Returning a large
    ! character function result can create a second copy on the thread stack.
    subroutine read_payload(directory,name,limit,payload)
        integer(c_int), intent(in) :: directory
        character(*), intent(in) :: name
        integer, intent(in) :: limit
        character(kind=c_char,len=:), allocatable, intent(out) :: payload
        character(kind=c_char,len=:), allocatable :: buffer
        type(file_metadata) :: metadata
        integer(c_int) :: file,status
        integer(c_size_t) :: length,offset
        integer(c_int64_t) :: count

        payload=''
        file=open_regular(directory,name)
        if(file<0)return
        status=inspect_file(file,metadata)
        if(status==0)then
            if(is_regular_file(metadata).and.metadata%is_private==1.and.metadata%links==1.and. &
                metadata%bytes>0.and.metadata%bytes<=limit)then
                length=int(metadata%bytes,c_size_t)
                allocate(character(kind=c_char,len=length)::buffer)
                offset=0
                do while(offset<length)
                    count=read_file(file,buffer(offset+1:),length-offset)
                    if(count<=0)exit
                    offset=offset+count
                end do
                status=inspect_file(file,metadata)
                if(offset==length.and.status==0)then
                    if(metadata%bytes==length.and.metadata%is_private==1.and.metadata%links==1.and. &
                        index(buffer,c_null_char)==0)call move_alloc(buffer,payload)
                end if
            end if
        end if
        status=close_file(file)
    end subroutine read_payload

    subroutine publish_response(directory,response,committed)
        integer(c_int), intent(in) :: directory
        type(QJsonObject), intent(in) :: response
        logical, intent(in) :: committed
        type(QJsonObject) :: summary
        character(:), allocatable :: payload,revision
        integer(c_int) :: file,status
        logical :: written,ok

        payload=response%toJson(.true.)
        if(len(payload)>max_mcp_response_bytes)then
            ! Never truncate JSON or turn a completed edit into a transport failure.
            ok=response%boolValue('ok')
            summary=QJsonObject()
            call summary%insert('ok',ok)
            call summary%insert('details_omitted',.true.)
            call summary%insert('committed',committed)
            revision=response%stringValue('design_revision')
            if(len(revision)>0.and.len(revision)<=256)call summary%insert('design_revision',revision)
            if(response%contains('assistant_session_current'))then
                call summary%insert('assistant_session_current',response%boolValue('assistant_session_current'))
            end if
            if(committed)then
                call summary%insert(trim(merge('message','error  ',ok)), &
                    'The design changed. Details exceed 256 KiB. Do not repeat this edit. Inspect the affected objects by ID.')
            else if(ok)then
                call summary%insert('message', &
                    'The command completed. Details exceed 256 KiB. Inspect fewer objects or request a smaller page.')
            else
                if(response%boolValue('denied'))call summary%insert('denied',.true.)
                if(response%boolValue('approval_invalidated'))call summary%insert('approval_invalidated',.true.)
                call summary%insert('error', &
                    'The command failed. Details exceed 256 KiB. Inspect the design and narrow the request.')
            end if
            payload=summary%toJson(.true.)
            call summary%delete()
        end if
        file=create_private_file(directory,reply_tmp)
        if(file<0)return
        written=write_payload(file,payload)
        status=close_file(file)
        if(written.and.status==0)then
            status=rename_child(directory,reply_tmp,directory,response_file,0_c_int)
            if(status==0)return
        end if
        status=remove_child(directory,reply_tmp,0_c_int)
    end subroutine publish_response

    subroutine retract_mcp_request(mailbox,removed)
        type(mcp_mailbox), intent(in) :: mailbox
        logical, optional, intent(out) :: removed
        integer(c_int) :: status

        status=-1
        if(mailbox%directory_fd>=0)status=remove_child(mailbox%directory_fd,request_file,0_c_int)
        if(present(removed))removed=status==0
    end subroutine retract_mcp_request

    subroutine close_mcp_mailbox(mailbox)
        type(mcp_mailbox), intent(inout) :: mailbox
        integer(c_int) :: status

        if(mailbox%directory_fd>=0)then
            call retract_mcp_request(mailbox)
            status=remove_child(mailbox%directory_fd,temporary_file,0_c_int)
            ! A caller can stop after a claim. Retire only this mailbox's files,
            ! even when a late reply would otherwise stay until the session closes.
            status=remove_child(mailbox%directory_fd,running_file,0_c_int)
            status=remove_child(mailbox%directory_fd,reply_tmp,0_c_int)
            status=remove_child(mailbox%directory_fd,response_file,0_c_int)
            status=remove_child(mailbox%directory_fd,approval_file,0_c_int)
            status=remove_child(mailbox%directory_fd,capture_file,0_c_int)
            if(mcp_mailbox_exists(mailbox))status=remove_child(mailbox%root_fd,mailbox%name,1_c_int)
            status=close_file(mailbox%directory_fd)
        end if
        if(mailbox%root_fd>=0)status=close_file(mailbox%root_fd)
        mailbox=mcp_mailbox()
    end subroutine close_mcp_mailbox

end module forcad_studio_mcp_mailbox

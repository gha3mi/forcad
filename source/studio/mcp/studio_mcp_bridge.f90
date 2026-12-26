! Dispatch local MCP mailbox requests on ForCAD Studio's Qt event thread.
module studio_mcp_bridge
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: iso_c_binding, only: c_char,c_int,c_int64_t,c_size_t
    use qt, only: QApplication_activeModalWidget, QDir_Dirs, QDir_entryList, QDir_NoDotAndDotDot, &
        QJsonDocument, QJsonDocument_fromJson, QJsonObject, QJsonValue_Object, QJsonValue_String, qt_string, &
        QDir_removeRecursively, QTimer, QWidget
    use studio_ai_cursor, only: set_studio_ai_tool_cursor, hide_studio_ai_cursor
    use studio_state, only: studio_t,studio_callback_t
    use studio_storage_paths, only: studio_work_directory
    use studio_mcp_refinement, only: patch_approval_summary
    use studio_presentation_text, only: integer_text
    use studio_mcp_interfaces, only: assembly_approval_summary
    use studio_mcp_effects, only: studio_tool_effect,studio_tool_result_effect,review_studio_change
    use studio_mcp_paths, only: checked_export_path
    use studio_mcp_mesh, only: mesh_approval_summary,mesh_finding_revision
    use studio_mcp_dimension_inputs, only: read_dimension_change
    use fordebug, only: debug
    use studio_mcp_controls, only: control_approval_summary
    use studio_mcp_mailbox, only: max_mcp_request_bytes
    use studio_edit_history, only: document_undo_stamp
    use studio_knot_interaction, only: knot_edit_in_progress
    use studio_live_viewport, only: transform_dragging
    use studio_selection, only: selection_set_t
    use studio_exchange, only: studio_exchange_suffix
    use studio_operations, only: execute_operation,prepare_operation,dispatch_operation,requires_approval,reject_request
    use studio_platform_files, only: file_metadata,current_directory,open_directory,open_regular,close_file, &
        inspect_file,inspect_entry,is_regular_file,same_file,create_private_file,rename_child,remove_child, &
        read_file,write_file,temporary_private_directory
    implicit none(type, external)
    private
    public :: bind_studio_mcp, start_studio_mcp, stop_studio_mcp, finish_studio_mcp
    public :: highlight_mesh_finding,studio_tool_effect,studio_tool_result_effect,checked_export_path
    public :: pending_studio_mcp_approval, decide_studio_mcp_approval, rebind_assistant_mcp_project

    integer,parameter :: calls_per_tick=2
    integer,parameter :: approval_waiting=0, approval_allowed=1, approval_denied=2, approval_seconds=120
    character(*),parameter :: request_file='request.json', running_file='running.json', &
        response_file='response.json', temporary_file='.response.tmp', approval_file='awaiting-approval'
    abstract interface
        subroutine tool_start_observer(name,args)
            import QJsonObject
            implicit none(type, external)
            character(*),intent(in) :: name
            type(QJsonObject),intent(in) :: args
        end subroutine tool_start_observer

        subroutine tool_observer(name,result,args,from_assistant,committed)
            import QJsonObject
            implicit none(type, external)
            character(*),intent(in) :: name
            type(QJsonObject),intent(in) :: result
            type(QJsonObject),intent(in) :: args
            logical,intent(in) :: from_assistant,committed
        end subroutine tool_observer
    end interface

    type(studio_t),pointer :: workspace=>null()
    procedure(tool_observer),pointer :: observe=>null()
    procedure(tool_start_observer),pointer :: observe_start=>null()
    type(QTimer) :: timer
    type :: mailbox_session
        character(:),allocatable :: path, project_directory
        type(qt_string),allocatable :: previous_mailboxes(:)
        integer(int64) :: document_revision=-1
        integer(c_int) :: root_fd=-1,project_fd=-1
    end type mailbox_session

    type :: studio_approval
        integer(c_int) :: directory=-1
        integer :: decision=approval_waiting
        integer(int64) :: started=0, ticket=0
        integer(int64) :: lattice_revision=-1_int64
        integer :: units(2)=0, focus(6)=0
        logical :: selection_dependent=.false.
        type(selection_set_t) :: selection=selection_set_t()
        type(studio_tool_effect) :: effect=studio_tool_effect()
        character(:),allocatable :: payload,project_path,mailbox
    end type studio_approval

    type(mailbox_session) :: external_session,assistant_session
    type(studio_approval) :: pending
    integer(int64) :: next_ticket=0
    logical :: dispatching=.false.,assistant_requires_approval=.false.,assistant_switching_project=.false.

contains

    subroutine highlight_mesh_finding(mesh,cell,revision,error)
        integer,intent(in) :: mesh,cell
        character(*),intent(in) :: revision
        character(:),allocatable,intent(out) :: error
        type(QJsonObject) :: args,result
        error='This mesh has changed. Check its quality again.'
        if(.not.associated(workspace))return
        if(len(revision)==0.or.mesh_finding_revision(workspace,mesh)/=revision)return
        args=QJsonObject()
        call args%insert('id',mesh)
        call args%insert('cell',cell)
        call execute_operation(workspace,'pick_mesh_cell',args,result)
        error=result%stringValue('error')
        call args%delete()
        call result%delete()
    end subroutine

    subroutine bind_studio_mcp(s,observer,started)
        type(studio_t),intent(inout),target :: s
        procedure(tool_observer) :: observer
        procedure(tool_start_observer),optional :: started

        workspace=>s
        s%callback%workspace=>s
        observe=>observer
        nullify(observe_start)
        if(present(started))observe_start=>started
        timer=QTimer(s%window)
        call timer%timeout%connect(poll_mailbox,s%callback)
    end subroutine bind_studio_mcp

    function start_studio_mcp(for_assistant,require_approval) result(path)
        logical,intent(in),optional :: for_assistant,require_approval
        character(:),allocatable :: path

        path=''
        if(.not.associated(workspace))return
        if(present(for_assistant))then
            if(for_assistant)then
                ! Each turn has its own mailbox, even when only the approval mode changes.
                call stop_studio_mcp(.true.)
                if(workspace%home_active.or..not.allocated(workspace%document%project_directory))return
                path=open_session(assistant_session,workspace%document%project_directory)
                if(len(path)>0)then
                    assistant_session%document_revision=workspace%document%document_revision
                    if(present(require_approval))assistant_requires_approval=require_approval
                end if
                return
            end if
        end if
        path=open_session(external_session,workspace%document%project_directory)
    end function start_studio_mcp

    function open_session(session,project) result(path)
        type(mailbox_session),intent(inout) :: session
        character(*),intent(in),optional :: project
        character(:),allocatable :: path

        if(allocated(session%path))then
            path=session%path
            return
        end if
        path=''
        if(present(project))then
            session%project_fd=open_directory(current_directory,project)
            if(session%project_fd<0)return
            session%project_directory=project
        end if
        path=temporary_private_directory(studio_work_directory(project),'mcp.')
        if(len(path)==0)then
            call close_session(session)
            return
        end if
        session%path=path
        session%root_fd=open_directory(current_directory,path)
        if(.not.session_path_current(session).or.(present(project).and..not.project_current(session)))then
            call close_session(session)
            path=''
            return
        end if
        if(.not.timer%isActive())call timer%start(60)
    end function open_session

    subroutine stop_studio_mcp(for_assistant)
        logical,intent(in),optional :: for_assistant
        logical :: embedded

        embedded=.false.
        if(present(for_assistant))embedded=for_assistant
        if(embedded)then
            assistant_requires_approval=.false.
            call clear_pending_approval()
            call close_session(assistant_session)
        else
            call close_session(external_session)
            if(associated(workspace).and.assistant_session%root_fd<0)call hide_studio_ai_cursor(workspace)
        end if
        if(external_session%root_fd<0.and.assistant_session%root_fd<0)then
            if(.not.timer%isNull())call timer%stop()
        end if
    end subroutine stop_studio_mcp

    subroutine close_session(session)
        type(mailbox_session),intent(inout) :: session
        integer(c_int) :: status
        logical :: removed

        if(session%root_fd>=0)then
            if(session_path_current(session))removed=QDir_removeRecursively(session%path)
            status=close_file(session%root_fd)
        end if
        if(session%project_fd>=0)status=close_file(session%project_fd)
        session=mailbox_session()
    end subroutine close_session

    logical function directory_current(parent,name,fd,require_private) result(current)
        integer(c_int),intent(in) :: parent,fd
        character(*),intent(in) :: name
        logical,intent(in) :: require_private
        type(file_metadata) :: original,entry

        current=.false.
        if(fd<0)return
        if(inspect_file(fd,original)/=0)return
        if(require_private.and.original%is_private/=1)return
        if(inspect_entry(parent,name,entry)/=0)return
        current=same_file(original,entry)
    end function directory_current

    logical function session_path_current(session) result(current)
        type(mailbox_session),intent(in) :: session

        current=.false.
        if(.not.allocated(session%path))return
        current=directory_current(current_directory,session%path,session%root_fd,.true.)
    end function session_path_current

    logical function project_current(session) result(current)
        type(mailbox_session),intent(in) :: session

        current=.false.
        if(.not.allocated(session%project_directory).or..not.allocated(workspace%document%project_directory))return
        if(len(workspace%document%project_directory)/=len(session%project_directory))return
        if(workspace%document%project_directory/=session%project_directory)return
        current=directory_current(current_directory,session%project_directory,session%project_fd,.false.)
    end function project_current

    logical function assistant_session_current() result(current)
        current=.false.
        if(workspace%home_active.or.assistant_session%root_fd<0)return
        if(workspace%document%document_revision/=assistant_session%document_revision)return
        if(.not.project_current(assistant_session))return
        current=session_path_current(assistant_session)
    end function assistant_session_current

    subroutine finish_studio_mcp()
        call stop_studio_mcp(.true.)
        call stop_studio_mcp()
        if(.not.timer%isNull())call timer%delete()
        nullify(workspace,observe,observe_start)
    end subroutine finish_studio_mcp

    logical function rebind_assistant_mcp_project(s) result(rebound)
        type(studio_t),intent(in) :: s

        rebound=.false.
        if(.not.assistant_switching_project.or..not.associated(workspace,s%callback%workspace).or.assistant_session%root_fd<0)return
        if(s%home_active.or..not.project_current(assistant_session))return
        if(.not.session_path_current(assistant_session))return
        assistant_session%document_revision=s%document%document_revision
        rebound=.true.
    end function rebind_assistant_mcp_project

    function current_project_path() result(path)
        character(:),allocatable :: path

        path=''
        if(allocated(workspace%document%project_path))path=workspace%document%project_path
    end function current_project_path

    subroutine run_studio_mcp_tool(name,args,result,from_assistant)
        character(*),intent(in) :: name
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(out) :: result
        logical,intent(in) :: from_assistant
        logical :: external_cursor,rebound
        integer(int64) :: revision

        if(.not.associated(workspace))then
            result=failed('ForCAD Studio is still starting.')
        else if(dispatching)then
            result=failed('ForCAD Studio is running another command.')
        else
            dispatching=.true.
            assistant_switching_project=from_assistant.and.(name=='open_project'.or.name=='new_project'.or.name=='switch_project_tab')
            external_cursor=.not.from_assistant.and.assistant_session%root_fd<0
            if(from_assistant.and.associated(observe_start))call observe_start(name,args)
            if(external_cursor)call set_studio_ai_tool_cursor(workspace,name,args)
            revision=workspace%document%document_revision
            call dispatch_operation(workspace,name,args,result)
            if(assistant_switching_project.and.result%boolValue('ok'))then
                rebound=rebind_assistant_mcp_project(workspace)
                if(rebound.and.revision/=workspace%document%document_revision)then
                    ! Reject old calls, including any queued during the switch, before considering fresh requests.
                    assistant_session%previous_mailboxes=QDir_entryList(assistant_session%path,ior(QDir_Dirs,QDir_NoDotAndDotDot))
                end if
                call result%insert('assistant_session_current',rebound)
            end if
            if(external_cursor)call set_studio_ai_tool_cursor(workspace,name,args,result)
            assistant_switching_project=.false.
            dispatching=.false.
        end if
    end subroutine run_studio_mcp_tool

    subroutine poll_mailbox(data)
        class(*),intent(inout),optional :: data
        type(QWidget) :: modal

        if(dispatching.or..not.associated(workspace))return
        if(workspace%project_io_busy)return
        if(assistant_session%root_fd>=0)then
            if(.not.assistant_session_current())call stop_studio_mcp(.true.)
        end if
        select type (context=>data)
        type is (studio_callback_t)
            if(.not.associated(context%workspace,workspace))return
            if(workspace%updating.or.workspace%dragging.or.workspace%control_dragging.or.workspace%deformation%drag.or. &
                knot_edit_in_progress(workspace).or.transform_dragging(workspace))return
        class default
            return
        end select
        modal=QApplication_activeModalWidget()
        if(.not.modal%isNull())return
        call process_pending_approval()
        if(pending%directory<0)call poll_session(assistant_session,.true.)
        call poll_session(external_session,.false.)
    end subroutine poll_mailbox

    subroutine poll_session(session,from_assistant)
        type(mailbox_session),intent(inout) :: session
        logical,intent(in) :: from_assistant
        type(qt_string),allocatable :: entries(:)
        integer(c_int) :: fd,status
        type(file_metadata) :: metadata
        integer :: i,count
        logical :: require_approval,stale
        type(debug) :: diagnostic
        type(QJsonObject) :: result
        character(:),allocatable :: name,payload,rejection

        if(.not.session_path_current(session))return
        require_approval=from_assistant.and.assistant_requires_approval
        entries=QDir_entryList(session%path,ior(QDir_Dirs,QDir_NoDotAndDotDot))
        count=0
        do i=1,size(entries)
            name=entries(i)%s
            if(.not.mailbox_name(name))cycle
            fd=open_directory(session%root_fd,name)
            if(fd<0)cycle
            status=inspect_file(fd,metadata)
            if(status==0)then
                if(metadata%is_private/=1)then
                    status=close_file(fd)
                    cycle
                end if
                stale=previous_mailbox(session,name)
                if(stale)then
                    rejection='The active project changed while this request was queued. Inspect the active project and ask again.'
                else if(require_approval)then
                    payload=read_request(fd,request_file)
                    if(queue_approval(fd,name,payload,rejection,diagnostic))return
                else if(wait_for_capture(fd))then
                    status=close_file(fd)
                    return
                end if
                status=rename_child(fd,request_file,fd,running_file,0_c_int)
                if(status==0)then
                    if(stale)then
                        result=failed(rejection)
                        call publish_response(fd,result%toJson(.true.))
                        call result%delete()
                    else if(require_approval)then
                        call deliver_request(fd,from_assistant,payload,rejection,diagnostic=diagnostic)
                    else
                        call deliver_request(fd,from_assistant)
                    end if
                    count=count+1
                end if
            end if
            status=close_file(fd)
            if(count>=calls_per_tick.or.session%root_fd<0)exit
        end do
    end subroutine poll_session

    logical function previous_mailbox(session,name) result(previous)
        type(mailbox_session),intent(in) :: session
        character(*),intent(in) :: name
        integer :: i

        previous=.false.
        if(.not.allocated(session%previous_mailboxes))return
        do i=1,size(session%previous_mailboxes)
            if(session%previous_mailboxes(i)%s/=name)cycle
            previous=.true.
            return
        end do
    end function previous_mailbox

    logical function wait_for_capture(directory) result(waiting)
        use studio_display_refinement, only: display_refinement_pending
        use studio_command_registry, only: commands,command_index
        integer(c_int),intent(in) :: directory
        type(QJsonObject) :: args
        character(:),allocatable :: name
        integer :: i

        ! Leave a PNG request unclaimed until the normal paint loop settles.
        ! Polling continues to check project identity, approval and cancellation.
        waiting=.false.
        if(workspace%surface%isNull().or.workspace%home_active)return
        if(.not.workspace%surface%isVisible().or.workspace%window%isMinimized())return
        if(.not.display_refinement_pending(workspace).and..not.workspace%surface%boolProperty('studioSceneNeedsPaint'))return
        ! Inspect the envelope only. Validation and dispatch still happen
        ! on the claimed payload, without rebuilding the schema on every tick.
        call read_envelope(read_request(directory,request_file),name,args)
        if(len(name)==0)return
        select case(name)
        case('export_file')
            waiting=studio_exchange_suffix(args%stringValue('path'))=='.png'
        case('execute')
            i=command_index(args%stringValue('command'))
            if(i>0)waiting=commands(i)%extension=='.png'
        case default
            waiting=.false.
        end select
        call args%delete()
    end function wait_for_capture

    function pending_studio_mcp_approval(ticket,details,effect) result(summary)
        character(:),allocatable,intent(out),optional :: details
        type(studio_tool_effect),intent(out),optional :: effect
        integer(int64),intent(out),optional :: ticket
        character(:),allocatable :: summary

        summary=''
        if(present(ticket))ticket=0
        if(present(details))details=''
        if(pending%directory<0.or.pending%decision/=approval_waiting)return
        if(.not.approval_current())return
        summary=pending%effect%summary
        if(present(details))details=pending%payload
        if(present(effect))effect=pending%effect
        if(present(ticket))ticket=pending%ticket
    end function pending_studio_mcp_approval

    subroutine decide_studio_mcp_approval(allowed,ticket)
        logical,intent(in) :: allowed
        integer(int64),intent(in),optional :: ticket

        if(pending%directory<0.or.pending%decision/=approval_waiting)return
        if(present(ticket))then
            if(ticket/=pending%ticket)return
        end if
        if(.not.approval_current())return
        pending%decision=merge(approval_allowed,approval_denied,allowed)
    end subroutine decide_studio_mcp_approval

    logical function approval_current() result(current)
        type(file_metadata) :: metadata

        current=.false.
        if(.not.assistant_session_current())return
        if(.not.directory_current(assistant_session%root_fd,pending%mailbox,pending%directory,.true.))return
        current=inspect_entry(pending%directory,request_file,metadata)==0
    end function approval_current

    logical function queue_approval(directory,mailbox,payload,rejection,diagnostic) result(queued)
        use studio_operations,only: validate_light_change
        type(debug),intent(out) :: diagnostic
        integer(c_int),intent(in) :: directory
        character(*),intent(in) :: mailbox,payload
        character(:),allocatable,intent(out) :: rejection
        type(QJsonObject) :: args
        character(:),allocatable :: name,summary,formula
        integer(c_int) :: marker,status
        integer :: id

        queued=.false.
        rejection=''
        call decode_request(payload,name,args,rejection)
        if(len(name)==0)return
        if(len(rejection)>0.or..not.requires_approval(name,args))then
            call args%delete()
            return
        end if

        summary=''
        if(name=='edit_patch')then
            if(args%stringValue('op')=='control')then
                call control_approval_summary(workspace,args,summary,rejection,diagnostic)
            else if(args%stringValue('op')=='dimension')then
                call read_dimension_change(workspace,args,id,formula,rejection,summary)
            else
                call patch_approval_summary(workspace,args,summary,rejection,diagnostic)
            end if
        end if
        if(name=='build_model'.and.args%contains('preview_revision'))then
            rejection='The construction preview changed. Preview the intended design again.'
            if(allocated(workspace%construction))then
                associate(d=>workspace%construction)
                    if(d%ticket==args%stringValue('preview_revision').and.d%stamp==document_undo_stamp(workspace%document))then
                        rejection=d%summary
                        if(d%ready)then
                            rejection=''
                            summary='Apply construction? '//d%summary
                        end if
                    end if
                end associate
            end if
        end if
        if(name=='assemble')call assembly_approval_summary(workspace,args,summary,rejection,diagnostic)
        if(name=='set_light_source')call validate_light_change(workspace,args,rejection)
        if(name=='mesh')call mesh_approval_summary(workspace,args,summary,rejection,diagnostic)
        if(len(rejection)>0)then
            call args%delete()
            return
        end if
        call system_clock(pending%started)
        next_ticket=next_ticket+1
        pending%ticket=next_ticket
        pending%directory=directory
        pending%mailbox=mailbox
        pending%payload=payload
        call review_studio_change(workspace,name,args,summary,pending%effect)
        if(name=='deform_selection')pending%lattice_revision=workspace%deformation%revision
        pending%project_path=current_project_path()
        pending%units=[workspace%document%model_unit,workspace%document%display_unit]
        pending%selection_dependent=uses_selection(name,args)
        if(pending%selection_dependent)then
            pending%focus=selection_focus()
            pending%selection=workspace%selection
        end if
        call args%delete()
        marker=create_private_file(directory,approval_file)
        if(marker>=0)status=close_file(marker)
        queued=.true.
    end function queue_approval

    logical function uses_selection(name,args) result(dependent)
        character(*),intent(in) :: name
        type(QJsonObject),intent(in) :: args
        character(:),allocatable :: suffix

        dependent=.false.
        select case(name)
        case('pattern_selection')
            dependent=.not.args%contains('targets')
        case('set_material')
            dependent=args%stringValue('action')/='lighting'.and.args%stringValue('action')/='texture'
        case('transform_selection','deform_selection','inspect_lattice')
            dependent=.true.
        case('delete')
            dependent=args%boolValue('selection').or.args%stringValue('kind')=='assembly'
        case('execute')
            dependent=args%stringValue('command')/='display.show-all'
        case('edit_patch','mesh')
            dependent=.not.args%contains('target').and.args%stringValue('op')/='dimension'
        case('export_file')
            suffix=studio_exchange_suffix(args%stringValue('path'))
            dependent=suffix=='.iges'.or.suffix=='.igs'.or.suffix=='.vtk'
        case default
            return
        end select
    end function uses_selection

    function selection_focus() result(focus)
        integer :: focus(6)

        focus=[workspace%entity_kind,merge(workspace%live_scene%variant,0,workspace%live_scene%valid), &
            workspace%selected_multipatch,workspace%selected_mesh,workspace%selected_control,workspace%knot_axis]
    end function selection_focus

    logical function selection_current() result(current)
        integer :: i

        current=.false.
        if(any(selection_focus()/=pending%focus))return
        if(workspace%selection%count()/=pending%selection%count())return
        do i=1,pending%selection%count()
            associate(a=>workspace%selection%items(i),b=>pending%selection%items(i))
                if(any([a%category,a%id,a%rank,a%part,a%item,a%feature]/=[b%category,b%id,b%rank,b%part,b%item,b%feature]))return
            end associate
        end do
        current=.true.
    end function selection_current

    subroutine process_pending_approval()
        integer(c_int) :: directory,status
        integer(int64) :: now,rate
        character(:),allocatable :: rejection
        logical :: expired

        directory=pending%directory
        if(directory<0)return
        if(.not.approval_current())then
            call clear_pending_approval()
            return
        end if
        call system_clock(now,rate)
        expired=rate>0.and.now-pending%started>=approval_seconds*rate
        if(.not.expired.and.pending%decision==approval_waiting)return

        rejection=''
        if(expired)then
            rejection='ForCAD Studio approval expired. Ask again to make this change.'
        else if(pending%decision==approval_denied)then
            rejection='The user denied this ForCAD Studio action.'
        else if(workspace%document%document_revision/=pending%effect%document_revision.or. &
                current_project_path()/=pending%project_path.or.document_undo_stamp(workspace%document)/=pending%effect%stamp.or. &
                any([workspace%document%model_unit,workspace%document%display_unit]/=pending%units))then
            rejection='The design changed while waiting for approval. Inspect the design and ask again.'
        else if(pending%lattice_revision>=0.and.pending%lattice_revision/=workspace%deformation%revision)then
            rejection='The control lattice changed while waiting for approval. Inspect the preview and ask again.'
        else if(pending%selection_dependent)then
            if(.not.selection_current())rejection='The selection changed while waiting for approval. Inspect the selection and ask again.'
        end if
        if(len(rejection)==0)then
            if(wait_for_capture(directory))return
        end if
        status=rename_child(directory,request_file,directory,running_file,0_c_int)
        if(status==0)then
            call deliver_request(directory,.true.,pending%payload,rejection,denied=pending%decision==approval_denied.and..not.expired)
        end if
        call clear_pending_approval()
    end subroutine process_pending_approval

    subroutine clear_pending_approval()
        integer(c_int) :: status

        if(pending%directory>=0)then
            status=remove_child(pending%directory,approval_file,0_c_int)
            status=close_file(pending%directory)
        end if
        pending=studio_approval()
    end subroutine clear_pending_approval

    logical function mailbox_name(name) result(valid)
        character(*),intent(in) :: name
        character(*),parameter :: allowed='0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz'

        valid=.false.
        if(len(name)/=20)return
        if(name(:4)/='mcp-')return
        valid=verify(name(5:),allowed)==0
    end function mailbox_name

    subroutine deliver_request(directory,from_assistant,reviewed_payload,rejection,denied,diagnostic)
        type(debug),optional,intent(in) :: diagnostic
        integer(c_int),intent(in) :: directory
        logical,intent(in) :: from_assistant
        character(*),intent(in),optional :: reviewed_payload,rejection
        logical,intent(in),optional :: denied
        type(QJsonObject) :: args,result
        character(:),allocatable :: payload,name,problem
        integer(int64) :: before
        logical :: committed,changed,refused

        payload=read_request(directory,running_file)
        committed=.false.
        call decode_request(payload,name,args,problem)
        if(present(rejection))then
            if(len(rejection)>0)problem=rejection
        end if
        if(from_assistant)then
            if(.not.assistant_session_current())problem='This Assistant session no longer has access to the active project.'
        else
            if(.not.project_current(external_session))problem='This MCP session does not have access to the active project.'// &
                ' Start ForCAD Studio with --project and --mcp for the project you want to use.'
        end if
        changed=.false.
        refused=.false.
        if(present(reviewed_payload))then
            changed=payload/=reviewed_payload
            if(changed)problem='The ForCAD Studio request changed while waiting.'
            if(present(denied))then
                refused=denied.and..not.changed
                if(.not.refused.and.len(problem)>0)changed=.true.
            end if
        end if
        if(len(problem)>0)then
            result=QJsonObject()
            call reject_request(result,problem,diagnostic,refused,changed)
        else if(len(name)==0)then
            result=failed('Invalid ForCAD Studio tool request.')
        else
            before=document_undo_stamp(workspace%document)
            call run_studio_mcp_tool(name,args,result,from_assistant)
            committed=document_undo_stamp(workspace%document)/=before
        end if
        if(len(name)>0)then
            if(associated(observe))call observe(name,result,args,from_assistant,committed)
            call args%delete()
        end if
        call publish_response(directory,result%toJson(.true.))
        call result%delete()
    end subroutine deliver_request

    subroutine decode_request(payload,name,args,problem)
        character(*),intent(in) :: payload
        character(:),allocatable,intent(out) :: problem
        character(:),allocatable,intent(out) :: name
        type(QJsonObject),intent(out) :: args

        problem=''
        call read_envelope(payload,name,args)
        if(len(name)>0)call prepare_operation(workspace,name,args,problem)
    end subroutine decode_request

    subroutine read_envelope(payload,name,args)
        character(*),intent(in) :: payload
        character(:),allocatable,intent(out) :: name
        type(QJsonObject),intent(out) :: args
        type(QJsonDocument) :: document
        type(QJsonObject) :: request

        name=''
        document=QJsonDocument_fromJson(payload)
        if(document%isObject())then
            request=document%object()
            if(request%size()==2.and.request%valueType('tool')==QJsonValue_String.and. &
                request%valueType('arguments')==QJsonValue_Object)then
                name=request%stringValue('tool')
                if(len(name)>0)args=request%objectValue('arguments')
            end if
            call request%delete()
        end if
        call document%delete()
    end subroutine read_envelope

    function read_request(directory,file) result(payload)
        integer(c_int),intent(in) :: directory
        character(*),intent(in) :: file
        character(kind=c_char,len=:),allocatable :: payload
        type(file_metadata) :: metadata
        integer(c_int) :: fd,status
        integer(c_int64_t) :: count
        integer :: offset

        payload=''
        fd=open_regular(directory,file)
        if(fd<0)return
        status=inspect_file(fd,metadata)
        if(status==0)then
            if(metadata%is_private==1.and. &
                is_regular_file(metadata).and. &
                metadata%links==1.and.metadata%bytes>0.and.metadata%bytes<=max_mcp_request_bytes)then
                payload=repeat(' ',int(metadata%bytes))
                offset=0
                do while(offset<len(payload))
                    count=read_file(fd,payload(offset+1:),int(len(payload)-offset,c_size_t))
                    if(count<=0)exit
                    offset=offset+int(count)
                end do
                if(offset/=len(payload))payload=''
            end if
        end if
        status=close_file(fd)
    end function read_request

    subroutine publish_response(directory,text)
        integer(c_int),intent(in) :: directory
        character(kind=c_char,len=*),intent(in) :: text
        integer(c_int) :: fd,status
        integer(c_int64_t) :: count

        fd=create_private_file(directory,temporary_file)
        if(fd<0)return
        count=write_file(fd,text,len(text,kind=c_size_t))
        status=close_file(fd)
        if(status==0.and.count==len(text,kind=c_size_t))then
            status=rename_child(directory,temporary_file,directory,response_file,0_c_int)
            if(status==0)return
        end if
        status=remove_child(directory,temporary_file,0_c_int)
    end subroutine publish_response

    function failed(message) result(result)
        character(*),intent(in) :: message
        type(QJsonObject) :: result

        result=QJsonObject()
        call reject_request(result,message)
    end function failed
end module studio_mcp_bridge

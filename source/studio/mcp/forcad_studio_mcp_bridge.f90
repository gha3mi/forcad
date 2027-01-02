! Dispatch local MCP mailbox requests on ForCAD Studio's Qt event thread.
module forcad_studio_mcp_bridge
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: iso_c_binding, only: c_int
    use qt, only: QApplication_activeModalWidget, QDir_Dirs, QDir_entryList, QDir_NoDotAndDotDot, &
        QJsonDocument, QJsonDocument_fromJson, QJsonObject, QJsonValue_Object, QJsonValue_String, qt_string, &
        QDir_removeRecursively, QTimer, QWidget
    use forcad_studio_ai_cursor, only: set_studio_ai_tool_cursor, hide_studio_ai_cursor
    use forcad_studio_state, only: studio_t
    use forcad_studio_storage_paths, only: studio_work_directory
    use forcad_studio_mcp_refinement, only: patch_approval_summary
    use forcad_studio_labels, only: integer_text
    use forcad_studio_mcp_interfaces, only: assembly_approval_summary
    use forcad_studio_mcp_effects, only: studio_tool_effect,studio_tool_result_effect,review_studio_change
    use forcad_studio_mcp_paths, only: checked_export_path
    use forcad_studio_mcp_mesh, only: mesh_approval_summary,mesh_finding_revision
    use forcad_studio_mcp_dimensions, only: read_dimension_change
    use fordebug, only: debug
    use forcad_studio_mcp_controls, only: control_approval_summary
    use forcad_studio_mcp_mailbox, only: mcp_approval_seconds, mcp_running_seconds, mark_capture_wait, &
        request_file, running_file, approval_file, read_request, publish_response
    use forcad_studio_edit_history, only: document_undo_stamp
    use forcad_studio_knot_interaction, only: knot_edit_in_progress
    use forcad_studio_live_viewport, only: transform_dragging
    use forcad_studio_selection, only: selection_set_t
    use forcad_studio_exchange, only: studio_exchange_suffix
    use forcad_studio_operations, only: execute_operation,prepare_operation,dispatch_operation,requires_approval,reject_request
    use forcad_studio_platform_files, only: file_metadata,current_directory,open_directory,close_file, &
        inspect_file,inspect_entry,is_regular_file,same_file,create_private_file,rename_child,remove_child, &
        temporary_private_directory
    implicit none(type, external)
    private
    public :: studio_tool_effect, studio_tool_result_effect, checked_export_path

    integer,parameter :: calls_per_tick=2
    integer,parameter :: approval_waiting=0, approval_allowed=1, approval_denied=2
    abstract interface
        subroutine tool_start_observer(name,args)
            import QJsonObject
            implicit none(type, external)
            character(*),intent(in) :: name
            type(QJsonObject),intent(in) :: args
        end subroutine tool_start_observer

        subroutine tool_observer(name,result,args,from_assistant,committed,retry,before)
            import QJsonObject,int64
            implicit none(type, external)
            character(*),intent(in) :: name
            type(QJsonObject),intent(inout) :: result
            type(QJsonObject),intent(in) :: args
            logical,intent(in) :: from_assistant,committed
            integer,intent(in) :: retry
            integer(int64),intent(in) :: before
        end subroutine tool_observer
    end interface

    integer, parameter :: external_slot = 1, assistant_slot = 2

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
        logical :: selection_dependent=.false.,preparing_frame=.false.
        type(selection_set_t) :: selection=selection_set_t()
        type(studio_tool_effect) :: effect=studio_tool_effect()
        character(:),allocatable :: payload,project_path,mailbox
    end type studio_approval

    ! One live window owns the timer, file descriptors, approvals and observer
    ! callbacks. No poll can be redirected to another workspace on tab changes.
    type, public :: studio_bridge
        private
        type(studio_t), pointer :: workspace => null()
        procedure(tool_observer), pointer, nopass :: observe => null()
        procedure(tool_start_observer), pointer, nopass :: observe_start => null()
        type(QTimer) :: timer
        type(mailbox_session) :: sessions(external_slot:assistant_slot)
        type(studio_approval) :: pending
        integer(int64) :: next_ticket = 0
        logical :: dispatching = .false., assistant_requires_approval = .false.
        logical :: assistant_switching_project = .false.
    contains
        procedure :: owns
        procedure :: bind => bind_bridge
        procedure :: start => start_bridge
        procedure :: poll => poll_bridge
        procedure :: stop => stop_bridge
        procedure :: finish => finish_bridge
        procedure :: rebind => rebind_project
        procedure :: highlight => highlight_mesh_finding
        procedure :: pending_approval
        procedure :: decide => decide_approval
    end type studio_bridge

contains

    logical function owns(self, s)
        class(studio_bridge), intent(in) :: self
        type(studio_t), intent(in) :: s

        owns = .false.
        if (self%timer%isNull()) return
        if (.not. associated(self%workspace)) return
        owns = associated(self%workspace, s%callback%workspace)
    end function owns

    subroutine highlight_mesh_finding(self, mesh,cell,revision,error)
        class(studio_bridge), intent(inout) :: self
        integer,intent(in) :: mesh,cell
        character(*),intent(in) :: revision
        character(:),allocatable,intent(out) :: error
        type(QJsonObject) :: args,result
        error='This mesh has changed. Check its quality again.'
        if (.not. associated(self%workspace) .or. self%timer%isNull()) return
        if(len(revision)==0.or.mesh_finding_revision(self%workspace,mesh)/=revision)return
        args=QJsonObject()
        call args%insert('id',mesh)
        call args%insert('cell',cell)
        call execute_operation(self%workspace,'pick_mesh_cell',args,result)
        error=result%stringValue('error')
        call args%delete()
        call result%delete()
    end subroutine highlight_mesh_finding

    subroutine bind_bridge(self, s,observer,started)
        class(studio_bridge), target, intent(inout) :: self
        type(studio_t),intent(inout),target :: s
        procedure(tool_observer) :: observer
        procedure(tool_start_observer),optional :: started

        if (associated(self%workspace)) call self%finish()
        self%workspace=>s
        s%callback%workspace=>s
        self%observe=>observer
        nullify(self%observe_start)
        if(present(started))self%observe_start=>started
        self%timer=QTimer(s%window)
        call self%timer%timeout%connect(on_timer, self)
    end subroutine bind_bridge

    function start_bridge(self, for_assistant,require_approval) result(path)
        class(studio_bridge), intent(inout) :: self
        logical,intent(in),optional :: for_assistant,require_approval
        character(:),allocatable :: path

        path=''
        if (.not. associated(self%workspace) .or. self%timer%isNull()) return
        if(present(for_assistant))then
            if(for_assistant)then
                ! Each turn has its own mailbox, even when only the approval mode changes.
                call self%stop(.true.)
                if(self%workspace%home_active.or..not.allocated(self%workspace%document%project_directory))return
                path=open_session(self, .true.,self%workspace%document%project_directory)
                if(len(path)>0)then
                    self%sessions(assistant_slot)%document_revision=self%workspace%document%document_revision
                    if(present(require_approval))self%assistant_requires_approval=require_approval
                end if
                return
            end if
        end if
        path=open_session(self, .false.,self%workspace%document%project_directory)
    end function start_bridge

    function open_session(self, embedded,project) result(path)
        class(studio_bridge), intent(inout) :: self
        logical, intent(in) :: embedded
        character(*),intent(in),optional :: project
        character(:),allocatable :: path

        associate (session => self%sessions(merge(assistant_slot, external_slot, embedded)))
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
            if(.not.session_path_current(session).or.(present(project).and..not.project_current(self, session)))then
                call close_session(session)
                path=''
                return
            end if
            if(.not.self%timer%isActive())call self%timer%start(60)
        end associate
    end function open_session

    subroutine stop_bridge(self, for_assistant)
        class(studio_bridge), intent(inout) :: self
        logical,intent(in),optional :: for_assistant
        logical :: embedded

        embedded=.false.
        if(present(for_assistant))embedded=for_assistant
        if(embedded)then
            self%assistant_requires_approval=.false.
            call clear_pending_approval(self)
            call close_session(self%sessions(assistant_slot))
        else
            call close_session(self%sessions(external_slot))
            if (associated(self%workspace) .and. self%sessions(assistant_slot)%root_fd < 0) then
                if (.not. self%timer%isNull()) call hide_studio_ai_cursor(self%workspace)
            end if
        end if
        if (all(self%sessions%root_fd < 0)) then
            if(.not.self%timer%isNull())call self%timer%stop()
        end if
    end subroutine stop_bridge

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

    logical function project_current(self, session) result(current)
        class(studio_bridge), intent(in) :: self
        type(mailbox_session),intent(in) :: session

        current=.false.
        if(.not.allocated(session%project_directory).or..not.allocated(self%workspace%document%project_directory))return
        if(len(self%workspace%document%project_directory)/=len(session%project_directory))return
        if(self%workspace%document%project_directory/=session%project_directory)return
        current=directory_current(current_directory,session%project_directory,session%project_fd,.false.)
    end function project_current

    logical function assistant_session_current(self) result(current)
        class(studio_bridge), intent(in) :: self
        current=.false.
        if (.not. associated(self%workspace) .or. self%timer%isNull()) return
        if(self%workspace%home_active.or.self%sessions(assistant_slot)%root_fd<0)return
        if(self%workspace%document%document_revision/=self%sessions(assistant_slot)%document_revision)return
        if(.not.project_current(self, self%sessions(assistant_slot)))return
        current=session_path_current(self%sessions(assistant_slot))
    end function assistant_session_current

    subroutine finish_bridge(self)
        class(studio_bridge), intent(inout) :: self
        call self%stop(.true.)
        call self%stop()
        if(.not.self%timer%isNull())call self%timer%delete()
        nullify(self%workspace,self%observe,self%observe_start)
    end subroutine finish_bridge

    logical function rebind_project(self, s) result(rebound)
        class(studio_bridge), intent(inout) :: self
        type(studio_t),intent(in) :: s

        rebound=.false.
        if (.not. self%assistant_switching_project .or. self%sessions(assistant_slot)%root_fd < 0) return
        if (.not. self%owns(s)) return
        if(s%home_active.or..not.project_current(self, self%sessions(assistant_slot)))return
        if(.not.session_path_current(self%sessions(assistant_slot)))return
        self%sessions(assistant_slot)%document_revision=s%document%document_revision
        rebound=.true.
    end function rebind_project

    function current_project_path(self) result(path)
        class(studio_bridge), intent(in) :: self
        character(:),allocatable :: path

        path=''
        if(allocated(self%workspace%document%project_path))path=self%workspace%document%project_path
    end function current_project_path

    subroutine dispatch_tool(self, name,args,result,from_assistant)
        class(studio_bridge), intent(inout) :: self
        character(*),intent(in) :: name
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(out) :: result
        logical,intent(in) :: from_assistant
        logical :: external_cursor,rebound
        integer(int64) :: revision

        if(.not.associated(self%workspace))then
            result=failed('ForCAD Studio is still starting.')
        else if(self%dispatching)then
            result=failed('ForCAD Studio is running another command.')
        else
            self%dispatching=.true.
            self%assistant_switching_project = from_assistant .and. &
                (name == 'open_project' .or. name == 'new_project' .or. name == 'switch_project_tab')
            external_cursor=.not.from_assistant.and.self%sessions(assistant_slot)%root_fd<0
            if(from_assistant.and.associated(self%observe_start))call self%observe_start(name,args)
            if(external_cursor)call set_studio_ai_tool_cursor(self%workspace,name,args)
            revision=self%workspace%document%document_revision
            call dispatch_operation(self%workspace,name,args,result)
            if(self%assistant_switching_project.and.result%boolValue('ok'))then
                rebound=self%rebind(self%workspace)
                if(rebound.and.revision/=self%workspace%document%document_revision)then
                    ! Reject old calls, including any queued during the switch, before considering fresh requests.
                    self%sessions(assistant_slot)%previous_mailboxes = QDir_entryList(self%sessions(assistant_slot)%path, &
                        ior(QDir_Dirs, QDir_NoDotAndDotDot))
                end if
                call result%insert('assistant_session_current',rebound)
            end if
            if(external_cursor)call set_studio_ai_tool_cursor(self%workspace,name,args,result)
            self%assistant_switching_project=.false.
            self%dispatching=.false.
        end if
    end subroutine dispatch_tool

    recursive subroutine on_timer(data)
        class(*), intent(inout), optional :: data

        select type (bridge => data)
        type is (studio_bridge)
            call bridge%poll()
        end select
    end subroutine on_timer

    recursive subroutine poll_bridge(self)
        class(studio_bridge), intent(inout) :: self
        type(QWidget) :: modal

        if (self%dispatching .or. .not. associated(self%workspace)) return
        if (self%timer%isNull()) return
        if (.not. associated(self%workspace%callback%workspace, self%workspace)) return
        if (self%workspace%project_busy()) return
        if (self%sessions(assistant_slot)%root_fd >= 0) then
            if (.not. assistant_session_current(self)) call self%stop(.true.)
        end if
        if (self%workspace%updating .or. self%workspace%dragging .or. self%workspace%control_dragging .or. &
            self%workspace%deformation%drag .or. knot_edit_in_progress(self%workspace) .or. &
            transform_dragging(self%workspace)) return
        modal = QApplication_activeModalWidget()
        if (.not. modal%isNull()) return
        call process_pending_approval(self)
        if (self%pending%directory < 0) call poll_session(self, .true.)
        call poll_session(self, .false.)
    end subroutine poll_bridge

    subroutine poll_session(self, from_assistant)
        class(studio_bridge), intent(inout) :: self
        logical,intent(in) :: from_assistant
        type(qt_string),allocatable :: entries(:)
        integer(c_int) :: fd,status
        type(file_metadata) :: metadata
        integer :: i,count
        logical :: require_approval,stale
        type(debug) :: diagnostic
        type(QJsonObject) :: result
        character(:),allocatable :: name,payload,rejection

        associate (session => self%sessions(merge(assistant_slot, external_slot, from_assistant)))
            if(.not.session_path_current(session))return
            require_approval=from_assistant.and.self%assistant_requires_approval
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
                        call read_request(fd,request_file,payload)
                        if(queue_approval(self, fd,name,payload,rejection,diagnostic))return
                    else if(wait_for_capture(self, fd))then
                        status=close_file(fd)
                        return
                    end if
                    status=rename_child(fd,request_file,fd,running_file,0_c_int)
                    if(status==0)then
                        if(stale)then
                            result=failed(rejection)
                            call publish_response(fd,result,.false.)
                            call result%delete()
                        else if(require_approval)then
                            call deliver_request(self, fd,from_assistant,payload,rejection,diagnostic=diagnostic)
                        else
                            call deliver_request(self, fd,from_assistant)
                        end if
                        count=count+1
                    end if
                end if
                status=close_file(fd)
                if(count>=calls_per_tick.or.session%root_fd<0)exit
            end do
        end associate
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

    logical function wait_for_capture(self, directory,approved_payload) result(waiting)
        use forcad_studio_refinement, only: display_refinement_pending
        use forcad_studio_command_registry, only: commands,command_index
        class(studio_bridge), intent(in) :: self
        integer(c_int),intent(in) :: directory
        character(*),optional,intent(in) :: approved_payload
        type(QJsonObject) :: args
        character(:),allocatable :: name,payload
        integer :: i

        ! Leave a PNG request unclaimed until the normal paint loop settles.
        ! Polling continues to check project identity, approval and cancellation.
        waiting=.false.
        if(self%workspace%surface%isNull().or.self%workspace%home_active)return
        if(.not.self%workspace%surface%isVisible().or.self%workspace%window%isMinimized())return
        if (.not. display_refinement_pending(self%workspace) .and. &
            .not. self%workspace%surface%boolProperty('studioSceneNeedsPaint')) return
        ! Inspect the envelope only. Validation and dispatch still happen
        ! on the claimed payload, without rebuilding the schema on every tick.
        if(present(approved_payload))then
            if(self%pending%preparing_frame)then
                waiting=.true.
                return
            end if
            call read_envelope(approved_payload,name,args)
        else
            call read_request(directory,request_file,payload)
            call read_envelope(payload,name,args)
        end if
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
        if(waiting)call mark_capture_wait(directory)
    end function wait_for_capture

    function pending_approval(self, ticket,details,effect) result(summary)
        class(studio_bridge), intent(in) :: self
        character(:),allocatable,intent(out),optional :: details
        type(studio_tool_effect),intent(out),optional :: effect
        integer(int64),intent(out),optional :: ticket
        character(:),allocatable :: summary

        summary=''
        if(present(ticket))ticket=0
        if(present(details))details=''
        if(self%pending%directory<0.or.self%pending%decision/=approval_waiting)return
        if(.not.approval_current(self))return
        summary=self%pending%effect%summary
        if(present(details))details=self%pending%payload
        if(present(effect))effect=self%pending%effect
        if(present(ticket))ticket=self%pending%ticket
    end function pending_approval

    subroutine decide_approval(self, allowed,ticket)
        class(studio_bridge), intent(inout) :: self
        logical,intent(in) :: allowed
        integer(int64),intent(in),optional :: ticket

        if(self%pending%directory<0.or.self%pending%decision/=approval_waiting)return
        if(present(ticket))then
            if(ticket/=self%pending%ticket)return
        end if
        if(.not.approval_current(self))return
        self%pending%decision=merge(approval_allowed,approval_denied,allowed)
    end subroutine decide_approval

    logical function approval_current(self) result(current)
        class(studio_bridge), intent(in) :: self
        type(file_metadata) :: metadata

        current=.false.
        if(.not.assistant_session_current(self))return
        if(.not.directory_current(self%sessions(assistant_slot)%root_fd,self%pending%mailbox,self%pending%directory,.true.))return
        if(inspect_entry(self%pending%directory,request_file,metadata)/=0)return
        current=is_regular_file(metadata).and.metadata%is_private==1.and.metadata%links==1
    end function approval_current

    logical function queue_approval(self, directory,mailbox,payload,rejection,diagnostic) result(queued)
        use forcad_studio_operations,only: validate_light_change
        class(studio_bridge), intent(inout) :: self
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
        call decode_request(self, payload,name,args,rejection)
        if(len(name)==0)return
        if(len(rejection)>0.or..not.requires_approval(name,args))then
            call args%delete()
            return
        end if

        summary=''
        if(name=='edit_patch')then
            if(args%stringValue('op')=='control')then
                call control_approval_summary(self%workspace,args,summary,rejection,diagnostic)
            else if(args%stringValue('op')=='dimension')then
                call read_dimension_change(self%workspace,args,id,formula,rejection,summary)
            else
                call patch_approval_summary(self%workspace,args,summary,rejection,diagnostic)
            end if
        end if
        if(name=='build_model'.and.args%contains('preview_revision'))then
            rejection='The construction preview changed. Preview the intended design again.'
            if(allocated(self%workspace%construction))then
                associate(d=>self%workspace%construction)
                    if(d%ticket==args%stringValue('preview_revision').and.d%stamp==document_undo_stamp(self%workspace%document))then
                        rejection=d%summary
                        if(d%ready)then
                            rejection=''
                            summary='Apply construction? '//d%summary
                        end if
                    end if
                end associate
            end if
        end if
        if(name=='assemble')call assembly_approval_summary(self%workspace,args,summary,rejection,diagnostic)
        if(name=='set_light_source')call validate_light_change(self%workspace,args,rejection)
        if(name=='mesh')call mesh_approval_summary(self%workspace,args,summary,rejection,diagnostic)
        if(len(rejection)>0)then
            call args%delete()
            return
        end if
        marker=create_private_file(directory,approval_file)
        status=-1
        if(marker>=0)status=close_file(marker)
        if(status/=0)then
            rejection='Could not start private review. The requested action was not applied.'
            call args%delete()
            return
        end if
        call system_clock(self%pending%started)
        self%next_ticket=self%next_ticket+1
        self%pending%ticket=self%next_ticket
        self%pending%directory=directory
        self%pending%mailbox=mailbox
        self%pending%payload=payload
        call review_studio_change(self%workspace,name,args,summary,self%pending%effect)
        if(name=='deform_selection')self%pending%lattice_revision=self%workspace%deformation%revision
        self%pending%project_path=current_project_path(self)
        self%pending%units=[self%workspace%document%model_unit,self%workspace%document%display_unit]
        self%pending%selection_dependent=uses_selection(name,args)
        if(self%pending%selection_dependent)then
            self%pending%focus=selection_focus(self)
            self%pending%selection=self%workspace%selection
        end if
        call args%delete()
        queued=.true.
    end function queue_approval

    logical function uses_selection(name,args) result(dependent)
        use forcad_studio_scene,only: project_material_action
        character(*),intent(in) :: name
        type(QJsonObject),intent(in) :: args
        character(:),allocatable :: suffix

        dependent=.false.
        select case(name)
        case('pattern_selection')
            dependent=.not.args%contains('targets')
        case('set_material')
            dependent=.not.project_material_action(args%stringValue('action'))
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

    function selection_focus(self) result(focus)
        class(studio_bridge), intent(in) :: self
        integer :: focus(6)

        focus=[self%workspace%entity_kind,merge(self%workspace%live_scene%variant,0,self%workspace%live_scene%valid), &
            self%workspace%selected_multipatch, self%workspace%selected_mesh, self%workspace%selected_control, &
            self%workspace%knot_axis]
    end function selection_focus

    logical function selection_current(self) result(current)
        class(studio_bridge), intent(in) :: self
        current=all(selection_focus(self)==self%pending%focus)
        if(current)current=self%workspace%selection%matches(self%pending%selection)
    end function selection_current

    subroutine process_pending_approval(self)
        class(studio_bridge), intent(inout) :: self
        integer(c_int) :: directory,status
        integer(int64) :: now,rate
        character(:), allocatable :: rejection, reviewed_payload
        logical :: expired

        directory=self%pending%directory
        if(directory<0)return
        if(.not.approval_current(self))then
            call clear_pending_approval(self)
            return
        end if
        call system_clock(now,rate)
        expired = rate > 0 .and. now - self%pending%started >= &
            merge(mcp_running_seconds, mcp_approval_seconds, self%pending%preparing_frame)*rate
        if(.not.expired.and.self%pending%decision==approval_waiting)return

        rejection=''
        if(expired)then
            rejection='ForCAD Studio approval expired. Ask again to make this change.'
            if(self%pending%preparing_frame)rejection='The viewport did not finish drawing in time. No file was written.'
        else if(self%pending%decision==approval_denied)then
            rejection='The user denied this ForCAD Studio action.'
        else if(self%workspace%document%document_revision/=self%pending%effect%document_revision.or. &
                current_project_path(self) /= self%pending%project_path .or. &
                document_undo_stamp(self%workspace%document) /= self%pending%effect%stamp .or. &
                any([self%workspace%document%model_unit,self%workspace%document%display_unit]/=self%pending%units))then
            rejection='The design changed while waiting for approval. Inspect the design and ask again.'
        else if(self%pending%lattice_revision>=0.and.self%pending%lattice_revision/=self%workspace%deformation%revision)then
            rejection='The control lattice changed while waiting for approval. Inspect the preview and ask again.'
        else if(self%pending%selection_dependent)then
            if (.not. selection_current(self)) then
              rejection = 'The selection changed while waiting for approval. Inspect the selection and ask again.'
            end if
        end if
        if(len(rejection)==0)then
            if(wait_for_capture(self, directory,self%pending%payload))then
                ! Review has ended. Start the frame budget once, while still
                ! rechecking cancellation and the approved project on each tick.
                if(.not.self%pending%preparing_frame)self%pending%started=now
                self%pending%preparing_frame=.true.
                return
            end if
        end if
        status=rename_child(directory,request_file,directory,running_file,0_c_int)
        if(status==0)then
            ! Dispatch can invalidate the session. Keep the approved bytes
            ! stable for the comparison without copying the payload.
            call move_alloc(self%pending%payload, reviewed_payload)
            call deliver_request(self, directory, .true., reviewed_payload, rejection, &
                denied=self%pending%decision == approval_denied .and. .not. expired)
        end if
        call clear_pending_approval(self)
    end subroutine process_pending_approval

    subroutine clear_pending_approval(self)
        class(studio_bridge), intent(inout) :: self
        integer(c_int) :: status

        if(self%pending%directory>=0)then
            status=remove_child(self%pending%directory,approval_file,0_c_int)
            status=close_file(self%pending%directory)
        end if
        self%pending=studio_approval()
    end subroutine clear_pending_approval

    logical function mailbox_name(name) result(valid)
        character(*),intent(in) :: name
        character(*),parameter :: allowed='0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz'

        valid=.false.
        if(len(name)/=20)return
        if(name(:4)/='mcp-')return
        valid=verify(name(5:),allowed)==0
    end function mailbox_name

    subroutine deliver_request(self, directory,from_assistant,reviewed_payload,rejection,denied,diagnostic)
        class(studio_bridge), intent(inout) :: self
        type(debug),optional,intent(in) :: diagnostic
        integer(c_int),intent(in) :: directory
        logical,intent(in) :: from_assistant
        character(*),intent(in),optional :: reviewed_payload,rejection
        logical,intent(in),optional :: denied
        type(QJsonObject) :: args,result
        character(:),allocatable :: payload,name,problem
        integer(int64) :: before
        integer :: retry
        logical :: committed,changed,refused

        call read_request(directory,running_file,payload)
        committed=.false.
        before=-1
        call decode_request(self, payload,name,args,problem,retry)
        if(present(rejection))then
            if(len(rejection)>0)problem=rejection
        end if
        if(from_assistant)then
            if(.not.assistant_session_current(self))problem='This Assistant session no longer has access to the active project.'
        else
            if (.not. project_current(self, self%sessions(external_slot))) then
              problem = 'This MCP session does not have access to the active project.'// &
                ' Start ForCAD Studio with --project and --mcp for the project you want to use.'
            end if
        end if
        changed=.false.
        refused=.false.
        if(present(reviewed_payload))then
            changed=len(payload)/=len(reviewed_payload).or.payload/=reviewed_payload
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
            before=document_undo_stamp(self%workspace%document)
            call dispatch_tool(self, name,args,result,from_assistant)
            committed=document_undo_stamp(self%workspace%document)/=before
        end if
        if(len(name)>0)then
            if(associated(self%observe))call self%observe(name,result,args,from_assistant,committed,retry,before)
            call args%delete()
        end if
        call publish_response(directory,result,committed)
        call result%delete()
    end subroutine deliver_request

    subroutine decode_request(self, payload,name,args,problem,retry)
        class(studio_bridge), intent(in) :: self
        integer,optional,intent(out) :: retry
        character(*),intent(in) :: payload
        character(:),allocatable,intent(out) :: problem
        character(:),allocatable,intent(out) :: name
        type(QJsonObject),intent(out) :: args

        problem=''
        call read_envelope(payload,name,args)
        if(present(retry))then
            retry=0
            if(len(name)>0)retry=args%intValue('retry_of')
        end if
        if(len(name)>0)call prepare_operation(self%workspace,name,args,problem)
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

    function failed(message) result(result)
        character(*),intent(in) :: message
        type(QJsonObject) :: result

        result=QJsonObject()
        call reject_request(result,message)
    end function failed
end module forcad_studio_mcp_bridge

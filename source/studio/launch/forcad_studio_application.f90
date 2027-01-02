!> One owner for the native window, project tabs, callbacks, and workers.
!! Call from the GUI thread. Use initialize for programmatic operation, or
!! run(command_line=.true.) for the standalone executable and its worker modes.
module forcad_studio_application
    use, intrinsic :: iso_fortran_env, only: error_unit, int64
    use fordebug, only: debug_error
    use qt, only: QApplication, QApplication_setOrganizationName, QApplication_setApplicationName, &
        QGuiApplication_primaryScreen, QGuiApplication_screenCount, QScreen, QMainWindow
    use forcad_core, only: diagnostic, solver_t=>simulation
    use forcad_studio_simulation, only: connect_solver,disconnect_solver,simulation_action,simulation_status,sync_simulation
    use forcad_studio_result_stream, only: result_reader
    use forcad_studio_selection, only: selection_target_t
    use forcad_studio_playback, only: connect_source, disconnect_source
    use forcad_studio_labels, only: studio_product_name
    use forcad_studio_state, only: studio_t, initialize_state, prepare_simulation
    use forcad_studio_document, only: project_document, attach_project
    use forcad_studio_viewport, only: viewport, bind_viewport, unbind_viewport
    use forcad_studio_viewport_camera, only: fit_framed_scene_in_clear_area
    use forcad_studio_ui, only: build_ui, on_studio_close, show_home, open_project_tab, open_studio_sample, &
        new_studio_project, invoke_command, studio_min_width, studio_min_height, start_project_tab, &
        activate_project_tab, close_project_tab, save_project_tab, refresh_project_merge_view, &
        cancel_workspace_progress, stop_project_workers
    use forcad_studio_commands, only: restore_layout_command, show_inspector_command, show_basis_command, &
        show_assistant_command, toggle_panel_command_base, close_panel_command_base
    use forcad_studio_preferences, only: read_preferences, workspace_preferences_t
    use forcad_studio_workspace_prefs, only: restore_preferences
    use forcad_studio_history_storage, only: finish_history_storage
    use forcad_studio_project_folder, only: canonical_project_folder
    use forcad_studio_exchange, only: studio_exchange_suffix
    use forcad_studio_cli, only: launch_options
    use forcad_studio_process_mode, only: dispatch_studio_process_mode
    use forcad_studio_capture, only: capture_request
    use forcad_studio_preview, only: apply_preview
    use forcad_studio_mcp_bridge, only: studio_bridge
    use forcad_studio_ai, only: bind_assistant_tools, finish_studio_assistant, hide_studio_assistant, &
        studio_assistant_is_visible
    use forcad_studio_ai_transport, only: register_assistant_worker
    implicit none(type, external)
    private

    public :: application_workspace

    type, public :: application
        ! Qt retains addresses of the callback context and its children.
        ! Keep them stable across calls, even if the caller moves this handle.
        type(project_document), pointer, private :: active_document => null()
        type(studio_t), pointer, private :: state => null()
        type(studio_bridge), pointer, private :: bridge => null()
        type(QMainWindow), private :: window
        type(QApplication), private :: qt_app
        logical, private :: owns_qt = .false.
        type(diagnostic) :: err
        type(viewport) :: view
    contains
        procedure :: initialize
        procedure :: run
        procedure :: close
        procedure :: ready
        procedure :: new_project
        procedure :: open => open_project
        procedure :: save
        procedure :: save_as
        procedure :: close_project
        procedure :: project_count
        procedure :: active_project
        procedure :: activate_project
        procedure :: document
        procedure :: refresh
        procedure :: show_home => home
        procedure :: show_panel
        procedure :: hide_panel
        procedure :: restore_layout
        procedure :: cancel
        procedure :: busy
        procedure :: connect_results, disconnect_results
        procedure :: connect_simulation, disconnect_simulation
        procedure :: simulation => control_simulation
        procedure :: simulation_status => solver_status
    end type application

contains

    !> Transfer an idle host connection to this tab. The optional preparation
    !! callback can visit the current geometry before each worker starts.
    subroutine connect_simulation(self,item,solver,prepare,policy,capacity,allow_assistant,dependencies)
        class(application),intent(inout) :: self
        type(selection_target_t),intent(in) :: item
        type(solver_t),intent(inout) :: solver
        procedure(prepare_simulation),optional :: prepare
        character(*),optional,intent(in) :: policy
        integer,optional,intent(in) :: capacity
        logical,optional,intent(in) :: allow_assistant
        type(selection_target_t),optional,intent(in) :: dependencies(:)

        if(.not.available(self,'connect_simulation',.true.))return
        call connect_solver(self%state,item,solver,self%err,prepare,policy,capacity,allow_assistant,dependencies)
    end subroutine

    subroutine disconnect_simulation(self)
        class(application),intent(inout) :: self
        if(.not.available(self,'disconnect_simulation'))return
        call disconnect_solver(self%state)
    end subroutine

    subroutine control_simulation(self,action)
        class(application),intent(inout) :: self
        character(*),intent(in) :: action
        if(.not.available(self,'simulation',.true.))return
        call simulation_action(self%state,action,self%err)
    end subroutine

    function solver_status(self) result(status)
        class(application),intent(inout) :: self
        character(:),allocatable :: status
        status='Disconnected'
        if(.not.self%ready())return
        call sync_simulation(self%state)
        status=simulation_status(self%state)
        if(status=='Failed'.or.status=='Needs input')self%err=self%state%simulation%err
    end function

    !> Poll an external producer in a worker. Zero capacity displays only.
    subroutine connect_results(self,item,reader,revision,capacity,interval,stride)
        class(application), intent(inout) :: self
        type(selection_target_t), intent(in) :: item
        procedure(result_reader) :: reader
        integer(int64), intent(in) :: revision
        integer, optional, intent(in) :: capacity,interval,stride
        if(.not.available(self,'connect_results',.true.))return
        call connect_source(self%state,item,reader,revision,capacity,interval,stride,self%err)
    end subroutine connect_results

    subroutine disconnect_results(self,discard)
        class(application), intent(inout) :: self
        logical, optional, intent(in) :: discard
        if(.not.available(self,'disconnect_results',.true.))return
        call disconnect_source(self%state,self%err,discard)
    end subroutine disconnect_results

    ! Internal Qt instrumentation borrows the active workspace until close.
    ! The ForCAD Studio entry module exposes only the application and its view.
    function application_workspace(self) result(workspace)
        type(application), intent(in) :: self
        type(studio_t), pointer :: workspace

        nullify(workspace)
        if (self%ready()) workspace => self%state
    end function application_workspace

    subroutine initialize(self, remember_workspace)
        class(application), intent(inout) :: self
        logical, optional, intent(in) :: remember_workspace
        type(launch_options) :: options

        options%remember_workspace = .false.
        if (present(remember_workspace)) options%remember_workspace = remember_workspace
        call start(self, options)
    end subroutine initialize

    subroutine start(self, options)
        class(application), intent(inout) :: self
        type(launch_options), intent(in) :: options
        type(QScreen) :: screen
        type(workspace_preferences_t) :: preferences
        logical :: has_preferences
        integer :: width, height

        call self%err%reset()
        if (self%ready()) return
        ! qt-fortran returns the host QApplication when one already exists.
        ! Its property protects process-wide Assistant and MCP registrations.
        self%owns_qt = QGuiApplication_screenCount() == 0
        self%qt_app = QApplication()
        if (self%qt_app%boolProperty('forcadStudioActive')) then
            call self%err%set(code=2260, category='application', location='initialize', severity=debug_error, &
                message='A Studio application is already active.', suggestion='Open a tab in the existing application.')
            return
        end if
        call self%qt_app%setProperty('forcadStudioActive', .true.)
        if (self%owns_qt) then
            call QApplication_setOrganizationName('ForCAD')
            call QApplication_setApplicationName(studio_product_name)
        end if
        allocate(self%state, self%bridge, self%active_document)
        call attach_project(self%active_document, self%state%document, self%state%viewport_settings)
        associate(s => self%state)
            call initialize_state(s)
            call build_ui(s, empty_document=.true.)
            self%window = s%window
            call bind_viewport(self%view, s)
            call bind_assistant_tools(s, self%bridge)
            width = options%width
            height = options%height
            if (.not. options%fixed_size .and. .not. allocated(options%screenshot)) then
                screen = QGuiApplication_primaryScreen()
                if (.not. screen%isNull()) then
                    width = max(studio_min_width, min(width, screen%availableWidth()-32))
                    height = max(studio_min_height, min(height, screen%availableHeight()-52))
                end if
            end if
            call s%window%resize(width, height)
            s%remember_workspace = options%remember_workspace
            if (s%remember_workspace) then
                call read_preferences(preferences, has_preferences)
                if (has_preferences) call restore_preferences(s, preferences)
            end if
            call s%window%closeEvent%connect(on_studio_close, s%callback)
            call show_home(s)
            call s%window%show()
        end associate
    end subroutine start

    subroutine run(self, command_line)
        class(application), intent(inout) :: self
        logical, optional, intent(in) :: command_line
        type(launch_options) :: options
        type(capture_request), target :: capture
        logical :: cli
        character(:), allocatable :: error
        integer :: status

        cli = .false.
        if (present(command_line)) cli = command_line
        call self%err%reset()
        if (self%ready()) then
            if (cli .or. self%window%boolProperty('forcadRunning')) then
                call self%err%set(code=2261, category='application', location='run', severity=debug_error, &
                    message='Studio has already started.', suggestion='Start the command-line application only once.')
                return
            end if
        else
            if (cli) then
                call dispatch_studio_process_mode()
                call options%read()
                call start(self, options)
            else
                call self%initialize()
            end if
            if (.not. self%err%ok) return
        end if

        error = ''
        status = 0
        call self%window%setProperty('forcadRunning', .true.)
        if (cli) call launch(self, options, error)
        if (len(error) == 0) then
            if (cli) call capture%schedule(self%state, options)
            status = self%qt_app%exec()
            if (cli) call move_alloc(capture%error, error)
        end if
        call release(self)
        if (cli) call finish_history_storage()
        if (status /= 0 .and. len(error) == 0) error = 'The Qt event loop exited with an error.'
        if (len(error) > 0) call self%err%set(code=2262, category='application', location='run', &
            severity=debug_error, message=error, suggestion='Check the project path and Studio launch options.')
    end subroutine run

    subroutine launch(self, options, error)
        class(application), intent(inout) :: self
        type(launch_options), intent(in) :: options
        character(:), allocatable, intent(out) :: error
        character(:), allocatable :: session_path
        integer :: i

        ! Only the standalone executable implements the Assistant worker protocol.
        call register_assistant_worker()
        error = ''
        do i = 1, options%project_count
            associate(project => options%projects(i))
                if (project%sample_command /= 0) then
                    call open_studio_sample(self%state, project%sample_command, error)
                else
                    call self%open(project%path)
                    if (.not. self%err%ok) error = project%path//': '//trim(self%err%get_message())
                end if
            end associate
            if (len(error) > 0) return
        end do
        if (len(options%preview) > 0) call apply_preview(self%state, options%preview, error)
        if (len(error) > 0) return
        if (options%new_project) call self%new_project()
        if (len(options%preview) == 0 .and. (options%view_command /= 0 .or. options%viewport_only)) then
            call self%qt_app%processEvents()
            if (options%view_command /= 0) call invoke_command(self%state, options%view_command)
            call fit_framed_scene_in_clear_area(self%state, opening=options%view_command==0)
        end if
        if (options%enable_mcp) then
            session_path = self%bridge%start()
            if (len(session_path) == 0) then
                error = 'Could not enable local MCP control.'
                return
            end if
            write(error_unit,'(a)') 'FORCAD_MCP_SESSION='//session_path
            flush(error_unit)
        end if
    end subroutine launch

    subroutine close(self)
        class(application), intent(inout) :: self

        call self%err%reset()
        if (.not. self%ready()) return
        if (.not. available(self, 'close')) return
        ! Let the regular close handler ask about unsaved tabs. A running
        ! event loop releases its resources on return, outside the callback.
        call self%window%close()
        if (self%window%isVisible()) then
            call cancelled(self, 'close')
            return
        end if
        if (.not. self%window%boolProperty('forcadRunning')) call release(self)
    end subroutine close

    subroutine release(self)
        class(application), intent(inout) :: self

        integer :: i

        call unbind_viewport(self%view)
        call stop_project_workers(self%state)
        call finish_studio_assistant()
        call self%bridge%finish()
        deallocate(self%bridge)
        nullify(self%state%callback%workspace)
        call self%state%viewport_frame%delete()
        call self%window%delete()
        ! Embedded users may still own other documents in the same process.
        call self%state%document%clear_history()
        associate(tabs => self%state%project_tabs)
            do i = 1, tabs%count()
                if (allocated(tabs%items(i)%document)) call tabs%items(i)%document%clear_history()
            end do
        end associate
        deallocate(self%active_document, self%state)
        call self%qt_app%setProperty('forcadStudioActive', .false.)
        if (self%owns_qt) call self%qt_app%delete()
    end subroutine release

    logical function ready(self)
        class(application), intent(in) :: self

        ! A copied handle also sees deletion through Qt's object serial.
        ready = .not. self%window%isNull()
    end function ready

    logical function available(self, operation, project) result(ok)
        class(application), intent(inout) :: self
        character(*), intent(in) :: operation
        logical, optional, intent(in) :: project

        call self%err%reset()
        if (.not. self%ready()) then
            call self%err%set(code=2263, category='application', location=operation, severity=debug_error, &
                message='Studio is closed.', suggestion='Initialize the application first.')
        else if (self%state%project_busy(self%err, operation)) then
            ok = .false.
            return
        else if (present(project)) then
            if (project .and. self%state%project_tabs%active == 0) then
                call self%err%set(code=2265, category='application', location=operation, severity=debug_error, &
                    message='There is no active project.', suggestion='Open or create a project first.')
            end if
        end if
        ok = self%err%ok
    end function available

    subroutine cancelled(self, operation)
        class(application), intent(inout) :: self
        character(*), intent(in) :: operation

        call self%err%set(code=2266, category='application', location=operation, severity=debug_error, &
            message='The project was left open.', suggestion='Save or discard the changes before closing.')
    end subroutine cancelled

    subroutine new_project(self, folder)
        class(application), intent(inout) :: self
        character(*), optional, intent(in) :: folder
        character(:), allocatable :: directory

        if (.not. available(self, 'new_project')) return
        directory = ''
        if (present(folder)) then
            directory = canonical_project_folder(folder)
            if (len(directory) == 0) then
                call self%err%set(code=2267, category='project', location='new_project', severity=debug_error, &
                    message='The project folder is unavailable.', suggestion='Choose an existing project directory.')
                return
            end if
        end if
        call start_project_tab(self%state)
        call new_studio_project(self%state, directory)
    end subroutine new_project

    subroutine open_project(self, path)
        class(application), intent(inout) :: self
        character(*), intent(in) :: path
        character(:), allocatable :: error

        if (.not. available(self, 'open')) return
        call open_project_tab(self%state, path, error)
        if (len(error) > 0) call self%err%set(code=2268, category='project', location='open', severity=debug_error, &
            message=error, suggestion='Check the project path and file format.')
    end subroutine open_project

    subroutine save(self)
        class(application), intent(inout) :: self
        character(:), allocatable :: path

        if (.not. available(self, 'save', project=.true.)) return
        if (.not. allocated(self%state%document%project_path)) then
            call self%err%set(code=2269, category='project', location='save', severity=debug_error, &
                message='This project has no filename.', suggestion='Use save_as with a .fcad path.')
            return
        end if
        ! The successful writer will replace the active document's path.
        path = self%state%document%project_path
        call write_project(self, path, 'save')
    end subroutine save

    subroutine save_as(self, path)
        class(application), intent(inout) :: self
        character(*), intent(in) :: path

        if (.not. available(self, 'save_as', project=.true.)) return
        call write_project(self, path, 'save_as')
    end subroutine save_as

    subroutine write_project(self, path, operation)
        class(application), intent(inout) :: self
        character(*), intent(in) :: path, operation
        character(:), allocatable :: error

        error = 'Choose a .fcad project file.'
        if (studio_exchange_suffix(path) == '.fcad') then
            call save_project_tab(self%state, self%state%project_tabs%active, path, error)
        end if
        if (len(error) > 0) call self%err%set(code=2270, category='project', location=operation, severity=debug_error, &
            message=error, suggestion='Choose a writable .fcad file that is not open in another tab.')
    end subroutine write_project

    integer function project_count(self) result(count)
        class(application), intent(in) :: self

        count = 0
        if (self%ready()) count = self%state%project_tabs%count()
    end function project_count

    integer function active_project(self) result(index)
        class(application), intent(in) :: self

        index = 0
        if (self%ready()) index = self%state%project_tabs%active
    end function active_project

    logical function valid_tab(self, operation, index) result(valid)
        class(application), intent(inout) :: self
        character(*), intent(in) :: operation
        integer, intent(in) :: index

        valid = available(self, operation, project=.true.)
        if (.not. valid) return
        valid = index > 0 .and. index <= self%project_count()
        if (.not. valid) call self%err%set(code=2271, category='project', location=operation, severity=debug_error, &
            message='The project tab is unavailable.', suggestion='Use a tab index from one to project_count().')
    end function valid_tab

    subroutine activate_project(self, index)
        class(application), intent(inout) :: self
        integer, intent(in) :: index

        if (.not. valid_tab(self, 'activate_project', index)) return
        call activate_project_tab(self%state, index)
    end subroutine activate_project

    subroutine close_project(self, index)
        class(application), intent(inout) :: self
        integer, optional, intent(in) :: index
        integer :: tab, count

        tab = self%active_project()
        if (present(index)) tab = index
        if (.not. valid_tab(self, 'close_project', tab)) return
        count = self%project_count()
        call close_project_tab(self%state, tab)
        if (self%project_count() == count) call cancelled(self, 'close_project')
    end subroutine close_project

    !> Borrow the active document until the next tab change or application close.
    !! Do not deallocate it. Call refresh after a batch of direct document edits.
    function document(self) result(active)
        class(application), intent(inout) :: self
        type(project_document), pointer :: active

        nullify(active)
        if (.not. available(self, 'document', project=.true.)) return
        active => self%active_document
    end function document

    subroutine refresh(self)
        class(application), intent(inout) :: self

        if (.not. available(self, 'refresh', project=.true.)) return
        call refresh_project_merge_view(self%state)
    end subroutine refresh

    subroutine home(self)
        class(application), intent(inout) :: self

        if (.not. available(self, 'show_home')) return
        if (.not. self%state%home_active) call show_home(self%state)
    end subroutine home

    subroutine show_panel(self, name)
        class(application), intent(inout) :: self
        character(*), intent(in) :: name

        call panel_visibility(self, name, .true.)
    end subroutine show_panel

    subroutine hide_panel(self, name)
        class(application), intent(inout) :: self
        character(*), intent(in) :: name

        call panel_visibility(self, name, .false.)
    end subroutine hide_panel

    subroutine panel_visibility(self, name, visible)
        class(application), intent(inout) :: self
        character(*), intent(in) :: name
        logical, intent(in) :: visible
        integer :: panel, command
        character(*), parameter :: names(*) = [character(9) :: 'scene', 'domain', 'basis', 'inspector']
        integer, parameter :: indices(*) = [1, 5, 6, 8]

        if (.not. available(self, 'panel_visibility', project=.true.)) return
        associate(s => self%state)
            if (name == 'assistant') then
                if (visible) then
                    call invoke_command(s, show_assistant_command)
                else if (studio_assistant_is_visible(s)) then
                    call hide_studio_assistant(s)
                end if
                return
            end if
            panel = findloc(names, name, dim=1)
            if (panel == 0) then
                call self%err%set(code=2272, category='application', location='panel_visibility', &
                    severity=debug_error, message='Unknown Studio panel.', &
                    suggestion='Use scene, domain, basis, inspector or assistant.')
                return
            end if
            panel = indices(panel)
            command = close_panel_command_base + panel
            if (visible) then
                select case (name)
                case ('inspector')
                    command = show_inspector_command
                case ('basis')
                    command = show_basis_command
                case default
                    if (s%panels(panel)%isVisible()) return
                    command = toggle_panel_command_base + panel
                end select
            end if
            call invoke_command(s, command)
        end associate
    end subroutine panel_visibility

    subroutine restore_layout(self)
        class(application), intent(inout) :: self

        if (.not. available(self, 'restore_layout', project=.true.)) return
        call invoke_command(self%state, restore_layout_command)
    end subroutine restore_layout

    logical function busy(self)
        class(application), intent(in) :: self

        busy = .false.
        if (.not. self%ready()) return
        busy = self%state%project_busy()
        if (.not. busy) busy = self%state%status%pendingProgress() /= 0
    end function busy

    subroutine cancel(self)
        class(application), intent(inout) :: self
        integer :: source

        if (.not. available(self, 'cancel')) return
        source = self%state%status%pendingProgress(cancellable=.true.)
        if (source /= 0) call cancel_workspace_progress(self%state, source)
    end subroutine cancel

end module forcad_studio_application

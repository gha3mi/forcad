!> One pending command-line capture. Its timers belong to the Studio window
!! and its callback state lives on the application's event-loop stack.
module forcad_studio_capture
    use qt, only: QDialog, QLineEdit, QPixmap, QTemporaryDir, QTimer, QApplication_processEvents, QApplication_quit
    use forcad_studio_cli, only: launch_options
    use forcad_studio_refinement, only: display_refinement_pending, request_display_refinement
    use forcad_studio_live_viewport, only: save_viewport_image
    use forcad_studio_platform_files, only: last_path_separator, replace_file
    use forcad_studio_state, only: studio_t
    use forcad_studio_ui, only: capture_workspace, invoke_command
    use forcad_studio_preview, only: is_dialog_preview
    use forcad_studio_commands, only: find_command
    implicit none(type, external)
    private

    type, public :: capture_request
        type(studio_t), pointer :: state => null()
        type(QTimer) :: timer, dialog_timer
        character(:), allocatable :: path, staged_path, error
        logical :: viewport_only = .false., dialog = .false.
        integer :: refinement_waits = 0
    contains
        procedure :: schedule
    end type capture_request

contains

    subroutine schedule(self, state, options)
        class(capture_request), target, intent(out) :: self
        type(studio_t), target, intent(inout) :: state
        type(launch_options), intent(in) :: options

        self%error = ''
        self%dialog = is_dialog_preview(options%preview)
        if (.not. allocated(options%screenshot) .and. .not. self%dialog) return
        self%state => state
        self%timer = QTimer(state%window)
        call self%timer%setSingleShot(.true.)
        call self%timer%timeout%connect(capture_preview, self)
        if (.not. allocated(options%screenshot)) then
            call self%timer%start(0)
            return
        end if
        self%path = options%screenshot
        self%viewport_only = options%viewport_only
        self%error = 'Studio closed before saving the screenshot: '//self%path
        if (options%preview == 'chess-close') self%refinement_waits = 100
        if (self%dialog) then
            self%dialog_timer = QTimer(state%window)
            call self%dialog_timer%setSingleShot(.true.)
            call self%dialog_timer%timeout%connect(capture_tool_dialog, self)
        end if
        call self%timer%start(400)
    end subroutine schedule

    subroutine capture_tool_dialog(data)
        class(*), intent(inout), optional :: data
        type(QDialog) :: dialog
        type(QLineEdit) :: query
        type(QPixmap) :: pixmap
        logical :: saved

        select type (request => data)
        type is (capture_request)
            call request%state%window%findChild('studioCommandFinder', dialog)
            if (dialog%isNull()) then
                request%error = 'Could not open the requested dialog.'
                call QApplication_quit()
                return
            end if
            call dialog%findChild('studioCommandQuery', query)
            if (.not. query%isNull()) call query%setText('camera')
            pixmap = dialog%grab()
            saved = pixmap%save(request%staged_path)
            call pixmap%delete()
            if (.not. saved) request%error = 'Could not save screenshot: '//request%path
            call dialog%reject()
        end select
    end subroutine capture_tool_dialog

    recursive subroutine capture_preview(data)
        class(*), intent(inout), optional :: data
        type(QTemporaryDir) :: staging
        character(:), allocatable :: parent
        integer :: separator
        logical :: saved

        select type (request => data)
        type is (capture_request)
            if (.not. allocated(request%path)) then
                call invoke_command(request%state, find_command)
                return
            end if
            call QApplication_processEvents()
            if (request%refinement_waits > 0) then
                call request_display_refinement(request%state)
                if (display_refinement_pending(request%state)) then
                    request%refinement_waits = request%refinement_waits - 1
                    call request%timer%start(40)
                    return
                end if
            end if
            request%error = ''
            separator = last_path_separator(request%path)
            parent = './'
            if (separator > 0) parent = request%path(:separator)
            staging = QTemporaryDir(parent//'.forcad-capture.XXXXXX')
            saved = .false.
            if (staging%isValid()) then
                request%staged_path = staging%filePath(request%path(separator+1:))
                if (request%dialog) then
                    call request%dialog_timer%start(100)
                    call invoke_command(request%state, find_command)
                    saved = len(request%error) == 0
                else if (request%viewport_only) then
                    saved = save_viewport_image(request%state, request%staged_path)
                else
                    saved = capture_workspace(request%state, request%staged_path)
                end if
                if (saved) saved = replace_file(request%staged_path, request%path) == 0
            end if
            call staging%delete()
            if (saved) then
                print '(a)', 'Saved '//request%path
            else if (len(request%error) == 0) then
                request%error = 'Could not save screenshot: '//request%path
            end if
            call QApplication_quit()
        end select
    end subroutine capture_preview

end module forcad_studio_capture

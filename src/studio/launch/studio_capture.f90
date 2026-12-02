module studio_capture
    use, intrinsic :: iso_c_binding, only: c_null_char
    use qt, only: QDialog,QLineEdit,QPixmap,QTemporaryDir,QTimer,QTimer_singleShot,QApplication_processEvents,QApplication_quit
    use studio_display_refinement, only: display_refinement_pending,request_display_refinement
    use studio_live_viewport, only: save_viewport_image
    use studio_platform_files, only: last_path_separator,replace_file
    use studio_state, only: studio_t
    use studio_ui, only: capture_workspace,invoke_command
    use studio_preview, only: is_dialog_preview
    use studio_commands, only: units_command,find_command
    implicit none(type,external)
    private
    public :: schedule_preview,capture_error

    character(:),allocatable,protected :: capture_error
    character(:),allocatable :: preview_name,screenshot_path,staged_path
    logical :: viewport_only
    type(QTimer) :: preview_timer, dialog_timer
    integer :: refinement_waits=0
contains
    subroutine schedule_preview(workspace,preview,screenshot,viewport)
        type(studio_t),target,intent(inout) :: workspace
        character(*),intent(in) :: preview
        character(:),allocatable,intent(in) :: screenshot
        logical,intent(in) :: viewport

        preview_name=preview
        capture_error=''
        viewport_only=viewport
        refinement_waits=0
        if(allocated(screenshot))then
            screenshot_path=screenshot
            capture_error='Studio closed before saving the screenshot: '//screenshot_path
            preview_timer=QTimer(workspace%window)
            call preview_timer%setSingleShot(.true.)
            call preview_timer%timeout%connect(capture_preview,workspace)
            if(is_dialog_preview(preview))then
                dialog_timer=QTimer(workspace%window)
                call dialog_timer%setSingleShot(.true.)
                call dialog_timer%timeout%connect(capture_tool_dialog,workspace)
            end if
            call preview_timer%start(400)
        else if(is_dialog_preview(preview_name))then
            call QTimer_singleShot(0,open_tool_dialog,workspace)
        end if
    end subroutine schedule_preview

    subroutine capture_tool_dialog(data)
        class(*),intent(inout),optional :: data
        type(QDialog) :: dialog
        type(QLineEdit) :: query
        type(QPixmap) :: pixmap
        logical :: saved

        select type(s=>data)
        type is(studio_t)
            if(preview_name=='units')then
                call s%window%findChild('studioUnitsDialog',dialog)
            else
                call s%window%findChild('studioCommandFinder',dialog)
            end if
            if(dialog%isNull())then
                capture_error='Could not open the requested dialog.'
                call QApplication_quit()
                return
            end if
            if(preview_name=='commands')then
                call dialog%findChild('studioCommandQuery',query)
                if(.not.query%isNull())call query%setText('camera')
            end if
            pixmap=dialog%grab()
            saved=pixmap%save(staged_path)
            call pixmap%delete()
            if(.not.saved)capture_error='Could not save screenshot: '//screenshot_path
            call dialog%reject()
        end select
    end subroutine capture_tool_dialog

    subroutine open_tool_dialog(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            select case(preview_name)
            case('units')
                call invoke_command(s,units_command)
            case default
                call invoke_command(s,find_command)
            end select
        end select
    end subroutine open_tool_dialog

    recursive subroutine capture_preview(data)
        class(*),intent(inout),optional :: data
        type(QTemporaryDir) :: staging
        character(:),allocatable :: parent
        integer :: separator
        logical :: saved

        select type(s=>data)
        type is(studio_t)
            call QApplication_processEvents()
            if(preview_name=='chess-close'.and.refinement_waits<100)then
                call request_display_refinement(s)
                if(display_refinement_pending(s))then
                    refinement_waits=refinement_waits+1
                    call preview_timer%start(40)
                    return
                end if
            end if
            capture_error=''
            separator=last_path_separator(screenshot_path)
            parent='./'
            if(separator>0)parent=screenshot_path(:separator)
            staging=QTemporaryDir(parent//'.forcad-capture.XXXXXX')
            if(staging%isValid())then
                staged_path=staging%filePath(screenshot_path(separator+1:))
                if(is_dialog_preview(preview_name))then
                    call dialog_timer%start(100)
                    call open_tool_dialog(s)
                    saved=len(capture_error)==0
                else if(viewport_only)then
                    saved=save_viewport_image(s,staged_path)
                else
                    saved=capture_workspace(s,staged_path)
                end if
                if(saved)saved=replace_file(staged_path//c_null_char,screenshot_path//c_null_char)==0
            else
                saved=.false.
            end if
            call staging%delete()
            if(saved)then
                print '(a)','Saved '//screenshot_path
            else if(len(capture_error)==0)then
                capture_error='Could not save screenshot: '//screenshot_path
            end if
            call QApplication_quit()
        end select
    end subroutine capture_preview
end module studio_capture

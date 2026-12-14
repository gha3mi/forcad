submodule(studio_assistant) studio_assistant_draft_ui
    use studio_chat_attachment, only: read_studio_attachment, choose_studio_attachments, prepare_studio_attachments, discard_attachment_copy
    use studio_platform_files, only: file_metadata, inspect_path, restrict_file
    use studio_assistant_suggestions, only: populate_suggestions, insert_suggestion
    use studio_state, only: dp
    use qt, only: QFontMetrics, QImage, QPixmap, QPixmap_fromImage, QPainter, QPainter_SmoothPixmapTransform, QColor, &
        QDropEvent, QMimeData, qt_string, Qt_CopyAction, Qt_Key_V, Qt_Key_Insert, Qt_ShiftModifier, Qt_NoFocus, &
        Qt_Key_Up, Qt_Key_Down, Qt_Key_Escape, Qt_Key_Tab, Qt_ScrollBarAlwaysOff, QSizePolicy_Ignored, QSizePolicy_Fixed
    implicit none(type, external)
contains

    module procedure connect_composer
        type(QtfEventFilter) :: events

        associate(panel=>state%panel)
            call panel%suggestions%setObjectName('studioAssistantSuggestions')
            call panel%suggestions%setAccessibleName('Assistant commands and scene references')
            call panel%suggestions%setFocusPolicy(Qt_NoFocus)
            call panel%suggestions%setHorizontalScrollBarPolicy(Qt_ScrollBarAlwaysOff)
            call panel%suggestions%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
            call panel%suggestions%setUniformItemSizes(.true.)
            call panel%suggestions%setStyleSheet('QListWidget{background:#1b2b38;color:#deebf4;border:1px solid #456170;}'// &
                'QListWidget::item{padding:4px 6px;}QListWidget::item:hover{background:#254151;}'// &
                'QListWidget::item:selected{background:#22525d;color:#eefafa;border-left:2px solid #79dfd4;}')
            call set_status_hint(panel%suggestions,'↑ ↓ to choose · Enter or Tab to insert · Esc to dismiss')
            call panel%suggestions%clicked%connect(on_suggestion_click,state)
            call panel%prompt%cursorPositionChanged%connect(update_suggestions,state)
            events=QtfEventFilter(panel%prompt)
            call connect_notification(events%focusOutEvent,hide_suggestions,state)
            call panel%attachment_thumbnail%setObjectName('studioAssistantThumbnail')
            call panel%attachment_thumbnail%setAccessibleName('Selected image attachment')
            call panel%attachment_list%currentRowChanged%connect(show_thumbnail,state)
            call connect_drop_target(panel%prompt%viewport(),state)
            call connect_drop_target(panel%dock,state)
        end associate
    end procedure connect_composer

    subroutine connect_drop_target(widget,state)
        class(QWidget),intent(in) :: widget
        type(assistant_t),target,intent(inout) :: state
        type(QtfEventFilter) :: events

        call widget%setAcceptDrops(.true.)
        events=QtfEventFilter(widget)
        call events%dragEnterEvent%connect(accept_attachment_drag,state)
        call events%dragMoveEvent%connect(accept_attachment_drag,state)
        call events%dropEvent%connect(on_attachment_drop,state)
    end subroutine

    subroutine accept_attachment_drag(event,data)
        type(QDropEvent),intent(in) :: event
        class(*),intent(inout),optional :: data

        if(.not.present(data))return
        if(iand(event%possibleActions(),Qt_CopyAction)==0)return
        if(.not.event%hasUrls().and..not.event%hasImage())return
        call event%setDropAction(Qt_CopyAction)
        call event%accept()
    end subroutine

    subroutine on_attachment_drop(event,data)
        type(QDropEvent),intent(in) :: event
        class(*),intent(inout),optional :: data
        type(QMimeData) :: mime
        type(QImage) :: image
        type(qt_string),allocatable :: paths(:)
        integer :: i,n

        select type(state=>data)
        type is(assistant_t)
            call accept_attachment_drag(event,state)
            if(.not.event%isAccepted())return
            n=0
            if(event%hasUrls())then
                paths=event%urls()
                do i=1,size(paths)
                    if(.not.local_file(paths(i)%s))cycle
                    n=n+1
                    if(n/=i)paths(n)%s=paths(i)%s
                end do
            end if
            if(n>0)then
                call attach_files(state,paths(:n))
            else if(event%hasImage())then
                mime=event%mimeData()
                image=mime%image()
                call attach_image(state,image)
                call image%delete()
            else
                call show_assistant_status(state,'Drop a local file or paste an image.',warning=.true.)
            end if
        end select
    end subroutine

    logical function local_file(path)
        character(*),intent(in) :: path
        local_file=.false.
        if(len(path)<2)return
        local_file=path(1:1)=='/'.and.path(2:2)/='/'
        if(len(path)>=3)local_file=local_file.or.path(2:3)==':/'.or.path(2:3)==':'//achar(92)
    end function

    module procedure composer_key
        type(QClipboard) :: clipboard
        type(QImage) :: image
        integer :: key,modifier,row,n

        handled=.false.
        key=event%key()
        modifier=event%modifiers()
        if((key==Qt_Key_V.and.modifier==Qt_ControlModifier).or.(key==Qt_Key_Insert.and.modifier==Qt_ShiftModifier))then
            clipboard=QGuiApplication_clipboard()
            if(.not.clipboard%hasImage())return
            call event%accept()
            handled=.true.
            if(event%isAutoRepeat())return
            image=clipboard%image()
            call attach_image(state,image)
            call image%delete()
            return
        end if

        if(modifier/=Qt_NoModifier.or..not.state%panel%suggestions%isVisible())return
        associate(list=>state%panel%suggestions)
            n=list%count()
            if(n==0)return
            select case(key)
            case(Qt_Key_Up,Qt_Key_Down)
                row=modulo(list%currentRow()+merge(1,-1,key==Qt_Key_Down),n)
                call list%setCurrentRow(row)
                call list%scrollToRow(row)
            case(Qt_Key_Escape)
                call list%hide()
            case(Qt_Key_Return,Qt_Key_Enter,Qt_Key_Tab)
                if(.not.event%isAutoRepeat())call on_suggestion_click(list%currentRow(),0,state)
            case default
                return
            end select
        end associate
        call event%accept()
        handled=.true.
    end procedure composer_key

    subroutine update_suggestions(data)
        class(*),intent(inout),optional :: data
        type(QFontMetrics) :: metrics
        integer :: rows

        select type(state=>data)
        type is(assistant_t)
            associate(panel=>state%panel)
                if(.not.associated(state%workspace).or..not.panel%prompt%hasFocus().or.panel%permission_box%isVisible())then
                    call panel%suggestions%hide()
                    return
                end if
                call populate_suggestions(state%workspace,panel%prompt,panel%suggestions)
                rows=panel%suggestions%count()
                if(rows==0)then
                    call panel%suggestions%hide()
                    return
                end if
                call panel%suggestions%setCurrentRow(0)
                metrics=QFontMetrics(panel%suggestions%font())
                rows=min(rows,max(1,min(4,panel%dock%height()/150)))
                call panel%suggestions%setFixedHeight(rows*(metrics%height()+8)+2)
                call metrics%delete()
                call panel%suggestions%show()
            end associate
        end select
    end subroutine

    subroutine hide_suggestions(data)
        class(*),intent(inout),optional :: data
        select type(state=>data)
        type is(assistant_t)
            if(.not.state%panel%suggestions%isNull())call state%panel%suggestions%hide()
        end select
    end subroutine

    subroutine on_suggestion_click(row,column,data)
        integer,intent(in) :: row,column
        class(*),intent(inout),optional :: data
        character(:),allocatable :: replacement
        integer :: next

        select type(state=>data)
        type is(assistant_t)
            associate(list=>state%panel%suggestions)
                if(column/=0.or.row<0.or.row>=list%count())return
                next=list%itemData(row)
                if(next>0)then
                    call populate_suggestions(state%workspace,state%panel%prompt,list,next)
                    if(row<list%count())then
                        call list%setCurrentRow(row)
                        call list%scrollToRow(row)
                    end if
                else
                    replacement=list%itemStringData(row)
                    call list%hide()
                    call insert_suggestion(state%panel%prompt,replacement)
                end if
            end associate
        end select
    end subroutine

    module procedure on_attach
        select type(state=>data)
        type is(assistant_t)
            call attach_files(state)
        end select
    end procedure on_attach

    subroutine attach_files(state,paths)
        type(assistant_t),intent(inout) :: state
        type(qt_string),intent(in),optional :: paths(:)
        type(studio_attachment),allocatable :: choices(:)
        character(:),allocatable :: error,folder
        integer :: added,i

        if(.not.ensure_project_folder(state))return
        folder=state%workspace%document%project_directory
        if(present(paths))then
            call prepare_studio_attachments(paths,folder,choices,error)
        else
            call choose_studio_attachments(state%workspace%window,choices,error,directory=folder)
        end if
        if(assistant_project_folder(state)/=folder)then
            do i=1,size(choices)
                call discard_attachment_copy(choices(i))
            end do
            return
        end if

        added=append_draft_attachments(state,choices,folder)
        if(added>0)then
            call update_controls(state)
            call state%panel%attachment_list%setCurrentRow(size(state%attachments)-1)
            call show_assistant_status(state,count_text(added)//trim(merge(' file attached. ',' files attached.',added==1)))
        else if(size(choices)>0)then
            call show_assistant_status(state,'These files are already attached.')
        end if
        if(len(error)>0)call show_assistant_status(state,error,warning=.true.)
    end subroutine

    module procedure on_attach_view
        select type(state=>data)
        type is(assistant_t)
            call attach_image(state)
        end select
    end procedure on_attach_view

    subroutine attach_image(state,image)
        type(assistant_t),intent(inout) :: state
        type(QImage),optional,intent(in) :: image
        type(studio_attachment) :: candidate
        type(file_metadata) :: copy_directory
        character(:),allocatable :: path,error,project,folder
        logical :: saved
        integer :: added

        if(present(image))then
            if(image%isNull())then
                call show_assistant_status(state,'The image could not be read.',warning=.true.)
                return
            end if
        end if
        if(.not.ensure_project_folder(state))return
        project=state%workspace%document%project_directory
        if(present(image))then
            folder=temporary_private_directory(studio_project_directory(project,'references'),'reference-')
            path=folder//'/Image.png'
        else
            folder=temporary_private_directory(studio_project_directory(project,'screenshots'),'viewport-')
            path=folder//'/Viewport.png'
        end if
        if(len(folder)>0)then
            saved=.false.
            if(inspect_path(folder,copy_directory))then
                if(present(image))then
                    saved=image%save(path)
                else
                    saved=save_viewport_image(state%workspace,path,max_dimension=1440)
                end if
            end if
            if(saved)saved=restrict_file(path)==0
            if(saved)then
                call read_studio_attachment(path,candidate,error)
                if(allocated(candidate%name))then
                    candidate%project_copy=folder
                    candidate%copy_directory=copy_directory
                    added=append_draft_attachments(state,[candidate],project)
                    if(added>0)then
                        call show_assistant_status(state,'Image attached.')
                        call update_controls(state)
                        call state%panel%attachment_list%setCurrentRow(size(state%attachments)-1)
                        return
                    end if
                end if
            end if
            if(.not.QDir_removeRecursively(folder))then
                call show_assistant_status(state,'Could not remove the temporary image folder.',warning=.true.)
                return
            end if
        end if
        call show_assistant_status(state,'Could not attach the image. Check that the project folder is writable.',warning=.true.)
    end subroutine

    subroutine show_thumbnail(row,data)
        integer,intent(in) :: row
        class(*),intent(inout),optional :: data
        type(QImage) :: source,thumbnail
        type(QPainter) :: painter
        type(QPixmap) :: pixmap
        integer :: width,height
        real(dp) :: scale

        select type(state=>data)
        type is(assistant_t)
            associate(label=>state%panel%attachment_thumbnail)
                call label%hide()
                call label%setText('')
                if(.not.allocated(state%attachments))return
                if(row<0.or.row>=size(state%attachments))return
                if(.not.allocated(state%attachments(row+1)%image))return
                source=QImage(state%attachments(row+1)%path)
                if(.not.source%isNull())then
                    scale=min(54.0_dp/source%width(),36.0_dp/source%height())
                    width=max(1,nint(source%width()*scale))
                    height=max(1,nint(source%height()*scale))
                    thumbnail=QImage(width,height)
                    call thumbnail%fill(QColor(21,34,44))
                    painter=QPainter(thumbnail)
                    call painter%setRenderHint(QPainter_SmoothPixmapTransform)
                    call painter%drawImage(0.0_dp,0.0_dp,real(width,dp),real(height,dp),source)
                    call painter%end()
                    pixmap=QPixmap_fromImage(thumbnail)
                    call label%setPixmap(pixmap)
                    call label%setFixedSize(width,height)
                    call label%show()
                    call pixmap%delete()
                    call thumbnail%delete()
                end if
                call source%delete()
            end associate
        end select
    end subroutine

    module procedure on_attach_selection
        character(:), allocatable :: label,details

        select type(state=>data)
        type is(assistant_t)
            if(.not.associated(state%workspace))return
            call capture_assistant_selection(state%workspace,label,details)
            if(len(details)==0)then
                call show_assistant_status(state,'Make a selection in Scene, the viewport, or Parameter Space first.')
                return
            end if
            state%attached_selection=details
            state%attached_selection_label=label
            state%attached_selection_document=state%workspace%document%document_revision
            call state%panel%attached_context%setText('Selection · '//label)
            call set_status_hint(state%panel%attached_context,details)
            call state%panel%context_bar%show()
            call show_assistant_status(state,'Selection attached.')
        end select
    end procedure on_attach_selection

    module procedure on_clear_draft_selection
        select type(state=>data)
        type is(assistant_t)
            call clear_draft_selection(state)
        end select
    end procedure on_clear_draft_selection

    module procedure clear_draft_selection
        if(allocated(state%attached_selection))deallocate(state%attached_selection)
        if(allocated(state%attached_selection_label))deallocate(state%attached_selection_label)
        state%attached_selection_document=-1_int64
        if(.not.state%panel%context_bar%isNull())call state%panel%context_bar%hide()
    end procedure clear_draft_selection

    module procedure sync_draft_attachment
        type(QFontMetrics) :: metrics
        character(:),allocatable :: mode
        integer :: i,vision,row,count

        if(state%panel%attachment_list%isNull())return
        if(.not.allocated(state%attachments))then
            call state%panel%attachment_list%clear()
            call state%panel%attachment_bar%hide()
            return
        end if
        row=state%panel%attachment_list%currentRow()
        count=size(state%attachments)
        if(state%panel%attachment_list%count()/=count)call state%panel%attachment_list%clear()
        vision=attachment_vision(state)
        do i=1,count
            associate(file=>state%attachments(i))
                mode='File reference'
                if(allocated(file%text))mode='Text input'
                if(allocated(file%image).and.vision/=0)then
                    mode='Image input'
                    if(vision<0)mode='Image'
                end if
                if(i>state%panel%attachment_list%count())then
                    call state%panel%attachment_list%addItem(file%name//' · '//mode)
                else if(state%panel%attachment_list%itemText(i-1)/=file%name//' · '//mode)then
                    call state%panel%attachment_list%setItemText(i-1,file%name//' · '//mode)
                end if
            end associate
        end do
        if(row/=max(0,min(row,count-1)))call state%panel%attachment_list%setCurrentRow(max(0,min(row,count-1)))
        metrics=QFontMetrics(state%panel%attachment_list%font())
        call state%panel%attachment_list%setFixedHeight(min(2,count)*(metrics%height()+6)+4)
        call metrics%delete()
        call state%panel%attachment_bar%show()
    end procedure sync_draft_attachment

end submodule studio_assistant_draft_ui

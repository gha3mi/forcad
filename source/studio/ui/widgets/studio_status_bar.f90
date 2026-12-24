module studio_status_bar
    use, intrinsic :: iso_c_binding, only: c_double
    use qt, only: Qt_AlignCenter,QFontMetrics,QIcon,QProgressBar,QHBoxLayout,QVBoxLayout,QLabel,QMainWindow,QPlainTextEdit,QKeyEvent,QResizeEvent, &
        QRect,QSize,QStatusBar,QToolButton,QtfEventFilter,QTimer,QWidget,Qt_Key_Escape,Qt_ElideRight, &
        Qt_PlainText,QSizePolicy_Ignored,QSizePolicy_Preferred,Qt_ToolButtonTextOnly,Qt_ToolButtonTextBesideIcon,Qt_StrongFocus,QScrollBar
    use studio_icons, only: line_icon,icon_close,icon_messages,icon_warning,icon_select,icon_assistant,icon_units
    use studio_presentation_text, only: integer_text
    use studio_theme, only: build_opaque_panel,build_panel_header,style_panel_action,studio_messages_fill
    implicit none(type,external)
    private
    public :: studio_status_t,studio_status_log

    integer,parameter :: compact_status_width=960,status_gap=4,left_inset=10,right_inset=4
    character(*),parameter :: separator=' · '
    character(*),parameter,public :: camera_guidance='Right drag to orbit · Middle drag to pan · Scroll to zoom'

    type :: status_notice
        character(:),allocatable :: summary,detail
        character(8) :: time
        logical :: warning
    end type status_notice

    type :: studio_status_log
        private
        type(status_notice),allocatable :: entries(:)
        integer :: count=0,unread=0
    end type studio_status_log

    type :: studio_status_t
        type(QStatusBar) :: widget
        type(QToolButton) :: context,assistant,unit_button,messages,close_drawer
        type(QLabel) :: performance
        type(QWidget),private :: content,workspace,drawer
        type(QProgressBar),private :: progress
        character(:),allocatable,private :: progress_label
        type(QLabel),private :: guidance,scene,warning_symbol
        character(48),private :: timings='— fps · — ms',cache_size='— MiB'
        type(QPlainTextEdit),private :: message_list
        integer,private :: rendered=0,selection_padding=0
        type(QTimer),private :: expiry
        type(studio_status_log),private :: log
        character(:),allocatable,private :: message,hint,activity,validation,selection,brief_selection,units,default_guidance
        character(:),allocatable,private :: assistant_activity,assistant_elapsed,assistant_chat,scene_summary,editor_preview
        logical,private :: warning=.false.,painted_warning=.false.,approval=.false.,editor_warning=.false.
    contains
        procedure :: build => build_status_bar
        procedure :: setProgress => set_progress
        procedure :: showMessage => show_message
        procedure :: clearMessage => clear_message
        procedure :: currentMessage => current_message
        procedure :: setHint => set_hint
        procedure :: setActivity => set_activity
        procedure :: setValidation => set_validation
        procedure :: setEditorPreview => set_editor_preview
        procedure :: setAssistantActivity => set_assistant_activity
        procedure :: setSceneSummary => set_scene_summary
        procedure :: setPerformance => set_performance
        procedure :: setContext => set_context
        procedure :: setSelection => set_selection
        procedure :: takeLog => take_log
        procedure :: restoreLog => restore_log
        procedure,private :: refresh,refresh_messages,position_messages
    end type studio_status_t

contains

    subroutine build_status_bar(self,window,workspace)
        class(studio_status_t),intent(inout),target :: self
        type(QMainWindow),intent(in) :: window
        type(QWidget),intent(in) :: workspace
        type(QHBoxLayout) :: layout,heading
        type(QWidget) :: drawer_frame,header
        type(QVBoxLayout) :: drawer_layout
        type(QIcon) :: icon
        type(QtfEventFilter) :: events,drawer_events,workspace_events
        type(QSize) :: content_size

        self%workspace=workspace
        self%widget=window%statusBar()
        call self%widget%setObjectName('studioStatusBar')
        self%content=QWidget(self%widget)
        call self%content%setObjectName('studioStatusContent')
        layout=QHBoxLayout(self%content)
        call layout%setContentsMargins(left_inset,2,right_inset,2)
        call layout%setSpacing(status_gap)
        self%warning_symbol=QLabel('')
        call self%warning_symbol%setObjectName('studioStatusWarning')
        call self%warning_symbol%setAccessibleName('Warning')
        call self%warning_symbol%setFixedSize(17,17)
        call self%warning_symbol%setScaledContents(.true.)
        icon=line_icon(icon_warning,self%warning_symbol)
        call icon%delete()
        call layout%addWidget(self%warning_symbol)
        call self%warning_symbol%hide()
        self%progress=QProgressBar(self%content)
        call self%progress%setObjectName('studioStatusProgress')
        call self%progress%setTextVisible(.false.)
        call self%progress%setFixedSize(120,8)
        call layout%addWidget(self%progress)
        call self%progress%hide()
        self%progress_label=''
        self%guidance=QLabel('')
        call self%guidance%setObjectName('studioStatusGuidance')
        call self%guidance%setTextFormat(Qt_PlainText)
        call self%guidance%setAccessibleName('Workspace feedback')
        call self%guidance%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Preferred)
        call layout%addWidget(self%guidance,1)

        self%scene=QLabel('')
        call self%scene%setObjectName('studioStatusScene')
        call self%scene%setTextFormat(Qt_PlainText)
        call self%scene%setAccessibleName('Visible scene')
        self%context=status_button(self%content,'studioStatusContext','Selection details',icon_select)
        ! Measure the styled icon and padding once, without changing the displayed caption during layout.
        call self%context%setText('Selection')
        self%selection_padding=preferred_width(self%context)-self%context%textWidth('Selection')
        self%assistant=status_button(self%content,'studioStatusAssistant','Assistant activity',icon_assistant)
        self%unit_button=status_button(self%content,'studioStatusUnits','Project units',icon_units)
        self%messages=status_button(self%content,'studioStatusMessages','Messages',icon_messages)
        call self%messages%setMinimumWidth(38)
        call self%messages%clicked%connect(toggle_messages,self)
        self%performance=QLabel('')
        call self%performance%setObjectName('studioViewportPerformance')
        call self%performance%setAccessibleName('Viewport performance')
        call self%performance%setAlignment(Qt_AlignCenter)
        call self%performance%setTextFormat(Qt_PlainText)
        call layout%addWidget(self%scene)
        call layout%addWidget(self%context)
        call layout%addWidget(self%assistant)
        call layout%addWidget(self%unit_button)
        call layout%addWidget(self%performance)
        call layout%addWidget(self%messages)

        call build_opaque_panel(self%drawer,drawer_frame,studio_messages_fill,'studioMessagesFrame',workspace)
        call self%drawer%setObjectName('studioMessagesDrawer')
        call self%drawer%setAccessibleName('Project messages')
        drawer_layout=QVBoxLayout(drawer_frame)
        call drawer_layout%setContentsMargins(1,1,1,1)
        call drawer_layout%setSpacing(0)
        call build_panel_header(header,heading,'Messages',icon_messages)
        self%close_drawer=QToolButton(header)
        call self%close_drawer%setObjectName('studioMessagesClose')
        call style_panel_action(self%close_drawer)
        icon=line_icon(icon_close)
        call self%close_drawer%setIcon(icon)
        call icon%delete()
        call self%close_drawer%setFocusPolicy(Qt_StrongFocus)
        call self%close_drawer%setAccessibleName('Close Messages')
        call self%close_drawer%clicked%connect(close_messages_slot,self)
        call heading%addWidget(self%close_drawer)
        call drawer_layout%addWidget(header)
        self%message_list=QPlainTextEdit('',drawer_frame)
        call self%message_list%setObjectName('studioMessagesList')
        call self%message_list%setReadOnly(.true.)
        call self%message_list%setPlaceholderText('No recent project messages.')
        call self%message_list%setAccessibleName('Recent messages for the active project')
        call drawer_layout%addWidget(self%message_list,1)
        call self%drawer%hide()
        drawer_events=QtfEventFilter(self%drawer)
        call drawer_events%keyPressEvent%connect(on_drawer_key,self)
        drawer_events=QtfEventFilter(self%message_list)
        call drawer_events%keyPressEvent%connect(on_drawer_key,self)
        drawer_events=QtfEventFilter(self%close_drawer)
        call drawer_events%keyPressEvent%connect(on_drawer_key,self)

        self%message=''
        self%hint=''
        self%activity=''
        self%validation=''
        self%editor_preview=''
        self%assistant_activity=''
        self%assistant_elapsed=''
        self%assistant_chat=''
        self%selection=''
        self%brief_selection=''
        self%scene_summary=''
        self%units=''
        self%default_guidance='Ready'
        self%expiry=QTimer(self%widget)
        call self%expiry%setSingleShot(.true.)
        call self%expiry%timeout%connect(on_expiry,self)
        events=QtfEventFilter(self%widget)
        call events%resizeEvent%connect(on_resize,self)
        call events%showEvent%connect(on_status_show,self)
        workspace_events=QtfEventFilter(workspace)
        call workspace_events%resizeEvent%connect(on_workspace_resize,self)
        content_size=self%content%sizeHint()
        call self%widget%setFixedHeight(max(32,content_size%height))
        call self%content%show()
        call on_status_show(self)
    end subroutine build_status_bar

    function status_button(parent,name,accessible,glyph) result(button)
        type(QWidget),intent(in) :: parent
        character(*),intent(in) :: name,accessible
        integer,intent(in) :: glyph
        type(QToolButton) :: button
        type(QIcon) :: icon

        button=QToolButton(parent)
        call button%setObjectName(name)
        icon=line_icon(glyph)
        call button%setIcon(icon)
        call icon%delete()
        call button%setIconSize(16,16)
        call button%setToolButtonStyle(Qt_ToolButtonTextBesideIcon)
        call button%setAccessibleName(accessible)
        call button%setFocusPolicy(Qt_StrongFocus)
    end function status_button

    subroutine set_progress(self,label,percent)
        class(studio_status_t),intent(inout) :: self
        character(*),intent(in) :: label
        integer,intent(in),optional :: percent
        integer :: value

        if(self%widget%isNull())return
        self%progress_label=label
        if(len(label)>0)then
            call self%progress%setAccessibleName(label)
            if(present(percent))then
                value=max(0,min(percent,100))
                call self%progress%setRange(0,100)
                call self%progress%setValue(value)
                self%progress_label=label//' · '//integer_text(value)//'%'
            else
                call self%progress%setRange(0,0)
            end if
        end if
        call self%progress%setVisible(len(label)>0)
        call self%refresh()
    end subroutine set_progress

    subroutine show_message(self,text,timeout,warning,detail,record)
        class(studio_status_t),intent(inout) :: self
        character(*),intent(in) :: text
        integer,intent(in),optional :: timeout
        logical,intent(in),optional :: warning,record
        character(*),intent(in),optional :: detail
        logical :: keep
        character(:),allocatable :: full

        if(self%widget%isNull())return
        self%message=status_line(text)
        self%warning=.false.
        if(present(warning))self%warning=warning
        call self%expiry%stop()
        if(present(timeout))then
            if(timeout>0)call self%expiry%start(timeout)
        end if
        keep=.true.
        if(present(record))keep=record
        if(keep.and.len(self%message)>0)then
            full=trim(text)
            if(present(detail))full=detail
            call record_notice(self,full)
        end if
        call self%refresh()
    end subroutine show_message

    subroutine record_notice(self,detail)
        class(studio_status_t),intent(inout) :: self
        character(*),intent(in) :: detail
        type(status_notice),allocatable :: grown(:)
        character(10) :: clock
        integer :: n

        n=self%log%count
        if(n>0)then
            associate(previous=>self%log%entries(n))
                if((self%warning.eqv.previous%warning).and.self%message==previous%summary.and.detail==previous%detail)return
            end associate
        end if
        if(.not.allocated(self%log%entries))allocate(self%log%entries(16))
        if(n==size(self%log%entries))then
            allocate(grown(2*n))
            grown(:n)=self%log%entries
            call move_alloc(grown,self%log%entries)
        end if
        call date_and_time(time=clock)
        self%log%count=n+1
        associate(entry=>self%log%entries(n+1))
            entry%time=clock(:2)//':'//clock(3:4)//':'//clock(5:6)
            entry%summary=self%message
            entry%detail=detail
            entry%warning=self%warning
        end associate
        if(self%drawer%isVisible())then
            call self%refresh_messages()
        else if(self%warning)then
            self%log%unread=self%log%unread+1
        end if
    end subroutine record_notice

    subroutine clear_message(self)
        class(studio_status_t),intent(inout) :: self
        call self%showMessage('')
    end subroutine clear_message

    function current_message(self) result(message)
        class(studio_status_t),intent(in) :: self
        character(:),allocatable :: message

        message=''
        if(allocated(self%message))message=self%message
        if(allocated(self%editor_preview))then
            if(len(self%editor_preview)>0)message=self%editor_preview
        end if
        if(allocated(self%validation))then
            if(len(self%validation)>0)message=self%validation
        end if
        if(allocated(self%progress_label))then
            if(len(self%progress_label)>0)message=self%progress_label
        end if
    end function current_message

    subroutine set_hint(self,text)
        class(studio_status_t),intent(inout) :: self
        character(*),intent(in) :: text

        if(self%widget%isNull())return
        if(text==self%hint)return
        self%hint=text
        call self%refresh()
    end subroutine set_hint

    subroutine set_activity(self,text)
        class(studio_status_t),intent(inout) :: self
        character(*),intent(in) :: text

        if(self%widget%isNull())return
        if(text==self%activity)return
        self%activity=text
        call self%refresh()
    end subroutine set_activity

    subroutine set_validation(self,text)
        class(studio_status_t),intent(inout) :: self
        character(*),intent(in) :: text

        if(self%widget%isNull())return
        if(text==self%validation)return
        self%validation=status_line(text)
        call self%refresh()
    end subroutine set_validation

    subroutine set_editor_preview(self,text,warning)
        class(studio_status_t),intent(inout) :: self
        character(*),intent(in) :: text
        logical,intent(in) :: warning

        if(self%widget%isNull())return
        if(text==self%editor_preview.and.(warning.eqv.self%editor_warning))return
        self%editor_preview=status_line(text)
        self%editor_warning=warning
        call self%refresh()
    end subroutine set_editor_preview

    subroutine set_assistant_activity(self,text,elapsed,approval,chat)
        class(studio_status_t),intent(inout) :: self
        character(*),intent(in),optional :: text,elapsed,chat
        logical,intent(in),optional :: approval

        if(self%widget%isNull())return
        if(present(text))self%assistant_activity=status_line(text)
        if(present(elapsed))self%assistant_elapsed=elapsed
        if(present(approval))then
            if(approval.neqv.self%approval)then
                self%approval=approval
                call self%assistant%setProperty('approval',approval)
                call self%assistant%repolish()
            end if
        end if
        if(present(chat))self%assistant_chat=chat
        call self%refresh()
    end subroutine set_assistant_activity

    subroutine set_performance(self,fps,frame_ms,cache_mib)
        class(studio_status_t),intent(inout) :: self
        integer,intent(in) :: fps
        real(c_double),intent(in) :: frame_ms,cache_mib
        character(:),allocatable :: rate

        if(self%performance%isNull())return
        rate='—'
        if(fps>0)rate=integer_text(fps)
        self%timings=rate//' fps · '//measurement(frame_ms,'ms')
        self%cache_size=measurement(cache_mib,'MiB')
        call update_performance(self,resize=.false.)
    end subroutine set_performance

    function measurement(value,unit) result(text)
        real(c_double),intent(in) :: value
        character(*),intent(in) :: unit
        character(:),allocatable :: text
        character(24) :: number

        if(value>=1000)then
            write(number,'(i0)')nint(value)
        else
            write(number,'(f24.1)')value
        end if
        text=trim(adjustl(number))//' '//unit
    end function measurement

    subroutine update_performance(self,resize)
        class(studio_status_t),intent(inout) :: self
        logical,intent(in) :: resize
        character(:),allocatable :: text,cache_label

        cache_label=' · Cache '
        if(self%widget%width()<compact_status_width)cache_label=separator
        if(resize)call self%performance%setFixedWidth(self%performance%textWidth('999 fps · 999.9 ms'//cache_label//'999.9 MiB')+18)
        text=trim(self%timings)//cache_label//trim(self%cache_size)
        if(text==self%performance%text())return
        call self%performance%setText(text)
        call self%performance%setAccessibleDescription(trim(self%timings)//' · Viewport cache '//trim(self%cache_size))
    end subroutine update_performance

    subroutine set_scene_summary(self,text)
        class(studio_status_t),intent(inout) :: self
        character(*),intent(in) :: text

        if(self%widget%isNull())return
        if(text==self%scene_summary)return
        self%scene_summary=text
        call self%scene%setText(text)
        call self%refresh()
    end subroutine set_scene_summary

    function status_line(text) result(line)
        character(*),intent(in) :: text
        character(:),allocatable :: line,part
        integer :: first,last,break

        line=''
        first=1
        do while(first<=len(text))
            break=scan(text(first:),achar(10)//achar(13))
            last=len(text)
            if(break>0)last=first+break-2
            part=trim(adjustl(text(first:last)))
            if(len(part)>0)then
                if(len(line)>0)line=line//' · '
                line=line//part
            end if
            first=last+2
        end do
    end function status_line

    subroutine set_context(self,selection,units,guidance,compact)
        class(studio_status_t),intent(inout) :: self
        character(*),intent(in) :: selection,units,guidance
        character(*),intent(in),optional :: compact

        if(self%widget%isNull())return
        self%selection=selection
        self%brief_selection=selection
        if(present(compact))self%brief_selection=compact
        self%units=units
        self%default_guidance=guidance
        call self%refresh()
    end subroutine set_context

    subroutine set_selection(self,text,compact)
        class(studio_status_t),intent(inout) :: self
        character(*),intent(in) :: text
        character(*),intent(in),optional :: compact

        if(self%widget%isNull())return
        self%selection=text
        self%brief_selection=text
        if(present(compact))self%brief_selection=compact
        call self%refresh()
    end subroutine set_selection

    integer function preferred_width(widget) result(width)
        class(QWidget),intent(in) :: widget
        type(QSize) :: size

        size=widget%sizeHint()
        width=size%width
    end function preferred_width

    subroutine refresh(self)
        class(studio_status_t),intent(inout) :: self
        character(:),allocatable :: feedback,notice_count
        integer :: width,available,reserve,cut
        logical :: warn,progress

        width=self%widget%width()
        progress=len(self%progress_label)>0
        warn=.false.
        if(progress)then
            feedback=self%progress_label
        else if(len(self%validation)>0)then
            feedback=self%validation
            warn=.true.
        else if(len(self%editor_preview)>0)then
            feedback=self%editor_preview
            warn=self%editor_warning
        else if(len(self%activity)>0)then
            feedback=self%activity
        else if(len(self%message)>0)then
            feedback=self%message
            warn=self%warning
        else if(len(self%hint)>0)then
            feedback=self%hint
        else
            feedback=self%default_guidance
        end if
        if(warn.neqv.self%painted_warning)then
            call self%guidance%setProperty('warning',warn)
            call self%guidance%repolish()
            call self%warning_symbol%setVisible(warn)
            self%painted_warning=warn
        end if

        ! Reserve the right-hand controls and the feedback symbol before fitting selection details.
        notice_count=''
        if(width>=1280)notice_count='Messages'
        if(self%log%unread>0)then
            if(len(notice_count)>0)notice_count=notice_count//separator
            notice_count=notice_count//integer_text(self%log%unread)
        end if
        call self%messages%setText(notice_count)
        call self%messages%setAccessibleDescription(integer_text(self%log%unread)//' unread warnings')
        available=width-left_inset-right_inset-max(38,preferred_width(self%messages))-status_gap
        call self%performance%setVisible(len(self%units)>0)
        call self%unit_button%setVisible(len(self%units)>0)
        if(len(self%units)>0)then
            call self%unit_button%setText(self%units)
            available=available-self%performance%width()-preferred_width(self%unit_button)-2*status_gap
        end if
        if(progress)available=available-self%progress%width()-status_gap
        if(warn)available=available-self%warning_symbol%width()-status_gap
        call fit_assistant(self,available)
        reserve=self%guidance%textWidth(feedback)+2
        if(.not.(warn.or.progress).and.len(self%activity)==0.and.len(self%editor_preview)==0)then
            reserve=min(reserve,max(96,available*2/5))
        end if
        if(feedback==camera_guidance)then
            cut=index(feedback,separator)
            reserve=max(reserve,self%guidance%textWidth(feedback(:cut-1))+2)
        end if
        call fit_selection(self,available,reserve)
        call fit_feedback(self,feedback,available)
    end subroutine refresh

    subroutine fit_assistant(self,available)
        class(studio_status_t),intent(inout) :: self
        integer,intent(inout) :: available
        character(:),allocatable :: caption,description
        logical :: compact

        compact=self%widget%width()<compact_status_width
        description=self%assistant_activity
        if(self%approval)then
            caption='Review approval'
            if(compact)caption='Review'
            description='Open Assistant to review the pending request'
        else if(len(description)>0.or.len(self%assistant_elapsed)>0)then
            caption=description
            if(index(caption,'Assistant · ')==1)caption=caption(len('Assistant · ')+1:)
            if(len(caption)==0.or.caption=='Working…')caption='Working'
            if(self%assistant%textWidth(caption)>self%widget%width()/5)caption='Working'
            if(len(self%assistant_elapsed)>0)then
                description=description//separator//self%assistant_elapsed
                if(compact.or.self%assistant%textWidth(caption//separator//self%assistant_elapsed)>available/4)then
                    caption=self%assistant_elapsed
                else
                    caption=caption//separator//self%assistant_elapsed
                end if
            end if
        else
            caption=self%assistant_chat
            description=caption
            if(compact.and.caption=='Chat unsaved')caption='Unsaved'
        end if
        call self%assistant%setText(caption)
        call self%assistant%setAccessibleDescription(description)
        call self%assistant%setVisible(len(caption)>0)
        if(len(caption)>0)available=available-preferred_width(self%assistant)-status_gap
    end subroutine fit_assistant

    subroutine fit_selection(self,available,reserve)
        class(studio_status_t),intent(inout) :: self
        integer,intent(inout) :: available
        integer,intent(in) :: reserve
        character(:),allocatable :: caption
        integer :: budget,cut
        logical :: show_scene

        budget=available-reserve-status_gap
        show_scene=len(self%selection)==0.and.len(self%units)>0.and.len(self%scene_summary)>0
        if(show_scene)show_scene=preferred_width(self%scene)<=budget
        call self%scene%setVisible(show_scene)
        if(show_scene)available=available-preferred_width(self%scene)-status_gap

        ! Keep whole labels. If even the selected object's name is too long, retain its kind.
        budget=budget-self%selection_padding
        caption=self%selection
        if(len(caption)>0.and.self%context%textWidth(caption)>budget)then
            caption=self%brief_selection
            do while(self%context%textWidth(caption)>budget)
                cut=index(caption,separator,back=.true.)
                if(cut==0)exit
                caption=caption(:cut-1)
            end do
            if(self%context%textWidth(caption)>budget)then
                cut=index(self%selection,separator)
                if(cut>1)caption=self%selection(:cut-1)
                if(self%context%textWidth(caption)>budget)caption='Selection'
                if(self%context%textWidth(caption)>budget)caption=''
            end if
        end if
        call self%context%setText(caption)
        call self%context%setAccessibleDescription(self%selection)
        call self%context%setVisible(len(caption)>0)
        if(len(caption)>0)available=available-preferred_width(self%context)-status_gap
    end subroutine fit_selection

    subroutine fit_feedback(self,feedback,available)
        class(studio_status_t),intent(inout) :: self
        character(*),intent(in) :: feedback
        integer,intent(in) :: available
        character(:),allocatable :: caption,suffix,label
        type(QFontMetrics) :: metrics
        integer :: cut,width,budget,excess

        caption=feedback
        width=max(0,available-2)
        if(feedback==camera_guidance)then
            do while(self%guidance%textWidth(caption)>width)
                cut=index(caption,separator,back=.true.)
                if(cut==0)exit
                caption=caption(:cut-1)
            end do
        end if
        if(self%guidance%textWidth(caption)>width)then
            suffix=''
            ! Keep a measured percentage visible even when the operation name must shrink.
            if(len(self%progress_label)>0.and.self%progress%maximum()>0)then
                cut=index(caption,separator,back=.true.)
                suffix=caption(cut:)
                caption=caption(:cut-1)
                width=width-self%guidance%textWidth(suffix)
                cut=index(caption,separator,back=.true.)
                if(cut>0.and.self%guidance%textWidth(caption)>width)caption=caption(cut+len(separator):)
            end if
            ! The binding reconstructs a point-size font. Check its elision against the styled widget's pixel font.
            metrics=QFontMetrics(self%guidance%font())
            label=caption
            budget=max(0,width)
            do
                caption=metrics%elidedText(label,Qt_ElideRight,budget)
                excess=self%guidance%textWidth(caption)-width
                if(excess<=0.or.budget==0)exit
                budget=max(0,budget-excess)
            end do
            call metrics%delete()
            ! Prefer a complete word to the start of the next one.
            if(caption/=label.and.index(caption,'…')>0)then
                cut=index(caption,' ',back=.true.)
                if(cut>len(caption)/2)then
                    if(cut>=len(separator))then
                        if(caption(cut-len(separator)+1:cut)==separator)cut=cut-len(separator)+1
                    end if
                    caption=caption(:cut-1)//'…'
                end if
            end if
            caption=caption//suffix
        end if
        call self%guidance%setText(caption)
        call self%guidance%setAccessibleDescription(feedback)
    end subroutine fit_feedback

    subroutine take_log(self,log)
        class(studio_status_t),intent(inout) :: self
        type(studio_status_log),intent(out) :: log

        call move_log(self%log,log)
        call self%setSceneSummary('')
        call self%setValidation('')
        call self%setEditorPreview('',.false.)
        call close_messages(self,restore_focus=.false.)
        call self%message_list%clear()
        self%rendered=0
        call self%clearMessage()
    end subroutine take_log

    subroutine restore_log(self,log)
        class(studio_status_t),intent(inout) :: self
        type(studio_status_log),intent(inout) :: log

        call move_log(log,self%log)
        call self%message_list%clear()
        self%rendered=0
        call self%refresh()
    end subroutine restore_log

    subroutine move_log(source,destination)
        type(studio_status_log),intent(inout) :: source
        type(studio_status_log),intent(out) :: destination

        call move_alloc(source%entries,destination%entries)
        destination%count=source%count
        destination%unread=source%unread
        source%count=0
        source%unread=0
    end subroutine move_log

    subroutine toggle_messages(data)
        class(*),intent(inout),optional :: data

        select type(self=>data)
        type is(studio_status_t)
            if(self%drawer%isVisible())then
                call close_messages(self)
                return
            end if
            self%log%unread=0
            call self%refresh()
            call self%refresh_messages()
        end select
    end subroutine toggle_messages

    subroutine close_messages_slot(data)
        class(*),intent(inout),optional :: data
        select type(self=>data)
        type is(studio_status_t)
            call close_messages(self)
        end select
    end subroutine close_messages_slot

    subroutine close_messages(self,restore_focus)
        class(studio_status_t),intent(inout) :: self
        logical,intent(in),optional :: restore_focus
        logical :: focus

        if(self%drawer%isNull())return
        focus=self%drawer%isVisible()
        if(present(restore_focus))focus=focus.and.restore_focus
        call self%drawer%hide()
        if(focus)call self%messages%setFocus()
    end subroutine close_messages

    subroutine refresh_messages(self)
        class(studio_status_t),intent(inout) :: self
        type(QScrollBar) :: scrollbar
        character(:),allocatable :: text
        integer :: i,position
        logical :: opening,follow

        opening=.not.self%drawer%isVisible()
        scrollbar=self%message_list%verticalScrollBar()
        position=scrollbar%value()
        follow=opening.or.position==scrollbar%maximum()
        do i=self%rendered+1,self%log%count
            associate(entry=>self%log%entries(i))
                text=entry%time//separator
                if(entry%warning)text=text//'Warning'//separator
                text=text//entry%summary
                if(len(entry%detail)>0.and.entry%detail/=entry%summary)text=text//new_line('a')//entry%detail
                if(i>1)text=new_line('a')//text
                call self%message_list%appendPlainText(text)
            end associate
        end do
        self%rendered=self%log%count
        call self%position_messages()
        if(opening)then
            call self%drawer%show()
            call self%drawer%raise()
            call self%close_drawer%setFocus()
        end if
        ! Only the visible editor has its final scroll range. Follow new entries unless reading earlier ones.
        if(follow)position=scrollbar%maximum()
        call scrollbar%setValue(position)
    end subroutine refresh_messages

    subroutine position_messages(self)
        class(studio_status_t),intent(inout) :: self
        integer :: width,height,lines

        width=min(520,max(1,self%workspace%width()-16))
        lines=self%message_list%blockCount()
        height=min(max(136,(lines+2)*self%message_list%lineHeight()+40),264,max(1,self%workspace%height()-16))
        call self%drawer%setGeometry(QRect(self%workspace%width()-width-8,max(0,self%workspace%height()-height-4),width,height))
    end subroutine position_messages

    subroutine on_drawer_key(event,data)
        type(QKeyEvent),intent(in) :: event
        class(*),intent(inout),optional :: data

        if(event%key()/=Qt_Key_Escape)return
        call close_messages_slot(data)
        call event%accept()
    end subroutine on_drawer_key

    subroutine on_expiry(data)
        class(*),intent(inout),optional :: data

        select type(self=>data)
        type is(studio_status_t)
            call self%clearMessage()
        end select
    end subroutine on_expiry

    subroutine on_status_show(data)
        class(*),intent(inout),optional :: data

        select type(self=>data)
        type is(studio_status_t)
            call self%content%setGeometry(QRect(0,0,self%widget%width(),self%widget%height()))
            call self%content%raise()
            if(self%widget%width()<compact_status_width)then
                call self%unit_button%setToolButtonStyle(Qt_ToolButtonTextOnly)
                call self%progress%setFixedWidth(48)
            else
                call self%unit_button%setToolButtonStyle(Qt_ToolButtonTextBesideIcon)
                call self%progress%setFixedWidth(120)
            end if
            call update_performance(self,resize=.true.)
            call self%refresh()
        end select
    end subroutine on_status_show

    subroutine on_resize(event,data)
        type(QResizeEvent),intent(in) :: event
        class(*),intent(inout),optional :: data

        if(event%width()<=0)return
        call on_status_show(data)
    end subroutine on_resize

    subroutine on_workspace_resize(event,data)
        type(QResizeEvent),intent(in) :: event
        class(*),intent(inout),optional :: data

        if(event%width()<=0)return
        select type(self=>data)
        type is(studio_status_t)
            if(self%drawer%isVisible())call self%position_messages()
        end select
    end subroutine on_workspace_resize
end module studio_status_bar

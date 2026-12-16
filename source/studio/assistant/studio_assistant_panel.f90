module studio_assistant_panel
    use qt, only: QWidget, QMainWindow, QDockWidget, QVBoxLayout, QHBoxLayout, QLabel, QComboBox, &
        QtfPlainTextEdit, QtfEventFilter, QResizeEvent, QPushButton, QToolButton, QCheckBox, QStackedWidget, &
        QAction, QMenu, QScrollArea, QScrollBar, QDialog, QListWidget, QDialogButtonBox, QDateTime, QDateTime_fromString, &
        QIcon, QDockWidget_DockWidgetClosable, QDockWidget_DockWidgetMovable, QDockWidget_DockWidgetFloatable, &
        QRectF, QSize, QFontMetrics, Qt_LeftDockWidgetArea, Qt_RightDockWidgetArea, Qt_PlainText, &
        Qt_AlignHCenter, Qt_StrongFocus, Qt_ScrollBarAlwaysOff, QSizePolicy_Ignored, QSizePolicy_Fixed, QSizePolicy_Preferred, &
        QPlainTextEdit_WidgetWidth, Qt_ToolButtonIconOnly, QToolButton_InstantPopup, QDialogButtonBox_Close, &
        QDialogButtonBox_AcceptRole, QDialogButtonBox_DestructiveRole, &
        QDialog_Accepted, QMessageBox, QAbstractButton, QMessageBox_Icon_Question, QMessageBox_Discard, QMessageBox_Cancel, &
        QMessageBox_Save, QMessageBox_Yes, QMessageBox_warning
    use studio_icons, only: line_icon, icon_check, icon_close, icon_dock, icon_attachment, icon_float, icon_more, icon_refresh, &
        icon_new_chat, icon_history, icon_send, icon_stop, icon_fit_selection, icon_chevron, icon_export, icon_box_selection, &
        icon_delete, icon_copy, icon_screenshot, icon_settings, icon_assistant_team, icon_chevron_right, icon_scene

    use studio_chat_history, only: chat_summary_t, delete_chat
    use studio_theme, only: assistant_fill=>studio_panel_fill,studio_frame_edge, studio_heading, studio_style_primary, &
        studio_secondary_text, studio_selected_fill, studio_active_edge, studio_tooltip, build_opaque_panel, &
        build_panel_header, style_panel_action
    use studio_status_hints, only: set_status_hint
    implicit none(type, external)
    private

    public :: assistant_panel_t, build_assistant_panel, choose_saved_chat, confirm_chat_replacement, set_details_disclosure

    integer, parameter :: composer_min_height=44, composer_max_height=104, send_button_height=28
    integer, parameter :: option_height=28, compact_body_height=450
    character(*), parameter :: saved_chats_label='Saved chats', save_chat_label='Save chat'

    type :: assistant_panel_t
        type(QDockWidget) :: dock
        type(QLabel) :: provider_label, active_model
        type(QListWidget) :: attachment_list, suggestions
        type(QLabel) :: attachment_thumbnail
        type(QComboBox) :: model, agent_model, agent_effort, approval_mode
        type(QWidget) :: effort_row, options
        integer :: body_height=0
        type(QtfPlainTextEdit) :: prompt, permission_summary
        type(QScrollArea) :: transcript
        type(QPushButton) :: jump_to_latest
        type(QScrollBar) :: transcript_scrollbar
        type(QStackedWidget) :: send_or_stop
        type(QPushButton) :: ask, stop, new_chat, refresh_models, detach, history_button, float_button
        type(QCheckBox) :: studio_tools
        type(QPushButton) :: clear_context, continue_scene, team_mode, team_settings
        type(QAction) :: save_button, copy_chat, export_chat, attach, attach_selection, attach_view
        type(QWidget) :: permission_box, attachment_bar, context_bar
        type(QLabel) :: permission_title, attached_context
        type(QPushButton) :: permission_details, locate_request
        character(:),allocatable :: approval_text, approval_details
        type(QPushButton) :: allow_once, deny_request
    contains
        procedure :: sync => sync_assistant_panel
        procedure :: show_request
        procedure :: sync_docking
    end type assistant_panel_t

    type :: history_picker
        type(QDialog) :: dialog
        type(QListWidget) :: list
        type(QPushButton) :: open_button, delete_button
        type(QLabel) :: empty_state
        type(chat_summary_t), allocatable :: items(:)
        character(:), allocatable :: active_id,file_name
        logical :: deleted_active=.false., deleted=.false.
    end type history_picker

contains

    subroutine build_assistant_panel(parent,overlay,panel,dock_host,content)
        class(QWidget), intent(in) :: parent
        type(QWidget), intent(out) :: overlay,content
        type(assistant_panel_t), target, intent(out) :: panel
        type(QMainWindow), intent(out) :: dock_host
        type(QVBoxLayout) :: layout, options
        type(QtfEventFilter) :: resize_events

        call create_assistant_dock(parent,overlay,dock_host,panel%dock)
        content=QWidget()
        call content%setObjectName('studioAssistantBody')
        call content%setMinimumWidth(310)
        layout=QVBoxLayout(content)
        call layout%setContentsMargins(8,6,8,6)
        call layout%setSpacing(4)
        call build_chat_title(panel)
        panel%options=QWidget(content)
        options=QVBoxLayout(panel%options)
        call options%setContentsMargins(0,0,0,0)
        call options%setSpacing(4)
        call build_assistant_header(options,panel)
        call layout%addWidget(panel%options)
        panel%active_model=QLabel('',content)
        call panel%active_model%setTextFormat(Qt_PlainText)
        call panel%active_model%setProperty('assistantOptionLabel',.true.)
        call panel%active_model%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
        call panel%active_model%hide()
        call layout%addWidget(panel%active_model)
        call build_transcript_area(layout,panel)
        call build_message_composer(layout,content,panel)
        resize_events=QtfEventFilter(content)
        call resize_events%resizeEvent%connect(on_body_resize,panel)
    end subroutine build_assistant_panel

    subroutine create_assistant_dock(parent,overlay,dock_host,dock)
        class(QWidget), intent(in) :: parent
        type(QWidget), intent(out) :: overlay
        type(QMainWindow), intent(out) :: dock_host
        type(QDockWidget), intent(out) :: dock
        type(QWidget) :: frame
        type(QVBoxLayout) :: overlay_layout
        integer :: features,areas

        ! The nested host keeps native detach/redock while owning no canvas layout space.
        call build_opaque_panel(overlay,frame,assistant_fill,'studioAssistantFrame',parent)
        call overlay%setObjectName('studioAssistantOverlay')
        overlay_layout=QVBoxLayout(frame)
        call overlay_layout%setContentsMargins(1,1,1,1)
        dock_host=QMainWindow()
        call dock_host%setObjectName('studioAssistantHost')
        call overlay_layout%addWidget(dock_host)
        call frame%setStyleSheet( &
            'QWidget#studioAssistantFrame { background:'//assistant_fill//'; border:1px solid '//studio_frame_edge//'; }'// &
            'QMainWindow#studioAssistantHost { background:transparent; }')
        dock=QDockWidget('Assistant',dock_host)
        call dock%setObjectName('studioAssistantDock')
        call dock%setAccessibleName('Assistant')
        features=ior(QDockWidget_DockWidgetClosable, &
            ior(QDockWidget_DockWidgetMovable,QDockWidget_DockWidgetFloatable))
        call dock%setFeatures(features)
        areas=ior(Qt_LeftDockWidgetArea,Qt_RightDockWidgetArea)
        call dock%setAllowedAreas(areas)
        call dock%setStyleSheet( &
            'QDockWidget#studioAssistantDock { background:'//assistant_fill//'; }'// &
            'QWidget#studioAssistantBody QComboBox { padding:2px 4px 2px 5px; font-size:13px; }'// &
            'QWidget#studioAssistantBody { background:'//assistant_fill//'; }'// &
            'QLabel[assistantOptionLabel="true"] { color:'//studio_secondary_text//'; font-size:12px; font-weight:600; }'// &
            'QScrollArea#studioAssistantTranscript { background:'//assistant_fill//'; color:#edf3f7; border:0; }'// &
            'QPushButton#studioAssistantJumpToLatest { background:'//studio_heading//'; border:1px solid '//studio_frame_edge//';'// &
            'padding:0; }'// &
            'QPushButton#studioAssistantJumpToLatest:hover { background:#30414e; }'// &
            'QWidget#studioAssistantComposer { background:#1b2833; border:1px solid '//studio_frame_edge//'; }'// &
            'QPlainTextEdit#studioAssistantPrompt { background:transparent; color:#edf3f7; min-height:28px; padding:3px 4px; font-size:14px;'// &
            'border:1px solid transparent; placeholder-text-color:'//studio_secondary_text//'; }'// &
            'QPlainTextEdit#studioAssistantPrompt:focus { background:'//assistant_fill//'; border-color:'//studio_active_edge//'; }'// &
            'QWidget[assistantAttachment="true"] { background:#223440; border:1px solid '//studio_frame_edge//'; }'// &
            'QWidget[assistantAttachment="true"] QLabel { color:#d8e7ef; font-size:12px; }'// &
            'QListWidget#studioAssistantAttachments { color:#d8e7ef; font-size:12px; background:transparent; border:none; }'// &
            'QListWidget#studioAssistantAttachments::item { padding:3px 4px; }'// &
            'QListWidget#studioAssistantAttachments::item:selected { background:'//studio_selected_fill//'; color:#edf3f7; }'// &
            'QWidget[assistantAttachment="true"] QPushButton { padding:0; border:1px solid transparent; }'// &
            'QWidget[assistantAttachment="true"] QPushButton:hover { background:#354b5a; }'// &
            'QWidget[assistantAttachment="true"] QPushButton:focus { border-color:#8de5e1; }'// &
            'QToolButton[assistantAttachmentAction="true"] { background:'//studio_heading//'; padding:0; border:1px solid '//studio_frame_edge//'; }'// &
            'QToolButton[assistantAttachmentAction="true"]:hover { background:#30414e; border-color:#536b79; }'// &
            'QToolButton[assistantAttachmentAction="true"]:focus { border-color:'//studio_active_edge//'; }'// &
            'QToolButton[assistantAttachmentAction="true"]:disabled { background:#1c2933; }'// &
            'QPushButton[assistantAction="true"] { font-size:12px; padding:2px 6px; }'// &
            'QToolButton[assistantMenu="true"]::menu-indicator { width:0; image:none; }'// &
            'QPushButton#studioAssistantJumpToLatest:focus { border-color:'//studio_active_edge//'; }'// &
            'QCheckBox#studioAssistantStudioTools { font-size:12px; spacing:4px; }'// &
            'QCheckBox#studioAssistantStudioTools:disabled { color:#9eb1be; }'// &
            'QPushButton#studioAssistantTeamMode,QPushButton#studioAssistantTeamSettings { padding:0; }'// &
            'QPushButton#studioAssistantContinueScene { padding:0 2px; }'// &
            'QPushButton#studioAssistantAsk,QPushButton#studioAssistantStop {'// &
            'padding:2px 7px; font-size:13px; font-weight:600; }'// &
            'QPushButton#studioAssistantAsk:enabled { background:'//studio_selected_fill//'; border:1px solid '//studio_active_edge//'; color:#edf3f7; }'// &
            'QPushButton#studioAssistantAsk:enabled:hover { background:#305966; }'// &
            'QPushButton#studioAssistantAsk:disabled { background:'//studio_heading//'; border:1px solid #344653; color:#90a6b6; }'// &
            'QPushButton#studioAssistantStop { background:#4c3039; color:#ffede9; border:1px solid #a66675; }'// &
            'QPushButton#studioAssistantStop:enabled:hover { background:#65404a; }'// &
            'QPushButton#studioAssistantAsk:focus,QPushButton#studioAssistantStop:focus { border-color:#a5eeeb; }')

    end subroutine create_assistant_dock

    function title_button(name,hint,icon_kind) result(button)
        character(*),intent(in) :: name,hint
        integer,intent(in) :: icon_kind
        type(QPushButton) :: button

        button=QPushButton('')
        call button%setObjectName('studioAssistant'//name)
        call button%setAccessibleName(hint)
        call set_status_hint(button,hint)
        call style_panel_action(button)
        call set_assistant_button_icon(button,icon_kind,16)
    end function title_button

    subroutine build_chat_title(panel)
        type(assistant_panel_t),intent(inout),target :: panel
        type(QWidget) :: bar
        type(QPushButton) :: close_button
        type(QHBoxLayout) :: row
        type(QToolButton) :: more
        type(QMenu) :: chats

        call build_panel_header(bar,row,'Assistant',29)
        ! QDockWidget measures its custom title from the layout size hint.
        call row%setContentsMargins(10,3,5,3)
        panel%new_chat=title_button('NewChat','New chat',icon_new_chat)
        panel%history_button=title_button('History',saved_chats_label,icon_history)
        panel%refresh_models=title_button('RefreshModels','Refresh available agents and models',icon_refresh)
        call row%addWidget(panel%new_chat)
        call row%addWidget(panel%history_button)
        call row%addWidget(panel%refresh_models)
        more=assistant_menu_button(bar,'studioAssistantMore','Chat options',icon_more)
        chats=QMenu('Chat options',more)
        panel%save_button=assistant_action(chats,'studioAssistantSave',save_chat_label,3)
        panel%copy_chat=assistant_action(chats,'studioAssistantCopyChat','Copy chat',icon_copy)
        panel%export_chat=assistant_action(chats,'studioAssistantExportChat','Export chat…',icon_export)
        call more%setMenu(chats)
        call row%addWidget(more)
        call row%addSpacing(6)
        panel%float_button=title_button('Float','Detach Assistant',icon_float)
        close_button=title_button('Close','Close Assistant',icon_close)
        call row%addWidget(panel%float_button)
        call row%addWidget(close_button)
        call panel%dock%setTitleBarWidget(bar)
        call panel%float_button%clicked%connect(toggle_floating,panel)
        call close_button%clicked%connect(close_panel,panel)
    end subroutine build_chat_title

    subroutine close_panel(data)
        class(*),intent(inout),optional :: data
        select type(panel=>data)
        type is(assistant_panel_t)
            call panel%dock%hide()
        end select
    end subroutine close_panel

    subroutine toggle_floating(data)
        class(*),intent(inout),optional :: data
        select type(panel=>data)
        type is(assistant_panel_t)
            call panel%dock%setFloating(.not.panel%dock%isFloating())
        end select
    end subroutine toggle_floating

    subroutine build_assistant_header(layout,panel)
        type(QVBoxLayout), intent(inout) :: layout
        type(assistant_panel_t), intent(inout) :: panel
        type(QHBoxLayout) :: row,options
        type(QLabel) :: effort_label

        row=QHBoxLayout()
        call row%setSpacing(5)
        panel%provider_label=QLabel('Agent')
        call panel%provider_label%setObjectName('assistantProvider')
        call panel%provider_label%setProperty('assistantOptionLabel',.true.)
        call panel%provider_label%setMinimumWidth(38)
        panel%model=QComboBox()
        call panel%model%setObjectName('studioAssistantModel')
        call panel%model%setAccessibleName('Assistant agent')
        call panel%model%setPlaceholderText('Select agent')
        call panel%model%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
        call panel%model%setMinimumWidth(80)
        call panel%model%setFixedHeight(option_height)
        call row%addWidget(panel%provider_label)
        call row%addWidget(panel%model,1)

        panel%effort_row=QWidget()
        options=QHBoxLayout(panel%effort_row)
        call options%setContentsMargins(0,0,0,0)
        call options%setSpacing(4)
        effort_label=QLabel('Effort')
        call effort_label%setProperty('assistantOptionLabel',.true.)
        call effort_label%setMinimumWidth(34)
        call options%addWidget(effort_label)
        panel%agent_effort=QComboBox()
        call panel%agent_effort%setObjectName('studioAssistantAgentEffort')
        call panel%agent_effort%setAccessibleName('Model reasoning effort')
        call panel%agent_effort%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
        call panel%agent_effort%setFixedHeight(option_height)
        call panel%agent_effort%setMinimumWidth(92)
        call panel%agent_effort%addItem('Default')
        call options%addWidget(panel%agent_effort,1)
        call panel%effort_row%hide()

        call row%addWidget(panel%effort_row,1)
        call panel%effort_row%setMaximumWidth(144)
        call layout%addLayout(row)
        call build_model_options_row(layout,panel)
        call build_studio_access_row(layout,panel)
    end subroutine build_assistant_header

    subroutine build_model_options_row(layout,panel)
        type(QVBoxLayout), intent(inout) :: layout
        type(assistant_panel_t), intent(inout) :: panel
        type(QHBoxLayout) :: row
        type(QLabel) :: model_label

        row=QHBoxLayout()
        call row%setSpacing(5)
        model_label=QLabel('Model')
        call model_label%setProperty('assistantOptionLabel',.true.)
        call model_label%setMinimumWidth(38)
        call row%addWidget(model_label)

        panel%agent_model=QComboBox()
        call panel%agent_model%setObjectName('studioAssistantAgentModel')
        call panel%agent_model%setAccessibleName('Assistant model')
        call panel%agent_model%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
        call panel%agent_model%setFixedHeight(option_height)
        call panel%agent_model%setMinimumWidth(80)
        call panel%agent_model%setPlaceholderText('Choose a model')
        call row%addWidget(panel%agent_model,1)
        call layout%addLayout(row)
    end subroutine build_model_options_row

    subroutine build_studio_access_row(layout,panel)
        type(QVBoxLayout), intent(inout) :: layout
        type(assistant_panel_t), intent(inout) :: panel
        type(QHBoxLayout) :: row

        row=QHBoxLayout()
        call row%setSpacing(4)
        panel%studio_tools=QCheckBox('Studio tools')
        call panel%studio_tools%setObjectName('studioAssistantStudioTools')
        call panel%studio_tools%setAccessibleName('ForCAD Studio tool access')
        call row%addWidget(panel%studio_tools)
        panel%approval_mode=QComboBox()
        call panel%approval_mode%setObjectName('studioAssistantApprovalMode')
        call panel%approval_mode%setAccessibleName('ForCAD Studio tool approval mode')
        call set_status_hint(panel%approval_mode,'Choose whether the Assistant asks before changing the project or writing an export.')
        call panel%approval_mode%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
        call panel%approval_mode%setFixedHeight(option_height)
        call panel%approval_mode%addItem('Ask for approval')
        call panel%approval_mode%addItem('Approve for me')
        call row%addWidget(panel%approval_mode,1)
        panel%team_mode=QPushButton('')
        call panel%team_mode%setObjectName('studioAssistantTeamMode')
        call panel%team_mode%setAccessibleName('Parallel agent team')
        call set_status_hint(panel%team_mode,studio_tooltip('Team','Run agents in parallel while the lead applies approved edits in order.'))
        call panel%team_mode%setCheckable(.true.)
        call set_assistant_button_icon(panel%team_mode,icon_assistant_team,18)
        call panel%team_mode%setFixedSize(option_height,option_height)
        call row%addWidget(panel%team_mode)
        panel%team_settings=QPushButton('')
        call panel%team_settings%setObjectName('studioAssistantTeamSettings')
        call panel%team_settings%setAccessibleName('Team settings')
        call set_status_hint(panel%team_settings,studio_tooltip('Team settings','Choose an agent, model and effort for each team role.'))
        call panel%team_settings%setFixedSize(option_height,option_height)
        call set_assistant_button_icon(panel%team_settings,icon_settings,16)
        call panel%team_settings%hide()
        call row%addWidget(panel%team_settings)
        call layout%addLayout(row)
    end subroutine build_studio_access_row

    subroutine sync_assistant_panel(panel,active,show_effort)
        class(assistant_panel_t), intent(inout) :: panel
        logical, intent(in) :: active,show_effort
        character(:),allocatable :: model

        call panel%send_or_stop%setCurrentIndex(merge(1,0,active))
        if(active)then
            call panel%prompt%setPlaceholderText('Draft a follow-up…')
            model=panel%model%currentText()//' · '//panel%agent_model%currentText()
            call panel%active_model%setText(model)
            call set_status_hint(panel%active_model,model)
        else
            call panel%prompt%setPlaceholderText('Message · @ objects · / commands')
        end if
        call panel%effort_row%setVisible(show_effort)
        call fit_panel_controls(panel)
    end subroutine sync_assistant_panel

    subroutine on_body_resize(event,data)
        type(QResizeEvent),intent(in) :: event
        class(*),intent(inout),optional :: data
        type(QSize) :: current

        select type(panel=>data)
        type is(assistant_panel_t)
            current=event%size()
            if(panel%body_height==current%height)return
            panel%body_height=current%height
            call fit_panel_controls(panel)
        end select
    end subroutine on_body_resize

    subroutine fit_panel_controls(panel)
        class(assistant_panel_t),intent(inout) :: panel
        logical :: compact
        integer :: rows

        ! During a request the settings are locked. Give their space to approvals and the draft on short docks.
        compact=panel%body_height<compact_body_height
        rows=min(panel%attachment_list%count(),merge(1,2,compact))
        if(rows>0)call panel%attachment_list%setFixedHeight(rows*(panel%attachment_list%lineHeight()+6)+4)
        compact=compact.and.panel%send_or_stop%currentIndex()==1
        call panel%options%setVisible(.not.compact)
        call panel%active_model%setVisible(compact)
    end subroutine fit_panel_controls

    subroutine build_transcript_area(layout,panel)
        type(QVBoxLayout), intent(inout) :: layout
        type(assistant_panel_t), intent(inout) :: panel

        panel%transcript=QScrollArea()
        call panel%transcript%setObjectName('studioAssistantTranscript')
        call panel%transcript%setAccessibleName('Assistant chat')
        call panel%transcript%setWidgetResizable(.true.)
        call panel%transcript%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Ignored)
        call panel%transcript%setMinimumHeight(32)
        panel%transcript_scrollbar=panel%transcript%verticalScrollBar()
        call layout%addWidget(panel%transcript,1)
    end subroutine build_transcript_area

    subroutine build_message_composer(layout,content,panel)
        type(QVBoxLayout), intent(inout) :: layout
        type(QWidget), intent(in) :: content
        type(assistant_panel_t), target, intent(inout) :: panel
        type(QWidget) :: composer
        type(QVBoxLayout) :: input
        type(QHBoxLayout) :: footer
        type(QtfEventFilter) :: resize_events

        call build_permission_box(layout,content,panel)
        panel%suggestions=QListWidget(content)
        call layout%addWidget(panel%suggestions)
        call panel%suggestions%hide()
        composer=QWidget(content)
        call composer%setObjectName('studioAssistantComposer')
        input=QVBoxLayout(composer)
        call input%setContentsMargins(5,4,5,4)
        call input%setSpacing(3)
        call build_attachment_list(input,panel)
        call build_attachment_chip(input,panel%context_bar,panel%attached_context,panel%clear_context, &
            'studioAssistantContextBar','studioAssistantAttachedContext','studioAssistantClearContext','Remove selection attachment')

        panel%prompt=QtfPlainTextEdit()
        call panel%prompt%setObjectName('studioAssistantPrompt')
        call panel%prompt%setAccessibleName('Message the Assistant')
        call panel%prompt%setPlaceholderText('Message · @ objects · / commands')
        call set_status_hint(panel%prompt,'Enter to send · Shift+Enter for a new line')
        call panel%prompt%setLineWrapMode(QPlainTextEdit_WidgetWidth)
        call panel%prompt%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Preferred)
        call panel%prompt%setMaximumHeight(composer_min_height)
        call panel%prompt%textChanged%connect(resize_composer,panel)
        resize_events=QtfEventFilter(panel%prompt)
        call resize_events%resizeEvent%connect(on_composer_resize,panel)
        call input%addWidget(panel%prompt)

        footer=QHBoxLayout()
        call footer%setSpacing(3)
        call add_attachment_action(footer,composer,panel%attach,'studioAssistantAttach','Attach files…', &
            'Choose one or more files to attach.',icon_attachment)
        call add_attachment_action(footer,composer,panel%attach_selection,'studioAssistantAttachSelection','Attach selection', &
            'Include the current geometry or feature selection.',icon_box_selection)
        call add_attachment_action(footer,composer,panel%attach_view,'studioAssistantAttachView','Attach screenshot', &
            'Capture the current 3D view for this message.',icon_screenshot)

        panel%jump_to_latest=QPushButton('',composer)
        call panel%jump_to_latest%setObjectName('studioAssistantJumpToLatest')
        call panel%jump_to_latest%setAccessibleName('Jump to the newest message')
        call set_status_hint(panel%jump_to_latest,'Jump to the newest message')
        call panel%jump_to_latest%setFixedSize(send_button_height,send_button_height)
        call set_assistant_button_icon(panel%jump_to_latest,icon_chevron,16)
        call footer%addStretch()
        call build_continue_scene(footer,panel)
        call footer%addWidget(panel%jump_to_latest)
        call panel%jump_to_latest%hide()
        call build_send_controls(footer,panel)
        call input%addLayout(footer)
        call layout%addWidget(composer)
    end subroutine build_message_composer

    subroutine add_attachment_action(footer,composer,action,name,title,help,icon_kind)
        type(QHBoxLayout), intent(inout) :: footer
        type(QWidget), intent(in) :: composer
        type(QAction), intent(out) :: action
        character(*), intent(in) :: name,title,help
        integer, intent(in) :: icon_kind
        type(QToolButton) :: button
        type(QIcon) :: icon

        button=QToolButton(composer)
        call button%setObjectName(name//'Button')
        action=QAction(title,button)
        call action%setObjectName(name)
        call set_status_hint(action,studio_tooltip(title,help))
        icon=line_icon(icon_kind)
        call action%setIcon(icon)
        call icon%delete()
        call button%setDefaultAction(action)
        call button%setAccessibleName(title)
        call button%setAccessibleDescription(help)
        call set_status_hint(button,studio_tooltip(title,help))
        call button%setToolButtonStyle(Qt_ToolButtonIconOnly)
        call button%setFocusPolicy(Qt_StrongFocus)
        call button%setProperty('assistantAttachmentAction',.true.)
        call button%setIconSize(18,18)
        call button%setSizePolicy(QSizePolicy_Fixed,QSizePolicy_Fixed)
        call button%setFixedSize(send_button_height,send_button_height)
        call footer%addWidget(button)
    end subroutine add_attachment_action

    subroutine build_send_controls(footer,panel)
        type(QHBoxLayout), intent(inout) :: footer
        type(assistant_panel_t), intent(inout) :: panel
        integer,parameter :: send_width=72

        panel%ask=QPushButton('Send')
        call panel%ask%setObjectName('studioAssistantAsk')
        call panel%ask%setAccessibleName('Send message')
        call set_status_hint(panel%ask,'Send message · Enter')
        call panel%ask%setFixedSize(send_width,send_button_height)
        call panel%ask%setProperty('assistantAction',.true.)
        call set_assistant_button_icon(panel%ask,icon_send,15)
        panel%stop=QPushButton('Stop')
        call panel%stop%setObjectName('studioAssistantStop')
        call panel%stop%setAccessibleName('Stop the current assistant request')
        call set_status_hint(panel%stop,'Stop the current request')
        call panel%stop%setFixedSize(send_width,send_button_height)
        call panel%stop%setProperty('assistantAction',.true.)
        call set_assistant_button_icon(panel%stop,icon_stop,15)
        panel%send_or_stop=QStackedWidget()
        call panel%send_or_stop%setFixedSize(send_width,send_button_height)
        call panel%send_or_stop%addWidget(panel%ask)
        call panel%send_or_stop%addWidget(panel%stop)
        call panel%send_or_stop%setCurrentIndex(0)
        call footer%addWidget(panel%send_or_stop)
    end subroutine build_send_controls

    subroutine build_continue_scene(layout,panel)
        type(QHBoxLayout), intent(inout) :: layout
        type(assistant_panel_t), intent(inout) :: panel

        panel%continue_scene=QPushButton('Continue')
        call panel%continue_scene%setObjectName('studioAssistantContinueScene')
        call set_status_hint(panel%continue_scene,'Draft a follow-up using the current scene.')
        call panel%continue_scene%setAccessibleName('Continue from current scene')
        call panel%continue_scene%setFixedSize(80,send_button_height)
        call panel%continue_scene%setProperty('assistantAction',.true.)
        call set_assistant_button_icon(panel%continue_scene,icon_scene,15)
        call layout%addWidget(panel%continue_scene)
        call panel%continue_scene%hide()
    end subroutine build_continue_scene

    subroutine sync_docking(panel)
        class(assistant_panel_t),intent(inout) :: panel
        character(:),allocatable :: hint

        if(panel%dock%isFloating())then
            hint='Dock Assistant'
            call set_assistant_button_icon(panel%float_button,icon_dock,16)
        else
            hint='Detach Assistant'
            call set_assistant_button_icon(panel%float_button,icon_float,16)
        end if
        call panel%float_button%setAccessibleName(hint)
        call set_status_hint(panel%float_button,hint)
    end subroutine sync_docking

    subroutine build_permission_box(layout,content,panel)
        type(QVBoxLayout), intent(inout) :: layout
        type(QWidget), intent(in) :: content
        type(assistant_panel_t), intent(inout),target :: panel
        type(QVBoxLayout) :: body
        type(QHBoxLayout) :: heading,buttons

        panel%permission_box=QWidget(content)
        call panel%permission_box%setObjectName('studioAssistantPermission')
        call panel%permission_box%setAccessibleName('Pending tool approval')
        call panel%permission_box%setStyleSheet( &
            'QWidget#studioAssistantPermission { background:#272b2c; border:1px solid #675740; border-left:2px solid #e8ba72; }'// &
            'QLabel#studioAssistantPermissionTitle { color:#f1c997; font-size:13px; font-weight:600; }'// &
            'QPlainTextEdit { background:transparent; color:#e7edf3; font-size:13px; min-height:46px; padding:0; border:0; }'// &
            'QPushButton { font-size:13px; padding:1px 5px; }'// &
            'QPushButton#studioAssistantDetails { background:transparent; color:#c1d9e8; border:0; padding:0 3px; }'// &
            'QPushButton#studioAssistantDetails:hover,QPushButton#studioAssistantDetails:focus { background:#344755; }'// &
            'QPushButton#studioAssistantPermissionAllow { background:#18545c; border:1px solid #5ecac5; color:white; }'// &
            'QPushButton#studioAssistantPermissionAllow:hover { background:#24686d; }')
        body=QVBoxLayout(panel%permission_box)
        call body%setContentsMargins(6,4,6,4)
        call body%setSpacing(3)
        heading=QHBoxLayout()
        panel%permission_title=QLabel('Tool approval')
        call panel%permission_title%setObjectName('studioAssistantPermissionTitle')
        call heading%addWidget(panel%permission_title,1)
        panel%permission_details=QPushButton('Details')
        call panel%permission_details%setObjectName('studioAssistantDetails')
        call panel%permission_details%setCheckable(.true.)
        call panel%permission_details%clicked%connect(toggle_request_details,panel)
        call heading%addWidget(panel%permission_details)
        call body%addLayout(heading)
        panel%permission_summary=QtfPlainTextEdit()
        call panel%permission_summary%setObjectName('studioAssistantPermissionSummary')
        call panel%permission_summary%setAccessibleName('Requested change')
        call panel%permission_summary%setReadOnly(.true.)
        call panel%permission_summary%setLineWrapMode(QPlainTextEdit_WidgetWidth)
        call panel%permission_summary%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Preferred)
        call panel%permission_summary%setMaximumHeight(86)
        call body%addWidget(panel%permission_summary)
        buttons=QHBoxLayout()
        call buttons%setSpacing(5)
        panel%locate_request=QPushButton('Locate')
        call panel%locate_request%setObjectName('studioAssistantLocate')
        call set_status_hint(panel%locate_request,'Fit the affected objects without changing the selection.')
        call set_assistant_button_icon(panel%locate_request,icon_fit_selection,15)
        call buttons%addWidget(panel%locate_request)
        call buttons%addStretch()
        panel%deny_request=QPushButton('Deny')
        call panel%deny_request%setObjectName('studioAssistantPermissionDeny')
        call set_assistant_button_icon(panel%deny_request,icon_close,15)
        call set_status_hint(panel%deny_request,'Decline this request.')
        call buttons%addWidget(panel%deny_request)
        panel%allow_once=QPushButton('Allow once')
        call panel%allow_once%setObjectName('studioAssistantPermissionAllow')
        call set_assistant_button_icon(panel%allow_once,icon_check,15)
        call set_status_hint(panel%allow_once,'Approve only this request.')
        call buttons%addWidget(panel%allow_once)
        call body%addLayout(buttons)
        call layout%addWidget(panel%permission_box)
        call panel%permission_box%hide()
    end subroutine build_permission_box

    subroutine show_request(panel,title,summary,details,locate)
        class(assistant_panel_t),intent(inout) :: panel
        character(*),intent(in) :: title,summary,details
        logical,intent(in) :: locate

        panel%approval_text=summary
        panel%approval_details=details
        call panel%permission_title%setText(title)
        call panel%permission_details%setVisible(len(details)>0)
        call panel%permission_details%setChecked(.false.)
        call set_details_disclosure(panel%permission_details,.false.,'request')
        call set_approval_text(panel,summary)
        call panel%locate_request%setVisible(locate)
        call panel%permission_box%show()
    end subroutine show_request

    subroutine set_approval_text(panel,text)
        class(assistant_panel_t),intent(in) :: panel
        character(*),intent(in) :: text
        type(QFontMetrics) :: metrics
        integer :: lines

        call panel%permission_summary%setPlainText(text)
        metrics=QFontMetrics(panel%permission_summary%font())
        lines=min(5,max(2,panel%permission_summary%blockCount()+1))
        call panel%permission_summary%setMaximumHeight(min(86,max(46,lines*metrics%lineSpacing()+12)))
        call panel%permission_summary%setCursorPosition(0)
        call metrics%delete()
    end subroutine set_approval_text

    subroutine set_details_disclosure(button,expanded,subject)
        type(QPushButton),intent(inout) :: button
        logical,intent(in) :: expanded
        character(*),intent(in) :: subject
        character(:),allocatable :: hint

        hint=merge('Hide ','Show ',expanded)//subject//' details'
        call button%setText('Details')
        call button%setAccessibleName(hint)
        call set_status_hint(button,hint)
        call set_assistant_button_icon(button,merge(icon_chevron,icon_chevron_right,expanded),13)
    end subroutine set_details_disclosure

    subroutine toggle_request_details(data)
        class(*),intent(inout),optional :: data
        select type(panel=>data)
        type is(assistant_panel_t)
            if(panel%permission_details%isChecked())then
                call panel%permission_summary%setMaximumHeight(86)
                call panel%permission_summary%setPlainText(panel%approval_details)
                call panel%permission_summary%setCursorPosition(0)
            else
                call set_approval_text(panel,panel%approval_text)
            end if
            call set_details_disclosure(panel%permission_details,panel%permission_details%isChecked(),'request')
        end select
    end subroutine toggle_request_details

    subroutine build_attachment_list(layout,panel)
        type(QVBoxLayout),intent(inout) :: layout
        type(assistant_panel_t),intent(inout) :: panel
        type(QHBoxLayout) :: row

        panel%attachment_bar=QWidget()
        call panel%attachment_bar%setObjectName('studioAssistantAttachmentBar')
        call panel%attachment_bar%setProperty('assistantAttachment',.true.)
        row=QHBoxLayout(panel%attachment_bar)
        call row%setContentsMargins(3,2,3,2)
        call row%setSpacing(5)

        panel%attachment_thumbnail=QLabel('')
        call row%addWidget(panel%attachment_thumbnail)
        call panel%attachment_thumbnail%hide()
        panel%attachment_list=QListWidget(panel%attachment_bar)
        call panel%attachment_list%setObjectName('studioAssistantAttachments')
        call panel%attachment_list%setAccessibleName('Files attached to this message')
        call set_status_hint(panel%attachment_list,'Select an attachment to remove it.')
        call panel%attachment_list%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
        ! Avoid a full list's default height while Qt lays out the first attachment.
        call panel%attachment_list%setFixedHeight(24)
        call panel%attachment_list%setHorizontalScrollBarPolicy(Qt_ScrollBarAlwaysOff)
        call row%addWidget(panel%attachment_list,1)

        panel%detach=QPushButton('')
        call panel%detach%setObjectName('studioAssistantDetach')
        call panel%detach%setAccessibleName('Remove selected attachment')
        call set_status_hint(panel%detach,'Remove the selected attachment.')
        call panel%detach%setFixedSize(24,22)
        call set_assistant_button_icon(panel%detach,icon_close,14)
        call row%addWidget(panel%detach)
        call layout%addWidget(panel%attachment_bar)
        call panel%attachment_bar%hide()
    end subroutine build_attachment_list

    subroutine build_attachment_chip(layout,bar,label,remove,bar_name,label_name,button_name,button_tip)
        type(QVBoxLayout), intent(inout) :: layout
        type(QWidget), intent(out) :: bar
        type(QLabel), intent(out) :: label
        type(QPushButton), intent(out) :: remove
        character(*), intent(in) :: bar_name,label_name,button_name,button_tip
        type(QHBoxLayout) :: row

        bar=QWidget()
        call bar%setObjectName(bar_name)
        call bar%setProperty('assistantAttachment',.true.)
        row=QHBoxLayout(bar)
        call row%setContentsMargins(7,2,3,2)
        call row%setSpacing(5)
        label=QLabel('')
        call label%setObjectName(label_name)
        call label%setTextFormat(Qt_PlainText)
        call label%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Preferred)
        call row%addWidget(label,1)
        remove=QPushButton('')
        call remove%setObjectName(button_name)
        call remove%setAccessibleName(button_tip)
        call set_status_hint(remove,button_tip)
        call remove%setFixedSize(24,22)
        call set_assistant_button_icon(remove,icon_close,14)
        call row%addWidget(remove)
        call layout%addWidget(bar)
        call bar%hide()
    end subroutine build_attachment_chip

    subroutine resize_composer(data)
        class(*), intent(inout), optional :: data
        type(QFontMetrics) :: metrics
        type(QRectF) :: bounds
        integer :: block,line_height,height

        select type(panel=>data)
        type is(assistant_panel_t)
            metrics=QFontMetrics(panel%prompt%font())
            line_height=metrics%lineSpacing()
            call metrics%delete()
            height=18
            do block=0,min(4,panel%prompt%blockCount()-1)
                bounds=panel%prompt%blockBoundingGeometry(block)
                height=height+max(line_height,ceiling(bounds%height))
                if(height>=composer_max_height)exit
            end do
            height=max(composer_min_height,min(height,composer_max_height))
            call panel%prompt%setMaximumHeight(height)
        end select
    end subroutine resize_composer

    subroutine on_composer_resize(event,data)
        type(QResizeEvent), intent(in) :: event
        class(*), intent(inout), optional :: data
        type(QSize) :: previous,current

        previous=event%oldSize()
        current=event%size()
        if(previous%width/=current%width)call resize_composer(data)
    end subroutine on_composer_resize

    function assistant_menu_button(parent,name,tooltip,icon_kind) result(button)
        type(QWidget), intent(in) :: parent
        character(*), intent(in) :: name,tooltip
        integer, intent(in) :: icon_kind
        type(QToolButton) :: button

        button=QToolButton(parent)
        call button%setObjectName(name)
        call button%setAccessibleName(tooltip)
        call set_status_hint(button,tooltip)
        call style_panel_action(button)
        call button%setPopupMode(QToolButton_InstantPopup)
        call button%setProperty('assistantMenu',.true.)
        call set_assistant_button_icon(button,icon_kind,16)
    end function assistant_menu_button

    function assistant_action(menu,name,title,icon_kind) result(action)
        type(QMenu), intent(inout) :: menu
        character(*), intent(in) :: name,title
        integer, intent(in) :: icon_kind
        type(QAction) :: action
        type(QIcon) :: icon

        action=QAction(title,menu)
        call action%setObjectName(name)
        call set_status_hint(action,title)
        icon=line_icon(icon_kind)
        call action%setIcon(icon)
        call icon%delete()
        call menu%addAction(action)
    end function assistant_action

    integer function confirm_chat_replacement(parent,dirty,unsent) result(choice)
        class(QWidget), intent(in) :: parent
        logical, intent(in) :: dirty,unsent
        type(QMessageBox) :: dialog
        type(QAbstractButton) :: button
        integer :: buttons

        dialog=QMessageBox(parent)
        call dialog%setObjectName('studioAssistantUnsavedDialog')
        call dialog%setWindowTitle('Unsaved changes')
        call dialog%setIcon(QMessageBox_Icon_Question)
        buttons=ior(QMessageBox_Discard,QMessageBox_Cancel)
        if (dirty) then
            buttons=ior(buttons,QMessageBox_Save)
            call dialog%setText('Save this chat?')
            call dialog%setInformativeText('Reopen it later from '//saved_chats_label//'.')
            if (unsent) call dialog%setInformativeText('Continuing clears the unsent message.')
        else
            call dialog%setText('Discard the unsent message?')
        end if
        call dialog%setStandardButtons(buttons)
        call dialog%setDefaultButton(QMessageBox_Cancel)
        button=dialog%button(QMessageBox_Discard)
        call button%setText('&Discard')
        call button%setObjectName('studioAssistantDiscard')
        button=dialog%button(QMessageBox_Cancel)
        call button%setObjectName('studioAssistantCancelReplace')
        if (dirty) then
            button=dialog%button(QMessageBox_Save)
            call button%setText('&Save')
            call set_assistant_button_icon(button,3,16)
            call button%setObjectName('studioAssistantSaveBeforeReplace')
        end if
        choice=dialog%exec()
        call dialog%delete()
    end function confirm_chat_replacement

    function choose_saved_chat(parent,items,file_name,active_id,deleted_active,deleted) result(id)
        class(QWidget), intent(in) :: parent
        character(len=:), allocatable :: id,caption,row_text
        type(chat_summary_t), intent(in) :: items(:)
        character(*), intent(in) :: file_name,active_id
        logical, intent(out) :: deleted_active,deleted
        type(history_picker), target :: picker
        type(QVBoxLayout) :: layout
        type(QDialogButtonBox) :: buttons
        type(QHBoxLayout) :: heading
        type(QLabel) :: title,history_icon
        type(QDateTime) :: updated
        integer :: i,row

        picker%items=items
        picker%active_id=active_id
        picker%file_name=file_name
        picker%dialog=QDialog(parent)
        call picker%dialog%setObjectName('studioAssistantHistoryDialog')
        call picker%dialog%setWindowTitle(saved_chats_label)
        call picker%dialog%setMinimumSize(390,270)
        call picker%dialog%resize(490,360)
        call picker%dialog%setStyleSheet( &
            'QListWidget#studioAssistantHistoryList {'// &
            'background:#151f29; color:#edf3f7; border:1px solid '//studio_frame_edge//'; padding:5px; }'// &
            'QListWidget#studioAssistantHistoryList:focus { border-color:'//studio_active_edge//'; }'// &
            'QListWidget#studioAssistantHistoryList::item { padding:7px 9px; }'// &
            'QListWidget#studioAssistantHistoryList::item:hover:!selected { background:#283b49; }'// &
            'QListWidget#studioAssistantHistoryList::item:selected { background:'//studio_selected_fill//'; color:#f1f6ff; }')
        layout=QVBoxLayout(picker%dialog)
        call layout%setContentsMargins(18,16,18,16)
        call layout%setSpacing(10)

        heading=QHBoxLayout()
        call heading%setSpacing(8)
        history_icon=QLabel('',picker%dialog)
        call set_assistant_label_icon(history_icon,icon_history,21)
        title=QLabel(saved_chats_label,picker%dialog)
        call title%setObjectName('studioAssistantHistoryTitle')
        call title%setProperty('dialogRole','title')
        call heading%addWidget(history_icon)
        call heading%addWidget(title,1)
        call layout%addLayout(heading)

        picker%list=QListWidget(picker%dialog)
        call picker%list%setObjectName('studioAssistantHistoryList')
        call picker%list%setAccessibleName(saved_chats_label)
        call picker%list%setWordWrap(.true.)
        call picker%list%setSpacing(3)
        do i=1,size(items)
            caption=items(i)%updated
            updated=QDateTime_fromString(caption,'yyyy-MM-dd HH:mm:ss')
            if (updated%isValid()) caption=updated%toString('d MMM yyyy · HH:mm')
            row_text=items(i)%title//new_line('a')//caption
            call picker%list%addItem(row_text)
        end do
        call layout%addWidget(picker%list,1)
        picker%empty_state=QLabel('No saved chats.',picker%dialog)
        call picker%empty_state%setObjectName('studioAssistantHistoryEmpty')
        call picker%empty_state%setAlignment(Qt_AlignHCenter)
        call layout%addWidget(picker%empty_state,1)
        call picker%empty_state%hide()

        buttons=QDialogButtonBox(QDialogButtonBox_Close,picker%dialog)
        picker%delete_button=buttons%addButton('Delete chat…',QDialogButtonBox_DestructiveRole)
        call picker%delete_button%setObjectName('studioAssistantHistoryDelete')
        call set_assistant_button_icon(picker%delete_button,icon_delete,16)
        call picker%delete_button%clicked%connect(delete_current_chat,picker)
        picker%open_button=buttons%addButton('Open chat',QDialogButtonBox_AcceptRole)
        call picker%open_button%setObjectName('studioAssistantHistoryOpen')
        call studio_style_primary(picker%open_button)
        call picker%open_button%setDefault(.true.)
        call set_assistant_button_icon(picker%open_button,2,16)
        call layout%addWidget(buttons)
        call buttons%accepted%connect(open_current_chat,picker)
        call buttons%rejected%connect(cancel_chat_picker,picker)
        call picker%list%itemDoubleClicked%connect(open_chat_row,picker)
        call picker%list%currentRowChanged%connect(update_history_actions,picker)
        call picker%list%setCurrentRow(0)
        call picker%list%setFocus()

        id=''
        if (picker%dialog%exec()==QDialog_Accepted) then
            row=picker%list%currentRow()
            if (row>=0.and.row<size(picker%items)) id=picker%items(row+1)%id
        end if
        deleted_active=picker%deleted_active
        deleted=picker%deleted
        call picker%dialog%delete()
    end function choose_saved_chat

    subroutine update_history_actions(row,data)
        integer, intent(in) :: row
        class(*), intent(inout), optional :: data
        logical :: selected

        select type(picker=>data)
        type is(history_picker)
            selected=row>=0.and.row<size(picker%items)
            call picker%open_button%setEnabled(selected)
            call picker%delete_button%setEnabled(selected)
        end select
    end subroutine update_history_actions

    subroutine delete_current_chat(data)
        class(*), intent(inout), optional :: data
        character(:), allocatable :: id,error
        type(QMessageBox) :: confirmation
        type(QAbstractButton) :: button
        integer :: row,result
        logical :: active

        select type(picker=>data)
        type is(history_picker)
            row=picker%list%currentRow()
            if (row<0.or.row>=size(picker%items)) return
            id=picker%items(row+1)%id
            active=id==picker%active_id
            confirmation=QMessageBox(picker%dialog)
            call confirmation%setObjectName('studioAssistantDeleteChatDialog')
            call confirmation%setWindowTitle('Delete saved chat')
            call confirmation%setText('Delete the selected chat from this project’s saved chats?')
            if (active) call confirmation%setInformativeText('The open chat stays in the Assistant as an unsaved chat.')
            call confirmation%setIcon(QMessageBox_Icon_Question)
            call confirmation%setStandardButtons(ior(QMessageBox_Yes,QMessageBox_Cancel))
            call confirmation%setDefaultButton(QMessageBox_Cancel)
            button=confirmation%button(QMessageBox_Yes)
            call button%setText('Delete chat')
            call set_assistant_button_icon(button,icon_delete,16)
            call button%setObjectName('studioAssistantConfirmDeleteChat')
            result=confirmation%exec()
            call confirmation%delete()
            if (result/=QMessageBox_Yes) return

            call delete_chat(id,error,picker%file_name)
            if (len(error)>0) then
                result=QMessageBox_warning('Could not delete chat',error,parent=picker%dialog)
                return
            end if
            picker%deleted=.true.
            picker%deleted_active=picker%deleted_active.or.active
            picker%items=[picker%items(:row),picker%items(row+2:)]
            call picker%list%takeItem(row)
            if (size(picker%items)==0) then
                call picker%list%hide()
                call picker%empty_state%show()
                call update_history_actions(-1,picker)
            else
                call picker%list%setCurrentRow(min(row,size(picker%items)-1))
                call update_history_actions(picker%list%currentRow(),picker)
                call picker%list%setFocus()
            end if
        end select
    end subroutine delete_current_chat

    subroutine open_chat_row(row,data)
        integer, intent(in) :: row
        class(*), intent(inout), optional :: data
        select type(picker=>data)
        type is(history_picker)
            if (row>=0.and.row<picker%list%count()) then
                call picker%list%setCurrentRow(row)
                call picker%dialog%accept()
            end if
        end select
    end subroutine open_chat_row

    subroutine open_current_chat(data)
        class(*), intent(inout), optional :: data
        select type(picker=>data)
        type is(history_picker)
            call open_chat_row(picker%list%currentRow(),picker)
        end select
    end subroutine open_current_chat

    subroutine cancel_chat_picker(data)
        class(*), intent(inout), optional :: data
        select type(picker=>data)
        type is(history_picker)
            call picker%dialog%reject()
        end select
    end subroutine cancel_chat_picker

    subroutine set_assistant_button_icon(button,kind,extent)
        class(QAbstractButton), intent(inout) :: button
        integer, intent(in) :: kind,extent
        type(QIcon) :: icon

        icon=line_icon(kind)
        call button%setIcon(icon)
        call button%setIconSize(extent,extent)
        call icon%delete()
    end subroutine set_assistant_button_icon

    subroutine set_assistant_label_icon(label,kind,extent)
        type(QLabel), intent(inout) :: label
        integer, intent(in) :: kind,extent
        type(QIcon) :: icon

        icon=line_icon(kind,label)
        call label%setScaledContents(.true.)
        call label%setFixedSize(extent,extent)
        call icon%delete()
    end subroutine set_assistant_label_icon
end module studio_assistant_panel

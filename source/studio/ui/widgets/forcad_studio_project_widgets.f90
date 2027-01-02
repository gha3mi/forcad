module forcad_studio_project_widgets
    use forcad_studio_status_hints, only: set_status_hint,register_status_menu
    use qt, only: QAbstractButton, QToolButton, QGridLayout, Qt_ToolButtonTextUnderIcon, Qt_StrongFocus, &
        QWidget, QLabel, QVBoxLayout, QHBoxLayout, QPushButton, QIcon, Qt_AlignHCenter
    use forcad_studio_state, only: studio_t
    use forcad_studio_icons, only: line_icon, add_studio_brand
    use forcad_studio_storage_paths, only: studio_sample_path
    use forcad_studio_command_registry, only: command_visual
    use forcad_studio_commands, only: new_project_command, open_project_command, resume_project_command, &
        studio_samples
    use forcad_studio_labels, only: integer_text
    use forcad_studio_units, only: unitless, unit_labels
    implicit none(type, external)
    private
    public :: build_project_home, choose_iges_unit, sync_home_density
    integer, parameter :: sample_count = size(studio_samples)
    integer, parameter :: columns = max(1,min(3,sample_count)), rows = max(1,ceiling(real(sample_count)/columns))
    integer, parameter :: tile_width = 264

    abstract interface
        subroutine project_button_connector(button,s,command)
            import :: QAbstractButton, studio_t
            implicit none(type, external)
            class(QAbstractButton), intent(inout) :: button
            type(studio_t), intent(inout), target :: s
            integer, intent(in) :: command
        end subroutine project_button_connector
    end interface

contains

    subroutine build_project_home(s,connect_button)
        type(studio_t),intent(inout),target::s
        procedure(project_button_connector) :: connect_button
        type(QVBoxLayout)::outer,body
        type(QHBoxLayout)::header,brand
        type(QGridLayout)::gallery
        type(QWidget)::content,title
        type(QLabel)::label
        type(QPushButton)::button
        type(QToolButton)::tile
        type(QIcon)::photo
        integer :: i

        s%home_page=QWidget()
        call s%home_page%setObjectName('studioHome')
        outer=QVBoxLayout(s%home_page)
        call outer%setContentsMargins(24,16,24,20)
        call outer%addStretch(1)
        content=QWidget(s%home_page)
        body=QVBoxLayout(content)
        call body%setContentsMargins(0,0,0,0)
        call body%setSpacing(12)
        header=QHBoxLayout()
        call header%setSpacing(8)
        title=QWidget()
        call title%setObjectName('studioHomeBrand')
        brand=QHBoxLayout(title)
        call brand%setContentsMargins(0,0,0,0)
        call brand%setSpacing(8)
        call add_studio_brand(brand,208,'studioHomeTitle')
        call header%addWidget(title)
        call header%addStretch()
        button=home_action(header,s,connect_button,'New project',new_project_command,81,'Start with an empty viewport')
        call button%setProperty('primary',.true.)
        button=home_action(header,s,connect_button,'Open project…',open_project_command,82,'Open a ForCAD Studio project file')
        s%widgets%resume_button=home_action(header,s,connect_button,'Resume project',resume_project_command,86, &
            'Return to the current workspace')
        call body%addLayout(header)
        call body%addSpacing(12)
        label=QLabel('Samples')
        call label%setObjectName('studioHomeSection')
        call body%addWidget(label)
        gallery=QGridLayout()
        call gallery%setContentsMargins(0,0,0,0)
        call gallery%setSpacing(9)
        do i=1,size(studio_samples)
            associate(sample=>studio_samples(i))
                tile=QToolButton()
                call tile%setObjectName('studioSample_'//trim(sample%key))
                call tile%setProperty('sampleTile',.true.)
                call tile%setText(trim(sample%title))
                call tile%setAccessibleName(trim(sample%title))
                call tile%setAccessibleDescription(trim(sample%description))
                call set_status_hint(tile,trim(sample%description))
                call tile%setToolButtonStyle(Qt_ToolButtonTextUnderIcon)
                photo=QIcon(studio_sample_path('previews/'//trim(sample%key)//'.png'))
                call tile%setIcon(photo)
                call photo%delete()
                call tile%setIconSize(tile_width,5*tile_width/8)
                call tile%setFocusPolicy(Qt_StrongFocus)
                call connect_button(tile,s,sample%command)
                call gallery%addWidget(tile,(i-1)/columns,mod(i-1,columns))
            end associate
        end do
        call body%addLayout(gallery)
        call outer%addWidget(content,alignment=Qt_AlignHCenter)
        call outer%addStretch(2)
        call s%pages%addWidget(s%home_page)
    end subroutine build_project_home

    subroutine sync_home_density(s)
        type(studio_t),intent(inout) :: s
        type(QToolButton) :: tile
        type(QWidget) :: title
        integer :: i,width

        if(s%home_page%isNull())return
        ! Reserve the header once and a caption, padding and gap on every row.
        width=min(tile_width,(s%window%width()-150)/columns,((s%window%height()-212)/rows-46)*8/5)
        width=max(80,width)
        call s%home_page%findChild('studioHomeBrand',title)
        call title%setVisible(s%window%width()>=880)
        if(s%home_page%intProperty('tileWidth')==width)return
        call s%home_page%setProperty('tileWidth',width)
        do i=1,size(studio_samples)
            call s%home_page%findChild('studioSample_'//trim(studio_samples(i)%key),tile)
            call tile%setIconSize(width,5*width/8)
        end do
    end subroutine sync_home_density

    function home_action(layout,s,connect_button,title,command,glyph,detail) result(button)
        type(QHBoxLayout),intent(inout)::layout
        type(studio_t),intent(inout),target::s
        procedure(project_button_connector) :: connect_button
        character(*),intent(in)::title,detail
        integer,intent(in)::command,glyph
        type(QPushButton)::button
        type(QIcon)::icon

        associate(visual=>command_visual(command,title,glyph))
            button=QPushButton(trim(visual%caption))
            call button%setAccessibleName(trim(visual%caption))
            icon=line_icon(visual%glyph)
        end associate
        call button%setObjectName('studioHomeAction'//integer_text(command))
        call button%setProperty('welcomeAction',.true.)
        call set_status_hint(button,detail)
        call button%setIcon(icon)
        call icon%delete()
        call button%setIconSize(20,20)
        call connect_button(button,s,command)
        call layout%addWidget(button)
    end function home_action

    logical function choose_iges_unit(parent,source) result(accepted)
        use, intrinsic :: iso_c_binding, only: c_associated
        use qt, only: QMenu,QAction,QCursor_pos
        use forcad_studio_icons, only: icon_units
        use forcad_studio_workspace_widgets, only: workspace_action
        class(QWidget),intent(in) :: parent
        integer,intent(inout) :: source
        type(QMenu) :: menu
        type(QAction) :: heading,choice,options(unitless:ubound(unit_labels,1))
        integer :: i

        menu=QMenu('IGES source units',parent)
        call menu%setObjectName('studioIgesUnits')
        call register_status_menu(menu)
        heading=QAction('IGES source units',menu)
        call heading%setEnabled(.false.)
        call menu%addAction(heading)
        call menu%addSeparator()
        options(unitless)=workspace_action(menu,'Keep numeric values',icon_units,'Import the coordinates without scaling.')
        call menu%addAction(options(unitless))
        do i=1,ubound(unit_labels,1)
            options(i)=workspace_action(menu,trim(unit_labels(i)),icon_units, &
                'This IGES file has no length unit. Interpret the coordinates as '//trim(unit_labels(i))//'.')
            call menu%addAction(options(i))
        end do
        choice=menu%exec(QCursor_pos())
        accepted=.false.
        do i=unitless,ubound(options,1)
            if(.not.c_associated(choice%ptr,options(i)%ptr))cycle
            source=i
            accepted=.true.
            exit
        end do
        call menu%delete()
    end function choose_iges_unit
end module forcad_studio_project_widgets

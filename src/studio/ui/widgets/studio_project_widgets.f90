module studio_project_widgets
    use studio_status_hints, only: set_status_hint
    use studio_theme, only: studio_style_primary
    use qt, only: QAbstractButton, QToolButton, QGridLayout, Qt_ToolButtonTextUnderIcon, Qt_StrongFocus, &
        QWidget, QLabel, QVBoxLayout, QHBoxLayout, QFormLayout, QPushButton, QIcon, QDialog, QComboBox, &
        QDialogButtonBox, QDialogButtonBox_Cancel, QDialogButtonBox_AcceptRole, QDialog_Accepted, Qt_AlignHCenter
    use studio_state, only: studio_t
    use studio_icons, only: line_icon
    use studio_storage_paths, only: studio_sample_path
    use studio_command_presentation, only: command_visual
    use studio_commands, only: new_project_command, open_project_command, resume_project_command, &
        studio_samples
    use studio_presentation_text, only: integer_text, studio_product_name
    use studio_units, only: unitless, unit_labels
    implicit none(type, external)
    private
    public :: build_project_home, edit_project_units, sync_home_density
    integer,parameter :: columns=5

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
        type(QHBoxLayout)::header
        type(QGridLayout)::gallery
        type(QWidget)::content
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
        label=QLabel(studio_product_name)
        call label%setObjectName('studioHomeTitle')
        call header%addWidget(label)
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
                call tile%setIconSize(176,110)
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
        type(QLabel) :: title
        integer :: i,width

        if(s%home_page%isNull())return
        width=min(176,(s%window%width()-180)/columns,(s%window%height()-300)*4/5)
        width=max(80,width)
        if(s%home_page%intProperty('tileWidth')==width)return
        call s%home_page%setProperty('tileWidth',width)
        call s%home_page%findChild('studioHomeTitle',title)
        call title%setVisible(s%window%width()>=880)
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

    logical function edit_project_units(parent,model_unit,display_unit) result(accepted)
        class(QWidget), intent(in) :: parent
        integer, intent(inout) :: model_unit,display_unit
        type(QDialog),target::dialog
        type(QVBoxLayout)::layout
        type(QFormLayout)::form
        type(QLabel)::header,note
        type(QComboBox)::model
        type(QComboBox),target::display
        type(QDialogButtonBox)::buttons
        type(QPushButton)::apply
        integer::i

        dialog=QDialog(parent)
        call dialog%setObjectName('studioUnitsDialog')
        call dialog%setWindowTitle('Project units')
        call dialog%setMinimumWidth(436)
        layout=QVBoxLayout(dialog)
        call layout%setContentsMargins(18,16,18,16)
        call layout%setSpacing(10)
        header=QLabel('Project units')
        call header%setObjectName('studioDialogTitle')
        call layout%addWidget(header)
        note=QLabel('Set the unit of the stored coordinates and choose a unit for measurements and numeric inputs.')
        call note%setProperty('dialogRole','detail')
        call note%setWordWrap(.true.)
        call layout%addWidget(note)
        form=QFormLayout()
        call form%setSpacing(10)
        model=QComboBox(dialog)
        display=QComboBox(dialog)
        call model%setObjectName('studioModelUnits')
        call display%setObjectName('studioDisplayUnits')
        call display%addItem('Same as model')
        do i=lbound(unit_labels,1),ubound(unit_labels,1)
            call model%addItem(trim(unit_labels(i)))
            if(i/=unitless)call display%addItem(trim(unit_labels(i)))
        end do
        call model%setCurrentIndex(model_unit)
        call display%setCurrentIndex(display_unit)
        call model_unit_changed(model_unit,display)
        call model%currentIndexChanged%connect(model_unit_changed,display)
        call model%setAccessibleName('Model unit')
        call display%setAccessibleName('Display unit')
        call set_status_hint(model,'The length unit attached to the geometry coordinates.')
        call set_status_hint(display,'The length unit shown in measurements and numeric inputs.')
        call form%addRow('Model unit',model)
        call form%addRow('Display unit',display)
        call layout%addLayout(form)
        buttons=QDialogButtonBox(QDialogButtonBox_Cancel,dialog)
        apply=buttons%addButton('Apply units',QDialogButtonBox_AcceptRole)
        call apply%setObjectName('studioUnitsApply')
        call studio_style_primary(apply)
        call apply%setDefault(.true.)
        call model%setFocus()
        call buttons%accepted%connect(accept_units,dialog)
        call buttons%rejected%connect(reject_units,dialog)
        call layout%addWidget(buttons)
        accepted=dialog%exec()==QDialog_Accepted
        if(accepted)then
            model_unit=model%currentIndex()
            display_unit=display%currentIndex()
            if(model_unit==unitless)display_unit=unitless
        end if
        call dialog%delete()
    end function edit_project_units

    subroutine model_unit_changed(index,data)
        integer,intent(in)::index
        class(*),intent(inout),optional::data
        select type(display=>data)
        type is(QComboBox)
            call display%setEnabled(index/=unitless)
            if(index==unitless)call display%setCurrentIndex(unitless)
        end select
    end subroutine model_unit_changed

    subroutine accept_units(data)
        class(*),intent(inout),optional::data
        select type(dialog=>data)
        type is(QDialog)
            call dialog%accept()
        end select
    end subroutine accept_units

    subroutine reject_units(data)
        class(*),intent(inout),optional::data
        select type(dialog=>data)
        type is(QDialog)
            call dialog%reject()
        end select
    end subroutine reject_units
end module studio_project_widgets

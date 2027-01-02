module forcad_studio_tool_style
    use qt, only: QHBoxLayout,QLabel,QLineEdit,QPushButton,QScrollBar,QIcon,QDoubleSpinBox,QWidget
    use forcad_studio_icons, only: line_icon,icon_close
    implicit none(type,external)
    private

    public :: tool_row,tool_field,tool_number,transform_pivot_selector,tool_strip_controls,tool_shortcuts
    integer,parameter,public :: exit_construction=1,exit_transform=2,exit_deformation=3,exit_control=4, &
        exit_mesh=5,exit_join=6,exit_quality=7,exit_refinement=8,exit_copy=9,exit_align=10,exit_units=11,exit_fill=12,exit_coordinates=13,exit_material=14,exit_lens=15,exit_options=16,exit_fields=17

    type :: tool_strip_controls
        type(QHBoxLayout) :: layout
        type(QLabel) :: symbol
        type(QScrollBar) :: scroll
        type(QPushButton) :: dismiss(exit_fields)
        integer :: active=0,icon=0
    contains
        procedure :: add_exit
        procedure :: show_tool
        procedure :: editing
        procedure :: dismiss_editor
    end type

contains

    subroutine tool_shortcuts(bar,data,cancel,finish)
        use qt, only: QShortcut,Qt_WidgetWithChildrenShortcut
        use qt_core, only: qt_slot
        type(QWidget),intent(in) :: bar
        class(*),intent(inout),target :: data
        procedure(qt_slot) :: cancel
        procedure(qt_slot),optional :: finish
        type(QShortcut) :: shortcut
        character(6),parameter :: keys(*)=[character(6)::'Return','Enter']
        integer :: i

        shortcut=QShortcut('Esc',bar)
        call shortcut%setContext(Qt_WidgetWithChildrenShortcut)
        call shortcut%activated%connect(cancel,data)
        if(.not.present(finish))return
        do i=1,size(keys)
            shortcut=QShortcut(trim(keys(i)),bar)
            call shortcut%setContext(Qt_WidgetWithChildrenShortcut)
            call shortcut%activated%connect(finish,data)
        end do
    end subroutine

    subroutine tool_row(row)
        type(QHBoxLayout),intent(inout) :: row
        call row%setContentsMargins(4,2,4,2)
        call row%setSpacing(5)
    end subroutine

    subroutine tool_field(field)
        type(QLineEdit),intent(inout) :: field
        call field%setMinimumWidth(54)
        call field%setMaximumWidth(116)
        call field%setFixedHeight(26)
    end subroutine

    function transform_pivot_selector(name) result(combo)
        use qt, only: QComboBox
        character(*),intent(in) :: name
        type(QComboBox) :: combo
        combo=QComboBox()
        call combo%setObjectName(name)
        call combo%setAccessibleName('Transform pivot')
        call combo%addItem('Pivot · Center')
        call combo%addItem('Pivot · Origin')
        call combo%addItem('Pivot · Custom')
    end function

    function tool_number(parent,name,label) result(field)
        use, intrinsic :: iso_c_binding,only: c_ptr
        class(QWidget),intent(in) :: parent
        character(*),intent(in) :: name,label
        type(QDoubleSpinBox) :: field
        interface
            type(c_ptr) function studio_tool_number(widget) bind(C)
                import c_ptr
                implicit none(type,external)
                type(c_ptr),value :: widget
            end function
        end interface
        call field%attach(studio_tool_number(parent%ptr))
        call field%setObjectName(name)
        call field%setAccessibleName(label)
        call field%setDecimals(15)
        call field%setRange(-huge(1.0d0),huge(1.0d0))
        call field%setMinimumWidth(66)
        call field%setMaximumWidth(130)
        call field%setFixedHeight(26)
    end function

    subroutine add_exit(self,button,kind)
        class(tool_strip_controls),intent(inout) :: self
        type(QPushButton),intent(inout) :: button
        integer,intent(in) :: kind
        call button%setIcon(line_icon(icon_close))
        call button%setIconSize(15,15)
        call button%setFixedSize(26,26)
        call button%setProperty('toolExit',.true.)
        call button%hide()
        call self%layout%addWidget(button)
        self%dismiss(kind)=button
    end subroutine

    ! These short-lived rows hold an unfinished edit of one project. Route
    ! navigation away from the editor through its own exit action, just like Esc.
    logical function editing(self)
        class(tool_strip_controls),intent(in) :: self
        editing=any(self%active==[exit_copy,exit_refinement,exit_align,exit_units,exit_fill,exit_coordinates,exit_material,exit_fields])
    end function

    subroutine dismiss_editor(self)
        class(tool_strip_controls),intent(inout) :: self
        if(self%editing())call self%dismiss(self%active)%click()
    end subroutine

    ! The tool body can scroll. Its symbol and exit stay fixed and the rest of the
    ! workspace keeps the same geometry when a different tool takes over.
    subroutine show_tool(self,kind,glyph)
        class(tool_strip_controls),intent(inout) :: self
        integer,intent(in) :: kind,glyph
        type(QIcon) :: icon

        if(self%active==kind.and.self%icon==glyph)return
        if(self%active/=kind)then
            if(self%active>0)call self%dismiss(self%active)%hide()
            if(kind>0)call self%dismiss(kind)%show()
            self%active=kind
        end if
        if(self%icon/=glyph)then
            icon=line_icon(glyph,self%symbol)
            call icon%delete()
            self%icon=glyph
        end if
        call self%scroll%setValue(0)
    end subroutine
end module forcad_studio_tool_style

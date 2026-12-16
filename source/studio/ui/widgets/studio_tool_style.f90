module studio_tool_style
    use qt, only: QHBoxLayout,QLabel,QLineEdit,QPushButton,QScrollBar,QIcon,QDoubleSpinBox,QWidget
    use studio_icons, only: line_icon,icon_close
    implicit none(type,external)
    private

    public :: tool_row,tool_field,tool_number,tool_strip_controls
    integer,parameter,public :: exit_construction=1,exit_transform=2,exit_deformation=3,exit_control=4, &
        exit_mesh=5,exit_join=6,exit_quality=7

    type :: tool_strip_controls
        type(QHBoxLayout) :: layout
        type(QLabel) :: symbol
        type(QScrollBar) :: scroll
        type(QPushButton) :: dismiss(exit_quality)
        integer :: active=0,icon=0
    contains
        procedure :: add_exit
        procedure :: show_tool
    end type

contains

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
        call field%setDecimals(9)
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
end module studio_tool_style

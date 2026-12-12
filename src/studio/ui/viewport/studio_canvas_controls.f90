module studio_canvas_controls
    use qt, only: QWidget,QLabel,QLineEdit,QHBoxLayout,QVBoxLayout,QShortcut,Qt_WidgetWithChildrenShortcut,QRegularExpressionValidator
    use studio_state, only: studio_t,dp,callback_workspace,clear_control_dependency_preview
    use forcad, only: coordinate_frame
    use studio_units, only: model_length,display_length,unit_symbol
    use studio_edit_history, only: document_undo_stamp
    use studio_parameter_editor, only: parameter_number_pattern,parse_parameter_number
    use studio_presentation_text, only: number_text,integer_text
    use studio_signals, only: connect_notification
    use studio_viewport_scene, only: begin_live_control_drag,update_control_dependency_preview
    implicit none(type,external)
    private
    public :: build_control_fields,display_control_fields,hide_control_fields
    abstract interface
        subroutine control_writer(s,point,position,weight)
            import studio_t,dp
            implicit none(type,external)
            type(studio_t),intent(inout),target :: s
            integer,intent(in) :: point
            real(dp),intent(in) :: position(3)
            real(dp),optional,intent(in) :: weight
        end subroutine
    end interface
    procedure(control_writer),pointer :: write_control=>null()
contains
    subroutine build_control_fields(s,layout,parent,writer)
        type(studio_t),intent(inout),target :: s
        type(QVBoxLayout),intent(inout) :: layout
        type(QWidget),intent(in) :: parent
        procedure(control_writer) :: writer
        type(QHBoxLayout) :: row
        type(QShortcut) :: escape
        character(6),parameter :: names(4)=[character(6)::'X','Y','Z','Weight']
        integer :: i
        write_control=>writer
        associate(c=>s%control_fields)
            c%bar=QWidget(parent)
            call c%bar%setObjectName('studioSelectedControlFields')
            row=QHBoxLayout(c%bar)
            call row%setContentsMargins(0,0,0,0)
            call row%setSpacing(3)
            c%label=QLabel('')
            call row%addWidget(c%label)
            c%validator=QRegularExpressionValidator(parameter_number_pattern,c%bar)
            do i=1,4
                call row%addWidget(QLabel(trim(names(i))))
                c%field(i)=QLineEdit(parent=c%bar)
                call c%field(i)%setAccessibleName('Control '//trim(names(i)))
                call c%field(i)%setObjectName('studioControl'//trim(names(i)))
                call c%field(i)%setFixedWidth(69)
                call c%field(i)%setValidator(c%validator)
                call connect_notification(c%field(i)%textChanged,values_changed,s)
                call c%field(i)%returnPressed%connect(commit_fields,s%callback)
                call row%addWidget(c%field(i))
            end do
            escape=QShortcut('Esc',c%bar)
            call escape%setContext(Qt_WidgetWithChildrenShortcut)
            call escape%activated%connect(reset_fields,s)
            call layout%addWidget(c%bar)
            call c%bar%hide()
        end associate
    end subroutine

    subroutine hide_control_fields(s)
        type(studio_t),intent(inout) :: s
        if(s%control_fields%bar%isNull())return
        if(s%control_fields%editing)then
            call clear_control_dependency_preview(s)
            call s%surface%update()
        end if
        s%control_fields%editing=.false.
        s%control_fields%point=0
        call s%control_fields%bar%hide()
    end subroutine

    subroutine display_control_fields(s,point,world,weight,unit)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: point,unit
        real(dp),intent(in) :: world(3),weight
        type(coordinate_frame) :: frame
        integer :: target(3)
        real(dp) :: values(4)
        associate(c=>s%control_fields)
            if(c%bar%isNull())return
            if(s%tool%command/=0.or.allocated(s%deformation%draft).or..not.s%layers(4))then
                call hide_control_fields(s)
                return
            end if
            frame=s%document%frames%current()
            values=[display_length(frame%point_to_local(world),s%document%model_unit,unit),weight]
            target=[s%entity_kind,s%live_scene%variant,s%selected_multipatch]
            if(c%point==point.and.all(c%target==target).and.c%document==s%document%document_revision.and. &
                c%stamp==document_undo_stamp(s%document).and.c%unit==unit.and.all(c%values==values).and. &
                all(c%frame%axes==frame%axes).and.all(c%frame%origin==frame%origin))return
            call hide_control_fields(s)
            c%frame=frame
            c%unit=unit
            c%point=point
            c%target=target
            c%world=world
            c%values=values
            c%stamp=document_undo_stamp(s%document)
            c%document=s%document%document_revision
            call c%label%setText('#'//integer_text(point)//' · '//trim(unit_symbol(unit)))
            call fill_fields(s)
            call c%bar%show()
        end associate
    end subroutine

    subroutine fill_fields(s)
        type(studio_t),intent(inout) :: s
        integer :: i
        s%control_fields%sync=.true.
        do i=1,4
            call s%control_fields%field(i)%setText(number_text(s%control_fields%values(i)))
            call s%control_fields%field(i)%setProperty('cursorPosition',0)
        end do
        s%control_fields%sync=.false.
    end subroutine

    subroutine reset_fields(data)
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            s%control_fields%editing=.false.
            call clear_control_dependency_preview(s)
            call fill_fields(s)
            call s%surface%setFocus()
            call s%surface%update()
        end select
    end subroutine

    logical function read_fields(s,position,weight) result(valid)
        type(studio_t),intent(inout) :: s
        real(dp),intent(out) :: position(3),weight
        type(coordinate_frame) :: frame
        real(dp) :: values(4)
        integer :: i
        valid=.false.
        associate(c=>s%control_fields)
            if(c%point<=0.or.c%point/=s%selected_control.or.s%control_dragging)return
            if(any(c%target/=[s%entity_kind,s%live_scene%variant,s%selected_multipatch]))return
            if(c%document/=s%document%document_revision.or.c%stamp/=document_undo_stamp(s%document))return
            frame=s%document%frames%current()
            if(any(frame%origin/=c%frame%origin).or.any(frame%axes/=c%frame%axes))return
            do i=1,4
                if(.not.parse_parameter_number(c%validator,c%field(i)%text(),values(i)))return
            end do
            weight=values(4)
            if(weight<=0)return
            position=c%world+c%frame%vector_to_world(model_length(values(:3)-c%values(:3),s%document%model_unit,c%unit))
        end associate
        valid=.true.
    end function

    subroutine values_changed(data)
        class(*),optional,intent(inout) :: data
        real(dp) :: position(3),weight
        integer :: point
        logical :: ready
        select type(s=>data)
        type is(studio_t)
            if(s%control_fields%sync)return
            if(.not.read_fields(s,position,weight))then
                if(s%control_fields%editing)then
                    s%control_fields%editing=.false.
                    call clear_control_dependency_preview(s)
                    call s%surface%update()
                end if
                return
            end if
            if(.not.s%control_fields%editing)then
                point=s%selected_control
                ready=begin_live_control_drag(s,0.0_dp,0.0_dp,point)
                if(.not.ready)return
                s%control_dragging=.false.
                s%control_fields%editing=.true.
            end if
            s%control_preview=position
            call update_control_dependency_preview(s,s%control_fields%world,weight)
            call s%surface%update()
        end select
    end subroutine

    subroutine commit_fields(data)
        class(*),optional,intent(inout) :: data
        real(dp) :: position(3),weight
        integer :: point
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.read_fields(s,position,weight))return
        s%control_fields%editing=.false.
        call clear_control_dependency_preview(s)
        if(any(position/=s%control_fields%world).or.weight/=s%control_fields%values(4))then
            point=s%control_fields%point
            call write_control(s,point,position,weight)
        end if
        call s%surface%setFocus()
        call s%surface%update()
    end subroutine
end module studio_canvas_controls

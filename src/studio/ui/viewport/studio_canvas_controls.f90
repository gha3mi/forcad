module studio_canvas_controls
    use qt, only: QFontMetrics,Qt_ElideRight,QWidget,QLabel,QPushButton,QLineEdit,QHBoxLayout,QVBoxLayout,QShortcut,Qt_WidgetWithChildrenShortcut,QRegularExpressionValidator
    use studio_state, only: studio_t,dp,callback_workspace,clear_control_dependency_preview
    use forcad, only: coordinate_frame
    use studio_units, only: model_length,display_length,unit_symbol
    use studio_icons, only: line_icon,icon_check,icon_close
    use studio_theme, only: studio_style_primary
    use studio_edit_history, only: document_undo_stamp
    use studio_parameter_editor, only: parameter_number_pattern,parse_parameter_number
    use studio_presentation_text, only: number_text,integer_text
    use studio_signals, only: connect_notification
    use studio_status_hints, only: set_status_hint
    use studio_viewport_scene, only: begin_live_control_drag,update_control_dependency_preview,control_drag_matches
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
            call c%bar%setProperty('liveTool',.true.)
            call c%bar%setObjectName('studioSelectedControlFields')
            row=QHBoxLayout(c%bar)
            call row%setContentsMargins(10,4,10,4)
            call row%setSpacing(8)
            c%label=QLabel('')
            call c%label%setObjectName('studioToolCaption')
            call row%addWidget(c%label)
            c%validator=QRegularExpressionValidator(parameter_number_pattern,c%bar)
            do i=1,4
                call row%addWidget(QLabel(trim(names(i))))
                c%field(i)=QLineEdit(parent=c%bar)
                call c%field(i)%setAccessibleName('Control '//trim(names(i)))
                call c%field(i)%setObjectName('studioControl'//trim(names(i)))
                if(i==4)then
                    call set_status_hint(c%field(i),'Positive weight of the active control · Enter to apply · Esc to cancel')
                else
                    call set_status_hint(c%field(i),'Move the selection along '//trim(names(i))//' · Enter to apply · Esc to cancel')
                end if
                call c%field(i)%setMinimumWidth(60)
                call c%field(i)%setValidator(c%validator)
                call connect_notification(c%field(i)%textChanged,values_changed,s)
                call c%field(i)%returnPressed%connect(commit_fields,s%callback)
                call row%addWidget(c%field(i),2)
            end do
            call row%addStretch()
            c%apply=QPushButton('Apply',c%bar)
            call c%apply%setObjectName('studioControlApply')
            call c%apply%setIcon(line_icon(icon_check))
            call c%apply%setIconSize(17,17)
            call studio_style_primary(c%apply)
            call set_status_hint(c%apply,'Apply all control edits as one step · Enter')
            call c%apply%clicked%connect(commit_fields,s%callback)
            call row%addWidget(c%apply)
            c%reset=QPushButton('',c%bar)
            call c%reset%setObjectName('studioControlCancel')
            call c%reset%setAccessibleName('Cancel control edit')
            call c%reset%setIcon(line_icon(icon_close))
            call c%reset%setIconSize(17,17)
            call c%reset%setFixedWidth(30)
            call set_status_hint(c%reset,'Restore the original coordinates and weight · Esc')
            call c%reset%clicked%connect(reset_fields,s)
            call row%addWidget(c%reset)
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
            call fill_fields(s)
            call c%bar%show()
        end associate
    end subroutine

    subroutine control_caption(s)
        type(studio_t),intent(inout) :: s
        character(:),allocatable :: caption,frame_name
        type(QFontMetrics) :: metrics
        integer :: point,patches,adjustments

        associate(c=>s%control_fields,source=>s%control_dependency_source,preview=>s%control_dependency_preview)
            point=c%point
            if(point<=0)return
            caption='Control #'//integer_text(point)
            if(s%selected_multipatch>0.and.s%shared_controls%valid)then
                if(s%shared_controls%copies(point)>1)caption='Shared #'//integer_text(point)
            end if
            frame_name=s%document%frames%name_at(s%document%frames%active)
            if(s%document%frames%active/=0)then
                metrics=QFontMetrics(c%label%font())
                frame_name=metrics%elidedText(frame_name,Qt_ElideRight,100)
                call metrics%delete()
            end if
            caption=caption//' · '//frame_name//' · '//trim(unit_symbol(c%unit))
            if(c%editing)then
                patches=0
                adjustments=0
                if(allocated(source%grids))patches=size(source%grids)
                if(allocated(preview%ids))adjustments=size(preview%ids)
                if(patches>1)caption=caption//' · '//integer_text(patches)//' patches'
                if(adjustments>0)caption=caption//' · G1 adjusts '//integer_text(adjustments)
            end if
            call c%label%setText(caption)
        end associate
    end subroutine

    subroutine fill_fields(s)
        type(studio_t),intent(inout) :: s
        integer :: i
        character(:),allocatable :: text
        s%control_fields%sync=.true.
        do i=1,4
            text=number_text(s%control_fields%values(i))
            call s%control_fields%field(i)%setMaximumWidth(max(128,s%control_fields%field(i)%textWidth(text)+26))
            call s%control_fields%field(i)%setText(text)
            call s%control_fields%field(i)%setProperty('cursorPosition',0)
        end do
        s%control_fields%sync=.false.
        call s%control_fields%apply%setEnabled(.false.)
        call s%control_fields%reset%setEnabled(.false.)
        call control_caption(s)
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
            call s%control_fields%reset%setEnabled(.true.)
            call s%control_fields%apply%setEnabled(.false.)
            ready=read_fields(s,position,weight)
            if(ready)ready=any(position/=s%control_fields%world).or.weight/=s%control_fields%values(4)
            if(.not.ready)then
                if(s%control_fields%editing)then
                    s%control_fields%editing=.false.
                    call clear_control_dependency_preview(s)
                    call control_caption(s)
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
            call control_caption(s)
            ready=.true.
            if(allocated(s%control_dependency_source%error))then
                ready=len(s%control_dependency_source%error)==0
                if(.not.ready)call s%status%showMessage(s%control_dependency_source%error,3500,warning=.true.,record=.false.)
            end if
            call s%control_fields%apply%setEnabled(ready)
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
        if(.not.s%control_fields%apply%isEnabled())return
        if(.not.read_fields(s,position,weight))return
        if(.not.s%control_fields%editing.or..not.control_drag_matches(s))then
            call reset_fields(s)
            call s%status%showMessage('Selection changed · Enter the new control values again',3500,record=.false.)
            return
        end if
        point=s%control_fields%point
        s%control_fields%editing=.false.
        call clear_control_dependency_preview(s)
        call fill_fields(s)
        call write_control(s,point,position,weight)
        call s%surface%setFocus()
        call s%surface%update()
    end subroutine
end module studio_canvas_controls

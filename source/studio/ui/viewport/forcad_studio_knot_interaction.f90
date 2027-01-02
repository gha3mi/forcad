! Native pointer and keyboard knot editing for the parameter canvas.
module forcad_studio_knot_interaction
    use fordebug, only: debug
    use forcad_studio_diagnostics, only: show_studio_diagnostic
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: iso_c_binding, only: c_associated
    use qt, only: QLineEdit, QShortcut, QtfEventFilter, Qt_WidgetShortcut, Qt_WidgetWithChildrenShortcut, QVBoxLayout, &
        QHBoxLayout, QWidget, QPushButton, QComboBox, QSpinBox, QSizePolicy_Ignored, QSizePolicy_Fixed, QAction, &
        QContextMenuEvent, QContextMenuEvent_Keyboard, QKeyEvent, QMenu, QMouseEvent, QPoint, Qt_Key_Delete, Qt_Key_Escape, &
        Qt_LeftButton, Qt_ShiftModifier, Qt_StrongFocus, Qt_Key_Return, Qt_Key_Enter
    use forcad_studio_labels, only: integer_text
    use forcad_studio_edit_history, only: document_undo_stamp
    use forcad_studio_parameter_editor, only: parse_parameter_number,number_text,focus_exact_input
    use forcad_studio_icons, only: icon_edit,icon_insert_knot,icon_remove_knot
    use forcad_studio_workspace_widgets, only: workspace_action
    use forcad_studio_signals, only: connect_notification
    use forcad_studio_state, only: dp, studio_t, callback_workspace, knot_select_tool, knot_insert_tool, knot_remove_tool, &
        knot_split_tool, live_patch_grid
    use forcad_studio_ruler_extract,only: ruler_current,move_ruler_handle,finish_ruler_extract,cancel_ruler_extract
    use forcad_studio_patch, only: sample_basis_plot, single_patch_plot
    use forcad_studio_multipatch_refine, only: edit_document_knots,move_document_knots
    use forcad_core, only: rk
    use forcad_studio_core_transforms, only: studio_native_patch
    use forcad_studio_core_data, only: sample_patch_geometry
    use forcad_studio_status_hints, only: register_status_menu,set_status_hint
    implicit none(type, external)
    private
    public :: build_knot_inputs,sync_knot_inputs,focus_knot_inputs
    public :: connect_knot_interactions, domain_knot_anchor, knot_selection, knot_drag_position
    public :: handle_domain_knot_press, handle_domain_knot_move, handle_domain_knot_release
    public :: knot_edit_in_progress,edit_exact_knot,cancel_knot_edit

    real(dp), parameter :: pick_radius=8.0_dp, drag_distance=3.0_dp

    abstract interface
        subroutine edit_report(s,value,operation,error,changed)
            import :: studio_t,dp
            implicit none(type, external)
            type(studio_t), intent(inout), target :: s
            real(dp), intent(in) :: value
            character(len=*), intent(in) :: operation,error
            logical, intent(in) :: changed
        end subroutine edit_report

        logical function domain_map(s,axis,x,y,fraction,pixels_per_unit)
            import :: studio_t,dp
            implicit none(type, external)
            type(studio_t), intent(in) :: s
            integer, intent(in) :: axis
            real(dp), intent(in) :: x,y
            real(dp), intent(out) :: fraction,pixels_per_unit
        end function domain_map

        logical function domain_anchor(s,axis,value,x,y)
            import :: studio_t,dp
            implicit none(type, external)
            type(studio_t), intent(in) :: s
            integer, intent(in) :: axis
            real(dp), intent(in) :: value
            real(dp), intent(out) :: x,y
        end function domain_anchor
    end interface

    type :: axis_location
        real(dp) :: lower,upper,span,fraction,pixels
    end type axis_location

    type :: knot_gesture
        real(dp), allocatable :: original(:)
        real(dp) :: pointer_fraction=0.0_dp,knot_at_start=0.0_dp,preview=0.0_dp
        real(dp) :: yaw=0.0_dp,pitch=0.0_dp
        real(dp) :: zoom=1.0_dp,pan_x=0.0_dp,pan_y=0.0_dp
        integer :: kind=0,axis=0,variant=0,width=0,height=0
        integer(int64) :: revision=-1_int64,document=-1_int64,stamp=-1_int64
        logical :: preview_visible=.false.,exact=.false.
    end type knot_gesture

    type(studio_t), pointer :: workspace=>null()
    procedure(edit_report), pointer :: report=>null()
    procedure(domain_map), pointer :: map_domain=>null()
    procedure(domain_anchor), pointer :: anchor_domain=>null()
    type(knot_gesture) :: drag
    logical :: domain_selection=.false., editing_pointer=.false.

contains

    subroutine build_knot_inputs(s,layout,inset)
        type(studio_t), intent(inout), target :: s
        type(QVBoxLayout), intent(inout) :: layout
        integer, intent(in) :: inset
        type(QHBoxLayout) :: row
        type(QShortcut) :: escape

        associate(e=>s%widgets%knot_inputs)
            e%row=QWidget()
            row=QHBoxLayout(e%row)
            call row%setContentsMargins(inset,0,inset,4)
            call row%setSpacing(4)
            e%value=QLineEdit(parent=e%row)
            call e%value%setMaxLength(128)
            call e%value%setMinimumWidth(48)
            call e%value%setObjectName('studioRulerValue')
            call connect_notification(e%value%textChanged,knot_input_changed,s%callback)
            call e%value%returnPressed%connect(commit_knot_input,s%callback)
            call row%addWidget(e%value,1)
            e%groups=QComboBox()
            call e%groups%setMinimumWidth(48)
            call e%groups%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
            call e%groups%setAccessibleName('Interior knot to remove')
            call set_status_hint(e%groups,'Choose an interior knot on the active axis')
            call connect_notification(e%groups%currentIndexChanged,knot_input_changed,s%callback)
            call row%addWidget(e%groups,1)
            e%copies=QSpinBox()
            call e%copies%setPrefix('× ')
            call e%copies%setAccessibleName('Knot copies')
            call set_status_hint(e%copies,'Number of copies to insert or remove')
            call row%addWidget(e%copies)
            e%action=QPushButton('')
            call e%action%clicked%connect(commit_knot_input,s%callback)
            call row%addWidget(e%action)
            escape=QShortcut('Esc',e%row)
            call escape%setContext(Qt_WidgetWithChildrenShortcut)
            call escape%activated%connect(leave_knot_input,s%callback)
            call layout%addWidget(e%row)
            call e%row%hide()
        end associate
    end subroutine

    logical function knot_input_current(s) result(current)
        type(studio_t), intent(in) :: s

        current=.false.
        if(.not.knots_loaded(s).or..not.s%domain_edit_knots.or.s%selected_mesh>0.or.s%selected_multipatch>0)return
        if(s%selection%count()>1.or.s%domain_knot_tool==knot_select_tool)return
        associate(e=>s%widgets%knot_inputs)
            if(any(e%context/=[s%entity_kind,s%live_scene%variant,s%knot_axis,s%domain_knot_tool]))return
            current=e%document==s%document%document_revision.and.e%revision==s%document%patches%patch_revision(s%entity_kind,s%live_scene%variant)
        end associate
    end function

    subroutine sync_knot_inputs(s)
        type(studio_t), intent(inout) :: s
        character(*), parameter :: verbs(3)=[character(6)::'Insert','Remove','Split']
        real(dp) :: value,selected
        integer :: axis,i,last
        logical :: removing

        associate(e=>s%widgets%knot_inputs)
            if(e%row%isNull())return
            if(s%domain_knot_tool==knot_select_tool.or..not.s%domain_edit_knots.or.s%selected_mesh>0.or.s%selected_multipatch>0.or. &
                s%selection%count()>1.or..not.knots_loaded(s))then
                e%context=0
                call e%row%hide()
                return
            end if
            if(knot_input_current(s))return
            e%loading=.true.
            axis=s%knot_axis
            e%context=[s%entity_kind,s%live_scene%variant,axis,s%domain_knot_tool]
            e%document=s%document%document_revision
            e%revision=s%document%patches%patch_revision(s%entity_kind,s%live_scene%variant)
            value=0.5_dp*s%live_scene%bounds(1,axis)+0.5_dp*s%live_scene%bounds(2,axis)
            if(s%live_probe%valid)then
                if(interior(s,s%live_probe%parameters(axis)))value=s%live_probe%parameters(axis)
            end if
            if(knot_selection(s,selected))then
                if(interior(s,selected))value=selected
            end if
            removing=s%domain_knot_tool==knot_remove_tool
            call e%groups%setVisible(removing)
            call e%copies%setVisible(s%domain_knot_tool/=knot_split_tool)
            call e%copies%setValue(1)
            call e%action%setText(trim(verbs(s%domain_knot_tool)))
            call set_status_hint(e%action,trim(verbs(s%domain_knot_tool))//' at this parameter · Esc to leave the tool')
            if(removing)then
                call e%value%clear()
                call e%value%setPlaceholderText('Tolerance')
                call e%value%setAccessibleName('Knot removal tolerance in model units')
                call set_status_hint(e%value,'Error budget in model units · Leave blank for roundoff only')
                call e%groups%clear()
                e%first_group=1+count(s%live_knot_groups<=s%live_scene%bounds(1,axis))
                last=count(s%live_knot_groups<s%live_scene%bounds(2,axis))
                do i=e%first_group,last
                    call e%groups%addItem(number_text(s%live_knot_groups(i)))
                end do
                if(last>=e%first_group)call e%groups%setCurrentIndex(minloc(abs(s%live_knot_groups(e%first_group:last)-value),dim=1)-1)
            else
                call e%value%setPlaceholderText('')
                call e%value%setText(number_text(value))
                call e%value%setAccessibleName(trim(verbs(s%domain_knot_tool))//' at parameter')
                call set_status_hint(e%value,'Enter a value inside the parameter range · Enter to '//merge('split ','insert',s%domain_knot_tool==knot_split_tool))
            end if
            e%loading=.false.
            call update_knot_limit(s)
            call e%row%show()
        end associate
    end subroutine

    subroutine focus_knot_inputs(s)
        type(studio_t), intent(inout) :: s
        if(.not.knot_input_current(s))return
        if(s%domain_knot_tool==knot_remove_tool)then
            call s%widgets%knot_inputs%groups%setFocus()
        else
            call focus_exact_input(s%widgets%knot_inputs%value)
        end if
    end subroutine

    logical function knot_input_value(s,value) result(valid)
        type(studio_t), intent(in) :: s
        real(dp), intent(out) :: value
        integer :: index_

        valid=.false.
        associate(e=>s%widgets%knot_inputs)
            if(s%domain_knot_tool==knot_remove_tool)then
                index_=e%groups%currentIndex()
                if(index_<0.or.e%first_group+index_>size(s%live_knot_groups))return
                value=s%live_knot_groups(e%first_group+index_)
            else
                if(.not.parse_parameter_number(s%widgets%interval_validator,e%value%text(),value))return
            end if
            valid=interior(s,value)
        end associate
    end function

    logical function removal_budget(s,tolerance) result(valid)
        type(studio_t), intent(in) :: s
        real(dp), allocatable, intent(out) :: tolerance
        character(:), allocatable :: text
        real(dp) :: value

        valid=.true.
        if(s%domain_knot_tool/=knot_remove_tool)return
        text=s%widgets%knot_inputs%value%text()
        if(len_trim(text)==0)return
        valid=parse_parameter_number(s%widgets%interval_validator,text,value)
        if(valid)valid=value>=0.0_dp
        if(valid)tolerance=value
    end function removal_budget

    subroutine update_knot_limit(s)
        type(studio_t), intent(inout) :: s
        real(dp) :: value
        real(dp), allocatable :: tolerance
        integer :: available,multiplicity

        associate(e=>s%widgets%knot_inputs)
            available=0
            if(knot_input_value(s,value))then
                multiplicity=count(s%live_knots==value)
                available=merge(multiplicity,s%live_scene%degree(s%knot_axis)+1-multiplicity,s%domain_knot_tool==knot_remove_tool)
                if(s%domain_knot_tool==knot_split_tool)available=1
                call e%copies%setRange(1,max(1,available))
                call set_status_hint(e%copies,'Current multiplicity '//integer_text(multiplicity)//' · Available copies '//integer_text(available))
            end if
            call e%copies%setEnabled(available>0)
            call e%action%setEnabled(removal_budget(s,tolerance).and.available>0)
        end associate
    end subroutine

    subroutine knot_input_changed(data)
        class(*), intent(inout), optional :: data
        type(studio_t), pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%widgets%knot_inputs%loading)return
        if(knot_input_current(s))call update_knot_limit(s)
    end subroutine

    subroutine commit_knot_input(data)
        class(*), intent(inout), optional :: data
        type(studio_t), pointer :: s
        real(dp) :: value

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.knot_input_current(s))then
            call sync_knot_inputs(s)
            call s%status%showMessage('The active patch changed. Review the current ruler.',5000)
            return
        end if
        if(.not.knot_input_value(s,value))then
            call s%status%showMessage('Enter a value strictly inside the active parameter range.',5000)
        else if(s%domain_knot_tool==knot_split_tool)then
            call report(s,value,'Split at ruler','',.false.)
        else if(.not.s%widgets%knot_inputs%action%isEnabled().and.s%domain_knot_tool==knot_remove_tool)then
            call s%status%showMessage('Enter a nonnegative tolerance in model units or leave it blank.',5000)
        else if(.not.s%widgets%knot_inputs%action%isEnabled())then
            call s%status%showMessage('This knot is already at its multiplicity limit.',5000)
        else
            call change_knot_count(s,value,s%domain_knot_tool==knot_remove_tool,s%widgets%knot_inputs%copies%value())
        end if
    end subroutine

    subroutine leave_knot_input(data)
        class(*), intent(inout), optional :: data
        type(studio_t), pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        s%domain_knot_tool=knot_select_tool
        call report(s,0.0_dp,'Select knot tool','',.false.)
        call s%domain%setFocus()
    end subroutine

    subroutine connect_knot_interactions(s,callback,mapper,anchor)
        type(studio_t), intent(inout), target :: s
        procedure(edit_report) :: callback
        procedure(domain_map), optional :: mapper
        procedure(domain_anchor), optional :: anchor
        type(QShortcut) :: enter
        type(QtfEventFilter) :: keys

        workspace=>s
        s%callback%workspace=>s
        report=>callback
        nullify(map_domain,anchor_domain)
        if (present(mapper)) map_domain=>mapper
        if (present(anchor)) anchor_domain=>anchor
        drag=knot_gesture()
        domain_selection=.false.
        editing_pointer=.false.
        if (.not.associated(map_domain)) return
        call s%domain%setFocusPolicy(Qt_StrongFocus)
        call s%domain%mouseDoubleClickEvent%connect(domain_double_click,s%callback)
        call s%domain%keyPressEvent%connect(domain_key_press,s%callback)
        call s%domain%contextMenuEvent%connect(domain_context_menu,s%callback)
        s%knot_exact=QLineEdit(parent=s%domain)
        call s%knot_exact%setObjectName('studioExactKnot')
        call s%knot_exact%setAccessibleName('Exact value of the selected knot group')
        call s%knot_exact%setMaxLength(128)
        call set_status_hint(s%knot_exact,'Move this knot group · Enter to move · Esc to reset')
        call connect_notification(s%knot_exact%textChanged,exact_changed,s%callback)
        keys=QtfEventFilter(s%knot_exact)
        call keys%keyPressEvent%connect(exact_key,s%callback)
        call s%knot_exact%editingFinished%connect(leave_exact,s%callback)
        call s%knot_exact%hide()
        enter=QShortcut('Return',s%knot_table)
        call enter%setContext(Qt_WidgetShortcut)
        call enter%activated%connect(edit_table_knot,s%callback)
    end subroutine connect_knot_interactions

    logical function domain_knot_anchor(s,axis,value,x,y) result(valid)
        type(studio_t), intent(in) :: s
        integer, intent(in) :: axis
        real(dp), intent(in) :: value
        real(dp), intent(out) :: x,y

        valid=.false.
        x=0.0_dp
        y=0.0_dp
        if (associated(anchor_domain)) valid=anchor_domain(s,axis,value,x,y)
    end function domain_knot_anchor

    logical function knots_loaded(s) result(loaded)
        type(studio_t), intent(in) :: s

        loaded=.false.
        if (.not.s%live_scene%valid.or.s%knot_axis<1.or.s%knot_axis>s%entity_kind) return
        if (.not.allocated(s%live_knots).or..not.allocated(s%live_knot_groups)) return
        loaded=size(s%live_knots)>=2.and.size(s%live_knot_groups)>=2
    end function knots_loaded

    logical function interior(s,value) result(editable)
        type(studio_t), intent(in) :: s
        real(dp), intent(in) :: value

        editable=value>s%live_scene%bounds(1,s%knot_axis).and.value<s%live_scene%bounds(2,s%knot_axis)
    end function interior

    logical function knot_selection(s,value) result(selected)
        type(studio_t), intent(in) :: s
        real(dp), intent(out) :: value
        integer :: row

        selected=.false.
        value=0.0_dp
        if (.not.knots_loaded(s)) return
        if (s%knot_table%isNull()) return
        row=s%knot_table%currentRow()+1
        if (row<1.or.row>size(s%live_knot_groups)) return
        value=s%live_knot_groups(row)
        selected=.true.
    end function knot_selection

    logical function knot_drag_position(s,value) result(visible)
        type(studio_t), intent(in) :: s
        real(dp), intent(out) :: value

        value=0.0_dp
        visible=drag_matches(s).and.drag%preview_visible
        if (visible) value=drag%preview
    end function knot_drag_position

    logical function knot_edit_in_progress(s) result(active)
        type(studio_t), intent(in) :: s
        active=drag_matches(s)
    end function knot_edit_in_progress

    logical function pointer_location(s,x,y,location) result(valid)
        type(studio_t), intent(in) :: s
        real(dp), intent(in) :: x,y
        type(axis_location), intent(out) :: location

        valid=.false.
        if (.not.knots_loaded(s).or..not.associated(map_domain)) return
        if (.not.map_domain(s,s%knot_axis,x,y,location%fraction,location%pixels)) return
        location%lower=s%live_scene%bounds(1,s%knot_axis)
        location%upper=s%live_scene%bounds(2,s%knot_axis)
        location%span=location%upper-location%lower
        valid=ieee_is_finite(location%span).and.location%span>0.0_dp.and.location%pixels>0.0_dp
    end function pointer_location

    logical function nearest_knot(s,location,value) result(found)
        type(studio_t), intent(in) :: s
        type(axis_location), intent(in) :: location
        real(dp), intent(out) :: value
        integer :: i,nearest
        real(dp) :: distance,closest

        nearest=0
        closest=pick_radius
        value=0.0_dp
        do i=1,size(s%live_knot_groups)
            if (s%live_knot_groups(i)<location%lower) cycle
            if (s%live_knot_groups(i)>location%upper) cycle
            distance=location%pixels*abs((s%live_knot_groups(i)-location%lower)/location%span-location%fraction)
            if (distance>closest) cycle
            closest=distance
            nearest=i
        end do
        found=nearest>0
        if (found) value=s%live_knot_groups(nearest)
    end function nearest_knot

    subroutine begin_drag(s,x,y)
        type(studio_t), intent(inout), target :: s
        real(dp), intent(in) :: x,y
        type(axis_location) :: location
        real(dp) :: value

        call cancel_knot_edit(s)
        call s%domain%setFocus()
        if (.not.pointer_location(s,x,y,location)) return
        if (.not.nearest_knot(s,location,value)) return
        call start_knot_edit(s,value)
        drag%pointer_fraction=location%fraction
    end subroutine begin_drag

    subroutine start_knot_edit(s,value)
        type(studio_t),intent(inout),target :: s
        real(dp),intent(in) :: value
        domain_selection=.true.
        call report(s,value,'Select knot','',.false.)
        if(.not.interior(s,value))return
        drag%document=s%document%document_revision
        drag%stamp=document_undo_stamp(s%document)
        drag%original=s%live_knots
        drag%knot_at_start=value
        drag%kind=s%entity_kind
        drag%axis=s%knot_axis
        drag%variant=s%live_scene%variant
        drag%revision=s%document%patches%patch_revision(drag%kind,drag%variant)
        drag%width=s%domain%width()
        drag%height=s%domain%height()
        drag%yaw=s%domain_yaw
        drag%pitch=s%domain_pitch
        drag%zoom=s%domain_zoom
        drag%pan_x=s%domain_pan_x
        drag%pan_y=s%domain_pan_y
    end subroutine start_knot_edit

    subroutine edit_table_knot(data)
        class(*),optional,intent(inout) :: data
        type(studio_t),pointer :: s
        real(dp) :: value

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(knot_selection(s,value))call edit_exact_knot(s,value)
    end subroutine

    subroutine edit_exact_knot(s,value)
        type(studio_t),intent(inout),target :: s
        real(dp),intent(in) :: value
        real(dp) :: x,y
        integer :: width,top,left
        if(.not.knots_loaded(s).or.ruler_current(s).or..not.s%domain%isVisible())return
        if(.not.interior(s,value).or..not.any(s%live_knot_groups==value))return
        call cancel_knot_edit(s)
        call start_knot_edit(s,value)
        editing_pointer=.false.
        if(.not.domain_knot_anchor(s,s%knot_axis,value,x,y))then
            x=0.5_dp*drag%width
            y=0.5_dp*drag%height
        end if
        width=min(202,drag%width-12)
        left=max(6,min(drag%width-width-6,nint(x)-width/2))
        top=nint(y)-40
        if(top<6)top=nint(y)+10
        top=max(6,min(drag%height-36,top))
        call s%knot_exact%setFixedSize(width,30)
        call s%knot_exact%move(left,top)
        call s%knot_exact%setText(number_text(value))
        drag%exact=.true.
        call s%knot_exact%show()
        call focus_exact_input(s%knot_exact)
        call s%status%showMessage('Move the selected knot · Enter to move · Esc to reset',3800,record=.false.)
    end subroutine

    subroutine exact_changed(data)
        class(*),optional,intent(inout) :: data
        type(studio_t),pointer :: s
        real(dp) :: value
        logical :: valid

        s=>callback_workspace(data)
        if(.not.associated(s).or..not.drag%exact)return
        if(.not.drag_matches(s))then
            call cancel_knot_edit(s)
            return
        end if
        valid=parse_parameter_number(s%widgets%interval_validator,s%knot_exact%text(),value)
        if(.not.valid)value=drag%knot_at_start
        call update_knot_view(s,value,value/=drag%knot_at_start)
    end subroutine

    subroutine exact_key(event,data)
        type(QKeyEvent), intent(in) :: event
        class(*),optional,intent(inout) :: data
        type(studio_t),pointer :: s
        real(dp) :: value

        if(.not.any(event%key()==[Qt_Key_Return,Qt_Key_Enter,Qt_Key_Escape]))return
        call event%accept()
        if(event%isAutoRepeat())return
        s=>callback_workspace(data)
        if(.not.associated(s).or..not.drag%exact)return
        if(event%key()==Qt_Key_Escape)then
            call cancel_knot_edit(s)
            call s%domain%setFocus()
            return
        end if
        if(.not.drag_matches(s))then
            call cancel_knot_edit(s)
            return
        end if
        if(.not.parse_parameter_number(s%widgets%interval_validator,s%knot_exact%text(),value))then
            call s%status%showMessage('Enter a finite knot value.',3500,warning=.true.,record=.false.)
            return
        end if
        if(value/=drag%knot_at_start.and..not.allocated(s%knot_drag_grid%points))then
            call s%status%showMessage('Keep the knot between the neighboring groups.',3500,warning=.true.,record=.false.)
            return
        end if
        call commit_knot_move(s)
        call s%domain%setFocus()
    end subroutine

    subroutine leave_exact(data)
        class(*),optional,intent(inout) :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s).or..not.drag%exact)return
        if(.not.s%knot_exact%hasFocus())call cancel_knot_edit(s)
    end subroutine

    logical function drag_matches(s) result(matches)
        type(studio_t), intent(in) :: s

        matches=.false.
        if (.not.allocated(drag%original).or..not.associated(workspace,s%callback%workspace)) return
        if (.not.knots_loaded(s).or..not.s%domain%isVisible()) return
        if (drag%kind/=s%entity_kind.or.drag%axis/=s%knot_axis.or.drag%variant/=s%live_scene%variant) return
        if (drag%revision/=s%document%patches%patch_revision(drag%kind,drag%variant)) return
        if (drag%document/=s%document%document_revision.or.drag%stamp/=document_undo_stamp(s%document)) return
        if (drag%kind==3.and.(s%domain_yaw/=drag%yaw.or.s%domain_pitch/=drag%pitch)) return
        if (s%domain_zoom/=drag%zoom.or.s%domain_pan_x/=drag%pan_x.or.s%domain_pan_y/=drag%pan_y) return
        matches=s%domain%width()==drag%width.and.s%domain%height()==drag%height
    end function drag_matches

    subroutine update_drag(s,x,y)
        type(studio_t), intent(inout), target :: s
        real(dp), intent(in) :: x,y
        type(axis_location) :: location
        real(dp) :: value
        logical :: visible

        if (.not.drag_matches(s)) then
            call cancel_knot_edit(s)
            return
        end if
        visible=.false.
        value=drag%knot_at_start
        if (pointer_location(s,x,y,location)) then
            if (abs(location%fraction-drag%pointer_fraction)*location%pixels>=drag_distance) then
                value=drag%knot_at_start+(location%fraction-drag%pointer_fraction)*location%span
                visible=ieee_is_finite(value)
            end if
        end if
        call update_knot_view(s,value,visible)
    end subroutine update_drag

    subroutine update_knot_view(s,value,visible)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: value
        logical,intent(in) :: visible

        if(visible.eqv.drag%preview_visible)then
            if(.not.visible.or.value==drag%preview)return
        end if
        drag%preview=value
        drag%preview_visible=visible
        s%knot_drag_grid=live_patch_grid()
        s%knot_drag_plot=single_patch_plot()
        if (drag%preview_visible) call sample_knot_drag(s)
        if (s%basis%isVisible()) call s%basis%update()
        call s%domain%update()
        call s%surface%update()
    end subroutine update_knot_view

    subroutine sample_knot_drag(s)
        type(debug) :: issue
        type(studio_t),intent(inout) :: s
        type(studio_native_patch) :: patch
        real(dp),allocatable :: knots(:)
        real(rk),allocatable :: points(:,:),controls(:,:)
        character(:),allocatable :: error

        knots=drag%original
        where(knots==drag%knot_at_start) knots=drag%preview
        call s%document%patches%stage_knot_values(drag%kind,drag%axis,knots,patch,error,drag%variant,issue)
        call show_studio_diagnostic(s,issue,3500,'edit_patch')
        if (.not.allocated(patch%geometry)) return
        associate(grid=>s%knot_drag_grid)
            grid%counts=s%live_scene%sample_counts
            if (.not.sample_patch_geometry(patch%geometry,grid%counts,points,controls)) return
            allocate(grid%points(3,size(points,1)),source=0.0_dp)
            grid%points(:size(points,2),:)=transpose(points)
            grid%id=drag%variant
        end associate
        if (s%basis%isVisible().and.s%live_probe%valid) then
            call sample_basis_plot(patch%geometry,real(s%live_probe%parameters,rk),drag%axis, &
                real(s%live_scene%bounds(:,drag%axis),rk),s%live_scene%control_counts,s%basis_derivative,s%knot_drag_plot)
        end if
    end subroutine sample_knot_drag

    subroutine finish_drag(s,x,y)
        type(studio_t), intent(inout), target :: s
        real(dp), intent(in) :: x,y

        call update_drag(s,x,y)
        call commit_knot_move(s)
    end subroutine finish_drag

    subroutine commit_knot_move(s)
        type(debug) :: issue
        type(studio_t),intent(inout),target :: s
        real(dp), allocatable :: candidate(:)
        real(dp) :: value,original
        logical :: changed
        integer :: patch_id
        character(:), allocatable :: error

        if (.not.drag%preview_visible) then
            call cancel_knot_edit(s)
            return
        end if
        candidate=drag%original
        value=drag%preview
        original=drag%knot_at_start
        patch_id=drag%variant
        call cancel_knot_edit(s)
        where(candidate==original) candidate=value
        call move_document_knots(s%document,s%entity_kind,patch_id,s%knot_axis,candidate,changed,error,issue)
        call show_studio_diagnostic(s,issue,5500,'edit_patch')
        if(issue%has_error())return
        call report(s,merge(value,original,changed),'Move knot',error,changed)
    end subroutine commit_knot_move

    subroutine cancel_knot_edit(s)
        type(studio_t), intent(inout) :: s

        if (drag%preview_visible) call s%domain%update()
        if (s%knot_drag_plot%valid) then
            s%knot_drag_plot=single_patch_plot()
            call s%basis%update()
        end if
        if (allocated(s%knot_drag_grid%points)) then
            s%knot_drag_grid=live_patch_grid()
            call s%surface%update()
        end if
        if(drag%exact)then
            drag%exact=.false.
            call s%knot_exact%hide()
        end if
        drag=knot_gesture()
    end subroutine cancel_knot_edit

    subroutine insert_at_pointer(s,x,y)
        type(studio_t), intent(inout), target :: s
        real(dp), intent(in) :: x,y
        type(axis_location) :: location
        real(dp) :: value

        call cancel_knot_edit(s)
        if (.not.pointer_location(s,x,y,location)) return
        if (nearest_knot(s,location,value)) return
        value=location%lower+location%span*location%fraction
        if (.not.interior(s,value)) return
        if(s%domain_knot_tool==knot_insert_tool.and.knot_input_current(s))then
            call change_knot_count(s,value,.false.,s%widgets%knot_inputs%copies%value())
        else
            call change_knot_count(s,value,.false.)
        end if
    end subroutine insert_at_pointer

    subroutine change_knot_count(s,value,remove,copies)
        type(debug) :: issue
        type(studio_t), intent(inout), target :: s
        real(dp), intent(in) :: value
        logical, intent(in) :: remove
        integer, optional, intent(in) :: copies
        integer :: accepted,requested
        real(dp),allocatable :: tolerance
        real(dp) :: bound
        character(:), allocatable :: error,operation

        if(s%selected_multipatch>0.or.s%selected_mesh>0.or.s%selection%count()>1)return
        requested=1
        if(present(copies))requested=copies
        if(remove.and.present(copies))then
            if(.not.removal_budget(s,tolerance))then
                call s%status%showMessage('Enter a nonnegative tolerance in model units or leave it blank.',5000)
                return
            end if
        end if
        call edit_document_knots(s%document,s%entity_kind,s%live_scene%variant,s%knot_axis,value,requested,remove, &
            accepted,error,issue,tolerance,bound)
        call show_studio_diagnostic(s,issue,5500,'edit_patch')
        if(issue%has_error())return
        if(accepted==0.and.len(error)==0)then
            call s%status%showMessage('No knot copies removed. The patch is unchanged.',4500)
            return
        end if
        operation=merge('Removed ','Inserted',remove)
        operation=trim(operation)//' '//integer_text(accepted)
        if(accepted<requested)operation=operation//' of '//integer_text(requested)
        operation=operation//' knot'
        if(requested/=1)operation=operation//'s'
        operation=operation//' at '//number_text(value)
        if(remove)operation=operation//' · Error bound '//number_text(bound)//' model units'
        call report(s,value,operation,error,accepted>0)
    end subroutine change_knot_count

    logical function editing_knots(s,modifiers)
        type(studio_t), intent(in) :: s
        integer, intent(in) :: modifiers

        editing_knots=associated(map_domain).and.(s%domain_edit_knots.or.iand(modifiers,Qt_ShiftModifier)/=0)
    end function editing_knots

    logical function handle_domain_knot_press(event,s) result(handled)
        type(QMouseEvent), intent(in) :: event
        type(studio_t), intent(inout), target :: s
        type(axis_location) :: location
        real(dp) :: value

        handled=.false.
        if (event%button()/=Qt_LeftButton) return
        if(ruler_current(s))then
            handled=.true.
            call s%domain%setFocus()
            if(pointer_location(s,x=event%x(),y=event%y(),location=location))then
                call move_ruler_handle(s,location%lower+location%span*location%fraction,.true.)
            end if
            return
        end if
        domain_selection=.false.
        editing_pointer=editing_knots(s,event%modifiers())
        handled=editing_pointer
        if (handled) then
            call s%domain%setFocus()
            select case(s%domain_knot_tool)
            case(knot_insert_tool)
                call insert_at_pointer(s,event%x(),event%y())
            case(knot_split_tool)
                call cancel_knot_edit(s)
                if(.not.pointer_location(s,event%x(),event%y(),location))return
                if(.not.nearest_knot(s,location,value))value=location%lower+location%span*location%fraction
                if(interior(s,value))call report(s,value,'Split at ruler','',.false.)
            case(knot_remove_tool)
                call cancel_knot_edit(s)
                if (.not.pointer_location(s,event%x(),event%y(),location)) return
                if (.not.nearest_knot(s,location,value)) return
                if(.not.interior(s,value))return
                call change_knot_count(s,value,.true.,min(s%widgets%knot_inputs%copies%value(),count(s%live_knots==value)))
            case default
                call begin_drag(s,event%x(),event%y())
            end select
        else
            call cancel_knot_edit(s)
        end if
    end function handle_domain_knot_press

    logical function handle_domain_knot_move(event,s) result(handled)
        type(QMouseEvent), intent(in) :: event
        type(studio_t), intent(inout), target :: s

        type(axis_location) :: location
        if(ruler_current(s).and.s%extraction%active/=0)then
            handled=.true.
            if(pointer_location(s,event%x(),event%y(),location))call move_ruler_handle(s,location%lower+location%span*location%fraction,.false.)
            return
        end if
        handled=editing_pointer.and.iand(event%buttons(),Qt_LeftButton)/=0
        if (handled.and.allocated(drag%original)) call update_drag(s,event%x(),event%y())
    end function handle_domain_knot_move

    logical function handle_domain_knot_release(event,s) result(handled)
        type(QMouseEvent), intent(in) :: event
        type(studio_t), intent(inout), target :: s

        type(axis_location) :: location
        handled=.false.
        if (event%button()/=Qt_LeftButton) return
        if(ruler_current(s))then
            if(s%extraction%active/=0)then
                if(pointer_location(s,event%x(),event%y(),location))then
                    call move_ruler_handle(s,location%lower+location%span*location%fraction,.false.)
                    if(s%extraction%ready.and.all(s%extraction%placed(:s%extraction%handles)))call finish_ruler_extract(s)
                end if
            end if
            s%extraction%active=0
            handled=.true.
            return
        end if
        handled=editing_pointer
        editing_pointer=.false.
        if (handled.and.allocated(drag%original)) call finish_drag(s,event%x(),event%y())
    end function handle_domain_knot_release

    subroutine domain_double_click(event,data)
        type(QMouseEvent), intent(in) :: event
        class(*), intent(inout), optional :: data
        type(studio_t), pointer :: s
        type(axis_location) :: location
        real(dp) :: value

        if (event%button()/=Qt_LeftButton) return
        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(ruler_current(s))return
        if (.not.editing_knots(s,event%modifiers())) return
        if(s%domain_knot_tool==knot_select_tool)then
            if(.not.pointer_location(s,event%x(),event%y(),location))return
            if(nearest_knot(s,location,value))then
                call edit_exact_knot(s,value)
            else
                call insert_at_pointer(s,event%x(),event%y())
            end if
        end if
        call event%accept()
    end subroutine domain_double_click

    subroutine domain_key_press(event,data)
        type(QKeyEvent), intent(in) :: event
        class(*), intent(inout), optional :: data
        type(studio_t), pointer :: s
        real(dp) :: value

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(ruler_current(s))then
            select case(event%key())
            case(Qt_Key_Escape); call cancel_ruler_extract(s)
            case(Qt_Key_Return,Qt_Key_Enter); call finish_ruler_extract(s)
            case default; return
            end select
            call event%accept()
            return
        end if
        select case(event%key())
        case(Qt_Key_Escape)
            if (allocated(drag%original)) then
                call cancel_knot_edit(s)
            else if (s%domain_knot_tool/=knot_select_tool) then
                s%domain_knot_tool=knot_select_tool
                call report(s,0.0_dp,'Select knot tool','',.false.)
            else
                return
            end if
        case(Qt_Key_Return,Qt_Key_Enter)
            if(.not.(s%domain_edit_knots.or.domain_selection))return
            if(.not.knot_selection(s,value))return
            call edit_exact_knot(s,value)
        case(Qt_Key_Delete)
            if (.not.(s%domain_edit_knots.or.domain_selection)) return
            if (event%isAutoRepeat()) return
            if (.not.knot_selection(s,value)) return
            if (.not.interior(s,value)) return
            call cancel_knot_edit(s)
            call change_knot_count(s,value,.true.)
        case default
            return
        end select
        call event%accept()
    end subroutine domain_key_press

    subroutine domain_context_menu(event,data)
        type(QContextMenuEvent), intent(in) :: event
        class(*), intent(inout), optional :: data
        type(studio_t), pointer :: s
        type(QMenu) :: menu
        type(QAction) :: edit,add,remove,chosen
        type(QPoint) :: at
        type(axis_location) :: location
        real(dp) :: value,x,y
        integer :: kind,axis,variant
        integer(int64) :: revision

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if (event%reason()==QContextMenuEvent_Keyboard) then
            if (.not.(s%domain_edit_knots.or.domain_selection)) return
            if (.not.knot_selection(s,value)) return
            if (.not.domain_knot_anchor(s,s%knot_axis,value,x,y)) return
            at=s%domain%mapToGlobal(QPoint(nint(x),nint(y)))
        else
            ! Right-drag belongs to the volume camera.
            if (s%entity_kind==3.or..not.editing_knots(s,event%modifiers())) return
            if (.not.pointer_location(s,real(event%x(),dp),real(event%y(),dp),location)) return
            if (.not.nearest_knot(s,location,value)) return
            at=event%globalPos()
        end if
        if (.not.interior(s,value)) return
        call report(s,value,'Select knot','',.false.)
        kind=s%entity_kind
        axis=s%knot_axis
        variant=s%live_scene%variant
        revision=s%document%patches%patch_revision(kind,variant)
        menu=QMenu('Knot',s%domain)
        call register_status_menu(menu)
        edit=workspace_action(menu,'Edit knot value',icon_edit, &
            'Move the entire knot group to an exact value · Enter',shortcut='Enter')
        add=workspace_action(menu,'Insert one copy',icon_insert_knot,'Increase the multiplicity of the selected knot by one')
        remove=workspace_action(menu,'Remove one copy',icon_remove_knot,'Decrease the multiplicity of the selected knot by one')
        call menu%addAction(edit)
        call menu%addAction(add)
        call menu%addAction(remove)
        chosen=menu%exec(at%x,at%y)
        if (.not.chosen%isNull().and.s%entity_kind==kind.and.s%knot_axis==axis.and.s%live_scene%variant==variant) then
            if (s%document%patches%patch_revision(kind,variant)==revision)then
                if(c_associated(chosen%ptr,edit%ptr))then
                    call edit_exact_knot(s,value)
                else if(c_associated(chosen%ptr,add%ptr).or.c_associated(chosen%ptr,remove%ptr))then
                    call change_knot_count(s,value,c_associated(chosen%ptr,remove%ptr))
                end if
            end if
        end if
        call menu%delete()
        call event%accept()
    end subroutine domain_context_menu

end module forcad_studio_knot_interaction

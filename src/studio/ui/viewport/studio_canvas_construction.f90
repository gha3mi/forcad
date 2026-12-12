module studio_canvas_construction
    use qt, only: QWidget,QPoint,QVBoxLayout,QGridLayout,QHBoxLayout,QLabel,QLineEdit,QPushButton,QSpinBox,QShortcut,Qt_WidgetWithChildrenShortcut
    use qt, only: QtfEventFilter,QMouseEvent,QPointF,QRect,Qt_SizeHorCursor,Qt_LeftButton,Qt_ShiftModifier
    use studio_icons, only: line_icon,icon_check,icon_settings,icon_close,icon_bounding_edge,icon_bounding_face
    use studio_status_hints, only: set_status_hint
    use studio_parameter_editor, only: focus_exact_input
    use studio_state, only: studio_t,dp,callback_workspace
    use forcad, only: coordinate_frame
    use studio_forcad, only: rk,studio_native_patch,stage_studio_primitive,primitive_names,point_shape,line_shape, &
        circle_shape,arc_shape,cylinder_shape,tube_shape,rectangle_shape,box_shape,sample_patch_geometry,native_patch_kind,extrude_operation,revolve_operation, &
        sweep_operation,loft_operation
    use studio_construction, only: construction_names,construction_normal,publish_selected_construction,profile_dimension
    use studio_single_patch, only: publish_native_patches,single_patch_count
    use studio_commands, only: primitive_command,construction_command,mirror_command,grid_snap
    use studio_selection, only: selection_target_t,selection_patch,pick_edge
    use studio_viewport_camera, only: viewport_camera,prepare_camera,project_vertex,workspace_view_bounds
    use studio_canvas_features,only: canvas_feature,start_feature,update_feature,press_feature,move_feature
    use studio_construction_draft,only: construction_draft
    use studio_canvas_controls,only: hide_control_fields
    use studio_viewport_scene, only: pick_scene_patch
    use studio_edit_history, only: document_undo_stamp
    use studio_units, only: model_length,display_length,length_caption
    use studio_presentation_text, only: number_text,integer_text,compact_scalar
    use studio_signals, only: connect_notification
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none(type,external)
    private
    public :: place_dimension_fields,focus_exact_input
    public :: build_construction_bar,start_canvas_construction,cancel_canvas_construction,construction_click, &
        construction_move,construction_release,finish_canvas_construction,construction_current

    abstract interface
        subroutine workspace_action(s,id)
            import studio_t
            implicit none(type,external)
            type(studio_t),intent(inout),target :: s
            integer,intent(in) :: id
        end subroutine
        subroutine feature_writer(s,d,error)
            import studio_t,construction_draft
            implicit none(type,external)
            type(studio_t),intent(inout),target :: s
            type(construction_draft),intent(inout) :: d
            character(:),allocatable,intent(out) :: error
        end subroutine
    end interface
    procedure(feature_writer),pointer :: publish_feature=>null()
    procedure(workspace_action),pointer :: show_result=>null(),open_options=>null()
contains
    subroutine build_construction_bar(s,layout,parent,created,options,writer)
        type(studio_t),intent(inout),target :: s
        type(QVBoxLayout),intent(inout) :: layout
        type(QWidget),intent(in) :: parent
        procedure(workspace_action) :: created,options
        procedure(feature_writer) :: writer
        type(QHBoxLayout) :: row
        type(QGridLayout) :: fields
        integer :: i
        type(QPushButton) :: more,dismiss
        type(QShortcut) :: escape
        type(QtfEventFilter) :: events
        publish_feature=>writer
        show_result=>created
        open_options=>options
        associate(t=>s%tool)
            t%bar=QWidget(parent)
            call t%bar%setObjectName('studioLiveConstruction')
            escape=QShortcut('Esc',t%bar)
            call escape%setContext(Qt_WidgetWithChildrenShortcut)
            call escape%activated%connect(cancel_click,s)
            call t%bar%setProperty('liveTool',.true.)
            row=QHBoxLayout(t%bar)
            call row%setContentsMargins(10,4,10,4)
            call row%setSpacing(8)
            t%prompt=QLabel('')
            call t%prompt%setObjectName('studioToolCaption')
            t%value=QLineEdit(parent=t%bar)
            call t%value%setObjectName('studioConstructionValue')
            call t%value%setFixedWidth(132)
            call set_status_hint(t%value,'Enter an exact value · Enter to apply · Esc to cancel')
            t%finish=QPushButton('Apply')
            call t%finish%setIcon(line_icon(icon_check))
            call set_status_hint(t%finish,'Apply this edit · Enter')
            more=QPushButton('Options…')
            call more%setIcon(line_icon(icon_settings))
            call set_status_hint(more,'Open the full editor for this operation')
            dismiss=QPushButton('Cancel')
            call dismiss%setIcon(line_icon(icon_close))
            call set_status_hint(dismiss,'Cancel this edit · Esc')
            call row%addWidget(t%prompt)
            call row%addWidget(t%value)
            t%copies_label=QLabel('Copies')
            t%copies=QSpinBox(t%bar)
            call t%copies%setRange(1,huge(1)-1)
            call t%copies%setAccessibleName('Additional copies')
            t%reference=QPushButton('Pick reference')
            call row%addWidget(t%copies_label)
            call row%addWidget(t%copies)
            call row%addWidget(t%reference)
            call t%reference%clicked%connect(reference_click,s)
            call t%copies%valueChanged%connect(copies_changed,s)
            call row%addStretch()
            call t%finish%setProperty('primary',.true.)
            call row%addWidget(more)
            call row%addWidget(t%finish)
            call row%addWidget(dismiss)
            call t%value%returnPressed%connect(finish_click,s%callback)
            call connect_notification(t%value%textChanged,typed_value,s)
            call t%finish%clicked%connect(finish_click,s%callback)
            call more%clicked%connect(options_click,s%callback)
            call dismiss%clicked%connect(cancel_click,s)
            t%dimensions=QWidget(s%surface)
            call t%dimensions%setObjectName('studioViewportDimensions')
            fields=QGridLayout(t%dimensions)
            call fields%setContentsMargins(4,3,4,3)
            call fields%setSpacing(6)
            do i=1,3
                t%dimension_label(i)=QLabel('')
                call t%dimension_label(i)%setCursor(Qt_SizeHorCursor)
                call set_status_hint(t%dimension_label(i),'Drag left or right to adjust · Hold Shift for finer steps')
                events=QtfEventFilter(t%dimension_label(i))
                call events%mousePressEvent%connect(begin_dimension_drag,s)
                call events%mouseMoveEvent%connect(adjust_dimension,s)
                call events%mouseReleaseEvent%connect(end_dimension_drag,s)
                t%dimension_input(i)=QLineEdit(parent=t%dimensions)
                call t%dimension_input(i)%setFixedWidth(108)
                call set_status_hint(t%dimension_input(i),'Enter an exact value · Enter to apply · Esc to cancel')
                call fields%addWidget(t%dimension_label(i),0,i-1)
                call fields%addWidget(t%dimension_input(i),1,i-1)
                call connect_notification(t%dimension_input(i)%textChanged,edit_dimensions,s)
                call t%dimension_input(i)%returnPressed%connect(finish_click,s%callback)
            end do
            escape=QShortcut('Esc',t%dimensions)
            call escape%setContext(Qt_WidgetWithChildrenShortcut)
            call escape%activated%connect(cancel_click,s)
            call t%dimensions%hide()
            call layout%addWidget(t%bar)
            call t%bar%hide()
        end associate
    end subroutine

    subroutine copies_changed(value,data)
        integer,intent(in) :: value
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            if(.not.s%tool%sync.and.canvas_feature(s%tool%command).and.value>0)call update_feature(s)
        end select
    end subroutine

    subroutine reference_click(data)
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            s%tool%picking_reference=.true.
            if(s%tool%command==mirror_command)then
                call s%tool%prompt%setText('Pick a planar face')
            else
                call s%tool%prompt%setText('Pick a straight edge')
            end if
            call s%surface%setFocus()
        end select
    end subroutine

    logical function construction_current(s)
        type(studio_t),intent(in) :: s
        construction_current=s%tool%document==s%document%document_revision.and.s%tool%stamp==document_undo_stamp(s%document)
    end function

    subroutine cancel_canvas_construction(s)
        type(studio_t),intent(inout) :: s
        associate(t=>s%tool)
            if(t%command==0)return
            if(canvas_feature(t%command))then
                call s%surface%QtfWidget%update()
            else
                call s%surface%update()
            end if
            t%command=0
            t%dimension_count=0
            t%dimension_drag=0
            t%exact=.false.
            call t%dimensions%hide()
            t%phase=0
            t%drag=.false.
            if(allocated(t%feature_draft))deallocate(t%feature_draft)
            if(allocated(t%corner_ids))deallocate(t%corner_ids)
            if(allocated(t%chosen))deallocate(t%chosen)
            if(allocated(t%corner_points))deallocate(t%corner_points)
            if(allocated(t%sources))deallocate(t%sources)
            if(allocated(t%grid%points))deallocate(t%grid%points)
            if(allocated(t%candidate%geometry))deallocate(t%candidate%geometry)
            call t%bar%hide()
        end associate
    end subroutine

    subroutine cancel_click(data)
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            call cancel_canvas_construction(s)
        end select
    end subroutine

    subroutine options_click(data)
        class(*),optional,intent(inout) :: data
        integer :: command
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        command=s%tool%command
        call cancel_canvas_construction(s)
        s%tool%options=.true.
        call open_options(s,command)
        s%tool%options=.false.
    end subroutine

    logical function start_canvas_construction(s,command,unit) result(started)
        type(studio_t),intent(inout),target :: s
        integer,intent(in) :: command,unit
        type(coordinate_frame) :: frame
        integer :: op,i
        started=.false.
        if(s%tool%options.or.s%tool%bar%isNull())return
        if(allocated(s%construction).or.allocated(s%deformation%draft))return
        if(command<construction_command)then
            if(.not.any(command-primitive_command==[point_shape,line_shape,circle_shape,arc_shape,rectangle_shape,box_shape,cylinder_shape,tube_shape]))return
        end if
        call cancel_canvas_construction(s)
        call hide_control_fields(s)
        associate(t=>s%tool)
            t%command=command
            call t%value%setProperty('invalidInput',.false.)
            t%stamp=document_undo_stamp(s%document)
            t%document=s%document%document_revision
            t%unit=unit
            frame=s%document%frames%current()
            t%frame=frame
            if(command<construction_command)t%frame=frame%on_plane(s%grid_plane)
            t%amount=0
            t%radius=0
            t%outer=0
            t%dimension_count=0
            t%dimension_drag=0
            t%exact=.false.
            t%start_angle=0
            t%anchor=0
            t%point=0
            t%phase=0
            t%drag=.false.
            t%direction=t%frame%axes(:,3)
            allocate(t%sources(0))
            call t%finish%setEnabled(.false.)
            call t%value%hide()
            call t%copies%hide()
            call t%copies_label%hide()
            call t%reference%hide()
            call t%bar%show()
            if(canvas_feature(command))then
                call t%reference%setIcon(line_icon(merge(icon_bounding_face,icon_bounding_edge,command==mirror_command)))
                call start_feature(s)
            else if(command>=construction_command)then
                op=command-construction_command+1
                t%name=trim(construction_names(op))
                call t%prompt%setText(t%name//' · Pick profile')
                do i=1,s%selection%count()
                    call add_profile(s,s%selection%items(i))
                end do
            else
                op=command-primitive_command
                t%name=trim(primitive_names(op))
                select case(op)
                case(circle_shape,arc_shape,cylinder_shape,tube_shape)
                    call t%prompt%setText(t%name//' · Pick center')
                case(box_shape,rectangle_shape)
                    call t%prompt%setText(t%name//' · Pick first corner')
                case default
                    call t%prompt%setText(t%name//' · Pick first point')
                end select
            end if
            call s%surface%setFocus()
        end associate
        started=.true.
    end function

    subroutine add_profile(s,target)
        type(studio_t),intent(inout) :: s
        type(selection_target_t),intent(in) :: target
        integer :: rank,op,n
        character(:),allocatable :: error
        rank=profile_dimension(target)
        if(rank<1.or.rank>2)return
        associate(t=>s%tool)
            n=size(t%sources)
            op=t%command-construction_command+1
            if(n>0)then
                if(any(t%sources%id==target%id.and.t%sources%rank==target%rank.and.t%sources%feature==target%feature.and.t%sources%item==target%item))return
                select case(op)
                case(extrude_operation,revolve_operation)
                    return
                case(sweep_operation)
                    if(n>=2.or.rank/=1)return
                case(loft_operation)
                    if(rank/=profile_dimension(t%sources(1)))return
                case default
                    return
                end select
            end if
            t%sources=[t%sources,target]
            select case(op)
            case(extrude_operation,revolve_operation)
                if(op==extrude_operation)then
                    associate(entry=>s%document%scene%catalog(target%rank)%entries(target%id))
                        t%anchor=0.5_dp*(entry%patch%world_bounds(:,1)+entry%patch%world_bounds(:,2))
                    end associate
                    call construction_normal(target,t%direction,error,s%document%patches)
                    if(len(error)>0)t%direction=t%frame%axes(:,3)
                    t%amount=1
                    call t%prompt%setText('Extrude · '//length_caption('Distance',t%unit))
                else
                    t%amount=90
                    call t%prompt%setText('Revolve · Angle (°)')
                end if
                call t%value%setAccessibleName(t%prompt%text())
                call t%value%show()
                call show_amount(s)
            case(sweep_operation)
                call t%prompt%setText('Sweep · Pick rail')
                if(n==1)call t%prompt%setText('Sweep · Profile and rail')
            case(loft_operation)
                call t%prompt%setText('Loft · '//integer_text(n+1)//' sections')
            case default
                return
            end select
            call update_candidate(s)
        end associate
    end subroutine

    subroutine open_dimensions(s,op,x,y)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: op
        real(dp),intent(in) :: x,y
        character(8) :: names(3)
        character(:),allocatable :: label
        integer :: i
        names=''
        select case(op)
        case(line_shape); names(:2)=[character(8)::'Length','Angle °']
        case(circle_shape); names(1)='Radius'
        case(arc_shape); names=[character(8)::'Radius','Start °','Sweep °']
        case(rectangle_shape,box_shape)
            names(:2)=[character(8)::'Width','Depth']
            if(op==box_shape)names(3)='Height'
        case(cylinder_shape); names(:2)=[character(8)::'Radius','Height']
        case(tube_shape); names=[character(8)::'Inner R','Outer R','Height']
        case default; return
        end select
        associate(t=>s%tool)
            t%sync=.true.
            t%dimension_count=count(names/='')
            do i=1,3
                call t%dimension_input(i)%setVisible(i<=t%dimension_count)
                call t%dimension_label(i)%setVisible(i<=t%dimension_count)
                if(i>t%dimension_count)cycle
                label=trim(names(i))
                if(index(label,'°')==0)label=length_caption(label,t%unit)
                call t%dimension_label(i)%setText('↔ '//label)
                call t%dimension_label(i)%setAccessibleName(label)
                call t%dimension_input(i)%setAccessibleName(label)
                call t%dimension_input(i)%clear()
            end do
            if(op==line_shape.or.op==arc_shape)call t%dimension_input(2)%setText('0')
            if(op==arc_shape)call t%dimension_input(3)%setText('90')
            t%sync=.false.
            call t%dimensions%show()
            call t%dimensions%adjustSize()
            call place_dimension_fields(s,[x,y])
            call t%dimensions%raise()
            call t%dimension_input(1)%setFocus()
        end associate
    end subroutine

    subroutine place_dimension_fields(s,screen)
        type(studio_t),intent(in) :: s
        real(dp),intent(in),optional :: screen(2)
        type(viewport_camera) :: camera
        type(QPoint) :: current
        real(dp) :: point(3),bounds(4)
        integer :: x,y
        logical :: empty
        associate(t=>s%tool)
            if(t%dimension_count==0)return
            if(present(screen))then
                point(:2)=screen
            else
                if(.not.prepare_camera(s,camera,empty))return
                point=project_vertex(camera,t%frame%point_to_world(t%anchor))
            end if
            bounds=workspace_view_bounds(s)
            x=max(nint(bounds(1)),min(nint(point(1)),nint(bounds(3))-t%dimensions%width()))
            y=max(nint(bounds(2)),min(nint(point(2))-t%dimensions%height()-15,nint(bounds(4))-t%dimensions%height()))
            current=t%dimensions%pos()
            if(current%x/=x.or.current%y/=y)call t%dimensions%move(x,y)
        end associate
    end subroutine

    logical function input_value(field,value) result(valid)
        type(QLineEdit),intent(in) :: field
        real(dp),intent(out) :: value
        character(:),allocatable :: text
        integer :: status,comma

        valid=.false.
        text=trim(adjustl(field%text()))
        if(len(text)==0.or.verify(text,'0123456789-+.,eEdD')/=0)return
        comma=index(text,',')
        if(comma>0)then
            text(comma:comma)='.'
            if(index(text,',')>0)return
        end if
        read(text,*,iostat=status,decimal='point')value
        if(status==0)valid=ieee_is_finite(value)
    end function

    subroutine begin_dimension_drag(event,data)
        type(QMouseEvent),intent(in) :: event
        class(*),optional,intent(inout) :: data
        type(viewport_camera) :: camera
        type(QPointF) :: cursor
        type(QPoint) :: point
        type(QRect) :: bounds
        integer :: i
        logical :: empty

        if(event%button()/=Qt_LeftButton)return
        select type(s=>data)
        type is(studio_t)
            associate(t=>s%tool)
                cursor=event%globalPosition()
                do i=1,t%dimension_count
                    point=t%dimension_label(i)%mapFromGlobal(QPoint(nint(cursor%x),nint(cursor%y)))
                    bounds=t%dimension_label(i)%rect()
                    if(.not.bounds%contains(point))cycle
                    if(.not.input_value(t%dimension_input(i),t%dimension_start))t%dimension_start=0
                    if(index(t%dimension_label(i)%text(),'°')>0)then
                        t%dimension_step=0.5_dp
                    else
                        if(.not.prepare_camera(s,camera,empty))return
                        t%dimension_step=display_length(1.0_dp/camera%scale,s%document%model_unit,t%unit)
                    end if
                    if(iand(event%modifiers(),Qt_ShiftModifier)/=0)t%dimension_step=t%dimension_step/10
                    t%dimension_drag=i
                    t%dimension_press=cursor%x
                    call t%dimension_input(i)%setFocus()
                    call event%accept()
                    return
                end do
            end associate
        end select
    end subroutine

    subroutine adjust_dimension(event,data)
        type(QMouseEvent),intent(in) :: event
        class(*),optional,intent(inout) :: data
        type(QPointF) :: cursor
        real(dp) :: value
        integer :: i

        if(iand(event%buttons(),Qt_LeftButton)==0)return
        select type(s=>data)
        type is(studio_t)
            associate(t=>s%tool)
                i=t%dimension_drag
                if(i==0.or.i>t%dimension_count)return
                cursor=event%globalPosition()
                value=t%dimension_start+(cursor%x-t%dimension_press)*t%dimension_step
                if(.not.ieee_is_finite(value))return
                call t%dimension_input(i)%setText(compact_scalar(value))
                call t%dimension_input(i)%setProperty('cursorPosition',0)
                call event%accept()
            end associate
        end select
    end subroutine

    subroutine end_dimension_drag(event,data)
        type(QMouseEvent),intent(in) :: event
        class(*),optional,intent(inout) :: data

        if(event%button()/=Qt_LeftButton)return
        select type(s=>data)
        type is(studio_t)
            associate(t=>s%tool)
                if(t%dimension_drag>0)call focus_exact_input(t%dimension_input(t%dimension_drag))
                t%dimension_drag=0
            end associate
            call event%accept()
        end select
    end subroutine

    subroutine edit_dimensions(data)
        class(*),optional,intent(inout) :: data
        real(dp) :: v(3),length,angle
        integer :: i,op
        select type(s=>data)
        type is(studio_t)
            associate(t=>s%tool)
                if(t%sync.or.t%dimension_count==0)return
                t%exact=.true.
                call t%prompt%setText(t%name//' · Enter dimensions')
                call clear_candidate(s)
                v=0
                do i=1,t%dimension_count
                    if(.not.input_value(t%dimension_input(i),v(i)))return
                end do
                op=t%command-primitive_command
                length=model_length(v(1),s%document%model_unit,t%unit)
                select case(op)
                case(line_shape)
                    if(length<=0)then
                        call t%prompt%setText(t%name//' · Length must be positive')
                        return
                    end if
                    angle=v(2)
                    t%point=t%anchor+length*[cosd(angle),sind(angle),0.0_dp]
                case(rectangle_shape,box_shape)
                    if(any(v(:2)==0).or.(op==box_shape.and.v(3)==0))then
                        call t%prompt%setText(t%name//' · Enter nonzero dimensions')
                        return
                    end if
                    t%point=t%anchor
                    t%point(:2)=t%anchor(:2)+model_length(v(:2),s%document%model_unit,t%unit)
                    t%amount=v(3)
                case(circle_shape,arc_shape,cylinder_shape,tube_shape)
                    if(length<=0)then
                        call t%prompt%setText(t%name//' · Radius must be positive')
                        return
                    end if
                    t%radius=length
                    select case(op)
                    case(circle_shape); t%amount=v(1)
                    case(arc_shape)
                        t%start_angle=v(2)
                        t%amount=v(3)
                    case(cylinder_shape); t%amount=v(2)
                    case default
                        if(v(2)<=v(1))then
                            call t%prompt%setText('Tube · Outer radius must exceed inner radius')
                            return
                        end if
                        t%outer=model_length(v(2),s%document%model_unit,t%unit)
                        t%amount=v(3)
                    end select
                case default
                    return
                end select
                call update_candidate(s)
                if(t%finish%isEnabled())call t%prompt%setText(t%name//' · Enter to apply')
            end associate
        end select
    end subroutine

    subroutine track_dimensions(s)
        type(studio_t),intent(inout) :: s
        real(dp) :: d(3),r,v(3)
        integer :: op,i,n
        associate(t=>s%tool)
            if(t%dimension_count==0.or.t%exact)return
            op=t%command-primitive_command
            d=display_length(t%point-t%anchor,s%document%model_unit,t%unit)
            r=norm2(d)
            v=0
            n=t%dimension_count
            select case(op)
            case(line_shape)
                v(1)=r
                if(r>0)v(2)=atan2d(d(2),d(1))
            case(rectangle_shape,box_shape)
                v=[d(1),d(2),t%amount]
                if(t%phase/=2)n=2
            case(circle_shape); v(1)=r
            case(arc_shape)
                v=[r,t%start_angle,t%amount]
                if(t%phase/=2)then
                    if(r>0)v(2)=atan2d(d(2),d(1))
                    v(3)=90
                end if
            case(cylinder_shape,tube_shape)
                v(1)=r
                n=1
                if(op==tube_shape.and.t%phase/=1)then
                    v(1)=display_length(t%radius,s%document%model_unit,t%unit)
                    v(2)=r
                    n=2
                end if
                if(t%phase==2)then
                    n=t%dimension_count
                    v(n)=t%amount
                end if
            case default
                return
            end select
            t%sync=.true.
            do i=1,n
                call t%dimension_input(i)%setText(number_text(v(i)))
                call t%dimension_input(i)%setProperty('cursorPosition',0)
            end do
            t%sync=.false.
        end associate
    end subroutine

    subroutine show_amount(s)
        type(studio_t),intent(inout) :: s
        s%tool%sync=.true.
        call s%tool%value%setText(number_text(s%tool%amount))
        s%tool%sync=.false.
    end subroutine

    subroutine typed_value(data)
        class(*),optional,intent(inout) :: data
        real(dp) :: value
        select type(s=>data)
        type is(studio_t)
            if(s%tool%command==0)return
            if(s%tool%sync)then
                call s%tool%value%setProperty('invalidInput',.false.)
                return
            end if
            if(input_value(s%tool%value,value))then
                call s%tool%value%setProperty('invalidInput',.false.)
                s%tool%amount=value
                call update_candidate(s)
                return
            end if
            call s%tool%value%setProperty('invalidInput',.true.)
            call clear_candidate(s)
        end select
    end subroutine

    subroutine clear_candidate(s)
        type(studio_t),intent(inout) :: s
        associate(t=>s%tool)
            if(allocated(t%feature_draft))deallocate(t%feature_draft)
            if(allocated(t%candidate%geometry))deallocate(t%candidate%geometry)
            if(allocated(t%grid%points))deallocate(t%grid%points)
            call t%finish%setEnabled(.false.)
            if(canvas_feature(t%command))then
                call s%surface%QtfWidget%update()
            else
                call s%surface%update()
            end if
        end associate
    end subroutine

    subroutine update_candidate(s)
        type(studio_t),intent(inout) :: s
        type(studio_native_patch) :: candidate
        real(rk),allocatable :: xyz(:,:),controls(:,:)
        real(rk) :: origin(3),values(3)
        integer :: op,n,kind,primitive
        logical :: complete
        character(:),allocatable :: error
        if(.not.construction_current(s))then
            call cancel_canvas_construction(s)
            return
        end if
        associate(t=>s%tool)
            if(canvas_feature(t%command))then
                call update_feature(s)
                return
            end if
            call clear_candidate(s)
            n=size(t%sources)
            complete=.true.
            if(t%command>=construction_command)then
                if(n==0)return
                op=t%command-construction_command+1
                select case(op)
                case(extrude_operation)
                    values=t%direction*model_length(t%amount,s%document%model_unit,t%unit)
                    call publish_selected_construction(op,t%sources,t%name,kind,error,vector=values,catalog=s%document%patches,candidate=candidate)
                case(revolve_operation)
                    call publish_selected_construction(op,t%sources,t%name,kind,error,vector=t%direction,axis_point=t%frame%origin, &
                        angle_degrees=t%amount,catalog=s%document%patches,candidate=candidate)
                case(sweep_operation)
                    if(n/=2)return
                    call publish_selected_construction(op,t%sources(:1),t%name,kind,error,spine=t%sources(2),catalog=s%document%patches,candidate=candidate)
                case(loft_operation)
                    if(n<2)return
                    call publish_selected_construction(op,t%sources,t%name,kind,error,match_sections=.true.,catalog=s%document%patches,candidate=candidate)
                case default
                    return
                end select
            else
                op=t%command-primitive_command
                primitive=op
                origin=t%anchor
                values=0
                select case(op)
                case(point_shape)
                    origin=t%point
                case(line_shape)
                    values=t%point
                case(circle_shape)
                    values(1)=model_length(t%amount,s%document%model_unit,t%unit)
                case(arc_shape,cylinder_shape,tube_shape)
                    complete=t%phase==2.or.t%exact
                    if(.not.complete)then
                        primitive=circle_shape
                        values(1)=norm2(t%point-t%anchor)
                    else if(op==arc_shape)then
                        values=[t%radius,t%start_angle,t%amount]
                    else
                        values(1)=t%radius
                        values(2)=model_length(t%amount,s%document%model_unit,t%unit)
                        origin(3)=min(0.0_rk,values(2))
                        values(2)=abs(values(2))
                        if(op==tube_shape)values=[t%radius,t%outer,values(2)]
                    end if
                case(rectangle_shape,box_shape)
                    origin(:2)=min(t%point(:2),t%anchor(:2))
                    values(:2)=abs(t%point(:2)-t%anchor(:2))
                    if(op==box_shape)then
                        complete=t%phase==2.or.t%exact
                        if(.not.complete)primitive=rectangle_shape
                        values(3)=model_length(t%amount,s%document%model_unit,t%unit)
                        origin(3)=min(0.0_rk,values(3))
                        values(3)=abs(values(3))
                    end if
                case default
                    return
                end select
                call stage_studio_primitive(primitive,origin,values,candidate,error,frame=t%frame)
            end if
            if(len(error)>0)then
                call s%status%showMessage(error,2500)
                return
            end if
            t%kind=native_patch_kind(candidate%geometry)
            t%grid%counts=1
            t%grid%counts(:t%kind)=merge(41,9,t%kind==1)
            if(t%command==primitive_command+point_shape)t%grid%counts=1
            if(.not.sample_patch_geometry(candidate%geometry,t%grid%counts,xyz,controls))return
            allocate(t%grid%points(3,size(xyz,1)),source=0.0_dp)
            t%grid%points(:size(xyz,2),:)=transpose(xyz)
            if(complete)call move_alloc(candidate%geometry,t%candidate%geometry)
            call t%finish%setEnabled(complete)
            call s%surface%update()
        end associate
    end subroutine

    logical function plane_position(s,x,y,point) result(ok)
        type(studio_t),intent(in) :: s
        real(dp),intent(in) :: x,y
        real(dp),intent(out) :: point(3)
        type(viewport_camera) :: camera
        real(dp) :: world(3),ray(3),normal(3),cosine
        logical :: empty
        ok=prepare_camera(s,camera,empty)
        if(.not.ok)return
        normal=s%tool%frame%axes(:,3)
        ray=camera%basis(3,:)
        cosine=dot_product(normal,ray)
        ok=abs(cosine)>sqrt(epsilon(cosine))
        if(.not.ok)return
        world=camera%center+matmul(transpose(camera%basis(:2,:)),([x,y]-camera%screen)/camera%scale)
        world=world+ray*(dot_product(s%tool%frame%origin-world,normal)/cosine)
        point=s%tool%frame%point_to_local(world)
        point(3)=0
        if(s%snap_enabled.and.s%snap_target==grid_snap.and.s%grid_spacing>0)point(:2)=anint(point(:2)/s%grid_spacing)*s%grid_spacing
    end function

    subroutine construction_click(s,x,y)
        type(studio_t),intent(inout),target :: s
        real(dp),intent(in) :: x,y
        type(selection_target_t) :: target
        real(dp) :: point(3)
        integer :: op,kind,id,feature,item
        real(dp) :: radius
        associate(t=>s%tool)
            if(.not.construction_current(s))then
                call cancel_canvas_construction(s)
                return
            end if
            if(canvas_feature(t%command))then
                call press_feature(s,x,y)
                return
            end if
            if(t%command>=construction_command)then
                op=t%command-construction_command+1
                if(size(t%sources)==0.or.op==sweep_operation.or.op==loft_operation)then
                    call pick_scene_patch(s,x,y,kind,id,feature,item)
                    if(kind==0)return
                    target=selection_target_t(selection_patch,id,kind)
                    if(kind==3.or.s%feature_pick_mode==pick_edge)then
                        target%feature=feature
                        target%item=item
                    end if
                    call add_profile(s,target)
                else
                    t%drag=.true.
                    t%press=[x,y]
                    t%start_amount=t%amount
                end if
                return
            end if
            op=t%command-primitive_command
            if(t%phase==2.or.t%exact)then
                call finish_canvas_construction(s)
                return
            end if
            if(.not.plane_position(s,x,y,point))then
                call s%status%showMessage('Orbit the view to see the working plane.',3500)
                return
            end if
            t%point=point
            if(t%phase==0)then
                t%anchor=point
                t%phase=1
                if(op==box_shape.or.op==rectangle_shape)then
                    call t%prompt%setText(t%name//' · Pick opposite corner')
                else
                    call t%prompt%setText(t%name//' · Pick second point')
                end if
                if(any(op==[circle_shape,arc_shape,cylinder_shape]))call t%prompt%setText(t%name//' · Pick radius')
                if(op==tube_shape)call t%prompt%setText('Tube · Pick inner radius')
                if(op/=point_shape)then
                    call t%value%hide()
                    call open_dimensions(s,op,x,y)
                    return
                end if
            else if(any(op==[box_shape,arc_shape,cylinder_shape,tube_shape]))then
                radius=norm2(point-t%anchor)
                if(op==box_shape)then
                    if(any(point(:2)==t%anchor(:2)))return
                else
                    if(radius<=0)return
                    if(op==tube_shape.and.t%phase==1)then
                        t%radius=radius
                        t%phase=3
                        call t%prompt%setText('Tube · Pick outer radius')
                        return
                    end if
                    if(op==tube_shape)then
                        if(radius<=t%radius)then
                            call s%status%showMessage('Pick an outer radius larger than the inner radius.',3000)
                            return
                        end if
                        t%outer=radius
                    else
                        t%radius=radius
                    end if
                end if
                t%phase=2
                t%press=[x,y]
                t%start_amount=0
                t%amount=1
                call t%prompt%setText(t%name//' · '//length_caption('Height',t%unit))
                call t%value%setAccessibleName('Height')
                if(op==arc_shape)then
                    t%start_angle=atan2d(point(2)-t%anchor(2),point(1)-t%anchor(1))
                    t%amount=90
                    call t%prompt%setText('Arc · Sweep (°)')
                    call t%value%setAccessibleName('Sweep angle')
                end if
                call show_amount(s)
                call track_dimensions(s)
                call update_candidate(s)
                return
            else if(op==circle_shape)then
                t%amount=display_length(norm2(point-t%anchor),s%document%model_unit,t%unit)
            end if
            call update_candidate(s)
            call finish_canvas_construction(s)
        end associate
    end subroutine

    subroutine construction_move(s,x,y)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: x,y
        type(viewport_camera) :: camera
        real(dp) :: point(3),axis(2),delta(2),distance,center(3),offset(2),angle
        logical :: empty
        associate(t=>s%tool)
            if(canvas_feature(t%command))then
                if(construction_current(s))call move_feature(s,x,y)
                return
            end if
            if(t%exact)return
            if(t%drag.or.t%phase==2)then
                if(.not.prepare_camera(s,camera,empty))return
                delta=[x,y]-t%press
                if(t%command==primitive_command+arc_shape)then
                    if(.not.plane_position(s,x,y,point))return
                    if(norm2(point-t%anchor)<=epsilon(distance))return
                    angle=atan2d(point(2)-t%anchor(2),point(1)-t%anchor(1))-t%start_angle
                    t%amount=angle+360*anint((t%amount-angle)/360)
                    t%amount=max(-360.0_dp,min(360.0_dp,t%amount))
                else if(t%command==construction_command+revolve_operation-1)then
                    center=project_vertex(camera,t%frame%origin)
                    axis=t%press-center(:2)
                    offset=[x,y]-center(:2)
                    if(min(norm2(axis),norm2(offset))<3)return
                    angle=t%start_amount+atan2d(axis(2)*offset(1)-axis(1)*offset(2),dot_product(axis,offset))
                    t%amount=angle+360*anint((t%amount-angle)/360)
                else
                    axis=matmul(camera%basis(:2,:),t%direction)
                    distance=-delta(2)/camera%scale
                    if(norm2(axis)>0.18_dp)distance=dot_product(delta,axis)/(sum(axis**2)*camera%scale)
                    t%amount=t%start_amount+display_length(distance,s%document%model_unit,t%unit)
                end if
                call show_amount(s)
            else
                if(t%command>=construction_command.or.t%phase==0)return
                if(.not.plane_position(s,x,y,point))return
                if(all(t%point==point))return
                t%point=point
                if(t%command==primitive_command+circle_shape)then
                    t%amount=display_length(norm2(point-t%anchor),s%document%model_unit,t%unit)
                    call show_amount(s)
                end if
            end if
            call track_dimensions(s)
            call update_candidate(s)
        end associate
    end subroutine

    subroutine construction_release(s,x,y)
        type(studio_t),intent(inout),target :: s
        real(dp),intent(in) :: x,y
        if(.not.s%tool%drag)return
        if(norm2([x,y]-s%tool%press)>=3)then
            call construction_move(s,x,y)
            call finish_canvas_construction(s)
        end if
        s%tool%drag=.false.
    end subroutine

    subroutine finish_click(data)
        class(*),optional,intent(inout) :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        call finish_canvas_construction(s)
    end subroutine

    subroutine finish_canvas_construction(s)
        type(studio_t),intent(inout),target :: s
        type(construction_draft),allocatable :: feature
        type(studio_native_patch) :: patches(1)
        integer :: kind,id
        character(:),allocatable :: error,name
        associate(t=>s%tool)
            if(t%command==0)return
            if(.not.construction_current(s))then
                call cancel_canvas_construction(s)
                return
            end if
            if(canvas_feature(t%command))then
                if(.not.allocated(t%feature_draft))return
                call move_alloc(t%feature_draft,feature)
                call publish_feature(s,feature,error)
                if(len(error)>0)call s%status%showMessage(error,5000,warning=.true.)
                call cancel_canvas_construction(s)
                return
            end if
            if(.not.allocated(t%candidate%geometry))return
            name=t%name//' '//integer_text(1+single_patch_count(t%kind,catalog=s%document%patches))
            call move_alloc(t%candidate%geometry,patches(1)%geometry)
            call publish_native_patches(patches,[name],kind,id,error,operation=t%name,catalog=s%document%patches)
            if(len(error)>0)then
                call s%status%showMessage(error,5000,warning=.true.)
                call clear_candidate(s)
                return
            end if
            call cancel_canvas_construction(s)
            call show_result(s,kind)
        end associate
    end subroutine
end module studio_canvas_construction

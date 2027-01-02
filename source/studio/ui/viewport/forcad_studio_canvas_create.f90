module forcad_studio_canvas_create
    use forcad_render, only: camera_t => camera
    use qt, only: QWidget, QPoint, QVBoxLayout, QComboBox, QHBoxLayout, QLabel, QLineEdit, QPushButton, QSpinBox, QShortcut, &
        Qt_WidgetWithChildrenShortcut, QSizePolicy_Maximum, QSizePolicy_Preferred, QtfEventFilter, QMouseEvent, QPointF, QRect, &
        Qt_SizeHorCursor, Qt_LeftButton, Qt_ShiftModifier
    use forcad_studio_icons, only: line_icon,icon_bounding_edge,icon_bounding_face
    use forcad_studio_tool_style, only: tool_row,tool_field,exit_construction
    use forcad_studio_status_hints, only: set_status_hint
    use forcad_studio_parameter_editor, only: focus_exact_input
    use forcad_studio_state, only: studio_t,dp,callback_workspace,sync_tool_row
    use forcad_core, only: frame_t => frame, rk
    use forcad_studio_core_transforms, only: studio_native_patch, native_patch_kind
    use forcad_studio_core_primitives, only: stage_studio_primitive, primitive_names, point_shape, line_shape, circle_shape, &
        arc_shape, cylinder_shape, tube_shape, rectangle_shape, box_shape
    use forcad_studio_core_data, only: sample_patch_geometry
    use forcad_studio_core_create, only: extrude_operation, revolve_operation, sweep_operation, loft_operation
    use forcad_studio_construction, only: linked_sections,construction_names,construction_normal,publish_selected_construction,profile_dimension,selected_coordinate_frame,next_primitive_name
    use forcad_studio_dimensions, only: dimension_edit,resolve_fields
    use forcad_studio_parametric, only: create_design_patch,profile_dimension_input,primitive_fields
    use forcad_studio_patterns,only: pattern_parameter_value
    use forcad_studio_commands, only: linear_pattern_command, circular_pattern_command, primitive_command, construction_command, &
        mirror_command, fillet_command, grid_snap
    use forcad_studio_selection, only: selection_target_t,selection_patch,pick_edge
    use forcad_studio_viewport_camera, only: prepare_camera
    use forcad_studio_canvas_features,only: canvas_feature,start_feature,update_feature,press_feature,move_feature,pick_reference
    use forcad_studio_create_draft,only: construction_draft
    use fordebug, only: debug
    use forcad_studio_diagnostics,only: show_studio_diagnostic,clear_studio_diagnostic
    use forcad_studio_patch_groups,only: extend_assembly_face,publish_assembly_extension
    use forcad_studio_create_controls,only: build_parameters,setup_parameters,profile_added,read_profile_settings, &
        input_value,profile_settings,resize_construction,set_frame_label
    use forcad_studio_canvas_controls,only: hide_control_fields
    use forcad_studio_viewport_scene, only: pick_scene_patch
    use forcad_studio_edit_history, only: document_undo_stamp
    use forcad_studio_units, only: radians_per_degree, model_length,display_length,length_caption
    use forcad_studio_labels, only: number_text,integer_text,compact_scalar
    use forcad_studio_signals, only: connect_notification
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none(type,external)
    private
    public :: focus_exact_input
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
    procedure(workspace_action),pointer :: show_result=>null()
contains
    subroutine build_construction_bar(s,layout,parent,created,writer)
        type(studio_t),intent(inout),target :: s
        type(QVBoxLayout),intent(inout) :: layout
        type(QWidget),intent(in) :: parent
        procedure(workspace_action) :: created
        procedure(feature_writer) :: writer
        type(QHBoxLayout) :: row
        type(QHBoxLayout) :: fields,identity
        type(QLabel) :: label
        character(*),parameter :: xyz='XYZ'
        integer :: i
        type(QPushButton) :: dismiss
        character(6),parameter :: keys(2)=[character(6)::'Return','Enter']
        type(QShortcut) :: escape,finish
        type(QtfEventFilter) :: events
        publish_feature=>writer
        show_result=>created
        associate(t=>s%tool)
            t%bar=QWidget(parent)
            call t%bar%setObjectName('studioLiveConstruction')
            escape=QShortcut('Esc',t%bar)
            call escape%setContext(Qt_WidgetWithChildrenShortcut)
            call escape%activated%connect(cancel_click,s)
            do i=1,size(keys)
                finish=QShortcut(trim(keys(i)),t%bar)
                call finish%setContext(Qt_WidgetWithChildrenShortcut)
                call finish%activated%connect(finish_click,s%callback)
            end do
            call t%bar%setProperty('liveTool',.true.)
            row=QHBoxLayout(t%bar)
            call tool_row(row)
            t%prompt=QLabel('')
            call t%prompt%setObjectName('studioToolCaption')
            t%value=QLineEdit(parent=t%bar)
            call t%value%setObjectName('studioConstructionValue')
            call tool_field(t%value)
            dismiss=QPushButton('',t%bar)
            call dismiss%setAccessibleName('Exit tool')
            call set_status_hint(dismiss,'Exit tool · Esc')
            t%identity=QWidget(t%bar)
            call t%identity%setSizePolicy(QSizePolicy_Maximum,QSizePolicy_Preferred)
            identity=QHBoxLayout(t%identity)
            call identity%setContentsMargins(0,0,0,0)
            call identity%setSpacing(4)
            t%shape=QComboBox(t%identity)
            call t%shape%setAccessibleName('Shape')
            do i=1,size(primitive_names)
                select case(i)
                case(cylinder_shape)
                    call t%shape%addItem('Cylinder')
                case(tube_shape)
                    call t%shape%addItem('Tube')
                case default
                    call t%shape%addItem(trim(primitive_names(i)))
                end select
            end do
            call t%shape%currentIndexChanged%connect(change_shape,s)
            call identity%addWidget(t%shape)
            t%object_name=QLineEdit(parent=t%identity)
            call t%object_name%setObjectName('studioPrimitiveName')
            call t%object_name%setAccessibleName('Object name')
            call set_status_hint(t%object_name,'Object name · Enter to finish')
            call t%object_name%setMaximumWidth(132)
            call t%object_name%returnPressed%connect(finish_click,s%callback)
            call connect_notification(t%object_name%textChanged,name_changed,s)
            call identity%addWidget(t%object_name)
            t%frame_label=QLabel('',t%identity)
            call t%frame_label%setProperty('textFormat',0)
            call t%frame_label%setProperty('dialogRole','detail')
            call identity%addWidget(t%frame_label)
            t%plane=QComboBox(t%identity)
            call t%plane%setAccessibleName('Placement plane')
            call t%plane%setObjectName('studioPrimitivePlacement')
            call t%plane%currentIndexChanged%connect(change_plane,s)
            call identity%addWidget(t%plane)
            t%line_mode=QComboBox(t%identity)
            call t%line_mode%setAccessibleName('Line definition')
            call set_status_hint(t%line_mode,'Define the line by length and angle or by the XYZ coordinates of its end point')
            call t%line_mode%addItem('Polar')
            call t%line_mode%addItem('XYZ')
            call t%line_mode%currentIndexChanged%connect(change_line_mode,s)
            call identity%addWidget(t%line_mode)
            call row%addWidget(t%identity)
            call row%addWidget(t%prompt)
            t%spacing=QComboBox(t%bar)
            call t%spacing%setAccessibleName('Pattern spacing')
            call t%spacing%setMinimumWidth(102)
            call row%addWidget(t%spacing)
            call connect_notification(t%spacing%currentIndexChanged,parameters_changed,s)
            call row%addWidget(t%value)
            t%profile_pick=QComboBox(t%bar)
            call t%profile_pick%setMinimumWidth(104)
            call t%profile_pick%setMaximumWidth(140)
            call t%profile_pick%setAccessibleName('Choose a profile by name')
            call set_status_hint(t%profile_pick,'Choose by name or pick in the viewport')
            call row%addWidget(t%profile_pick)
            call t%profile_pick%currentIndexChanged%connect(pick_named_profile,s)
            t%copies_label=QLabel('Copies')
            t%copies=QSpinBox(t%bar)
            call t%copies%setRange(1,huge(1)-1)
            call t%copies%setFixedWidth(60)
            call t%copies%setAccessibleName('Additional copies')
            call set_status_hint(t%copies,'Number of copies in addition to the source')
            call row%addWidget(t%copies_label)
            call row%addWidget(t%copies)
            call build_parameters(s,row,parameters_changed,finish_click)
            call t%pick_points%clicked%connect(pick_points_click,s)
            call t%reference%clicked%connect(reference_click,s)
            call t%copies%valueChanged%connect(copies_changed,s)
            call t%value%returnPressed%connect(finish_click,s%callback)
            call connect_notification(t%value%textChanged,typed_value,s)
            call dismiss%clicked%connect(cancel_click,s)
            t%dimensions=QWidget(t%bar)
            fields=QHBoxLayout(t%dimensions)
            call fields%setContentsMargins(0,0,0,0)
            call fields%setSpacing(3)
            t%origin_label=QLabel('',t%dimensions)
            call fields%addWidget(t%origin_label)
            do i=1,3
                label=QLabel(xyz(i:i),t%dimensions)
                call label%setProperty('dialogRole','detail')
                call fields%addWidget(label)
                t%coordinates(i)=QLineEdit(parent=t%dimensions)
                call t%coordinates(i)%setObjectName('studioPrimitiveOrigin'//xyz(i:i))
                call t%coordinates(i)%setAccessibleName('Origin '//xyz(i:i))
                call set_status_hint(t%coordinates(i),'Working frame coordinate · Enter to finish')
                call tool_field(t%coordinates(i))
                call fields%addWidget(t%coordinates(i),1)
                call connect_notification(t%coordinates(i)%textChanged,edit_origin,s)
                call t%coordinates(i)%returnPressed%connect(finish_click,s%callback)
            end do
            do i=1,3
                t%dimension_label(i)=QLabel('')
                call t%dimension_label(i)%setCursor(Qt_SizeHorCursor)
                call set_status_hint(t%dimension_label(i),'Drag left or right to adjust · Hold Shift for finer steps')
                events=QtfEventFilter(t%dimension_label(i))
                call events%mousePressEvent%connect(begin_dimension_drag,s)
                call events%mouseMoveEvent%connect(adjust_dimension,s)
                call events%mouseReleaseEvent%connect(end_dimension_drag,s%callback)
                t%dimension_input(i)=QLineEdit(parent=t%dimensions)
                call tool_field(t%dimension_input(i))
                call t%dimension_input(i)%setObjectName('studioPrimitiveValue'//integer_text(i))
                call set_status_hint(t%dimension_input(i),'Value, Width = 20 or 2 * Width · Enter to create · Esc to exit')
                call fields%addWidget(t%dimension_label(i))
                call fields%addWidget(t%dimension_input(i),1)
                call connect_notification(t%dimension_input(i)%textChanged,edit_dimensions,s)
                call t%dimension_input(i)%returnPressed%connect(finish_click,s%callback)
            end do
            call row%addWidget(t%dimensions)
            call row%addStretch()
            call s%strip%add_exit(dismiss,exit_construction)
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
            s%tool%points_needed=0
            s%tool%picking_reference=.true.
            if(s%tool%command==mirror_command)then
                call s%status%showMessage('Pick a planar face for the mirror plane.',4000)
            else
                call s%status%showMessage('Pick a straight edge for the direction.',4000)
            end if
            call s%surface%setFocus()
        end select
    end subroutine

    subroutine pick_points_click(data)
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            s%tool%picking_reference=.true.
            s%tool%point_count=0
            s%tool%points_needed=merge(3,2,s%tool%command==mirror_command)
            call s%status%showMessage('Pick the first vertex.',4000)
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
            call clear_studio_diagnostic(s,'construct')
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
            if(allocated(t%section_maps))deallocate(t%section_maps,t%section_values)
            if(allocated(t%assembly_ids))deallocate(t%assembly_ids)
            if(allocated(t%profile_choices))deallocate(t%profile_choices)
            if(allocated(t%sources))deallocate(t%sources)
            if(allocated(t%grid%points))deallocate(t%grid%points)
            if(allocated(t%candidate%geometry))deallocate(t%candidate%geometry)
            t%extension_group=0
            t%ready=.false.
            call sync_tool_row(s)
        end associate
    end subroutine

    subroutine cancel_click(data)
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            call cancel_canvas_construction(s)
        end select
    end subroutine

    subroutine start_canvas_construction(s,command,unit)
        type(studio_t),intent(inout),target :: s
        integer,intent(in) :: command,unit
        type(frame_t) :: frame
        integer :: op,i
        if(s%tool%bar%isNull())return
        if(allocated(s%deformation%draft))then
            call s%status%showMessage('Finish the current edit first.',3500)
            return
        end if
        if(command<construction_command)then
            if(command<primitive_command.or.command>primitive_command+size(primitive_names))return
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
            t%ready=.false.
            call t%value%hide()
            call t%value%setEnabled(.true.)
            call t%copies%hide()
            call t%copies_label%hide()
            call t%spacing%hide()
            t%picking_reference=.false.
            t%points_needed=0
            call t%reference%hide()
            call t%pick_points%hide()
            call t%profile_pick%hide()
            call t%place_xy%hide()
            call t%reference%setAccessibleName(merge('Pick face','Pick edge',command==mirror_command))
            call t%reference%setIcon(line_icon(merge(icon_bounding_face,icon_bounding_edge,command==mirror_command)))
            if(command==mirror_command)then
                call set_status_hint(t%reference,'Pick a planar face for the mirror plane')
                call t%pick_points%setAccessibleName('Pick three points')
                call set_status_hint(t%pick_points,'Pick three vertices for the mirror plane')
            else
                call set_status_hint(t%reference,'Pick a straight edge for the direction')
                call t%pick_points%setAccessibleName('Pick two points')
                call set_status_hint(t%pick_points,'Pick two vertices for the direction')
            end if
            if(command>=construction_command)call sync_tool_row(s)
            call t%identity%setVisible(command<mirror_command.or.command>=fillet_command)
            call t%shape%setVisible(command<construction_command)
            call t%frame_label%setVisible(command<construction_command)
            call t%prompt%setVisible(command>=construction_command)
            if(command>=construction_command)then
                call t%object_name%setMinimumWidth(74)
                call t%plane%hide()
                call t%line_mode%hide()
            end if
            call t%parameters%setVisible(command>=construction_command)
            if(command>=construction_command)call setup_parameters(s)
            if(canvas_feature(command))then
                call start_feature(s)
            else if(command>=construction_command)then
                op=command-construction_command+1
                t%name=trim(construction_names(op))
                t%sync=.true.
                call t%object_name%setText(next_primitive_name(t%name,s%document%patches))
                call t%object_name%setProperty('cursorPosition',0)
                t%sync=.false.
                call set_status_hint(t%value,'Value or formula for a linked profile · Enter to finish · Esc to exit')
                do i=1,s%selection%count()
                    call add_profile(s,s%selection%at(i))
                end do
            else
                op=max(1,command-primitive_command)
                call start_shape(s,op)
            end if
            call s%surface%setFocus()
        end associate
    end subroutine

    subroutine parameters_changed(data)
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            if(s%tool%sync.or.s%tool%command<construction_command)return
            call update_candidate(s)
        end select
    end subroutine

    subroutine pick_named_profile(index,data)
        integer,intent(in) :: index
        class(*),optional,intent(inout) :: data
        type(selection_target_t) :: target
        integer :: n
        select type(s=>data)
        type is(studio_t)
            associate(t=>s%tool)
                if(t%sync.or.index<=0.or..not.allocated(t%profile_choices))return
                if(.not.construction_current(s))then
                    call cancel_canvas_construction(s)
                    return
                end if
                target=t%profile_choices(index)
                n=size(t%sources)
                call t%profile_pick%setCurrentIndex(0)
                call add_profile(s,target)
                if(size(t%sources)==n)call s%status%showMessage('Choose a different profile of the required dimension.',3000)
            end associate
        end select
    end subroutine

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
                    call t%prompt%setText(length_caption('Distance',t%unit))
                else
                    t%amount=90
                    call t%prompt%setText('Angle °')
                end if
                call t%value%setAccessibleName(t%prompt%text())
                call t%value%show()
                call show_amount(s)
            case(sweep_operation,loft_operation)
                continue
            case default
                return
            end select
            call profile_added(s)
            call update_candidate(s)
            if(t%ready.and.any(op==[sweep_operation,loft_operation]))then
                call s%status%showMessage('Click empty space or press Enter to finish',4000,record=.false.)
            end if
        end associate
    end subroutine

    subroutine start_shape(s,op)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: op
        integer :: i
        type(frame_t) :: base
        logical :: ready

        associate(t=>s%tool)
            t%sync=.true.
            t%command=primitive_command+op
            t%name=trim(t%shape%itemText(op-1))
            t%phase=0
            t%dimension_drag=0
            t%exact=.false.
            t%amount=0
            t%point=0
            t%anchor=0
            call t%shape%setCurrentIndex(op-1)
            call t%object_name%setText(next_primitive_name(t%name,s%document%patches))
            call t%object_name%setProperty('cursorPosition',0)
            base=s%document%frames%current()
            t%frame=base%on_plane(s%grid_plane)
            t%direction=t%frame%axes(:,3)
            call set_frame_label(t%frame_label,s%document%frames%name_at(s%document%frames%active))
            call set_status_hint(t%plane,'Placement plane in '//t%frame_label%accessibleName())
            call t%plane%clear()
            call t%plane%addItem('XY')
            call t%plane%addItem('XZ')
            call t%plane%addItem('YZ')
            call t%plane%addItem('ZX')
            if(s%selection%count()>0.and.s%selection%count()<=3)then
                call selected_coordinate_frame(s%selection%items(),t%picked_plane,ready,s%document%patches)
                if(ready)call t%plane%addItem('Selection')
            end if
            call t%plane%setCurrentIndex(s%grid_plane-1)
            call t%plane%setVisible(op/=point_shape)
            call t%line_mode%setVisible(op==line_shape)
            call t%line_mode%setCurrentIndex(0)
            do i=1,3
                call t%coordinates(i)%setText('0')
            end do
            call configure_dimensions(s,op)
            call sync_tool_row(s)
            t%sync=.false.
            call edit_dimensions(s)
            t%exact=.false.
            select case(op)
            case(circle_shape,arc_shape,cylinder_shape,tube_shape)
                call s%status%showMessage('Pick center',3500,record=.false.)
            case(box_shape,rectangle_shape)
                call s%status%showMessage('Pick the first corner or enter dimensions and press Enter',4000,record=.false.)
            case(point_shape)
                call s%status%showMessage('Pick position',3500,record=.false.)
            case default
                call s%status%showMessage('Pick first point',3500,record=.false.)
            end select
        end associate
    end subroutine

    subroutine change_shape(index,data)
        integer,intent(in) :: index
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            if(.not.s%tool%sync.and.index>=0.and.s%tool%command>=primitive_command.and.s%tool%command<construction_command)then
                call start_shape(s,index+1)
            end if
        end select
    end subroutine

    subroutine name_changed(data)
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            associate(t=>s%tool)
                if(t%sync.or.t%command<primitive_command)return
                if(t%command>=fillet_command)then
                    call update_feature(s)
                    return
                end if
                t%ready=allocated(t%candidate%geometry).and.len_trim(t%object_name%text())>0
            end associate
        end select
    end subroutine

    subroutine change_plane(index,data)
        integer,intent(in) :: index
        class(*),optional,intent(inout) :: data
        type(frame_t) :: base

        select type(s=>data)
        type is(studio_t)
            associate(t=>s%tool)
                if(t%sync.or.index<0.or.t%command<primitive_command.or.t%command>=construction_command)return
                base=s%document%frames%current()
                select case(index)
                case(0:2)
                    t%frame=base%on_plane(index+1)
                case(3)
                    t%frame=base
                    t%frame%axes=base%axes(:,[3,1,2])
                case(4)
                    t%frame=t%picked_plane
                    call show_origin(s,t%picked_plane%origin)
                case default
                    return
                end select
                t%direction=t%frame%axes(:,3)
                call resize_construction(s)
                call edit_origin(s)
            end associate
        end select
    end subroutine

    subroutine show_origin(s,point)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: point(3)
        type(frame_t) :: base
        real(dp) :: local(3)
        integer :: i

        base=s%document%frames%current()
        local=display_length(base%point_to_local(point),s%document%model_unit,s%tool%unit)
        s%tool%sync=.true.
        do i=1,3
            call s%tool%coordinates(i)%setText(number_text(local(i)))
            call s%tool%coordinates(i)%setProperty('cursorPosition',0)
        end do
        s%tool%sync=.false.
    end subroutine

    subroutine change_line_mode(index,data)
        integer,intent(in) :: index
        class(*),optional,intent(inout) :: data

        select type(s=>data)
        type is(studio_t)
            associate(t=>s%tool)
                if(t%sync.or.index<0.or.t%command/=primitive_command+line_shape)return
                t%sync=.true.
                call configure_dimensions(s,line_shape)
                t%sync=.false.
                t%exact=.false.
                call track_dimensions(s)
                call edit_dimensions(s)
            end associate
        end select
    end subroutine

    subroutine configure_dimensions(s,op)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: op
        character(10) :: names(3),origin
        real(dp) :: defaults(3)
        integer :: i
        call primitive_fields(op,s%tool%line_mode%currentIndex()==1,names,origin,defaults)
        associate(t=>s%tool)
            call t%origin_label%setAccessibleName(length_caption(trim(origin),t%unit))
            call set_status_hint(t%origin_label,trim(origin)//' in '//t%frame_label%accessibleName())
            t%dimension_count=count(names/='')
            do i=1,3
                call t%dimension_input(i)%setVisible(i<=t%dimension_count)
                call t%dimension_label(i)%setVisible(i<=t%dimension_count)
                if(i>t%dimension_count)cycle
                call t%dimension_label(i)%setText(trim(names(i)))
                if(op==line_shape.and.t%line_mode%currentIndex()==1.and.i>1)call t%dimension_label(i)%setText(names(i)(5:5))
                call t%dimension_label(i)%setAccessibleName(trim(names(i)))
                call t%dimension_input(i)%setAccessibleName(trim(names(i)))
                call t%dimension_input(i)%setText(number_text(defaults(i)))
            end do
            call resize_construction(s)
            call t%dimensions%show()
        end associate
    end subroutine

    subroutine begin_dimension_drag(event,data)
        type(QMouseEvent),intent(in) :: event
        class(*),optional,intent(inout) :: data
        type(camera_t) :: camera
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
                    if(.not.input_value(t%dimension_input(i),t%dimension_start))then
                        call focus_exact_input(t%dimension_input(i))
                        return
                    end if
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

        type(QPointF) :: position
        type(studio_t),pointer :: s
        if(event%button()/=Qt_LeftButton)return
        position=event%globalPosition()
        s=>callback_workspace(data)
        if(.not.associated(s))return
        associate(t=>s%tool)
            if(t%dimension_drag<=0)return
            if(t%ready.and.abs(position%x-t%dimension_press)>=3)then
                call finish_canvas_construction(s)
            else
                call focus_exact_input(t%dimension_input(t%dimension_drag))
                t%dimension_drag=0
            end if
        end associate
        call event%accept()
    end subroutine

    subroutine edit_origin(data)
        class(*),optional,intent(inout) :: data
        logical :: exact
        select type(s=>data)
        type is(studio_t)
            if(s%tool%sync)return
            exact=s%tool%exact
            call edit_dimensions(s)
            s%tool%exact=exact
        end select
    end subroutine

    ! Changing the model unit reinterprets existing coordinates. Keep the
    ! original rules intact and allow independent numeric construction.
    logical function design_units_match(s) result(ok)
        type(studio_t),intent(in) :: s
        ok=.true.
        if(.not.allocated(s%document%patches%design))return
        associate(d=>s%document%patches%design)
            if(d%model%feature_count()>0)ok=d%unit==s%document%model_unit
        end associate
    end function

    ! Parse named inputs as one group so
    ! Width = 20 and Length = 2*Width work in either field order.
    subroutine primitive_inputs(s,op,edit,v,error)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: op
        type(dimension_edit),intent(out) :: edit
        real(dp),intent(out) :: v(3)
        character(:),allocatable,intent(out) :: error
        character(16) :: labels(3)
        character(:),allocatable :: text(:)
        type(frame_t) :: base
        integer :: i,n,m
        real(dp) :: x,origin(3)
        logical :: positive

        error=''
        v=0
        associate(t=>s%tool,d=>s%document)
            n=t%dimension_count
            if(n==0)return
            if(.not.design_units_match(s))then
                do i=1,n
                    if(input_value(t%dimension_input(i),v(i)))cycle
                    error='Restore the original model units to use formulas, or enter numbers for independent geometry.'
                    return
                end do
                return
            end if
            edit%shape=op
            select case(op)
            case(line_shape,arc_shape,circle_shape)
                edit%kind=1
            case(rectangle_shape,cylinder_shape)
                edit%kind=2
            case(box_shape,tube_shape)
                edit%kind=3
            case default
                return
            end select
            edit%variant=d%patches%patch_count(edit%kind)+1
            m=40
            do i=1,n
                m=max(m,len(t%dimension_input(i)%text()))
            end do
            allocate(character(m)::text(n))
            do i=1,n
                labels(i)=t%dimension_label(i)%accessibleName()
                text(i)=t%dimension_input(i)%text()
                positive=op==rectangle_shape.or.op==box_shape.or. &
                    ((op==tube_shape.or.op==cylinder_shape).and.i==n)
                if(positive.and.input_value(t%dimension_input(i),x))then
                    if(x<0)text(i)=number_text(abs(x))
                end if
            end do
            call resolve_fields(d%patches%design,d%model_unit,edit%kind,edit%variant,labels(:n),text,t%unit,edit%fields,v(:n),error)
            if(len(error)>0)return
            do i=1,n
                if(edit%fields(i)%angle)then
                    v(i)=v(i)*180/acos(-1.0_dp)
                else
                    v(i)=display_length(v(i),d%model_unit,t%unit)
                end if
                if(input_value(t%dimension_input(i),x))v(i)=x
            end do
            edit%placement=t%frame
            origin=t%anchor
            if(op==rectangle_shape.or.op==box_shape)origin(:2)=origin(:2)+model_length(min(0.0_dp,v(:2)),d%model_unit,t%unit)
            if(any(op==[box_shape,cylinder_shape,tube_shape]))origin(3)=origin(3)+model_length(min(0.0_dp,v(n)),d%model_unit,t%unit)
            edit%placement%origin=t%frame%point_to_world(origin)
            if(op==line_shape.and.n==3)then
                base=d%frames%current()
                edit%origin=base%point_to_local(edit%placement%origin)
                edit%placement=base
            end if
            if(d%frames%active>0)then
                edit%frame_index=d%frames%active
                edit%base=d%frames%current()
                edit%placement%origin=edit%base%point_to_local(edit%placement%origin)
                edit%placement%axes=matmul(transpose(edit%base%axes),edit%placement%axes)
            end if
        end associate
    end subroutine

    subroutine profile_input(s,edit,value,error)
        type(studio_t),intent(inout) :: s
        type(dimension_edit),intent(out) :: edit
        real(dp),intent(out) :: value
        character(:),allocatable,intent(out) :: error
        type(profile_settings) :: settings
        integer :: op

        value=0
        error=''
        associate(t=>s%tool,d=>s%document)
            op=t%command-construction_command+1
            if(.not.design_units_match(s))return
            if(any(op==[sweep_operation,loft_operation]))then
                if(.not.read_profile_settings(s,settings))return
                if(allocated(settings%placement).or.allocated(settings%reference))return
                if(allocated(settings%orientations).or.allocated(settings%parameters))return
                call linked_sections(d%patches,op,t%sources,edit,error,settings%degree,t%match_sections%isChecked(), &
                    settings%attachment,settings%tolerance)
                return
            end if
            if(.not.any(op==[extrude_operation,revolve_operation]).or.size(t%sources)/=1)return
            if(t%place_xy%isChecked().and.t%place_xy%isEnabled())return
            if(op==extrude_operation.and.t%assembly%currentIndex()>0)return
            if(t%sources(1)%feature/=0)return
            call profile_dimension_input(d,op,t%sources(1)%rank,t%sources(1)%id,t%value%text(),t%unit, &
                t%direction,t%reference_origin,edit,value,error)
        end associate
    end subroutine

    subroutine edit_dimensions(data)
        class(*),optional,intent(inout) :: data
        real(dp) :: v(3),length,angle,origin(3)
        type(dimension_edit) :: edit
        character(:),allocatable :: error
        type(frame_t) :: base
        integer :: i,op
        select type(s=>data)
        type is(studio_t)
            associate(t=>s%tool)
                if(t%sync.or.t%command<primitive_command.or.t%command>=construction_command)return
                t%exact=.true.
                call clear_candidate(s)
                do i=1,3
                    if(.not.input_value(t%coordinates(i),origin(i)))return
                end do
                base=s%document%frames%current()
                origin=model_length(origin,s%document%model_unit,t%unit)
                t%anchor=t%frame%point_to_local(base%point_to_world(origin))
                op=t%command-primitive_command
                ! Numeric drags do not need to bind a graph on every move.
                v=0
                do i=1,t%dimension_count
                    if(input_value(t%dimension_input(i),v(i)))cycle
                    call primitive_inputs(s,op,edit,v,error)
                    if(len(error)>0)then
                        call s%status%showMessage(error,3000,record=.false.)
                        return
                    end if
                    exit
                end do
                length=model_length(v(1),s%document%model_unit,t%unit)
                select case(op)
                case(point_shape)
                    t%point=t%anchor
                case(line_shape)
                    if(t%line_mode%currentIndex()==1)then
                        t%point=t%frame%point_to_local(base%point_to_world(model_length(v,s%document%model_unit,t%unit)))
                        call update_candidate(s)
                        return
                    end if
                    if(length<=0)then
                        call s%status%showMessage(t%name//' · Length must be positive',3500,record=.false.)
                        return
                    end if
                    angle=v(2)
                    t%point=t%anchor+length*[cosd(angle),sind(angle),0.0_dp]
                case(rectangle_shape,box_shape)
                    if(any(v(:2)==0).or.(op==box_shape.and.v(3)==0))then
                        call s%status%showMessage(t%name//' · Enter nonzero dimensions',3500,record=.false.)
                        return
                    end if
                    t%point=t%anchor
                    t%point(:2)=t%anchor(:2)+model_length(v(:2),s%document%model_unit,t%unit)
                    t%amount=v(3)
                case(circle_shape,arc_shape,cylinder_shape,tube_shape)
                    if(length<=0)then
                        call s%status%showMessage(t%name//' · Radius must be positive',3500,record=.false.)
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
                            call s%status%showMessage('Tube · Outer radius must exceed inner radius',3500,record=.false.)
                            return
                        end if
                        t%outer=model_length(v(2),s%document%model_unit,t%unit)
                        t%amount=v(3)
                    end select
                case default
                    return
                end select
                call update_candidate(s)
            end associate
        end select
    end subroutine

    subroutine track_dimensions(s)
        type(studio_t),intent(inout) :: s
        real(dp) :: d(3),r,v(3)
        type(frame_t) :: base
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
                if(t%line_mode%currentIndex()==1)then
                    base=s%document%frames%current()
                    v=display_length(base%point_to_local(t%frame%point_to_world(t%point)),s%document%model_unit,t%unit)
                else
                    v(1)=r
                    if(r>0)v(2)=atan2d(d(2),d(1))
                end if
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
        call s%tool%value%setProperty('cursorPosition',0)
        s%tool%sync=.false.
    end subroutine

    subroutine typed_value(data)
        class(*),optional,intent(inout) :: data
        real(dp) :: value
        type(dimension_edit) :: edit
        character(:),allocatable :: error
        select type(s=>data)
        type is(studio_t)
            if(s%tool%command==0)return
            if(s%tool%sync)then
                call s%tool%value%setProperty('invalidInput',.false.)
                return
            end if
            if(.not.input_value(s%tool%value,value))then
                if(any(s%tool%command==[linear_pattern_command,circular_pattern_command]))then
                    call pattern_parameter_value(s%document,s%tool%value%text(),s%tool%command==circular_pattern_command,value,error)
                    if(len(error)==0.and.s%tool%command==linear_pattern_command)then
                        value=display_length(value,s%document%model_unit,s%tool%unit)
                    end if
                else
                    call profile_input(s,edit,value,error)
                    if(len(error)==0.and..not.allocated(edit%fields))error='Use a value or select a linked profile for an expression.'
                end if
                if(len(error)>0)then
                    call s%status%showMessage(error,3000,record=.false.)
                    call s%tool%value%setProperty('invalidInput',.true.)
                    call clear_candidate(s)
                    return
                end if
            end if
            call s%tool%value%setProperty('invalidInput',.false.)
            s%tool%amount=value
            call update_candidate(s)
        end select
    end subroutine

    subroutine clear_candidate(s)
        type(studio_t),intent(inout) :: s
        associate(t=>s%tool)
            if(allocated(t%feature_draft))deallocate(t%feature_draft)
            if(allocated(t%candidate%geometry))deallocate(t%candidate%geometry)
            t%extension_group=0
            if(allocated(t%grid%points))deallocate(t%grid%points)
            t%ready=.false.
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
        type(debug) :: diagnostic
        real(rk),allocatable :: xyz(:,:),controls(:,:)
        real(rk) :: origin(3),values(3)
        integer :: op,n,kind,primitive,created
        type(profile_settings) :: settings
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
                if(.not.read_profile_settings(s,settings))return
                op=t%command-construction_command+1
                select case(op)
                case(extrude_operation)
                    values=t%direction*model_length(t%amount,s%document%model_unit,t%unit)
                    if(settings%group>0)then
                        associate(d=>s%document,p=>t%sources(1))
                            call extend_assembly_face(d%multipatches,settings%group,p%id,p%item,values,t%name,created, &
                                diagnostic,d%patches,preview=candidate,preview_join=t%extension_join)
                        end associate
                        if(diagnostic%has_error())then
                            call show_studio_diagnostic(s,diagnostic,2500,'extend_face')
                            return
                        end if
                        t%extension_group=settings%group
                        call clear_studio_diagnostic(s,'extend_face')
                        error=''
                    else
                        call publish_selected_construction(op,t%sources,t%name,kind,error,vector=values, &
                            catalog=s%document%patches,candidate=candidate,profile_frame=settings%placement, &
                        diagnostic=diagnostic)
                    end if
                case(revolve_operation)
                    call publish_selected_construction(op,t%sources,t%name,kind,error,vector=t%direction,axis_point=t%reference_origin, &
                        angle=t%amount*radians_per_degree,catalog=s%document%patches,candidate=candidate,profile_frame=settings%placement, &
                        diagnostic=diagnostic)
                case(sweep_operation)
                    if(n/=2)return
                    call publish_selected_construction(op,t%sources(:1),t%name,kind,error,spine=t%sources(2), &
                        catalog=s%document%patches,candidate=candidate,attachment=settings%attachment, &
                        follow_tolerance=settings%tolerance,reference=settings%reference,profile_frame=settings%placement, &
                        diagnostic=diagnostic)
                case(loft_operation)
                    if(n<2)return
                    call publish_selected_construction(op,t%sources,t%name,kind,error,match_sections=t%match_sections%isChecked(), &
                        degree=settings%degree,orientations=settings%orientations,parameters=settings%parameters, &
                        catalog=s%document%patches,candidate=candidate,profile_frame=settings%placement, &
                        diagnostic=diagnostic)
                case default
                    return
                end select
                if(diagnostic%has_error())then
                    call show_studio_diagnostic(s,diagnostic,2500,'construct')
                    return
                end if
                call clear_studio_diagnostic(s,'construct')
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
                        origin(3)=t%anchor(3)+min(0.0_rk,values(2))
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
                        origin(3)=t%anchor(3)+min(0.0_rk,values(3))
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
            complete=complete.and.len_trim(t%object_name%text())>0
            t%ready=complete
            call s%surface%update()
        end associate
    end subroutine

    logical function plane_position(s,x,y,point) result(ok)
        type(studio_t),intent(in) :: s
        real(dp),intent(in) :: x,y
        real(dp),intent(out) :: point(3)
        type(camera_t) :: camera
        real(dp) :: world(3),ray(3),normal(3),cosine,depth
        logical :: empty
        ok=prepare_camera(s,camera,empty)
        if(.not.ok)return
        normal=s%tool%frame%axes(:,3)
        call camera%ray([x,y],world,ray)
        cosine=dot_product(normal,ray)
        ok=abs(cosine)>sqrt(epsilon(cosine))*norm2(ray)
        if(.not.ok)return
        depth=(dot_product(s%tool%frame%origin-world,normal)+s%tool%anchor(3))/cosine
        ok=camera%is_visible(depth)
        if(.not.ok)return
        world=world+ray*depth
        point=s%tool%frame%point_to_local(world)
        point(3)=s%tool%anchor(3)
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
            if(t%picking_reference)then
                call pick_reference(s,x,y)
                if(.not.t%picking_reference)call update_candidate(s)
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
                    if(kind==0)then
                        if(t%ready)call finish_canvas_construction(s)
                        return
                    end if
                    target=selection_target_t(selection_patch,id,kind)
                    if(kind==3.or.s%feature_pick_mode==pick_edge)then
                        target%feature=feature
                        target%item=item
                    end if
                    call add_profile(s,target)
                else if(.not.input_value(t%value,radius))then
                    ! Do not silently replace a typed formula with a drag distance.
                    if(t%ready)call finish_canvas_construction(s)
                else
                    t%drag=.true.
                    t%press=[x,y]
                    t%start_amount=t%amount
                end if
                return
            end if
            op=t%command-primitive_command
            if(t%phase==2.or.(t%exact.and.t%phase/=0))then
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
                call show_origin(s,t%frame%point_to_world(point))
                if(t%exact.and.op/=point_shape)then
                    call edit_dimensions(s)
                    if(t%ready)call finish_canvas_construction(s)
                    return
                end if
                if(op==box_shape.or.op==rectangle_shape)then
                    call s%status%showMessage('Pick opposite corner',3500,record=.false.)
                else
                    call s%status%showMessage('Pick second point',3500,record=.false.)
                end if
                if(any(op==[circle_shape,arc_shape,cylinder_shape]))call s%status%showMessage('Pick radius',3500,record=.false.)
                if(op==tube_shape)call s%status%showMessage('Tube · Pick inner radius',3500,record=.false.)
                if(op/=point_shape)then
                    call t%value%hide()
                    call clear_candidate(s)
                    call focus_exact_input(t%dimension_input(1))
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
                        call s%status%showMessage('Tube · Pick outer radius',3500,record=.false.)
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
                call s%status%showMessage('Set height',3500,record=.false.)
                call t%value%setAccessibleName('Height')
                if(op==arc_shape)then
                    t%start_angle=atan2d(point(2)-t%anchor(2),point(1)-t%anchor(1))
                    t%amount=90
                    call s%status%showMessage('Set sweep',3500,record=.false.)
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
        type(camera_t) :: camera
        real(dp) :: point(3),axis(2),delta(2),distance,center(3),offset(2),angle,axes(3,3),drag(3)
        logical :: visible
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
                    center=camera%project(t%reference_origin)
                    axis=t%press-center(:2)
                    offset=[x,y]-center(:2)
                    if(min(norm2(axis),norm2(offset))<3)return
                    angle=t%start_amount+atan2d(axis(2)*offset(1)-axis(1)*offset(2),dot_product(axis,offset))
                    t%amount=angle+360*anint((t%amount-angle)/360)
                else
                    point=t%reference_origin
                    if(t%command<construction_command)point=t%frame%point_to_world(t%point)
                    point=point+t%direction*model_length(t%start_amount,s%document%model_unit,t%unit)
                    axes=t%frame%axes
                    axes(:,3)=t%direction
                    call camera%drag_in_frame(axes,point,delta,3,0.18_dp,drag,visible)
                    if(visible)then
                        distance=drag(3)
                    else
                        center=camera%project(point)
                        if(.not.camera%is_visible(center(3)))return
                        distance=-delta(2)*camera%projection_weight(center(3))/camera%scale
                    end if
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
        type(debug) :: diagnostic
        type(dimension_edit) :: edit
        real(dp) :: v(3)
        integer :: kind,id
        character(:),allocatable :: error,name
        associate(t=>s%tool)
            if(t%command==0)return
            if(.not.construction_current(s))then
                call cancel_canvas_construction(s)
                return
            end if
            if(.not.t%ready)then
                call s%status%showMessage('Complete the required inputs or picks first.',3000,record=.false.)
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
            name=trim(adjustl(t%object_name%text()))
            if(len(name)==0)return
            error=''
            if(t%command<construction_command)then
                call track_dimensions(s)
                call primitive_inputs(s,t%command-primitive_command,edit,v,error)
            else
                call profile_input(s,edit,v(1),error)
                if(.not.allocated(edit%fields).and.any(t%command==[construction_command,construction_command+1]))then
                    if(.not.input_value(t%value,v(1)))error='Choose a linked profile before using a formula.'
                end if
            end if
            if(len(error)>0)then
                call s%status%showMessage(error,5000,warning=.true.)
                return
            end if
            if(allocated(edit%fields))then
                call create_design_patch(s%document%patches,edit,name,error,diagnostic)
                if(diagnostic%has_error())then
                    call show_studio_diagnostic(s,diagnostic,5000,'construct')
                    call clear_candidate(s)
                    return
                end if
                kind=edit%kind
            else
                call move_alloc(t%candidate%geometry,patches(1)%geometry)
                if(t%extension_group>0)then
                    ! The document stamp still matches the prepared geometry and join.
                    associate(d=>s%document)
                        call publish_assembly_extension(d%multipatches,t%extension_group,patches,[name],t%extension_join, &
                            id,diagnostic,d%patches,d%meshes)
                    end associate
                    if(diagnostic%has_error())then
                        call show_studio_diagnostic(s,diagnostic,5000,'extend_face')
                        call clear_candidate(s)
                        return
                    end if
                    kind=3
                else
                    call s%document%patches%publish(patches,[name],kind,id,error,operation=t%name)
                end if
            end if
            if(len(error)>0)then
                call s%status%showMessage(error,5000,warning=.true.)
                call clear_candidate(s)
                return
            end if
            call cancel_canvas_construction(s)
            call show_result(s,kind)
        end associate
    end subroutine
end module forcad_studio_canvas_create

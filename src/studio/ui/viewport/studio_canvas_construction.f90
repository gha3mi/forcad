module studio_canvas_construction
    use qt, only: QWidget,QVBoxLayout,QHBoxLayout,QLabel,QLineEdit,QPushButton,QShortcut,Qt_WidgetWithChildrenShortcut
    use studio_state, only: studio_t,dp
    use forcad, only: coordinate_frame
    use studio_forcad, only: rk,studio_native_patch,stage_studio_primitive,primitive_names,point_shape,line_shape, &
        circle_shape,arc_shape,cylinder_shape,tube_shape,rectangle_shape,box_shape,sample_patch_geometry,native_patch_kind,extrude_operation,revolve_operation, &
        sweep_operation,loft_operation
    use studio_construction, only: construction_names,construction_normal,publish_selected_construction,profile_dimension
    use studio_single_patch, only: publish_native_patches,single_patch_count
    use studio_commands, only: primitive_command,construction_command,grid_snap
    use studio_selection, only: selection_target_t,selection_patch,pick_edge
    use studio_viewport_camera, only: viewport_camera,prepare_camera,project_vertex
    use studio_canvas_controls,only: hide_control_fields
    use studio_viewport_scene, only: pick_scene_patch
    use studio_edit_history, only: document_undo_stamp
    use studio_units, only: model_length,display_length,unit_symbol
    use studio_presentation_text, only: number_text,integer_text
    use studio_signals, only: connect_notification
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none(type,external)
    private
    public :: build_construction_bar,start_canvas_construction,cancel_canvas_construction,construction_click, &
        construction_move,construction_release,finish_canvas_construction,construction_current

    abstract interface
        subroutine workspace_action(s,id)
            import studio_t
            implicit none(type,external)
            type(studio_t),intent(inout),target :: s
            integer,intent(in) :: id
        end subroutine
    end interface
    procedure(workspace_action),pointer :: show_result=>null(),open_options=>null()
contains
    subroutine build_construction_bar(s,layout,parent,created,options)
        type(studio_t),intent(inout),target :: s
        type(QVBoxLayout),intent(inout) :: layout
        type(QWidget),intent(in) :: parent
        procedure(workspace_action) :: created,options
        type(QHBoxLayout) :: row
        type(QPushButton) :: more,dismiss
        type(QShortcut) :: escape
        show_result=>created
        open_options=>options
        associate(t=>s%tool)
            t%bar=QWidget(parent)
            call t%bar%setObjectName('studioLiveConstruction')
            escape=QShortcut('Esc',t%bar)
            call escape%setContext(Qt_WidgetWithChildrenShortcut)
            call escape%activated%connect(cancel_click,s)
            row=QHBoxLayout(t%bar)
            call row%setContentsMargins(2,2,2,2)
            t%prompt=QLabel('')
            t%value=QLineEdit(parent=t%bar)
            call t%value%setObjectName('studioConstructionValue')
            call t%value%setFixedWidth(92)
            t%finish=QPushButton('Finish')
            more=QPushButton('Options…')
            dismiss=QPushButton('Cancel')
            call row%addWidget(t%prompt)
            call row%addWidget(t%value)
            call row%addWidget(t%finish)
            call row%addWidget(more)
            call row%addWidget(dismiss)
            call t%value%returnPressed%connect(finish_click,s)
            call connect_notification(t%value%textChanged,typed_value,s)
            call t%finish%clicked%connect(finish_click,s)
            call more%clicked%connect(options_click,s)
            call dismiss%clicked%connect(cancel_click,s)
            call layout%addWidget(t%bar)
            call t%bar%hide()
        end associate
    end subroutine

    logical function construction_current(s)
        type(studio_t),intent(in) :: s
        construction_current=s%tool%document==s%document%document_revision.and.s%tool%stamp==document_undo_stamp(s%document)
    end function

    subroutine cancel_canvas_construction(s)
        type(studio_t),intent(inout) :: s
        associate(t=>s%tool)
            if(t%command==0)return
            t%command=0
            t%phase=0
            t%drag=.false.
            if(allocated(t%sources))deallocate(t%sources)
            if(allocated(t%grid%points))deallocate(t%grid%points)
            if(allocated(t%candidate%geometry))deallocate(t%candidate%geometry)
            call t%bar%hide()
            call s%surface%update()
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
        select type(s=>data)
        type is(studio_t)
            command=s%tool%command
            call cancel_canvas_construction(s)
            s%tool%options=.true.
            call open_options(s,command)
            s%tool%options=.false.
        end select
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
            t%stamp=document_undo_stamp(s%document)
            t%document=s%document%document_revision
            t%unit=unit
            frame=s%document%frames%current()
            t%frame=frame
            if(command<construction_command)t%frame=frame%on_plane(s%grid_plane)
            t%amount=0
            t%radius=0
            t%outer=0
            t%start_angle=0
            t%anchor=0
            t%point=0
            t%phase=0
            t%drag=.false.
            t%direction=t%frame%axes(:,3)
            allocate(t%sources(0))
            call t%finish%setEnabled(.false.)
            call t%value%hide()
            call t%bar%show()
            if(command>=construction_command)then
                op=command-construction_command+1
                t%name=trim(construction_names(op))
                call t%prompt%setText(t%name//' · Pick profile')
                do i=1,s%selection%count()
                    call add_profile(s,s%selection%items(i))
                end do
            else
                op=command-primitive_command
                t%name=trim(primitive_names(op))
                call t%prompt%setText(t%name//' · Pick first point')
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
                    call t%prompt%setText('Extrude · Distance '//trim(unit_symbol(t%unit)))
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

    subroutine show_amount(s)
        type(studio_t),intent(inout) :: s
        s%tool%sync=.true.
        call s%tool%value%setText(number_text(s%tool%amount))
        s%tool%sync=.false.
    end subroutine

    subroutine typed_value(data)
        class(*),optional,intent(inout) :: data
        integer :: status
        real(dp) :: value
        character(:),allocatable :: text
        select type(s=>data)
        type is(studio_t)
            if(s%tool%sync.or.s%tool%command==0)return
            text=trim(s%tool%value%text())
            if(len(text)>0.and.verify(text,'0123456789-+.eEdD')==0)then
                read(text,*,iostat=status)value
                if(status==0)then
                    if(ieee_is_finite(value))then
                        s%tool%amount=value
                        call update_candidate(s)
                        return
                    end if
                end if
            end if
            call clear_candidate(s)
        end select
    end subroutine

    subroutine clear_candidate(s)
        type(studio_t),intent(inout) :: s
        associate(t=>s%tool)
            if(allocated(t%candidate%geometry))deallocate(t%candidate%geometry)
            if(allocated(t%grid%points))deallocate(t%grid%points)
            call t%finish%setEnabled(.false.)
            call s%surface%update()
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
        call clear_candidate(s)
        if(.not.construction_current(s))then
            call cancel_canvas_construction(s)
            return
        end if
        associate(t=>s%tool)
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
                    complete=t%phase==2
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
                        complete=t%phase==2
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
            if(t%phase==2)then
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
                call t%prompt%setText(t%name//' · Pick second point')
                if(op==circle_shape)then
                    call t%prompt%setText('Radius '//trim(unit_symbol(t%unit)))
                    call t%value%setAccessibleName('Radius')
                    call t%value%show()
                end if
                if(any(op==[arc_shape,cylinder_shape,tube_shape]))call t%prompt%setText(t%name//' · Pick radius')
                if(op/=point_shape)return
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
                        if(radius<=t%radius)return
                        t%outer=radius
                    else
                        t%radius=radius
                    end if
                end if
                t%phase=2
                t%press=[x,y]
                t%start_amount=0
                t%amount=1
                call t%value%show()
                call t%prompt%setText('Height '//trim(unit_symbol(t%unit)))
                call t%value%setAccessibleName('Height')
                if(op==arc_shape)then
                    t%start_angle=atan2d(point(2)-t%anchor(2),point(1)-t%anchor(1))
                    t%amount=90
                    call t%prompt%setText('Arc · Sweep (°)')
                    call t%value%setAccessibleName('Sweep angle')
                end if
                call show_amount(s)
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
        select type(s=>data)
        type is(studio_t)
            call finish_canvas_construction(s)
        end select
    end subroutine

    subroutine finish_canvas_construction(s)
        type(studio_t),intent(inout),target :: s
        type(studio_native_patch) :: patches(1)
        integer :: kind,id
        character(:),allocatable :: error,name
        associate(t=>s%tool)
            if(t%command==0)return
            if(.not.construction_current(s))then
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

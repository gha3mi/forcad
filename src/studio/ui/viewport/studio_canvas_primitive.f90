! Pointer placement is Studio state. Exact primitives come from the existing Core adapter.
module studio_canvas_primitive
    use qt, only: QColor,QPainter,QPen
    use studio_state, only: studio_t,canvas_primitive_placement_t,dp,sync_canvas_actions
    use studio_viewport_camera, only: viewport_camera,prepare_camera,project_vertex,rotate_for_view,viewport_axis_drag
    use studio_canvas_workplane, only: refresh_drawing_context,drawing_plane_point,remember_drawing_cursor
    use studio_workplane_frame, only: frame_world_point,frame_native_transform
    use studio_viewport_primitives, only: draw_dot
    use studio_forcad_primitives, only: stage_studio_primitive,primitive_names,point_shape,line_shape,circle_shape, &
        arc_shape,rectangle_shape,box_shape,cylinder_shape,tube_shape
    use studio_forcad, only: studio_native_patch,multipatch_join,transform_patch
    use studio_construction_draft, only: construction_draft,prepare_single_draft
    use studio_edit_history, only: document_undo_stamp
    use studio_presentation_text, only: number_text
    use studio_units, only: display_length,unit_symbol
    implicit none(type,external)
    private
    public :: arm_canvas_primitive,choose_canvas_primitive,cancel_canvas_primitive,pick_canvas_primitive
    public :: track_canvas_primitive,prepare_canvas_primitive,paint_canvas_primitive,place_primitive_at

    real(dp),parameter :: vertical(3)=[0.0_dp,0.0_dp,1.0_dp],pi=acos(-1.0_dp)

contains

    subroutine arm_canvas_primitive(s,error)
        type(studio_t),intent(inout) :: s
        character(:),allocatable,intent(out) :: error

        error='Finish the active tool or preview before placing another shape.'
        if(s%presenting.or.s%dragging.or.s%control_dragging.or.s%transform_mode>0.or.s%mesh_only.or.s%mesh_pick)return
        if(s%curve_sketch%active.or.s%canvas_build%command/=0.or.s%canvas_nurbs%active.or.s%box_draw%phase>0)return
        if(s%face_pull%group>0.or.allocated(s%construction).or.allocated(s%deformation%draft))return
        if(allocated(s%bow).or.allocated(s%mesh_plan))return
        call refresh_drawing_context(s)
        s%canvas_primitive=canvas_primitive_placement_t()
        s%canvas_primitive%active=.true.
        s%canvas_primitive%document=s%document%document_revision
        s%canvas_primitive%stamp=document_undo_stamp(s%document)
        call sync_canvas_actions(s)
        call update_primitive_hint(s,'Choose a shape, then place it on the canvas')
        call s%surface%update()
        error=''
    end subroutine arm_canvas_primitive

    logical function placement_current(s) result(current)
        type(studio_t),intent(in) :: s
        current=s%canvas_primitive%active.and.s%canvas_primitive%document==s%document%document_revision.and. &
            s%canvas_primitive%stamp==document_undo_stamp(s%document)
    end function placement_current

    subroutine cancel_canvas_primitive(s)
        type(studio_t),intent(inout) :: s
        s%canvas_primitive=canvas_primitive_placement_t()
        s%drawing_pick_face=.false.
        s%drawing_cursor_valid=.false.
        call sync_canvas_actions(s)
        call s%surface%setFocus()
        call s%surface%update()
    end subroutine cancel_canvas_primitive

    subroutine update_primitive_hint(s,label)
        type(studio_t),intent(inout) :: s
        character(*),intent(in) :: label
        if(.not.s%canvas_primitive_hint%isNull())then
            if(s%canvas_primitive_hint%text()/=label)call s%canvas_primitive_hint%setText(label)
        end if
    end subroutine update_primitive_hint

    subroutine choose_canvas_primitive(s,kind)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: kind

        if(.not.placement_current(s))return
        if(kind<point_shape.or.kind>tube_shape.or.kind==box_shape)return
        s%canvas_primitive%kind=kind
        s%canvas_primitive%stage=0
        s%canvas_primitive%valid=.false.
        call update_primitive_hint(s,trim(primitive_names(kind))//' · Click the start on the drawing plane')
        call s%surface%setFocus()
        call s%surface%update()
    end subroutine choose_canvas_primitive

    subroutine track_canvas_primitive(s,screen)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: screen(2)
        type(viewport_camera) :: camera
        real(dp) :: point(3),axis(3),height
        character(2) :: unit
        character(:),allocatable :: caption
        logical :: valid

        if(.not.placement_current(s))return
        associate(p=>s%canvas_primitive)
            p%valid=.false.
            if(p%kind==0.or..not.prepare_camera(s,camera))return
            if((p%kind==cylinder_shape.and.p%stage==2).or.(p%kind==tube_shape.and.p%stage==3))then
                s%drawing_cursor_valid=.false.
                axis=rotate_for_view(camera,s%drawing_frame%basis(:,3))
                call viewport_axis_drag(screen-p%reference,axis(:2),camera%scale,height,valid)
                if(.not.valid)height=(p%reference(2)-screen(2))/camera%scale
                p%pointer=p%first+max(0.0_dp,height)*vertical
                p%origin=p%first
                if(p%kind==cylinder_shape)then
                    p%values=[p%radius,height,0.0_dp]
                else
                    p%values=[p%inner,p%radius,height]
                end if
                p%valid=height>0.0_dp
                unit=unit_symbol(s%document%display_unit)
                caption='Height '//number_text(display_length(max(0.0_dp,height),s%document%model_unit,s%document%display_unit))
                if(len_trim(unit)>0)caption=caption//' '//trim(unit)
                call update_primitive_hint(s,caption//' · Click to place')
                call s%surface%QWidget%update()
                return
            end if

            call drawing_plane_point(s,camera,screen,point,valid)
            call remember_drawing_cursor(s,point,valid)
            if(.not.valid)then
                call update_primitive_hint(s,'The plane is edge-on · Look square')
                call s%surface%QWidget%update()
                return
            end if
            call set_primitive_planar_point(p,point)
            call s%surface%QWidget%update()
        end associate
    end subroutine track_canvas_primitive


    subroutine set_primitive_planar_point(p,point)
        type(canvas_primitive_placement_t),intent(inout) :: p
        real(dp),intent(in) :: point(3)
        real(dp) :: delta(3),radius,angle,angle0

        p%valid=.false.
        p%pointer=point
        if(p%stage==0)then
            p%origin=point
            p%values=0.0_dp
            p%valid=.true.
        else
            delta=point-p%first
            radius=norm2(delta(:2))
            p%origin=p%first
            select case(p%kind)
            case(line_shape)
                p%values=point
                p%valid=radius>0.0_dp
            case(rectangle_shape)
                p%origin(:2)=min(p%first(:2),point(:2))
                p%values=[abs(delta(:2)),0.0_dp]
                p%valid=all(p%values(:2)>0.0_dp)
            case(circle_shape,cylinder_shape,tube_shape)
                p%values=[radius,0.0_dp,0.0_dp]
                p%valid=radius>0.0_dp
                if(p%kind==tube_shape.and.p%stage==2)p%valid=p%valid.and.radius<p%radius
            case(arc_shape)
                if(p%stage==1)then
                    p%values=[radius,0.0_dp,0.0_dp]
                    p%valid=radius>0.0_dp
                else if(radius>0.0_dp)then
                    angle0=atan2(p%radial(2),p%radial(1))
                    angle=modulo(atan2(delta(2),delta(1))-angle0+pi,2.0_dp*pi)-pi
                    p%values=[p%radius,angle0*180.0_dp/pi,angle*180.0_dp/pi]
                    p%valid=abs(p%values(3))>0.0_dp
                end if
            case default
                continue
            end select
        end if
    end subroutine set_primitive_planar_point

    subroutine place_primitive_at(s,local,finished,error)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: local(2)
        logical,intent(out) :: finished
        character(:),allocatable,intent(out) :: error
        type(viewport_camera) :: camera
        real(dp) :: point(3)

        finished=.false.
        error='Choose a shape before entering placement coordinates.'
        if(.not.placement_current(s).or.s%canvas_primitive%kind==0)return
        associate(p=>s%canvas_primitive)
            if((p%kind==cylinder_shape.and.p%stage==2).or.(p%kind==tube_shape.and.p%stage==3))then
                error='Enter a positive height along the drawing plane normal.'
                if(local(1)<=0.0_dp)return
                p%pointer=p%first+local(1)*vertical
                p%origin=p%first
                if(p%kind==cylinder_shape)then
                    p%values=[p%radius,local(1),0.0_dp]
                else
                    p%values=[p%inner,p%radius,local(1)]
                end if
                p%valid=.true.
                finished=.true.
                error=''
                return
            end if
            call set_primitive_planar_point(p,[local,0.0_dp])
            error='Choose distinct points and positive dimensions for the shape.'
            if(.not.p%valid)return
        end associate
        call remember_drawing_cursor(s,[local,0.0_dp],.true.)
        if(.not.prepare_camera(s,camera))return
        point=project_vertex(camera,frame_world_point(s%drawing_frame,[local,0.0_dp]))
        call advance_primitive_placement(s,point(:2),finished)
        error=''
    end subroutine place_primitive_at

    subroutine pick_canvas_primitive(s,screen,review)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: screen(2)
        logical,intent(out) :: review

        review=.false.
        if(.not.placement_current(s))then
            call cancel_canvas_primitive(s)
            return
        end if
        if(s%canvas_primitive%kind==0)return

        call track_canvas_primitive(s,screen)
        call advance_primitive_placement(s,screen,review)
    end subroutine pick_canvas_primitive

    subroutine advance_primitive_placement(s,screen,review)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: screen(2)
        logical,intent(out) :: review

        review=.false.
        associate(p=>s%canvas_primitive)
            if(.not.p%valid)return
            if(p%kind==point_shape)then
                review=.true.
            else if(p%stage==0)then
                p%first=p%pointer
                p%stage=1
                call sync_canvas_actions(s)
                select case(p%kind)
                case(arc_shape,circle_shape,cylinder_shape,tube_shape)
                    call update_primitive_hint(s,'Click the radius on the drawing plane')
                case(rectangle_shape)
                    call update_primitive_hint(s,'Click the opposite corner')
                case default
                    call update_primitive_hint(s,'Click the endpoint')
                end select
            else if(p%stage==1.and.any(p%kind==[arc_shape,cylinder_shape,tube_shape]))then
                p%radius=p%values(1)
                p%radial=p%pointer-p%first
                p%reference=screen
                p%stage=2
                select case(p%kind)
                case(arc_shape)
                    call update_primitive_hint(s,'Click the arc end for the shorter signed sweep')
                case(tube_shape)
                    call update_primitive_hint(s,'Click the inner radius')
                case default
                    call update_primitive_hint(s,'Move upward from the radius point to set height')
                end select
            else if(p%kind==tube_shape.and.p%stage==2)then
                p%inner=p%values(1)
                p%reference=screen
                p%stage=3
                call update_primitive_hint(s,'Move upward from the inner radius point to set height')
            else
                review=.true.
            end if
        end associate
        call s%surface%update()
    end subroutine advance_primitive_placement

    subroutine prepare_canvas_primitive(s,draft,error)
        type(studio_t),intent(inout) :: s
        type(construction_draft),allocatable,intent(out) :: draft
        character(:),allocatable,intent(out) :: error
        type(studio_native_patch) :: candidate

        error='Place the shape again before previewing it.'
        if(.not.placement_current(s).or..not.s%canvas_primitive%valid)return
        associate(p=>s%canvas_primitive)
            call stage_studio_primitive(p%kind,p%origin,p%values,candidate,error)
            if(len(error)>0)return
            if(.not.transform_patch(candidate%geometry,frame_native_transform(s%drawing_frame)))then
                error='ForCAD could not place the shape in these coordinates.'
                return
            end if
            call prepare_single_draft(draft,candidate,trim(primitive_names(p%kind)),0,multipatch_join(),error)
            if(len(error)==0)draft%stamp=document_undo_stamp(s%document)
        end associate
        if(len(error)==0)call cancel_canvas_primitive(s)
    end subroutine prepare_canvas_primitive

    subroutine paint_canvas_primitive(painter,s,camera)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(viewport_camera),intent(in) :: camera
        real(dp) :: start(3),finish(3)

        if(.not.placement_current(s).or.s%canvas_primitive%kind==0)return
        associate(p=>s%canvas_primitive)
            if(p%stage==0.and..not.p%valid)return
            call painter%save()
            call painter%setPen(QPen(QColor('#84f0de'),1.8_dp))
            call painter%setBrush(QColor('#213f4b'))
            finish=project_vertex(camera,frame_world_point(s%drawing_frame,p%pointer))
            if(p%stage>0)then
                start=project_vertex(camera,frame_world_point(s%drawing_frame,p%first))
                call painter%drawLine(start(1),start(2),finish(1),finish(2))
                call draw_dot(painter,start(:2),4.0_dp)
            end if
            call draw_dot(painter,finish(:2),4.0_dp)
            call painter%restore()
        end associate
    end subroutine paint_canvas_primitive
end module studio_canvas_primitive

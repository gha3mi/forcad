module studio_viewport_box_draw
    use qt, only: QColor, QPainter, QPen
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use studio_state, only: studio_t, viewport_box_draw_t, dp,sync_canvas_actions
    use studio_viewport_camera, only: viewport_camera, prepare_camera, project_vertex, rotate_for_view, &
        viewport_workplane_point, viewport_axis_drag, set_viewport_orientation,workspace_view_bounds
    use studio_forcad, only: rk, box_shape, studio_native_patch, stage_studio_primitive
    use studio_construction_draft, only: construction_draft, prepare_single_draft
    use studio_edit_history, only: document_undo_stamp
    use studio_multipatch, only: multipatch_join
    use studio_units, only: display_length,model_length,unit_symbol,positive_model_length
    implicit none(type, external)
    private

    public :: box_waiting, box_footprint, box_height, arm_box_draw, cancel_box_draw
    public :: start_box_draw, move_box_draw, finish_box_footprint, prepare_box_draw_draft, paint_box_draw
    public :: edit_box_dimension,choose_box_dimension

    integer,parameter :: box_waiting=1, box_footprint=2, box_height=3
    real(dp),parameter :: minimum_pixels=6.0_dp
    real(dp),parameter :: z_axis(3)=[0.0_dp,0.0_dp,1.0_dp]

contains

    subroutine arm_box_draw(s,error)
        type(studio_t),intent(inout) :: s
        character(:),allocatable,intent(out) :: error
        error='Finish the active tool or preview before drawing a box.'
        if(s%curve_sketch%active.or.s%presenting)return
        if(allocated(s%construction).or.allocated(s%deformation%draft).or.s%transform_mode>0)return
        if(s%face_pull%group>0.or.s%mesh_only.or.s%mesh_pick.or.allocated(s%bow).or.allocated(s%mesh_plan))return
        s%box_draw=viewport_box_draw_t()
        s%box_draw%phase=box_waiting
        call sync_canvas_actions(s)
        s%box_draw%document=s%document%document_revision
        s%box_draw%stamp=document_undo_stamp(s%document)
        call set_viewport_orientation(s,1)
        call s%surface%setFocus()
        call s%status%setActivity('Draw box: drag its base on the XY plane. Hold Shift to snap.')
        call s%surface%update()
        error=''
    end subroutine arm_box_draw

    subroutine cancel_box_draw(s)
        type(studio_t),intent(inout) :: s
        s%box_draw=viewport_box_draw_t()
        call sync_canvas_actions(s)
        call s%status%setActivity('')
        call s%surface%update()
    end subroutine cancel_box_draw

    logical function box_current(s) result(current)
        type(studio_t),intent(in) :: s
        current=.false.
        if(s%box_draw%phase==0.or.s%mesh_only.or.s%mesh_pick.or.s%transform_mode>0)return
        if(allocated(s%construction).or.allocated(s%deformation%draft))return
        current=s%box_draw%document==s%document%document_revision.and.s%box_draw%stamp==document_undo_stamp(s%document)
    end function box_current

    subroutine start_box_draw(s,screen)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: screen(2)
        type(viewport_camera) :: camera
        logical :: valid
        if(.not.box_current(s))then
            call cancel_box_draw(s)
            return
        end if
        if(s%box_draw%phase/=box_waiting)return
        if(.not.prepare_camera(s,camera))return
        call viewport_workplane_point(camera,screen,0.0_dp,s%box_draw%start,valid)
        if(.not.valid)return
        s%box_draw%reference=screen
        s%box_draw%corner=s%box_draw%start
        s%box_draw%phase=box_footprint
        call s%surface%update()
    end subroutine start_box_draw

    subroutine move_box_draw(s,screen,snap)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: screen(2)
        logical,intent(in),optional :: snap
        type(viewport_camera) :: camera
        real(dp) :: point(3),axis(3),distance,step
        logical :: valid,snapping
        if(.not.box_current(s))then
            call cancel_box_draw(s)
            return
        end if
        if(s%box_draw%phase==box_waiting)return
        if(.not.prepare_camera(s,camera))return
        snapping=.false.
        if(present(snap))snapping=snap
        step=model_length(1.0_dp,s%document%model_unit,s%document%display_unit)
        if(s%box_draw%phase==box_footprint)then
            call viewport_workplane_point(camera,screen,0.0_dp,point,valid)
            if(.not.valid)return
            if(snapping)point(:2)=s%box_draw%start(:2)+step*anint((point(:2)-s%box_draw%start(:2))/step)
            s%box_draw%corner=point
            call s%status%setActivity(box_dimensions(s)//'  ·  Release to set the base.')
        else
            if(len_trim(s%box_draw%exact(3))==0)then
                axis=rotate_for_view(camera,z_axis)
                call viewport_axis_drag(screen-s%box_draw%reference,axis(:2),camera%scale,distance,valid)
                if(.not.valid)return
                distance=s%box_draw%base_height+distance
                if(snapping)distance=step*anint(distance/step)
                s%box_draw%height=max(0.0_dp,distance)
            end if
            call s%status%setActivity(box_height_hint(s))
        end if
        call s%surface%update()
    end subroutine move_box_draw

    subroutine finish_box_footprint(s,screen,snap)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: screen(2)
        logical,intent(in),optional :: snap
        type(viewport_camera) :: camera
        real(dp) :: span(2)
        if(s%box_draw%phase/=box_footprint)return
        call move_box_draw(s,screen,snap)
        if(s%box_draw%phase/=box_footprint)return
        if(.not.prepare_camera(s,camera))return
        span=abs(s%box_draw%corner(:2)-s%box_draw%start(:2))
        if(norm2(screen-s%box_draw%reference)<minimum_pixels.or.any(span*camera%scale<minimum_pixels/2.0_dp))then
            s%box_draw%phase=box_waiting
            call s%status%setActivity('Drag a box base with positive width and depth.')
        else
            s%box_draw%phase=box_height
            call sync_canvas_actions(s)
            s%box_draw%base_height=0.5_dp*minval(span)
            s%box_draw%height=s%box_draw%base_height
            s%box_draw%reference=screen
            call s%status%setActivity(box_height_hint(s))
        end if
        call s%surface%update()
    end subroutine finish_box_footprint

    subroutine choose_box_dimension(s,axis)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: axis

        if(.not.box_current(s).or.s%box_draw%phase/=box_height)return
        if(axis<1.or.axis>3)return
        s%box_draw%dimension=axis
        call s%status%setActivity(box_height_hint(s))
        call s%surface%update()
    end subroutine choose_box_dimension

    subroutine edit_box_dimension(s,symbol,erase)
        type(studio_t),intent(inout) :: s
        character(*),intent(in) :: symbol
        logical,intent(in) :: erase
        real(dp) :: value
        integer :: axis,n

        if(.not.box_current(s).or.s%box_draw%phase/=box_height)return
        axis=s%box_draw%dimension
        associate(entry=>s%box_draw%exact(axis))
            n=len_trim(entry)
            if(erase)then
                if(n>0)entry(n:)=' '
            else
                if(len(symbol)/=1.or.index('0123456789.,',symbol)==0.or.n>=len(entry))return
                entry(n+1:n+1)=symbol
            end if
            value=positive_model_length(entry,s%document%model_unit,s%document%display_unit)
        end associate
        if(value>0.0_dp)then
            if(axis==3)then
                s%box_draw%height=value
            else
                s%box_draw%corner(axis)=s%box_draw%start(axis)+ &
                    sign(value,s%box_draw%corner(axis)-s%box_draw%start(axis))
            end if
        end if
        call s%status%setActivity(box_height_hint(s))
        call s%surface%update()
    end subroutine edit_box_dimension

    function box_height_hint(s) result(label)
        type(studio_t),intent(in) :: s
        character(:),allocatable :: label
        label=box_dimensions(s)//'  ·  X/Y/Z: type size · Shift: snap · Click or Enter: preview'
    end function box_height_hint

    subroutine prepare_box_draw_draft(s,draft,error)
        type(studio_t),intent(in) :: s
        type(construction_draft),allocatable,intent(out) :: draft
        character(:),allocatable,intent(out) :: error
        type(studio_native_patch) :: candidate
        real(dp) :: origin(3),span(3)
        integer :: axis
        error='The drawing no longer matches the current model. Start the box again.'
        if(.not.box_current(s))return
        error='Draw a base and choose a positive height.'
        if(s%box_draw%phase/=box_height)return
        do axis=1,3
            if(len_trim(s%box_draw%exact(axis))==0)cycle
            if(positive_model_length(s%box_draw%exact(axis),s%document%model_unit,s%document%display_unit)>0.0_dp)cycle
            error='Enter a positive number for each typed box dimension.'
            return
        end do
        origin=min(s%box_draw%start,s%box_draw%corner)
        span=[abs(s%box_draw%corner(:2)-s%box_draw%start(:2)),s%box_draw%height]
        if(.not.all(ieee_is_finite([origin,span])).or.any(span<=0.0_dp))return
        call stage_studio_primitive(box_shape,real(origin,rk),real(span,rk),candidate,error)
        if(len(error)==0)call prepare_single_draft(draft,candidate,'Box',0,multipatch_join(),error)
    end subroutine prepare_box_draw_draft

    function box_dimensions(s) result(label)
        type(studio_t),intent(in) :: s
        character(:),allocatable :: label
        character(32) :: amount(3)
        character(:),allocatable :: active
        character(2) :: unit
        real(dp) :: span(3)
        integer :: i
        span=[abs(s%box_draw%corner(:2)-s%box_draw%start(:2)),s%box_draw%height]
        span=display_length(span,s%document%model_unit,s%document%display_unit)
        do i=1,3
            write(amount(i),'(G0.5)')span(i)
        end do
        label=trim(amount(1))//' × '//trim(amount(2))
        if(s%box_draw%phase==box_height)label=label//' × '//trim(amount(3))
        unit=unit_symbol(s%document%display_unit)
        if(len_trim(unit)>0)label=label//' '//trim(unit)
        if(s%box_draw%phase==box_height)then
            i=s%box_draw%dimension
            active=trim(s%box_draw%exact(i))
            if(len(active)==0)active=trim(amount(i))
            label=label//'  |  '//achar(87+i)//': '//active
        end if
    end function box_dimensions

    subroutine paint_box_draw(painter,s,camera)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(viewport_camera),intent(in) :: camera
        real(dp) :: start(3),corner(3),base(3,4),point(3,4),top(3,4)
        integer :: i,j
        if(s%box_draw%phase<box_footprint)return
        if(.not.box_current(s))return
        start=s%box_draw%start
        corner=s%box_draw%corner
        base(:,1)=start
        base(:,2)=[corner(1),start(2),start(3)]
        base(:,3)=corner
        base(:,4)=[start(1),corner(2),start(3)]
        do i=1,4
            point(:,i)=project_vertex(camera,base(:,i))
            top(:,i)=project_vertex(camera,base(:,i)+s%box_draw%height*z_axis)
        end do
        call painter%save()
        call painter%setPen(QPen(QColor('#82e6df'),2.0_dp))
        do i=1,4
            j=mod(i,4)+1
            call painter%drawLine(point(1,i),point(2,i),point(1,j),point(2,j))
            if(s%box_draw%phase/=box_height)cycle
            call painter%drawLine(point(1,i),point(2,i),top(1,i),top(2,i))
            call painter%drawLine(top(1,i),top(2,i),top(1,j),top(2,j))
        end do
        call paint_box_label(painter,s,point(:,1))
        call painter%restore()
    end subroutine paint_box_draw

    subroutine paint_box_label(painter,s,anchor)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        real(dp),intent(in) :: anchor(2)
        character(:),allocatable :: label
        real(dp) :: view(4),x,y,w,h

        label=box_dimensions(s)
        view=workspace_view_bounds(s)
        w=real(painter%textWidth(label),dp)+16.0_dp
        h=real(painter%fontHeight(),dp)+8.0_dp
        if(w+8.0_dp>view(3)-view(1).or.h+8.0_dp>view(4)-view(2))return
        x=max(view(1)+4.0_dp,min(anchor(1)+12.0_dp,view(3)-w-4.0_dp))
        y=max(view(2)+4.0_dp,min(anchor(2)+10.0_dp,view(4)-h-4.0_dp))
        call painter%setPen(QPen(QColor('#417279'),1.0_dp))
        call painter%setBrush(QColor('#142833'))
        call painter%drawRoundedRect(x,y,w,h,5.0_dp,5.0_dp)
        call painter%setPen(QPen(QColor('#e5fbf8')))
        call painter%drawText(x+8.0_dp,y+h-6.0_dp,label)
    end subroutine paint_box_label
end module studio_viewport_box_draw

module studio_viewport_box_draw
    use qt, only: QColor, QPainter, QPen
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use studio_state, only: studio_t, viewport_box_draw_t, dp
    use studio_viewport_camera, only: viewport_camera, prepare_camera, project_vertex, rotate_for_view, &
        viewport_workplane_point, viewport_axis_drag, set_viewport_orientation
    use studio_forcad, only: rk, box_shape, studio_native_patch, stage_studio_primitive
    use studio_construction_draft, only: construction_draft, prepare_single_draft
    use studio_edit_history, only: document_undo_stamp
    use studio_multipatch, only: multipatch_join
    use studio_units, only: display_length, unit_symbol
    implicit none(type, external)
    private

    public :: box_waiting, box_footprint, box_height, arm_box_draw, cancel_box_draw
    public :: start_box_draw, move_box_draw, finish_box_footprint, prepare_box_draw_draft, paint_box_draw

    integer,parameter :: box_waiting=1, box_footprint=2, box_height=3
    real(dp),parameter :: minimum_pixels=6.0_dp
    real(dp),parameter :: z_axis(3)=[0.0_dp,0.0_dp,1.0_dp]

contains

    subroutine arm_box_draw(s,error)
        type(studio_t),intent(inout) :: s
        character(:),allocatable,intent(out) :: error
        error='Finish the active tool or preview before drawing a box.'
        if(allocated(s%construction).or.allocated(s%deformation%draft).or.s%transform_mode>0)return
        if(s%face_pull%group>0.or.s%mesh_only.or.s%mesh_pick.or.allocated(s%bow).or.allocated(s%mesh_plan))return
        s%box_draw=viewport_box_draw_t()
        s%box_draw%phase=box_waiting
        s%box_draw%document=s%document%document_revision
        s%box_draw%stamp=document_undo_stamp(s%document)
        call set_viewport_orientation(s,1)
        call s%surface%setFocus()
        call s%status%setActivity('Draw box: drag its base on the XY plane.')
        call s%surface%update()
        error=''
    end subroutine arm_box_draw

    subroutine cancel_box_draw(s)
        type(studio_t),intent(inout) :: s
        s%box_draw=viewport_box_draw_t()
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

    subroutine move_box_draw(s,screen)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: screen(2)
        type(viewport_camera) :: camera
        real(dp) :: point(3),axis(3),distance
        logical :: valid
        if(.not.box_current(s))then
            call cancel_box_draw(s)
            return
        end if
        if(s%box_draw%phase==box_waiting)return
        if(.not.prepare_camera(s,camera))return
        if(s%box_draw%phase==box_footprint)then
            call viewport_workplane_point(camera,screen,0.0_dp,point,valid)
            if(.not.valid)return
            s%box_draw%corner=point
            call s%status%setActivity(box_dimensions(s)//'  ·  Release to set the base.')
        else
            axis=rotate_for_view(camera,z_axis)
            call viewport_axis_drag(screen-s%box_draw%reference,axis(:2),camera%scale,distance,valid)
            if(.not.valid)return
            s%box_draw%height=max(0.0_dp,s%box_draw%base_height+distance)
            call s%status%setActivity(box_dimensions(s)//'  ·  Click or Enter to preview.')
        end if
        call s%surface%update()
    end subroutine move_box_draw

    subroutine finish_box_footprint(s,screen)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: screen(2)
        type(viewport_camera) :: camera
        real(dp) :: span(2)
        if(s%box_draw%phase/=box_footprint)return
        call move_box_draw(s,screen)
        if(s%box_draw%phase/=box_footprint)return
        if(.not.prepare_camera(s,camera))return
        span=abs(s%box_draw%corner(:2)-s%box_draw%start(:2))
        if(norm2(screen-s%box_draw%reference)<minimum_pixels.or.any(span*camera%scale<minimum_pixels/2.0_dp))then
            s%box_draw%phase=box_waiting
            call s%status%setActivity('Drag a box base with positive width and depth.')
        else
            s%box_draw%phase=box_height
            s%box_draw%base_height=0.5_dp*minval(span)
            s%box_draw%height=s%box_draw%base_height
            s%box_draw%reference=screen
            call s%status%setActivity(box_dimensions(s)//'  ·  Move to set height, then click or press Enter.')
        end if
        call s%surface%update()
    end subroutine finish_box_footprint

    subroutine prepare_box_draw_draft(s,draft,error)
        type(studio_t),intent(in) :: s
        type(construction_draft),allocatable,intent(out) :: draft
        character(:),allocatable,intent(out) :: error
        type(studio_native_patch) :: candidate
        real(dp) :: origin(3),span(3)
        error='The drawing no longer matches the current model. Start the box again.'
        if(.not.box_current(s))return
        error='Draw a base and choose a positive height.'
        if(s%box_draw%phase/=box_height)return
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
        call painter%restore()
    end subroutine paint_box_draw
end module studio_viewport_box_draw

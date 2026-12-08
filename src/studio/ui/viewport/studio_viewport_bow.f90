! On-canvas control for the verified Bow starter; the opaque view normally hides its interface.
module studio_viewport_bow
    use qt, only: QColor,QPainter,QPen
    use studio_state, only: studio_t,viewport_bow_t,dp
    use studio_forcad, only: rk
    use studio_bow_partition, only: begin_bow_edit,bow_wall_limit,bow_volumes,validate_bow_edit,apply_bow_edit
    use studio_edit_history, only: document_undo_stamp
    use studio_units, only: display_length,unit_symbol
    use studio_viewport_camera, only: viewport_camera,prepare_camera,project_vertex,rotate_for_view, &
        viewport_axis_drag,viewport_axis_min_projection,workspace_view_hit
    use studio_viewport_primitives, only: draw_dot
    implicit none(type,external)
    private
    public :: arm_bow, cancel_bow, begin_bow_drag, move_bow_drag, finish_bow_drag, nudge_bow, commit_bow, paint_bow
    real(dp),parameter :: normal(3)=[1.0_dp,0.0_dp,0.0_dp]
contains

    subroutine arm_bow(s,group,error)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: group
        character(:),allocatable,intent(out) :: error
        type(viewport_bow_t) :: box
        error='Finish the active tool or preview before bowing the shared wall.'
        if(allocated(s%construction).or.allocated(s%deformation%draft).or.s%transform_mode>0)return
        if(s%face_pull%group>0.or.s%box_draw%phase>0.or.s%mesh_only.or.s%mesh_pick.or.allocated(s%bow))return
        if(allocated(s%mesh_plan))return
        call begin_bow_edit(s%document,group,box%edit,error)
        if(len(error)>0)return
        box%stamp=document_undo_stamp(s%document)
        box%document=s%document%document_revision
        box%distance=real(box%edit%initial,dp)
        allocate(s%bow,source=box)
        call update_bow_distance(s,box%distance)
        call s%surface%setFocus()
        call s%status%showMessage('Drag the cyan handle or use Up/Down. Enter applies; Esc cancels.',3500)
        call s%surface%update()
    end subroutine arm_bow

    subroutine cancel_bow(s)
        type(studio_t),intent(inout) :: s
        if(allocated(s%bow))deallocate(s%bow)
        call s%status%setActivity('')
        call s%surface%update()
    end subroutine cancel_bow

    logical function bow_current(s) result(current)
        type(studio_t),intent(in) :: s
        current=.false.
        if(.not.allocated(s%bow))return
        if(allocated(s%construction).or.allocated(s%deformation%draft).or.s%transform_mode>0)return
        if(s%mesh_only.or.s%mesh_pick)return
        current=s%bow%document==s%document%document_revision.and.s%bow%stamp==document_undo_stamp(s%document)
    end function bow_current

    logical function bow_handle(s,camera,point,anchor,axis) result(visible)
        type(studio_t),intent(in) :: s
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(out) :: point(2),anchor(2),axis(2)
        real(dp) :: projected(3),length
        projected=project_vertex(camera,[1.0_dp+s%bow%distance,0.5_dp,0.5_dp])
        anchor=projected(:2)
        projected=rotate_for_view(camera,normal)
        axis=projected(:2)
        length=norm2(axis)
        point=anchor
        visible=.false.
        if(length<viewport_axis_min_projection)return
        point=anchor+49.0_dp*axis/length
        visible=workspace_view_hit(s,point(1),point(2))
    end function bow_handle

    subroutine begin_bow_drag(s,location)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: location(2)
        type(viewport_camera) :: camera
        real(dp) :: point(2),anchor(2),axis(2)
        if(.not.bow_current(s))then
            call cancel_bow(s)
            return
        end if
        if(.not.prepare_camera(s,camera))return
        if(.not.bow_handle(s,camera,point,anchor,axis))return
        if(norm2(location-point)>11.0_dp)return
        s%bow%dragging=.true.
        s%bow%start=location
        s%bow%axis=axis
        s%bow%scale=camera%scale
        s%bow%base=s%bow%distance
    end subroutine begin_bow_drag

    subroutine move_bow_drag(s,location)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: location(2)
        real(dp) :: delta
        logical :: valid
        if(.not.bow_current(s))then
            call cancel_bow(s)
            return
        end if
        if(.not.s%bow%dragging)return
        call viewport_axis_drag(location-s%bow%start,s%bow%axis,s%bow%scale,delta,valid)
        if(valid)call update_bow_distance(s,s%bow%base+delta)
    end subroutine move_bow_drag

    subroutine finish_bow_drag(s,location)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: location(2)
        call move_bow_drag(s,location)
        if(allocated(s%bow))s%bow%dragging=.false.
    end subroutine finish_bow_drag

    subroutine nudge_bow(s,direction)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: direction
        if(.not.bow_current(s))then
            call cancel_bow(s)
            return
        end if
        if(s%bow%dragging)return
        call update_bow_distance(s,s%bow%distance+0.005_dp*real(direction,dp))
    end subroutine nudge_bow

    subroutine update_bow_distance(s,distance)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: distance
        real(dp),parameter :: limit=real(bow_wall_limit,dp)
        real(dp) :: length_scale,values(3)
        character(96) :: caption
        character(2) :: unit
        character(:),allocatable :: suffix
        s%bow%distance=max(-limit,min(limit,distance))
        length_scale=display_length(1.0_dp,s%document%model_unit,s%document%display_unit)
        values=real(bow_volumes(real(s%bow%distance,rk)),dp)*length_scale**3
        unit=unit_symbol(s%document%display_unit)
        suffix=''
        if(len_trim(unit)>0)suffix=' '//trim(unit)//'³'
        write(caption,'(a,g0.5,2a,g0.5,a,g0.5,a,g0.5)') 'Wall ΔX ',s%bow%distance*length_scale,trim(unit), &
            '  |  Left ',values(1),'  Right ',values(2),'  Total ',values(3)
        call s%status%setActivity(trim(caption)//suffix//'  ·  Enter applies; Esc cancels.')
        call s%surface%update()
    end subroutine update_bow_distance

    subroutine commit_bow(s,changed,error)
        type(studio_t),intent(inout) :: s
        logical,intent(out) :: changed
        character(:),allocatable,intent(out) :: error
        changed=.false.
        error='The model changed during Bow. Start again.'
        if(.not.bow_current(s))then
            call cancel_bow(s)
            return
        end if
        if(s%bow%dragging)then
            error='Release the Bow handle before applying.'
            return
        end if
        call validate_bow_edit(s%document,s%bow%edit,real(s%bow%distance,rk),error)
        if(len(error)>0)return
        call apply_bow_edit(s%document,s%bow%edit,real(s%bow%distance,rk),changed,error)
        if(len(error)==0)call cancel_bow(s)
    end subroutine commit_bow

    subroutine paint_bow(painter,s,camera)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(viewport_camera),intent(in) :: camera
        integer :: i,j,axis
        real(dp) :: uv(2),point(2),anchor(2),projected(3),prior(3),direction(2),weight
        logical :: visible
        if(.not.bow_current(s))return
        visible=bow_handle(s,camera,point,anchor,direction)
        call painter%save()
        call painter%setPen(QPen(QColor('#82e6df'),1.0_dp))
        do axis=1,2
            do i=0,4
                prior=0.0_dp
                uv(axis)=real(i,dp)/4.0_dp
                do j=0,8
                    uv(3-axis)=real(j,dp)/8.0_dp
                    weight=16.0_dp*product(uv*(1.0_dp-uv))
                    projected=project_vertex(camera,[1.0_dp+s%bow%distance*weight,uv])
                    if(j>0)call painter%drawLine(prior(1),prior(2),projected(1),projected(2))
                    prior=projected
                end do
            end do
        end do
        if(visible)then
            call painter%setPen(QPen(QColor('#aef9ec'),2.0_dp))
            call painter%drawLine(anchor(1),anchor(2),point(1),point(2))
            call painter%setBrush(QColor('#24424c'))
            call draw_dot(painter,point,7.0_dp)
            call painter%drawText(point(1)+12.0_dp,point(2)-9.0_dp,'Bow wall')
        end if
        call painter%restore()
    end subroutine paint_bow
end module studio_viewport_bow

module studio_viewport_mesh_sizing
    use qt, only: QColor,QPainter,QPen
    use studio_state, only: studio_t,dp,scene_patch_drawn,sync_canvas_actions
    use studio_canvas_mesh_plan, only: begin_canvas_mesh_plan,adjust_canvas_mesh_plan,canvas_mesh_plan_current, &
        canvas_mesh_min_step,canvas_mesh_max_step,lock_canvas_mesh_interfaces
    use studio_mesh_operations, only: mesh_source_t,read_document_mesh_source
    use studio_viewport_camera, only: workspace_view_bounds
    use studio_viewport_primitives, only: draw_dot
    use studio_units, only: display_length,unit_symbol
    use studio_presentation_text, only: number_text
    implicit none(type,external)
    private
    public :: arm_canvas_mesh,cancel_canvas_mesh,press_canvas_mesh,move_canvas_mesh,finish_canvas_mesh,nudge_canvas_mesh
    public :: paint_canvas_mesh,canvas_mesh_feedback,toggle_canvas_mesh_lock
    real(dp),parameter :: panel_width=302.0_dp,panel_height=123.0_dp
contains

    subroutine arm_canvas_mesh(s,kind,patch_id,assembly_id,mesh_id,error)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: kind,patch_id,assembly_id,mesh_id
        character(:),allocatable,intent(out) :: error
        type(mesh_source_t) :: source
        real(dp) :: base,span
        integer :: i,id
        error='Finish the active tool or preview before sizing a mesh.'
        if(allocated(s%construction).or.allocated(s%deformation%draft).or.allocated(s%bow))return
        if(s%face_pull%group>0.or.s%box_draw%phase>0.or.s%transform_mode>0.or.s%curve_sketch%active.or.s%presenting)return
        source=read_document_mesh_source(s%document,kind,patch_id,assembly_id,mesh_id)
        error='Select a valid patch or assembly with a visible source.'
        if(.not.allocated(source%members))return
        if(size(source%members)==0)return
        base=0.0_dp
        if(source%mesh_id>0)base=real(s%document%meshes(source%mesh_id)%target_size,dp)
        if(base<=0.0_dp)then
            span=0.0_dp
            do i=1,size(source%members)
                id=source%members(i)
                if(.not.scene_patch_drawn(s,source%kind,id))cycle
                associate(patch=>s%document%scene%catalog(source%kind)%entries(id)%patch)
                    if(.not.allocated(patch%points))cycle
                    span=max(span,maxval(maxval(patch%points,dim=2)-minval(patch%points,dim=2)))
                end associate
            end do
            base=span/8.0_dp
        end if
        if(base<=0.0_dp)base=1.0_dp
        if(allocated(s%mesh_plan))deallocate(s%mesh_plan)
        allocate(s%mesh_plan)
        call begin_canvas_mesh_plan(s%document,source,base,s%mesh_plan,error)
        if(len(error)>0)then
            deallocate(s%mesh_plan)
            return
        end if
        call s%surface%setFocus()
        call canvas_mesh_feedback(s)
    end subroutine arm_canvas_mesh

    subroutine cancel_canvas_mesh(s)
        type(studio_t),intent(inout) :: s
        if(allocated(s%mesh_plan))deallocate(s%mesh_plan)
        call sync_canvas_actions(s)
        call s%status%setActivity('')
        call s%surface%update()
    end subroutine cancel_canvas_mesh

    function panel_origin(s) result(origin)
        type(studio_t),intent(in) :: s
        real(dp) :: origin(2),bounds(4)
        bounds=workspace_view_bounds(s)
        origin=[bounds(1)+16.0_dp,max(bounds(2)+12.0_dp,bounds(4)-panel_height-20.0_dp)]
    end function panel_origin

    function size_caption(s) result(label)
        type(studio_t),intent(in) :: s
        character(:),allocatable :: label
        character(2) :: unit
        unit=unit_symbol(s%document%display_unit)
        label='Target length: '//number_text(display_length(s%mesh_plan%target,s%document%model_unit,s%document%display_unit))
        if(len_trim(unit)>0)label=label//' '//trim(unit)
    end function size_caption

    subroutine canvas_mesh_feedback(s)
        type(studio_t),intent(inout) :: s
        character(24) :: total
        character(:),allocatable :: feedback
        if(.not.allocated(s%mesh_plan))return
        if(allocated(s%mesh_plan%cells))then
            write(total,'(i0)')s%mesh_plan%total
            feedback=trim(total)//' estimated cells · Generate when ready'
        else
            feedback=size_caption(s)//' · Finer or coarser; estimate before generating'
        end if
        if(s%mesh_plan%can_lock)then
            if(s%mesh_plan%locked)then
                feedback=feedback//' · Interfaces locked'
            else
                feedback=feedback//' · Keep seams retains existing interface counts'
            end if
        end if
        call s%status%setActivity(feedback)
        call sync_canvas_actions(s)
        if(.not.s%canvas_mesh_size%isNull())call s%canvas_mesh_size%setText(size_caption(s))
        call s%surface%update()
    end subroutine canvas_mesh_feedback

    subroutine press_canvas_mesh(s,x,y,confirm)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: x,y
        logical,intent(out) :: confirm
        real(dp) :: at(2)
        confirm=.false.
        if(.not.allocated(s%mesh_plan).or..not.s%canvas_mesh_slider%isNull())return
        at=[x,y]-panel_origin(s)
        if(at(1)<16.0_dp.or.at(1)>panel_width-16.0_dp)return
        if(at(2)>=85.0_dp.and.at(2)<=113.0_dp)then
            confirm=.true.
        else if(at(2)>=54.0_dp.and.at(2)<=83.0_dp)then
            s%mesh_plan%dragging=.true.
            call move_canvas_mesh(s,x)
        end if
    end subroutine press_canvas_mesh

    subroutine move_canvas_mesh(s,x)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: x
        real(dp) :: origin(2),fraction
        integer :: step
        if(.not.allocated(s%mesh_plan))return
        if(.not.s%mesh_plan%dragging)return
        origin=panel_origin(s)
        fraction=max(0.0_dp,min(1.0_dp,(x-origin(1)-20.0_dp)/(panel_width-40.0_dp)))
        step=canvas_mesh_min_step+nint(fraction*real(canvas_mesh_max_step-canvas_mesh_min_step,dp))
        call adjust_canvas_mesh_plan(s%mesh_plan,step)
        call canvas_mesh_feedback(s)
    end subroutine move_canvas_mesh

    subroutine finish_canvas_mesh(s,x)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: x
        call move_canvas_mesh(s,x)
        if(allocated(s%mesh_plan))s%mesh_plan%dragging=.false.
    end subroutine finish_canvas_mesh

    subroutine nudge_canvas_mesh(s,direction)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: direction
        if(.not.allocated(s%mesh_plan))return
        call adjust_canvas_mesh_plan(s%mesh_plan,s%mesh_plan%step+direction)
        call canvas_mesh_feedback(s)
    end subroutine nudge_canvas_mesh

    subroutine toggle_canvas_mesh_lock(s)
        type(studio_t),intent(inout) :: s
        if(.not.allocated(s%mesh_plan))return
        call lock_canvas_mesh_interfaces(s%mesh_plan)
        call canvas_mesh_feedback(s)
    end subroutine toggle_canvas_mesh_lock

    subroutine paint_canvas_mesh(painter,s)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        real(dp) :: origin(2),x,y,fraction
        character(:),allocatable :: caption
        character(24) :: total
        if(.not.allocated(s%mesh_plan).or..not.s%canvas_mesh_slider%isNull())return
        if(.not.canvas_mesh_plan_current(s%document,s%mesh_plan))return
        origin=panel_origin(s)
        x=origin(1)
        y=origin(2)
        call painter%save()
        call painter%setPen(QPen(QColor('#417279'),1.0_dp))
        call painter%setBrush(QColor('#142833'))
        call painter%drawRoundedRect(x,y,panel_width,panel_height,7.0_dp,7.0_dp)
        call painter%setPen(QPen(QColor('#e5fbf8')))
        caption='Mesh size   ·   Esc cancels'
        if(s%mesh_plan%can_lock)caption='Mesh size   ·   L locks seams   ·   Esc cancels'
        if(s%mesh_plan%locked)caption='Mesh size   ·   Seams locked   ·   L unlocks'
        call painter%drawText(x+12.0_dp,y+20.0_dp,caption)
        call painter%drawText(x+12.0_dp,y+39.0_dp,size_caption(s))
        call painter%drawText(x+18.0_dp,y+57.0_dp,'Finer')
        call painter%drawText(x+panel_width-60.0_dp,y+57.0_dp,'Coarser')
        call painter%setPen(QPen(QColor('#72a6aa'),2.0_dp))
        call painter%drawLine(x+20.0_dp,y+70.0_dp,x+panel_width-20.0_dp,y+70.0_dp)
        fraction=real(s%mesh_plan%step-canvas_mesh_min_step,dp)/real(canvas_mesh_max_step-canvas_mesh_min_step,dp)
        call painter%setBrush(QColor('#82e6df'))
        call draw_dot(painter,[x+20.0_dp+fraction*(panel_width-40.0_dp),y+70.0_dp],6.0_dp)
        call painter%setBrush(QColor('#24424c'))
        call painter%drawRoundedRect(x+16.0_dp,y+85.0_dp,panel_width-32.0_dp,28.0_dp,5.0_dp,5.0_dp)
        caption='Estimate cell counts'
        if(allocated(s%mesh_plan%cells))then
            write(total,'(i0)')s%mesh_plan%total
            caption='Generate · '//trim(total)//' estimated cells'
        end if
        call painter%setPen(QPen(QColor('#e5fbf8')))
        call painter%drawText(x+27.0_dp,y+103.0_dp,caption)
        call painter%restore()
    end subroutine paint_canvas_mesh
end module studio_viewport_mesh_sizing

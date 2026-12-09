module studio_viewport_mesh_sizing
    use qt, only: QColor,QPainter,QPen
    use studio_state, only: studio_t,dp,scene_patch_drawn,sync_canvas_actions,callback_workspace
    use studio_canvas_mesh_plan, only: begin_canvas_mesh_plan,adjust_canvas_mesh_plan,canvas_mesh_plan_current, &
        canvas_mesh_min_step,canvas_mesh_max_step,lock_canvas_mesh_interfaces,review_canvas_mesh_plan
    use studio_mesh_operations, only: mesh_source_t,read_document_mesh_source
    use studio_viewport_camera, only: workspace_view_bounds,workspace_view_hit,viewport_camera,prepare_camera,project_vertex
    use studio_viewport_primitives, only: draw_dot
    use studio_units, only: display_length,unit_symbol
    use studio_presentation_text, only: number_text,integer_text
    implicit none(type,external)
    private
    public :: arm_canvas_mesh,cancel_canvas_mesh,press_canvas_mesh,move_canvas_mesh,finish_canvas_mesh,nudge_canvas_mesh
    public :: paint_canvas_mesh,canvas_mesh_feedback,toggle_canvas_mesh_lock,mesh_ruler_geometry
    public :: schedule_canvas_mesh_estimate,refresh_live_mesh_estimate
    real(dp),parameter :: panel_width=248.0_dp,panel_height=110.0_dp
    integer,parameter :: mesh_estimate_pause_ms=130
contains

    subroutine arm_canvas_mesh(s,kind,patch_id,assembly_id,mesh_id,error)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: kind,patch_id,assembly_id,mesh_id
        character(:),allocatable,intent(out) :: error
        type(mesh_source_t) :: source
        real(dp) :: base,span,lo(3),hi(3)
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
        s%mesh_ruler_anchored=.false.
        span=0.0_dp
        do i=1,size(source%members)
            id=source%members(i)
            if(.not.scene_patch_drawn(s,source%kind,id))cycle
            associate(patch=>s%document%scene%catalog(source%kind)%entries(id)%patch)
                if(.not.allocated(patch%points))cycle
                if(size(patch%points,2)==0)cycle
                lo=minval(patch%points,dim=2)
                hi=maxval(patch%points,dim=2)
                span=max(span,maxval(hi-lo))
                if(.not.s%mesh_ruler_anchored.or.id==patch_id)then
                    s%mesh_ruler_anchor=0.5_dp*(lo+hi)
                    s%mesh_ruler_anchored=.true.
                end if
            end associate
        end do
        if(base<=0.0_dp)base=span/8.0_dp
        if(base<=0.0_dp)base=1.0_dp
        if(allocated(s%mesh_plan))deallocate(s%mesh_plan)
        allocate(s%mesh_plan)
        call begin_canvas_mesh_plan(s%document,source,base,s%mesh_plan,error)
        if(len(error)>0)then
            deallocate(s%mesh_plan)
            return
        end if
        call s%surface%setFocus()
        call schedule_canvas_mesh_estimate(s)
    end subroutine arm_canvas_mesh

    subroutine cancel_canvas_mesh(s)
        type(studio_t),intent(inout) :: s
        if(allocated(s%mesh_plan))deallocate(s%mesh_plan)
        s%mesh_ruler_anchored=.false.
        s%mesh_ruler_visible=.false.
        if(allocated(s%mesh_estimate_error))deallocate(s%mesh_estimate_error)
        if(.not.s%mesh_estimate_timer%isNull())call s%mesh_estimate_timer%stop()
        call sync_canvas_actions(s)
        call s%status%setActivity('')
        call s%surface%update()
    end subroutine cancel_canvas_mesh

    subroutine mesh_ruler_geometry(s,origin,anchor,ready,linked)
        type(studio_t),intent(in) :: s
        real(dp),intent(out) :: origin(2),anchor(2)
        logical,intent(out) :: ready,linked
        real(dp) :: bounds(4),projected(3),limits(2)
        type(viewport_camera) :: camera

        bounds=workspace_view_bounds(s)
        ready=.false.
        linked=.false.
        origin=0.0_dp
        anchor=0.0_dp
        if(bounds(3)-bounds(1)<panel_width+24.0_dp.or.bounds(4)-bounds(2)<panel_height+30.0_dp)return
        origin=[bounds(1)+12.0_dp,bounds(4)-panel_height-16.0_dp]
        if(s%mesh_ruler_anchored)then
            if(prepare_camera(s,camera))then
                projected=project_vertex(camera,s%mesh_ruler_anchor)
                anchor=projected(:2)
                linked=workspace_view_hit(s,anchor(1),anchor(2))
                if(linked)then
                    limits=[bounds(3)-panel_width-12.0_dp,bounds(4)-panel_height-16.0_dp]
                    origin=anchor+[26.0_dp,16.0_dp]
                    if(origin(1)>limits(1))origin(1)=anchor(1)-panel_width-26.0_dp
                    if(origin(2)>limits(2))origin(2)=anchor(2)-panel_height-16.0_dp
                    origin=max(bounds(:2)+[12.0_dp,18.0_dp],min(limits,origin))
                end if
            end if
        end if
        ready=workspace_view_hit(s,origin(1)+2.0_dp,origin(2)+2.0_dp).and. &
            workspace_view_hit(s,origin(1)+panel_width-2.0_dp,origin(2)+panel_height-2.0_dp)
        if(.not.ready.and.linked)then
            origin=[bounds(1)+12.0_dp,bounds(4)-panel_height-16.0_dp]
            ready=workspace_view_hit(s,origin(1)+2.0_dp,origin(2)+2.0_dp).and. &
                workspace_view_hit(s,origin(1)+panel_width-2.0_dp,origin(2)+panel_height-2.0_dp)
        end if
    end subroutine mesh_ruler_geometry

    function size_caption(s) result(label)
        type(studio_t),intent(in) :: s
        character(:),allocatable :: label
        character(2) :: unit
        unit=unit_symbol(s%document%display_unit)
        label='Target length: '//number_text(display_length(s%mesh_plan%target,s%document%model_unit,s%document%display_unit))
        if(len_trim(unit)>0)label=label//' '//trim(unit)
    end function size_caption

    subroutine schedule_canvas_mesh_estimate(s)
        type(studio_t),intent(inout) :: s

        if(.not.allocated(s%mesh_plan))return
        if(allocated(s%mesh_estimate_error))deallocate(s%mesh_estimate_error)
        if(.not.s%mesh_estimate_timer%isNull())then
            if(allocated(s%mesh_plan%cells))then
                call s%mesh_estimate_timer%stop()
            else
                call s%mesh_estimate_timer%start(mesh_estimate_pause_ms)
            end if
        end if
        call canvas_mesh_feedback(s)
    end subroutine schedule_canvas_mesh_estimate

    subroutine refresh_live_mesh_estimate(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        character(:),allocatable :: error

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.allocated(s%mesh_plan))return
        if(.not.canvas_mesh_plan_current(s%document,s%mesh_plan))then
            call cancel_canvas_mesh(s)
            return
        end if
        if(allocated(s%mesh_plan%cells))return
        if(s%dragging.or.s%updating)then
            if(.not.s%mesh_estimate_timer%isNull())call s%mesh_estimate_timer%start(mesh_estimate_pause_ms)
            return
        end if
        call review_canvas_mesh_plan(s%document,s%mesh_plan,error)
        if(len(error)>0)s%mesh_estimate_error=error
        call canvas_mesh_feedback(s)
    end subroutine refresh_live_mesh_estimate

    subroutine canvas_mesh_feedback(s)
        type(studio_t),intent(inout) :: s
        character(24) :: total
        character(:),allocatable :: feedback
        real(dp) :: origin(2),anchor(2)
        logical :: fits,linked

        if(.not.allocated(s%mesh_plan))return
        call mesh_ruler_geometry(s,origin,anchor,fits,linked)
        s%mesh_ruler_visible=fits
        if(allocated(s%mesh_plan%cells))then
            write(total,'(i0)')s%mesh_plan%total
            feedback=trim(total)//' estimated cells · Generate when ready'
        else
            feedback=size_caption(s)//' · Counting cells…'
            if(allocated(s%mesh_estimate_error))feedback=s%mesh_estimate_error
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
        call s%surface%QWidget%update()
    end subroutine canvas_mesh_feedback

    subroutine press_canvas_mesh(s,x,y,confirm)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: x,y
        logical,intent(out) :: confirm
        real(dp) :: at(2),origin(2),anchor(2)
        logical :: ready,linked

        confirm=.false.
        if(.not.allocated(s%mesh_plan))return
        if(.not.canvas_mesh_plan_current(s%document,s%mesh_plan))return
        call mesh_ruler_geometry(s,origin,anchor,ready,linked)
        if(.not.ready)return
        at=[x,y]-origin
        if(at(2)>=1.0_dp.and.at(2)<=24.0_dp.and.at(1)>=panel_width-29.0_dp.and.at(1)<=panel_width-1.0_dp)then
            call cancel_canvas_mesh(s)
            return
        end if
        if(at(2)>=22.0_dp.and.at(2)<=42.0_dp.and.at(1)>=panel_width-63.0_dp.and.at(1)<=panel_width-8.0_dp)then
            if(s%mesh_plan%can_lock)then
                call toggle_canvas_mesh_lock(s)
                return
            end if
        end if
        if(at(1)<16.0_dp.or.at(1)>panel_width-16.0_dp)return
        if(at(2)>=76.0_dp.and.at(2)<=104.0_dp)then
            confirm=allocated(s%mesh_plan%cells)
        else if(at(2)>=46.0_dp.and.at(2)<=74.0_dp)then
            s%mesh_plan%dragging=.true.
            s%mesh_ruler_drag_x=origin(1)
            call move_canvas_mesh(s,x)
        end if
    end subroutine press_canvas_mesh

    subroutine move_canvas_mesh(s,x)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: x
        real(dp) :: fraction
        integer :: step

        if(.not.allocated(s%mesh_plan))return
        if(.not.s%mesh_plan%dragging)return
        if(.not.canvas_mesh_plan_current(s%document,s%mesh_plan))return
        fraction=max(0.0_dp,min(1.0_dp,(x-s%mesh_ruler_drag_x-20.0_dp)/(panel_width-40.0_dp)))
        step=canvas_mesh_min_step+nint(fraction*real(canvas_mesh_max_step-canvas_mesh_min_step,dp))
        if(step==s%mesh_plan%step)return
        call adjust_canvas_mesh_plan(s%mesh_plan,step)
        call schedule_canvas_mesh_estimate(s)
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
        call schedule_canvas_mesh_estimate(s)
    end subroutine nudge_canvas_mesh

    subroutine toggle_canvas_mesh_lock(s)
        type(studio_t),intent(inout) :: s
        if(.not.allocated(s%mesh_plan))return
        if(.not.s%mesh_plan%can_lock)return
        call lock_canvas_mesh_interfaces(s%mesh_plan)
        call schedule_canvas_mesh_estimate(s)
    end subroutine toggle_canvas_mesh_lock

    subroutine paint_canvas_mesh(painter,s)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        real(dp) :: origin(2),anchor(2),tip(2),x,y,fraction,mark
        character(:),allocatable :: caption
        character(24) :: total
        logical :: ready,linked

        if(.not.allocated(s%mesh_plan))return
        if(.not.canvas_mesh_plan_current(s%document,s%mesh_plan))return
        call mesh_ruler_geometry(s,origin,anchor,ready,linked)
        if(.not.ready)return
        x=origin(1)
        y=origin(2)
        call painter%save()
        call painter%setPen(QPen(QColor('#77d9db'),1.4_dp))
        if(linked)then
            tip=max(origin,min(origin+[panel_width,panel_height],anchor))
            call painter%drawLine(anchor(1),anchor(2),tip(1),tip(2))
            call painter%setBrush(QColor('#193843'))
            call draw_dot(painter,anchor,4.0_dp)
        end if
        call painter%setPen(QPen(QColor('#416e78'),1.0_dp))
        call painter%setBrush(QColor('#142833'))
        call painter%drawRoundedRect(x,y,panel_width,panel_height,7.0_dp,7.0_dp)
        call painter%setPen(QPen(QColor('#edf9fa')))
        caption='Size this mesh'
        if(s%mesh_plan%source%assembly_id>0)then
            caption='Size joined mesh · '//integer_text(size(s%mesh_plan%source%members))//' patches'
        end if
        if(s%mesh_plan%locked)caption='Size joined mesh · Seams locked'
        call painter%drawText(x+12.0_dp,y+18.0_dp,caption)
        call painter%drawText(x+panel_width-23.0_dp,y+18.0_dp,'×')
        if(s%mesh_plan%can_lock)then
            caption='Lock'
            if(s%mesh_plan%locked)caption='Unlock'
            call painter%drawText(x+panel_width-57.0_dp,y+36.0_dp,caption)
        end if
        call painter%setPen(QPen(QColor('#c1d9e3')))
        call painter%drawText(x+12.0_dp,y+36.0_dp,size_caption(s))
        call painter%drawText(x+20.0_dp,y+53.0_dp,'Finer')
        call painter%drawText(x+panel_width-60.0_dp,y+53.0_dp,'Coarser')
        call painter%setPen(QPen(QColor('#72a6aa'),2.0_dp))
        call painter%drawLine(x+20.0_dp,y+64.0_dp,x+panel_width-20.0_dp,y+64.0_dp)
        fraction=real(s%mesh_plan%step-canvas_mesh_min_step,dp)/real(canvas_mesh_max_step-canvas_mesh_min_step,dp)
        mark=x+20.0_dp+fraction*(panel_width-40.0_dp)
        call painter%setPen(QPen(QColor('#183943'),1.4_dp))
        call painter%setBrush(QColor('#a1f2eb'))
        call draw_dot(painter,[mark,y+64.0_dp],7.0_dp)
        call painter%setBrush(QColor('#24505b'))
        call painter%drawRoundedRect(x+16.0_dp,y+76.0_dp,panel_width-32.0_dp,28.0_dp,5.0_dp,5.0_dp)
        caption='Counting cells…'
        if(allocated(s%mesh_estimate_error))caption='Change size to retry'
        if(allocated(s%mesh_plan%cells))then
            write(total,'(i0)')s%mesh_plan%total
            caption='Generate · '//trim(total)//' cells'
        end if
        call painter%setPen(QPen(QColor('#effdfb')))
        call painter%drawText(x+26.0_dp,y+95.0_dp,caption)
        call painter%restore()
    end subroutine paint_canvas_mesh
end module studio_viewport_mesh_sizing

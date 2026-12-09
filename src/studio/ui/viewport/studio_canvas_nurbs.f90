! On-canvas spline workbench: state and actions, no second geometry implementation.
module studio_canvas_nurbs
    use qt, only: QColor,QPainter,QPen,Qt_DashLine
    use studio_state, only: studio_t,canvas_nurbs_edit_t,dp,scene_patch_drawn,sync_canvas_actions,callback_workspace
    use studio_viewport_camera, only: viewport_camera,project_vertex,prepare_camera,rotate_for_view
    use studio_viewport_primitives, only: draw_dot
    use studio_selection, only: selection_target_t,selection_patch,pick_face,pick_edge
    use studio_edit_history, only: document_undo_stamp
    use studio_construction_draft, only: construction_draft
    use studio_forcad, only: studio_native_patch
    use studio_construction_transaction, only: prepare_canvas_section
    use studio_canvas_parametric, only: canvas_native_parameter,nearest_editable_knot,commit_canvas_parametric, &
        sample_canvas_section,canvas_knot_handle,stage_canvas_knot_move,commit_canvas_knot_move
    use studio_presentation_text, only: integer_text,number_text
    implicit none(type,external)
    private
    public :: arm_canvas_nurbs,cancel_canvas_nurbs,update_canvas_nurbs,canvas_nurbs_current
    public :: review_canvas_nurbs_section,apply_canvas_nurbs_edit,rebuild_canvas_section_guide,paint_canvas_section_guide
    public :: begin_canvas_knot_drag,move_canvas_knot_drag,finish_canvas_knot_drag,begin_direct_knot_drag

contains

    subroutine arm_canvas_nurbs(s,target,error)
        type(studio_t),intent(inout) :: s
        type(selection_target_t),intent(in) :: target
        character(:),allocatable,intent(out) :: error
        real(dp) :: native

        error='Finish the active tool or preview before editing the NURBS structure.'
        if(s%presenting.or.s%dragging.or.s%control_dragging.or.s%transform_mode>0)return
        if(s%curve_sketch%active.or.s%canvas_build%command/=0.or.s%box_draw%phase>0.or.s%face_pull%group>0)return
        if(allocated(s%construction).or.allocated(s%mesh_plan).or.allocated(s%bow).or.allocated(s%deformation%draft))return
        error='Select one visible spline patch or its boundary.'
        if(target%category/=selection_patch.or..not.scene_patch_drawn(s,target%rank,target%id))return
        if(.not.canvas_native_parameter(s%document,target,1,0.5_dp,native))return
        s%canvas_nurbs=canvas_nurbs_edit_t()
        s%canvas_nurbs%active=.true.
        s%canvas_nurbs%target=target
        s%canvas_nurbs%document=s%document%document_revision
        s%canvas_nurbs%stamp=document_undo_stamp(s%document)
        if((target%rank==3.and.target%feature==pick_face).or.(target%rank==2.and.target%feature==pick_edge))then
            s%canvas_nurbs%axis=(target%item+1)/2
            s%canvas_nurbs%step=merge(0,1000,mod(target%item,2)==1)
        end if
        call update_canvas_nurbs(s)
        error=''
    end subroutine arm_canvas_nurbs

    logical function canvas_nurbs_current(s) result(current)
        type(studio_t),intent(in) :: s
        current=s%canvas_nurbs%active.and.s%canvas_nurbs%document==s%document%document_revision.and. &
            s%canvas_nurbs%stamp==document_undo_stamp(s%document)
    end function canvas_nurbs_current

    subroutine cancel_canvas_nurbs(s)
        type(studio_t),intent(inout) :: s

        s%canvas_nurbs=canvas_nurbs_edit_t()
        if(.not.s%canvas_nurbs_timer%isNull())call s%canvas_nurbs_timer%stop()
        call sync_canvas_actions(s)
        call s%surface%setFocus()
        call s%surface%update()
    end subroutine cancel_canvas_nurbs

    subroutine update_canvas_nurbs(s,inspect_knot)
        type(studio_t),intent(inout) :: s
        logical,optional,intent(in) :: inspect_knot
        character(3),parameter :: axes='UVW'
        integer :: axis,i
        real(dp) :: fraction,value,knot
        character(:),allocatable :: caption

        call sync_canvas_actions(s)
        if(.not.s%canvas_nurbs%active.or.s%canvas_nurbs_panel%isNull())return
        axis=s%canvas_nurbs%axis
        fraction=real(s%canvas_nurbs%step,dp)/1000.0_dp
        do i=1,3
            call s%canvas_nurbs_axis(i)%setVisible(i<=s%canvas_nurbs%target%rank)
            call s%canvas_nurbs_axis(i)%setChecked(i==axis)
        end do
        if(s%canvas_nurbs_position%value()/=s%canvas_nurbs%step)call s%canvas_nurbs_position%setValue(s%canvas_nurbs%step)
        call s%canvas_nurbs_extract%setVisible(s%canvas_nurbs%target%rank>=2)
        call s%canvas_nurbs_link%setVisible(s%canvas_nurbs%target%rank>=2)
        call s%canvas_nurbs_link%setChecked(s%canvas_nurbs%linked)
        caption='Position '//integer_text(nint(100.0_dp*fraction))//'%'
        if(canvas_native_parameter(s%document,s%canvas_nurbs%target,axis,fraction,value))then
            caption=axes(axis:axis)//' = '//number_text(value)//' · '//caption
            if(present(inspect_knot))then
                if(inspect_knot)then
                    if(nearest_editable_knot(s%document,s%canvas_nurbs%target,axis,value,knot))then
                        caption=caption//' · Nearest knot '//number_text(knot)
                    end if
                end if
            end if
        end if
        call s%canvas_nurbs_readout%setText(caption)
        s%canvas_nurbs%knot_handle=.false.
        if(allocated(s%canvas_nurbs%section_guide))deallocate(s%canvas_nurbs%section_guide)
        if(.not.s%canvas_nurbs_timer%isNull())call s%canvas_nurbs_timer%start(40)
        call s%surface%QWidget%update()
    end subroutine update_canvas_nurbs


    subroutine rebuild_canvas_section_guide(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(studio_native_patch) :: candidate
        character(:),allocatable :: error
        real(dp) :: fraction

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.canvas_nurbs_current(s))return
        associate(nurbs=>s%canvas_nurbs)

            if(nurbs%knot_drag)then
                call stage_canvas_knot_move(s%document,nurbs%target,nurbs%axis,nurbs%knot_neighbors(2), &
                    nurbs%knot_value,candidate,error)
                if(len(error)==0)then
                    fraction=(nurbs%knot_value-nurbs%knot_bounds(1))/(nurbs%knot_bounds(2)-nurbs%knot_bounds(1))
                    call sample_canvas_section(s%document,nurbs%target,nurbs%axis,fraction,nurbs%section_guide,candidate)
                end if
            else
                fraction=real(nurbs%step,dp)/1000.0_dp
                call sample_canvas_section(s%document,nurbs%target,nurbs%axis,fraction,nurbs%section_guide)
                call canvas_knot_handle(s%document,nurbs%target,nurbs%axis,fraction,nurbs%knot_point, &
                    nurbs%knot_tangent,nurbs%knot_neighbors,nurbs%knot_bounds,nurbs%knot_handle)
                if(nurbs%knot_handle)nurbs%knot_value=nurbs%knot_neighbors(2)
            end if
        end associate
        call s%surface%QWidget%update()
    end subroutine rebuild_canvas_section_guide

    subroutine paint_canvas_section_guide(painter,s,camera)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(viewport_camera),intent(in) :: camera

        character(3),parameter :: axes='UVW'
        real(dp) :: points(3,17),knot(3)
        integer :: line,i,n

        if(.not.canvas_nurbs_current(s))return
        call painter%save()
        call painter%setPen(QPen(QColor('#142533'),4.0_dp))
        call painter%setBrush(QColor('#99ddff'))

        if(allocated(s%canvas_nurbs%section_guide))then
        associate(guide=>s%canvas_nurbs%section_guide)
            n=size(guide,2)
            do line=1,size(guide,3)
                do i=1,n
                    points(:,i)=project_vertex(camera,guide(:,i,line))
                end do
                if(n==1)then
                    call draw_dot(painter,points(:2,1),5.0_dp)
                else
                    call painter%setPen(QPen(QColor('#142533'),4.0_dp))
                    call painter%drawPolyline(points(1,:n),points(2,:n))
                    call painter%setPen(QPen(QColor('#99ddff'),2.0_dp,Qt_DashLine))
                    call painter%drawPolyline(points(1,:n),points(2,:n))
                end if
            end do

        end associate
        end if
        associate(n=>s%canvas_nurbs)
            if(n%knot_handle)then
                knot=project_vertex(camera,n%knot_point+(n%knot_value-n%knot_neighbors(2))*n%knot_tangent)
                call painter%setPen(QPen(QColor('#172630'),1.8_dp))
                call painter%setBrush(QColor('#f6cb84'))
                call draw_dot(painter,knot(:2),6.0_dp)
                call painter%setPen(QPen(QColor('#f7dda8')))
                call painter%drawText(knot(1)+9.0_dp,knot(2)-8.0_dp,axes(n%axis:n%axis)//' knot '//number_text(n%knot_value))
            end if
        end associate
        call painter%restore()
    end subroutine paint_canvas_section_guide

    logical function begin_direct_knot_drag(s,target,axis,parameters,screen) result(hit)
        type(studio_t),intent(inout) :: s
        type(selection_target_t),intent(in) :: target
        integer,intent(in) :: axis
        real(dp),intent(in) :: parameters(3),screen(2)
        type(canvas_nurbs_edit_t) :: edit
        type(viewport_camera) :: camera

        hit=.false.
        if(.not.prepare_camera(s,camera))return
        call canvas_knot_handle(s%document,target,axis,0.0_dp,edit%knot_point,edit%knot_tangent, &
            edit%knot_neighbors,edit%knot_bounds,edit%knot_handle,parameters)
        if(.not.edit%knot_handle)return
        if(norm2(rotate_for_view(camera,edit%knot_tangent)*[1.0_dp,1.0_dp,0.0_dp])*camera%scale<= &
            12.0_dp/(edit%knot_bounds(2)-edit%knot_bounds(1)))return
        edit%active=.true.
        edit%direct=.true.
        edit%target=target
        edit%axis=axis
        edit%document=s%document%document_revision
        edit%stamp=document_undo_stamp(s%document)
        call start_knot_drag(edit,camera,screen)
        s%canvas_nurbs=edit
        call s%surface%QWidget%update()
        hit=.true.
    end function begin_direct_knot_drag

    subroutine begin_canvas_knot_drag(s,screen)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: screen(2)
        type(viewport_camera) :: camera
        real(dp) :: projected(3)

        if(.not.canvas_nurbs_current(s).or..not.s%canvas_nurbs%knot_handle)return
        if(.not.prepare_camera(s,camera))return
        projected=project_vertex(camera,s%canvas_nurbs%knot_point)
        if(norm2(projected(:2)-screen)>12.0_dp)return
        call start_knot_drag(s%canvas_nurbs,camera,screen)
    end subroutine begin_canvas_knot_drag

    subroutine start_knot_drag(edit,camera,screen)
        type(canvas_nurbs_edit_t),intent(inout) :: edit
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: screen(2)
        real(dp) :: tangent(3),scale

        tangent=rotate_for_view(camera,edit%knot_tangent)
        scale=norm2(tangent(:2))*camera%scale
        if(scale>12.0_dp/(edit%knot_bounds(2)-edit%knot_bounds(1)))then
            edit%knot_axis_screen=tangent(:2)/norm2(tangent(:2))
            edit%knot_parameter_per_pixel=1.0_dp/scale
        else
            edit%knot_axis_screen=[0.0_dp,-1.0_dp]
            edit%knot_parameter_per_pixel=(edit%knot_bounds(2)-edit%knot_bounds(1))/150.0_dp
        end if
        edit%knot_start=screen
        edit%knot_drag=.true.
        edit%knot_value=edit%knot_neighbors(2)
    end subroutine start_knot_drag

    subroutine move_canvas_knot_drag(s,screen)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: screen(2)
        real(dp) :: lower,upper,trial,displacement

        if(.not.canvas_nurbs_current(s).or..not.s%canvas_nurbs%knot_drag)return
        associate(n=>s%canvas_nurbs)
            lower=nearest(n%knot_neighbors(1),1.0_dp)
            upper=nearest(n%knot_neighbors(3),-1.0_dp)
            displacement=dot_product(screen-n%knot_start,n%knot_axis_screen)
            if(abs(displacement)<3.0_dp)displacement=0.0_dp
            trial=n%knot_neighbors(2)+n%knot_parameter_per_pixel*displacement
            trial=max(lower,min(upper,trial))
            if(trial==n%knot_value)return
            n%knot_value=trial
        end associate
        if(.not.s%canvas_nurbs_timer%isNull())then
            if(.not.s%canvas_nurbs_timer%isActive())call s%canvas_nurbs_timer%start(33)
        end if
        call s%surface%QWidget%update()
    end subroutine move_canvas_knot_drag

    subroutine finish_canvas_knot_drag(s,changed,error)
        type(studio_t),intent(inout) :: s
        logical,intent(out) :: changed
        character(:),allocatable,intent(out) :: error

        changed=.false.
        error=''
        if(.not.s%canvas_nurbs%knot_drag)return
        if(.not.canvas_nurbs_current(s))then
            call cancel_canvas_nurbs(s)
            error='The model changed during the knot drag. Grab the knot again.'
            return
        end if
        associate(n=>s%canvas_nurbs)
            n%knot_drag=.false.
            call commit_canvas_knot_move(s%document,n%target,n%axis,n%knot_neighbors(2),n%knot_value,changed,error)
        end associate
        if(changed.or.s%canvas_nurbs%direct)then
            call cancel_canvas_nurbs(s)
        else
            call update_canvas_nurbs(s)
        end if
    end subroutine finish_canvas_knot_drag

    subroutine review_canvas_nurbs_section(s,draft,error)
        type(studio_t),intent(inout) :: s
        type(construction_draft),allocatable,intent(out) :: draft
        character(:),allocatable,intent(out) :: error

        error='The model changed. Reopen the NURBS workbench.'
        if(.not.canvas_nurbs_current(s))then
            call cancel_canvas_nurbs(s)
            return
        end if
        call prepare_canvas_section(s%document,s%canvas_nurbs%target,s%canvas_nurbs%axis, &
            real(s%canvas_nurbs%step,dp)/1000.0_dp,s%canvas_nurbs%linked,draft,error)
        if(len(error)==0)call cancel_canvas_nurbs(s)
    end subroutine review_canvas_nurbs_section

    subroutine apply_canvas_nurbs_edit(s,operation,created,assembly,changed,error,tolerance)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: operation
        integer,intent(out) :: created,assembly
        logical,intent(out) :: changed
        character(:),allocatable,intent(out) :: error

        real(dp),intent(in),optional :: tolerance

        created=0
        assembly=0
        changed=.false.
        error='The model changed. Reopen the NURBS workbench.'
        if(.not.canvas_nurbs_current(s))then
            call cancel_canvas_nurbs(s)
            return
        end if
        call commit_canvas_parametric(s%document,s%canvas_nurbs%target,s%canvas_nurbs%axis,operation, &
            real(s%canvas_nurbs%step,dp)/1000.0_dp,created,assembly,changed,error,tolerance)
        if(changed)call cancel_canvas_nurbs(s)
    end subroutine apply_canvas_nurbs_edit
end module studio_canvas_nurbs

! On-canvas spline workbench: state and actions, no second geometry implementation.
module studio_canvas_nurbs
    use qt, only: QColor,QPainter,QPen,Qt_DashLine
    use studio_state, only: studio_t,canvas_nurbs_edit_t,dp,scene_patch_drawn,sync_canvas_actions,callback_workspace
    use studio_viewport_camera, only: viewport_camera,project_vertex
    use studio_viewport_primitives, only: draw_dot
    use studio_selection, only: selection_target_t,selection_patch,pick_face,pick_edge
    use studio_edit_history, only: document_undo_stamp
    use studio_construction_draft, only: construction_draft
    use studio_construction_transaction, only: prepare_canvas_section
    use studio_canvas_parametric, only: canvas_native_parameter,nearest_editable_knot,commit_canvas_parametric,sample_canvas_section
    use studio_presentation_text, only: integer_text,number_text
    implicit none(type,external)
    private
    public :: arm_canvas_nurbs,cancel_canvas_nurbs,update_canvas_nurbs,canvas_nurbs_current
    public :: review_canvas_nurbs_section,apply_canvas_nurbs_edit,rebuild_canvas_section_guide,paint_canvas_section_guide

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
        if(allocated(s%canvas_nurbs%section_guide))deallocate(s%canvas_nurbs%section_guide)
        if(.not.s%canvas_nurbs_timer%isNull())call s%canvas_nurbs_timer%start(40)
        call s%surface%QWidget%update()
    end subroutine update_canvas_nurbs

    subroutine rebuild_canvas_section_guide(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.canvas_nurbs_current(s))return
        associate(nurbs=>s%canvas_nurbs)
            call sample_canvas_section(s%document,nurbs%target,nurbs%axis,real(nurbs%step,dp)/1000.0_dp,nurbs%section_guide)
        end associate
        call s%surface%QWidget%update()
    end subroutine rebuild_canvas_section_guide

    subroutine paint_canvas_section_guide(painter,s,camera)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(viewport_camera),intent(in) :: camera
        real(dp) :: points(3,17)
        integer :: line,i,n

        if(.not.canvas_nurbs_current(s))return
        if(.not.allocated(s%canvas_nurbs%section_guide))return
        call painter%save()
        call painter%setPen(QPen(QColor('#142533'),4.0_dp))
        call painter%setBrush(QColor('#99ddff'))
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
        call painter%restore()
    end subroutine paint_canvas_section_guide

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

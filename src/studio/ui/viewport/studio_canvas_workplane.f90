! One drawing frame is shared by the cursor, ruler, gestures and exact geometry publication.
module studio_canvas_workplane
    use qt, only: QColor,QPainter,QPen
    use studio_state, only: studio_t,dp
    use studio_workplane_frame, only: world_xy,face_plane,canvas_frame_t,world_drawing_frame,face_drawing_frame,frame_world_point
    use studio_single_patch, only: single_patch_lineage,single_patch_revision
    use studio_selection, only: selection_target_t
    use studio_viewport_camera, only: viewport_camera,viewport_local_plane_point,prepare_camera,project_vertex,workspace_view_bounds
    use studio_viewport_primitives, only: draw_dot
    use studio_units, only: model_length,display_length,unit_symbol
    use studio_presentation_text, only: number_text
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none(type,external)
    private
    public :: reset_world_plane,set_picked_plane,refresh_drawing_context,track_drawing_cursor,drawing_frame_current
    public :: drawing_plane_point,paint_drawing_plane,drawing_frame_label,remember_drawing_cursor,refresh_drawing_readout
contains

    subroutine reset_world_plane(s,kind)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: kind

        s%drawing_frame=world_drawing_frame(kind)
        s%drawing_document=s%document%document_revision
        s%drawing_reference_lineage=0
        s%drawing_source_revision=0

        s%drawing_cursor_valid=.false.
        s%drawing_pick_face=.false.
        call refresh_drawing_readout(s)
    end subroutine reset_world_plane

    subroutine set_picked_plane(s,target,error)
        type(studio_t),intent(inout) :: s
        type(selection_target_t),intent(in) :: target
        character(:),allocatable,intent(out) :: error

        type(canvas_frame_t) :: frame

        call face_drawing_frame(s%document%patches,target,frame,error)
        if(len(error)>0)return
        s%drawing_frame=frame
        s%drawing_document=s%document%document_revision
        s%drawing_reference_lineage=single_patch_lineage(s%document%patches,target%rank,target%id)
        s%drawing_source_revision=single_patch_revision(target%rank,target%id,s%document%patches)

        s%drawing_cursor_valid=.false.
        s%drawing_pick_face=.false.
        call refresh_drawing_readout(s)
    end subroutine set_picked_plane

    logical function drawing_frame_current(s) result(current)
        type(studio_t),intent(in) :: s
        type(selection_target_t) :: source

        current=s%drawing_document==s%document%document_revision
        if(.not.current)return
        source=s%drawing_frame%source
        if(source%id<=0)return
        current=single_patch_lineage(s%document%patches,source%rank,source%id)==s%drawing_reference_lineage.and. &
            single_patch_revision(source%rank,source%id,s%document%patches)==s%drawing_source_revision
    end function drawing_frame_current

    subroutine refresh_drawing_context(s)
        type(studio_t),intent(inout) :: s
        type(selection_target_t) :: source
        character(:),allocatable :: error

        s%drawing_cursor_valid=.false.
        s%drawing_pick_face=.false.
        call refresh_drawing_readout(s)
        if(s%drawing_document/=s%document%document_revision)then
            call reset_world_plane(s,world_xy)
            return
        end if
        if(s%drawing_frame%kind/=face_plane.or.s%drawing_frame%source%id==0)return
        source=s%drawing_frame%source
        if(single_patch_lineage(s%document%patches,source%rank,source%id)==s%drawing_reference_lineage)then
            if(single_patch_revision(source%rank,source%id,s%document%patches)==s%drawing_source_revision)return
            call set_picked_plane(s,source,error)
            if(len(error)==0)return
        end if
        call reset_world_plane(s,world_xy)
        call s%status%showMessage('The picked drawing face changed. Using World XY until you pick a new face.',6000)
    end subroutine refresh_drawing_context

    pure subroutine drawing_plane_point(s,camera,screen,local,valid)
        type(studio_t),intent(in) :: s
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: screen(2)
        real(dp),intent(out) :: local(3)
        logical,intent(out) :: valid

        call viewport_local_plane_point(camera,screen,s%drawing_frame%basis,s%drawing_frame%origin,local,valid)
    end subroutine drawing_plane_point

    subroutine remember_drawing_cursor(s,local,valid)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: local(3)
        logical,intent(in) :: valid

        s%drawing_cursor_valid=valid
        if(valid)s%drawing_cursor=local
    end subroutine remember_drawing_cursor

    subroutine track_drawing_cursor(s,screen)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: screen(2)
        type(viewport_camera) :: camera
        real(dp) :: local(3)
        logical :: valid

        if(.not.prepare_camera(s,camera))return
        call drawing_plane_point(s,camera,screen,local,valid)
        call remember_drawing_cursor(s,local,valid)
        call s%surface%QWidget%update()
    end subroutine track_drawing_cursor

    subroutine refresh_drawing_readout(s)
        type(studio_t),intent(inout) :: s
        real(dp) :: origin(3)
        integer :: i
        character(32) :: field

        if(s%drawing_readout%isNull())return
        origin=display_length(s%drawing_frame%origin,s%document%model_unit,s%document%display_unit)
        call s%drawing_readout%setText(drawing_frame_label(s))
        do i=1,3
            write(field,'(es25.16e3)')origin(i)
            call s%drawing_origin(i)%setText(trim(adjustl(field)))
        end do
    end subroutine refresh_drawing_readout

    function drawing_frame_label(s) result(label)
        type(studio_t),intent(in) :: s
        character(:),allocatable :: label
        real(dp) :: origin(3)
        character(2) :: unit

        origin=display_length(s%drawing_frame%origin,s%document%model_unit,s%document%display_unit)
        unit=unit_symbol(s%document%display_unit)
        label=trim(s%drawing_frame%caption)//' · World origin ('//number_text(origin(1))//', '// &
            number_text(origin(2))//', '//number_text(origin(3))//')'
        if(len_trim(unit)>0)label=label//' '//trim(unit)
    end function drawing_frame_label

    subroutine paint_drawing_plane(painter,s,camera)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(viewport_camera),intent(in) :: camera
        real(dp) :: step,gap,grid(2),a(3),b(3),center(2),ext(4),cursor(3),values(3),x,y,w,h
        integer :: i
        logical :: valid
        character(2) :: unit
        character(:),allocatable :: caption

        if(.not.(s%curve_sketch%active.or.s%box_draw%phase>0.or.s%canvas_primitive%active))return
        if(s%presenting)return
        ext=workspace_view_bounds(s)
        center=0.5_dp*(ext(:2)+ext(3:))
        call drawing_plane_point(s,camera,center,cursor,valid)
        if(.not.valid)return
        if(s%drawing_cursor_valid)cursor=s%drawing_cursor
        step=model_length(1.0_dp,s%document%model_unit,s%document%display_unit)
        if(.not.ieee_is_finite(step).or.step<=0.0_dp)return
        gap=42.0_dp/camera%scale/step
        if(.not.ieee_is_finite(gap).or.gap<=0.0_dp)return
        step=step*10.0_dp**floor(log10(gap))
        if(.not.ieee_is_finite(step).or.step<=0.0_dp)return
        if(step*camera%scale<18.0_dp)step=5.0_dp*step
        grid=step*anint(cursor(:2)/step)
        if(.not.all(ieee_is_finite(grid)))return
        call painter%save()
        call painter%setPen(QPen(QColor(119,176,192,85),1.0_dp))
        do i=-5,5
            call grid_line(grid+[real(i,dp),-5.0_dp]*step,grid+[real(i,dp),5.0_dp]*step)
            call grid_line(grid+[-5.0_dp,real(i,dp)]*step,grid+[5.0_dp,real(i,dp)]*step)
        end do

        a=project_vertex(camera,s%drawing_frame%origin)
        if(all(a(:2)>=ext(:2)).and.all(a(:2)<=ext(3:)))then
            call painter%setPen(QPen(QColor('#64dacf'),2.0_dp))
            call grid_line([0.0_dp,0.0_dp],[2.0_dp*step,0.0_dp])
            b=screen_point([2.0_dp*step,0.0_dp])
            call painter%drawText(b(1)+4.0_dp,b(2),s%drawing_frame%axes(1))
            call painter%setPen(QPen(QColor('#99c9ff'),2.0_dp))
            call grid_line([0.0_dp,0.0_dp],[0.0_dp,2.0_dp*step])
            b=screen_point([0.0_dp,2.0_dp*step])
            call painter%drawText(b(1)+4.0_dp,b(2),s%drawing_frame%axes(2))
            call painter%setBrush(QColor('#e8faff'))
            call draw_dot(painter,a(:2),3.0_dp)
        end if

        if(s%drawing_cursor_valid)then
            a=project_vertex(camera,frame_world_point(s%drawing_frame,cursor))
            values=display_length(cursor,s%document%model_unit,s%document%display_unit)
            unit=unit_symbol(s%document%display_unit)
            caption=s%drawing_frame%axes(1)//' '//number_text(values(1))//'   '// &
                s%drawing_frame%axes(2)//' '//number_text(values(2))
            if(len_trim(unit)>0)caption=caption//' '//trim(unit)
            w=real(painter%textWidth(caption),dp)+16.0_dp
            h=real(painter%fontHeight(),dp)+8.0_dp
            if(w<ext(3)-ext(1).and.h<ext(4)-ext(2))then
                x=max(ext(1)+4.0_dp,min(a(1)+12.0_dp,ext(3)-w-4.0_dp))
                y=max(ext(2)+4.0_dp,min(a(2)-h-10.0_dp,ext(4)-h-4.0_dp))
                call painter%setPen(QPen(QColor('#53818c'),1.0_dp))
                call painter%setBrush(QColor('#172a36'))
                call painter%drawRoundedRect(x,y,w,h,4.0_dp,4.0_dp)
                call painter%setPen(QPen(QColor('#effbff')))
                call painter%drawText(x+8.0_dp,y+h-5.0_dp,caption)
                call painter%setBrush(QColor('#71eadc'))
                call draw_dot(painter,a(:2),3.5_dp)
            end if
        end if
        call painter%restore()
    contains
        function screen_point(local) result(point)
            real(dp),intent(in) :: local(2)
            real(dp) :: point(3)
            point=project_vertex(camera,frame_world_point(s%drawing_frame,[local,0.0_dp]))
        end function screen_point
        subroutine grid_line(first,last)
            real(dp),intent(in) :: first(2),last(2)
            real(dp) :: start(3),finish(3)
            start=screen_point(first)
            finish=screen_point(last)
            call painter%drawLine(start(1),start(2),finish(1),finish(2))
        end subroutine grid_line
    end subroutine paint_drawing_plane
end module studio_canvas_workplane

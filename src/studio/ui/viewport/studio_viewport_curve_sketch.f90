module studio_viewport_curve_sketch
    use qt, only: QColor,QPainter,QPen
    use forcad, only: nurbs_curve
    use studio_state, only: studio_t,viewport_curve_sketch_t,dp
    use studio_viewport_camera, only: viewport_camera,prepare_camera,project_vertex
    use studio_canvas_workplane, only: refresh_drawing_context,drawing_plane_point,remember_drawing_cursor
    use studio_workplane_frame, only: frame_world_point
    use studio_viewport_primitives, only: draw_dot
    use studio_construction_draft, only: construction_draft
    use studio_construction_transaction, only: build_curve_sketch,prepare_curve_sketch,curve_sketch_max_sites
    use studio_edit_history, only: document_undo_stamp
    implicit none(type,external)
    private
    public :: arm_curve_sketch,cancel_curve_sketch,add_curve_site,drag_curve_handle,drop_curve_site
    public :: prepare_canvas_sketch,paint_curve_sketch,append_curve_local_point

contains

    subroutine arm_curve_sketch(s,error)
        type(studio_t),intent(inout) :: s
        character(:),allocatable,intent(out) :: error

        error='Finish the active tool or preview before sketching a curve.'
        if(s%presenting.or.s%dragging.or.s%control_dragging.or.s%transform_mode>0.or.s%mesh_only.or.s%mesh_pick)return
        if(allocated(s%construction).or.allocated(s%deformation%draft).or.allocated(s%mesh_plan).or.allocated(s%bow))return
        if(s%face_pull%group>0.or.s%box_draw%phase>0.or.s%curve_sketch%active)return
        call refresh_drawing_context(s)
        s%curve_sketch=viewport_curve_sketch_t()
        s%curve_sketch%active=.true.
        s%curve_sketch%document=s%document%document_revision
        s%curve_sketch%stamp=document_undo_stamp(s%document)
        allocate(s%curve_sketch%sites(3,0))
        call s%surface%setFocus()
        call s%status%setActivity('Click points on the drawing plane · Shift-drag an endpoint · Enter to finish · Esc to cancel')
        call s%surface%update()
        error=''
    end subroutine arm_curve_sketch

    logical function sketch_current(s) result(current)
        type(studio_t),intent(in) :: s
        current=s%curve_sketch%active.and.s%curve_sketch%document==s%document%document_revision.and. &
            s%curve_sketch%stamp==document_undo_stamp(s%document)
    end function sketch_current

    subroutine cancel_curve_sketch(s)
        type(studio_t),intent(inout) :: s
        s%curve_sketch=viewport_curve_sketch_t()
        s%drawing_pick_face=.false.
        s%drawing_cursor_valid=.false.
        call s%status%setActivity('')
        call s%surface%update()
    end subroutine cancel_curve_sketch

    subroutine add_curve_site(s,screen,handle_pick)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: screen(2)
        logical,intent(in) :: handle_pick
        type(viewport_camera) :: camera
        real(dp) :: point(3),p(3),first,last
        integer :: n
        logical :: valid

        if(.not.sketch_current(s))then
            call cancel_curve_sketch(s)
            return
        end if
        if(.not.prepare_camera(s,camera))return
        n=size(s%curve_sketch%sites,2)
        if(handle_pick.and.n>1)then
            p=project_vertex(camera,s%curve_sketch%sites(:,1))
            first=norm2(p(:2)-screen)
            p=project_vertex(camera,s%curve_sketch%sites(:,n))
            last=norm2(p(:2)-screen)
            if(min(first,last)<=12.0_dp)s%curve_sketch%handle_drag=merge(1,2,first<=last)
            return
        end if
        if(n>=curve_sketch_max_sites)then
            call s%status%showMessage('Sketch is full. Press Enter to preview or Backspace to remove the last point.',4500)
            return
        end if
        call drawing_plane_point(s,camera,screen,point,valid)
        call remember_drawing_cursor(s,point,valid)
        if(.not.valid)then
            call s%status%showMessage('The drawing plane is edge-on. Choose Look square or orbit the view.',4500)
            return
        end if
        if(n>0)then
            p=project_vertex(camera,s%curve_sketch%sites(:,n))
            if(norm2(p(:2)-screen)<3.0_dp)return
        end if

        call append_curve_local_point(s,point(:2))
    end subroutine add_curve_site

    subroutine append_curve_local_point(s,coordinates)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: coordinates(2)
        real(dp) :: point(3)
        integer :: n

        if(.not.sketch_current(s))return
        n=size(s%curve_sketch%sites,2)
        if(n>=curve_sketch_max_sites)return
        point=frame_world_point(s%drawing_frame,[coordinates,0.0_dp])
        if(n>0)then
            if(all(point==s%curve_sketch%sites(:,n)))return
        end if
        s%curve_sketch%sites=reshape([reshape(s%curve_sketch%sites,[3*n]),point],[3,n+1])
        s%curve_sketch%handle_set(2)=.false.
        call remember_drawing_cursor(s,[coordinates,0.0_dp],.true.)
        call rebuild_sketch_display(s)
    end subroutine append_curve_local_point

    subroutine drag_curve_handle(s,screen)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: screen(2)
        type(viewport_camera) :: camera
        real(dp) :: point(3)
        integer :: slot
        logical :: valid

        if(.not.sketch_current(s))then
            call cancel_curve_sketch(s)
            return
        end if
        slot=s%curve_sketch%handle_drag
        if(slot==0)return
        if(.not.prepare_camera(s,camera))return
        call drawing_plane_point(s,camera,screen,point,valid)
        call remember_drawing_cursor(s,point,valid)
        if(.not.valid)return
        s%curve_sketch%handles(:,slot)=frame_world_point(s%drawing_frame,point)
        s%curve_sketch%handle_set(slot)=.true.
        call rebuild_sketch_display(s)
    end subroutine drag_curve_handle

    subroutine drop_curve_site(s)
        type(studio_t),intent(inout) :: s
        integer :: n

        if(.not.sketch_current(s))then
            call cancel_curve_sketch(s)
            return
        end if
        n=size(s%curve_sketch%sites,2)
        if(n==0)return
        s%curve_sketch%sites=s%curve_sketch%sites(:,:n-1)
        s%curve_sketch%handle_set(2)=.false.
        if(n<=2)s%curve_sketch%handle_set(1)=.false.
        call rebuild_sketch_display(s)
    end subroutine drop_curve_site

    subroutine sketch_handles(s,first,last)
        type(studio_t),intent(in) :: s
        real(dp),allocatable,intent(out) :: first(:),last(:)
        if(s%curve_sketch%handle_set(1))first=s%curve_sketch%handles(:,1)
        if(s%curve_sketch%handle_set(2))last=s%curve_sketch%handles(:,2)
    end subroutine sketch_handles

    subroutine rebuild_sketch_display(s)
        type(studio_t),intent(inout) :: s
        type(nurbs_curve) :: curve
        real(dp),allocatable :: first(:),last(:)
        character(:),allocatable :: error
        integer :: n,i,steps

        n=size(s%curve_sketch%sites,2)
        if(allocated(s%curve_sketch%spline))deallocate(s%curve_sketch%spline)
        if(n>=2)then
            call sketch_handles(s,first,last)
            call build_curve_sketch(transpose(s%curve_sketch%sites),curve,error,first,last)
            if(len(error)==0)then
                steps=min(256,max(24,8*(n-1)))
                s%curve_sketch%spline=transpose(curve%cmp_Xg([(real(i,dp)/real(steps,dp),i=0,steps)]))
            end if
        end if
        call s%surface%update()
    end subroutine rebuild_sketch_display

    subroutine prepare_canvas_sketch(s,draft,error)
        type(studio_t),intent(inout) :: s
        type(construction_draft),allocatable,intent(out) :: draft
        character(:),allocatable,intent(out) :: error
        real(dp),allocatable :: first(:),last(:)

        error='The model changed while sketching. Start a new sketch.'
        if(.not.sketch_current(s))then
            call cancel_curve_sketch(s)
            return
        end if
        call sketch_handles(s,first,last)
        call prepare_curve_sketch(s%document,transpose(s%curve_sketch%sites),draft,error,first,last)
    end subroutine prepare_canvas_sketch

    subroutine paint_curve_sketch(painter,s,camera)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(viewport_camera),intent(in) :: camera
        real(dp) :: p(3),q(3)
        integer :: i,n

        if(.not.sketch_current(s))return
        n=size(s%curve_sketch%sites,2)
        call painter%save()
        call painter%setPen(QPen(QColor('#7ff0db'),2.3_dp))
        if(allocated(s%curve_sketch%spline))then
            p=project_vertex(camera,s%curve_sketch%spline(:,1))
            do i=2,size(s%curve_sketch%spline,2)
                q=project_vertex(camera,s%curve_sketch%spline(:,i))
                call painter%drawLine(p(1),p(2),q(1),q(2))
                p=q
            end do
        end if
        call painter%setBrush(QColor('#174853'))
        do i=1,n
            p=project_vertex(camera,s%curve_sketch%sites(:,i))
            call draw_dot(painter,p(:2),5.0_dp)
        end do
        call painter%setPen(QPen(QColor('#ffd482'),1.4_dp))
        call painter%setBrush(QColor('#36414e'))
        do i=1,2
            if(.not.s%curve_sketch%handle_set(i))cycle
            p=project_vertex(camera,s%curve_sketch%sites(:,merge(1,n,i==1)))
            q=project_vertex(camera,s%curve_sketch%handles(:,i))
            call painter%drawLine(p(1),p(2),q(1),q(2))
            call painter%drawRect(q(1)-4.0_dp,q(2)-4.0_dp,8.0_dp,8.0_dp)
        end do
        call painter%restore()
    end subroutine paint_curve_sketch

end module studio_viewport_curve_sketch

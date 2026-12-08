! Lightweight viewport gesture; native construction is validated only after release.
module studio_viewport_face_pull
    use qt, only: QColor, QPainter, QPen
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use studio_state, only: studio_t, viewport_face_pull_t, dp, scene_patch_drawn
    use studio_selection, only: selection_target_t, selection_patch, pick_face
    use studio_forcad, only: rk,studio_native_patch
    use studio_construction_draft, only: construction_draft,prepare_single_draft
    use studio_multipatch, only: multipatch_join
    use studio_construction, only: construction_normal
    use studio_edit_history, only: document_undo_stamp
    use studio_multipatch_collection, only: count_multipatches, multipatch_contains, extend_assembly_face
    use studio_viewport_camera, only: viewport_camera, prepare_camera, project_vertex, rotate_for_view, &
        viewport_axis_drag, viewport_axis_min_projection, workspace_view_hit
    use studio_viewport_primitives, only: draw_dot
    implicit none(type, external)
    private
    public :: arm_face_pull, begin_face_pull, move_face_pull, cancel_face_pull, paint_face_pull, face_pull_corner_ids

    public :: prepare_face_pull_draft

    real(dp), parameter :: handle_pixels=54.0_dp, hit_pixels=11.0_dp, drag_slop=4.0_dp

contains

    pure function face_pull_corner_ids(counts,side) result(ids)
        integer, intent(in) :: counts(3),side
        integer :: ids(4), step(3), normal, u, v, first, du, dv
        ids=0
        if(any(counts<2).or.side<1.or.side>6)return
        step=[1,counts(1),counts(1)*counts(2)]
        normal=(side+1)/2
        u=mod(normal,3)+1
        v=mod(normal+1,3)+1
        first=1
        if(mod(side,2)==0)first=first+(counts(normal)-1)*step(normal)
        du=(counts(u)-1)*step(u)
        dv=(counts(v)-1)*step(v)
        ids=[first,first+du,first+du+dv,first+dv]
    end function face_pull_corner_ids

    subroutine arm_face_pull(s,target,error)
        type(studio_t), intent(inout) :: s
        type(selection_target_t), intent(in) :: target
        character(:),allocatable,intent(out) :: error
        type(viewport_face_pull_t) :: pull
        real(rk) :: normal(3)
        integer :: i, group, ids(4)
        error='Choose a visible volume face in a single assembly.'
        if(target%category/=selection_patch.or.target%rank/=3.or.target%feature/=pick_face)return
        if(.not.scene_patch_drawn(s,3,target%id))return
        if(allocated(s%construction).or.allocated(s%deformation%draft).or.s%transform_mode>0)then
            error='Finish the active preview or tool before pulling a face.'
            return
        end if
        group=0
        do i=1,count_multipatches(s%document%multipatches)
            if(.not.multipatch_contains(s%document%multipatches,i,3,target%id))cycle
            if(group/=0)return
            group=i
        end do
        if(group==0)return
        associate(definition=>s%document%multipatches%groups(group)%definition)
            if(allocated(definition%joins))then
                do i=1,size(definition%joins)
                    associate(join=>definition%joins(i))
                        if((join%patch_a==target%id.and.join%side_a==target%item).or. &
                            (join%patch_b==target%id.and.join%side_b==target%item))then
                            error='Choose an exterior face that does not already have a join.'
                            return
                        end if
                    end associate
                end do
            end if
        end associate
        call construction_normal(target,normal,error,s%document%patches)
        if(len(error)>0)return
        error='The selected face has no usable viewport samples.'
        associate(patch=>s%document%scene%catalog(3)%entries(target%id)%patch)
            if(.not.allocated(patch%points))return
            ids=face_pull_corner_ids(patch%sample_counts,target%item)
            if(any(ids<1).or.any(ids>size(patch%points,2)))return
            pull%corners=patch%points(:,ids)
        end associate
        pull%target=target
        pull%group=group
        pull%normal=real(normal,dp)
        pull%stamp=document_undo_stamp(s%document)
        pull%document=s%document%document_revision
        s%face_pull=pull
        error=''
        call s%surface%update()
    end subroutine arm_face_pull

    logical function pull_current(s) result(current)
        type(studio_t), intent(in) :: s
        current=.false.
        if(s%face_pull%group<1.or.s%transform_mode>0.or.s%mesh_only.or.s%mesh_pick)return
        if(allocated(s%construction).or.allocated(s%deformation%draft))return
        if(s%face_pull%document/=s%document%document_revision)return
        if(s%face_pull%stamp/=document_undo_stamp(s%document))return
        current=scene_patch_drawn(s,3,s%face_pull%target%id)
    end function pull_current

    logical function handle_position(s,camera,anchor,tip,axis) result(visible)
        type(studio_t), intent(in) :: s
        type(viewport_camera), intent(in) :: camera
        real(dp),intent(out) :: anchor(2),tip(2),axis(2)
        real(dp) :: point(3), rotated(3), length
        visible=.false.
        if(.not.pull_current(s))return
        rotated=rotate_for_view(camera,s%face_pull%normal)
        axis=rotated(:2)
        length=norm2(axis)
        if(length<viewport_axis_min_projection)return
        point=project_vertex(camera,sum(s%face_pull%corners,dim=2)/4.0_dp+s%face_pull%distance*s%face_pull%normal)
        anchor=point(:2)
        tip=anchor+handle_pixels*axis/length
        visible=workspace_view_hit(s,tip(1),tip(2))
    end function handle_position

    logical function begin_face_pull(s,x,y) result(hit)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: x,y
        type(viewport_camera) :: camera
        real(dp) :: anchor(2),tip(2),axis(2)
        hit=.false.
        if(s%face_pull%group==0)return
        if(.not.prepare_camera(s,camera))return
        if(.not.handle_position(s,camera,anchor,tip,axis))return
        if(norm2([x,y]-tip)>hit_pixels)return
        s%face_pull%start=[x,y]
        s%face_pull%axis=axis
        s%face_pull%scale=camera%scale
        s%face_pull%dragging=.true.
        hit=.true.
    end function begin_face_pull

    subroutine move_face_pull(s,x,y)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: x,y
        real(dp) :: delta(2),distance
        logical :: valid
        s%face_pull%distance=0.0_dp
        if(.not.s%face_pull%dragging.or..not.pull_current(s))return
        delta=[x,y]-s%face_pull%start
        if(norm2(delta)>=drag_slop)then
            call viewport_axis_drag(delta,s%face_pull%axis,s%face_pull%scale,distance,valid)
            if(valid)s%face_pull%distance=max(0.0_dp,distance)
        end if
        call s%surface%update()
    end subroutine move_face_pull

    subroutine prepare_face_pull_draft(s,pull,draft,error)
        type(studio_t),intent(inout) :: s
        type(viewport_face_pull_t),intent(in) :: pull
        type(construction_draft),allocatable,intent(out) :: draft
        character(:),allocatable,intent(out) :: error
        type(studio_native_patch) :: candidate
        type(multipatch_join) :: join
        character(*),parameter :: name='Face extension'
        integer :: created

        error='Finish the active construction preview before pulling a face.'
        if(allocated(s%construction))return
        error='The model changed during the pull. Select the face again.'
        if(pull%document/=s%document%document_revision.or.pull%stamp/=document_undo_stamp(s%document))return
        error='Pull a planar volume face outward in the selected assembly.'
        if(pull%target%rank/=3.or.pull%target%feature/=pick_face.or.pull%group<1)return
        if(.not.all(ieee_is_finite([pull%distance,pull%normal])).or.pull%distance<=0.0_dp)return
        call extend_assembly_face(s%document%multipatches,pull%group,pull%target%id,pull%target%item, &
            real(pull%distance*pull%normal,rk),name,created,error,s%document%patches,s%document%meshes,candidate,join)
        if(len(error)==0)call prepare_single_draft(draft,candidate,name,pull%group,join,error)
    end subroutine prepare_face_pull_draft

    subroutine cancel_face_pull(s)
        type(studio_t),intent(inout) :: s
        s%face_pull=viewport_face_pull_t()
    end subroutine cancel_face_pull

    subroutine paint_face_pull(painter,s,camera)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(viewport_camera),intent(in) :: camera
        real(dp) :: anchor(2),tip(2),axis(2),old(3,4),moved(3,4)
        integer :: i,j
        if(s%face_pull%group==0)return
        if(.not.handle_position(s,camera,anchor,tip,axis))return
        call painter%save()
        call painter%setPen(QPen(QColor('#82e6df'),2.0_dp))
        if(s%face_pull%distance>0.0_dp)then
            do i=1,4
                old(:,i)=project_vertex(camera,s%face_pull%corners(:,i))
                moved(:,i)=project_vertex(camera,s%face_pull%corners(:,i)+s%face_pull%distance*s%face_pull%normal)
            end do
            do i=1,4
                j=mod(i,4)+1
                call painter%drawLine(old(1,i),old(2,i),moved(1,i),moved(2,i))
                call painter%drawLine(moved(1,i),moved(2,i),moved(1,j),moved(2,j))
            end do
        end if
        call painter%drawLine(anchor(1),anchor(2),tip(1),tip(2))
        call painter%setBrush(QColor('#24424c'))
        call draw_dot(painter,tip,6.0_dp)
        call painter%drawText(tip(1)+10.0_dp,tip(2)-8.0_dp,'Pull')
        call painter%restore()
    end subroutine paint_face_pull
end module studio_viewport_face_pull

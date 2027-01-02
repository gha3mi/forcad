module forcad_studio_viewport_transform
    use forcad_render, only: camera_t => camera
    use forcad_studio_view_options, only: opt_handle,opt_rotate,opt_scale
    use forcad_core, only: frame_t => frame, transform_t => transform
    use qt, only: QColor, QFont, QFontMetrics, QPainter, QPen, Qt_AlignCenter
    use forcad_studio_labels, only: compact_scalar
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_studio_scene, only: geometry_center
    use forcad_studio_geometry_ops, only: independent_patch_ids
    use forcad_studio_units, only: unitless,unit_symbol,display_length,model_length
    use forcad_studio_core_transforms, only: rotation_matrix
    use forcad_studio_state, only: studio_t, dp, viewport_transform_t, world_axes=>viewport_world_axes, scene_patch_drawn
    use forcad_studio_patch_groups, only: count_multipatches
    use forcad_studio_viewport_camera, only: prepare_camera, workspace_view_hit, workspace_view_bounds, &
        gizmo_screen_axes, screen_drag_offset, min_axis_projection
    use forcad_studio_viewport_shapes, only: draw_dot,segment_distance
    use forcad_studio_viewport_scene, only: active_patch_visible
    implicit none(type, external)
    private

    public :: paint_working_frame,paint_frame_axes,screen_drag_offset
    public :: transform_gizmo_available, transform_gizmo_pivot, transform_gizmo_point, transform_gizmo_hint
    public :: begin_transform_drag, update_transform_drag, finish_transform_drag, cancel_transform_drag, transform_dragging
    public :: transform_drag_matches, paint_transform_gizmo,update_numeric_transform

    real(dp), parameter :: gizmo_slop=3.0_dp
    real(dp), parameter :: pi=acos(-1.0_dp)
    integer, parameter :: gizmo_colors(3,3)=reshape([245,128,125,116,222,171,127,177,247],[3,3])
    character(len=3), parameter :: gizmo_axes='XYZ'

contains

    subroutine selected_transform_target(s,kind,variants,ready,numeric)
        type(studio_t),intent(in) :: s
        logical,intent(in),optional :: numeric
        logical :: needs_handles
        integer,intent(out) :: kind
        integer,allocatable,intent(out) :: variants(:)
        logical,intent(out) :: ready
        integer :: id

        ready=.false.
        kind=s%live_scene%dimension
        ! Exact entry remains available for a selected hidden patch. Never
        ! draw handles or hit-test invisible geometry.
        needs_handles=.true.
        if(present(numeric))needs_handles=.not.numeric
        if(s%selected_mesh>0.or.(.not.s%display%geometry.and.needs_handles))return
        id=s%selected_multipatch
        if(s%selection%is_set().and.id==0)then
            call independent_patch_ids(s%document,s%selection,kind,variants)
            ready=size(variants)>0
            if(ready.and.needs_handles)ready=any([(scene_patch_drawn(s,kind,variants(id)),id=1,size(variants))])
            return
        end if
        if(s%selection%count()>1)return
        if(id==0)then
            if(.not.s%live_scene%valid.or.s%selected_control>0)return
            if(s%document%in_multipatch(kind,s%live_scene%variant))return
            if(needs_handles.and..not.active_patch_visible(s))return
            variants=[s%live_scene%variant]
            ready=.true.
            return
        end if
        if(id<1.or.id>count_multipatches(s%document%multipatches))return
        associate(group=>s%document%multipatches%groups(id))
            if(.not.allocated(group%native))return
            kind=group%definition%kind
            variants=group%definition%members
        end associate
        ready=size(variants)>0
        if(needs_handles)ready=any([(scene_patch_drawn(s,kind,variants(id)),id=1,size(variants))])
    end subroutine selected_transform_target

    logical function transform_gizmo_available(s,numeric) result(ready)
        type(studio_t),intent(in) :: s
        logical,intent(in),optional :: numeric
        integer :: kind
        integer,allocatable :: variants(:)

        call selected_transform_target(s,kind,variants,ready,numeric)
    end function transform_gizmo_available

    function transform_gizmo_pivot(s) result(pivot)
        type(studio_t),intent(in) :: s
        real(dp) :: pivot(3)
        type(frame_t) :: frame
        integer :: kind
        integer,allocatable :: variants(:)
        logical :: ready

        frame=s%document%frames%current()
        if(s%transform_mode>1)then
            select case(s%transform_pivot_mode)
            case(1)
                pivot=frame%origin
                return
            case(2)
                pivot=frame%point_to_world(s%transform_custom_pivot)
                return
            case default
                continue
            end select
        end if
        pivot=frame%origin
        call selected_transform_target(s,kind,variants,ready,numeric=.true.)
        if(ready)pivot=geometry_center(s%document%scene,s%document%patches,spread(kind,1,size(variants)),variants)
    end function transform_gizmo_pivot

    pure function gizmo_ring_plane(axes,axis) result(plane)
        real(dp),intent(in) :: axes(2,3)
        integer,intent(in) :: axis
        real(dp) :: plane(2,2)

        plane=axes(:,[mod(axis,3)+1,mod(axis+1,3)+1])
    end function gizmo_ring_plane

    pure real(dp) function determinant(plane)
        real(dp),intent(in) :: plane(2,2)

        determinant=plane(1,1)*plane(2,2)-plane(1,2)*plane(2,1)
    end function determinant

    logical function gizmo_point(s,axes,center,mode,axis,fraction,point) result(valid)
        type(studio_t),intent(in) :: s
        real(dp),intent(in) :: axes(2,3),center(2),fraction
        integer,intent(in) :: mode,axis
        real(dp),intent(out) :: point(2)
        real(dp) :: angle,plane(2,2),length

        point=center
        valid=.false.
        if(axis==4)then
            valid=mode==1.or.mode==3
        else if(mode==2)then
            plane=gizmo_ring_plane(axes,axis)
            if(abs(determinant(plane))<0.11_dp)return
            angle=2.0_dp*pi*fraction
            point=center+(s%options%value(opt_handle)*(54.0_dp/67))*matmul(plane,[cos(angle),sin(angle)])
            valid=.true.
        else
            length=norm2(axes(:,axis))
            if(length<min_axis_projection)return
            point=center+s%options%value(opt_handle)*fraction*axes(:,axis)/length
            valid=.true.
        end if
    end function gizmo_point

    logical function transform_gizmo_point(s,axis,fraction,x,y) result(valid)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: axis
        real(dp),intent(in) :: fraction
        real(dp),intent(out) :: x,y
        type(camera_t) :: camera
        real(dp) :: center(3),point(2),pivot(3)

        valid=.false.; x=0.0_dp; y=0.0_dp
        if(s%transform_mode<1.or.s%transform_mode>3.or.axis<1.or.axis>4)return
        if(.not.transform_gizmo_available(s).or..not.prepare_camera(s,camera))return
        pivot=transform_gizmo_pivot(s)
        center=camera%project(pivot)
        if(.not.camera%is_visible(center(3)))return
        if(.not.gizmo_point(s,gizmo_screen_axes(camera,s%document%frames%current(),pivot),center(:2),s%transform_mode,axis,fraction,point))return
        x=point(1); y=point(2)
        valid=workspace_view_hit(s,x,y)
    end function transform_gizmo_point

    integer function hit_gizmo(s,axes,center,mode,click) result(hit)
        type(studio_t),intent(in) :: s
        real(dp) :: gizmo_pick
        real(dp),intent(in) :: axes(2,3),center(2),click(2)
        integer,intent(in) :: mode
        integer,parameter :: divisions=48
        real(dp) :: a(2),b(2),distance,nearest
        integer :: axis,i

        gizmo_pick=max(4.0_dp,s%options%value(opt_handle)*(8.0_dp/67))
        hit=0
        if(mode/=2.and.norm2(click-center)<=gizmo_pick)then
            hit=4
            return
        end if
        nearest=gizmo_pick
        do axis=1,3
            if(mode==2)then
                if(.not.gizmo_point(s,axes,center,mode,axis,0.0_dp,a))cycle
                distance=huge(1.0_dp)
                do i=1,divisions
                    if(.not.gizmo_point(s,axes,center,mode,axis,real(i,dp)/divisions,b))exit
                    distance=min(distance,segment_distance(click,a,b))
                    a=b
                end do
            else
                if(.not.gizmo_point(s,axes,center,mode,axis,0.22_dp,a))cycle
                if(.not.gizmo_point(s,axes,center,mode,axis,1.0_dp,b))cycle
                distance=segment_distance(click,a,b)
            end if
            if(distance>=nearest)cycle
            nearest=distance
            hit=axis
        end do
    end function hit_gizmo

    pure real(dp) function gizmo_angle(plane,offset) result(angle)
        real(dp),intent(in) :: plane(2,2),offset(2)
        real(dp) :: coordinates(2)

        coordinates=[plane(2,2)*offset(1)-plane(1,2)*offset(2), &
            -plane(2,1)*offset(1)+plane(1,1)*offset(2)]/determinant(plane)
        angle=atan2(coordinates(2),coordinates(1))
    end function gizmo_angle

    pure logical function transform_dragging(s)
        type(studio_t),intent(in) :: s
        transform_dragging=s%transform_drag%axis>0
    end function transform_dragging

    logical function transform_drag_matches(s) result(matches)
        type(studio_t),intent(in) :: s
        integer :: kind,i
        integer,allocatable :: variants(:)
        logical :: ready

        type(camera_t) :: camera
        matches=.false.
        if(.not.(transform_dragging(s).or.s%transform_drag%numeric).or.s%transform_mode/=s%transform_drag%mode)return
        associate(frame=>s%document%frames%current())
            if(any(frame%origin/=s%transform_drag%frame%origin).or.any(frame%axes/=s%transform_drag%frame%axes))return
        end associate
        if(s%selected_multipatch/=s%transform_drag%group)return
        if(.not.s%transform_drag%numeric)then
            if(any([s%surface%width(),s%surface%height()]/=s%transform_drag%viewport_size))return
            if(.not.prepare_camera(s,camera))return
            associate(saved=>s%transform_drag%camera)
                if(any(saved%basis/=camera%basis).or.any(saved%center/=camera%center).or.any(saved%screen/=camera%screen))return
                if(saved%scale/=camera%scale.or.saved%distance/=camera%distance)return
            end associate
        end if
        call selected_transform_target(s,kind,variants,ready,s%transform_drag%numeric)
        if(.not.ready.or.kind/=s%transform_drag%kind)return
        if(size(variants)/=size(s%transform_drag%variants))return
        if(any(variants/=s%transform_drag%variants))return
        do i=1,size(variants)
            if(s%document%patches%patch_revision(kind,variants(i))/=s%transform_drag%revisions(i))return
        end do
        matches=.true.
    end function transform_drag_matches

    subroutine capture_transform_target(s,kind,variants,pivot)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: kind,variants(:)
        real(dp),intent(in) :: pivot(3)
        integer :: i
        s%transform_drag=viewport_transform_t(linear=world_axes)
        associate(d=>s%transform_drag)
            d%frame=s%document%frames%current()
            d%mode=s%transform_mode
            d%kind=kind
            d%group=s%selected_multipatch
            d%variants=variants
            d%revisions=[(s%document%patches%patch_revision(kind,variants(i)),i=1,size(variants))]
            d%pivot=pivot
        end associate
    end subroutine

    subroutine update_numeric_transform(s)
        type(studio_t),intent(inout) :: s
        type(transform_t) :: transform
        integer :: i,kind,unit
        integer,allocatable :: variants(:)
        logical :: ready
        real(dp) :: values(3),pivot(3)

        if(s%updating_transform_pivot.or.transform_dragging(s).or.s%transform_mode==0)return
        if(s%transform_drag%numeric)call cancel_transform_drag(s)
        values=[(s%widgets%transform_inputs(i)%value(),i=1,3)]
        if(.not.all(ieee_is_finite(values)))return
        select case(s%transform_mode)
        case(1)
            if(all(values==0))return
            unit=s%document%display_unit
            if(unit==unitless)unit=s%document%model_unit
            transform%offset=model_length(values,s%document%model_unit,unit)
        case(2)
            if(all(modulo(values,360.0_dp)==0))return
            transform%linear=rotation_matrix(values)
        case(3)
            if(all(values==1))return
            call transform%set_scale(values)
        case default
            return
        end select
        call selected_transform_target(s,kind,variants,ready,.true.)
        if(.not.ready)return
        pivot=transform_gizmo_pivot(s)
        call capture_transform_target(s,kind,variants,pivot)
        call transform%resolve_frame(s%transform_drag%frame)
        s%transform_drag%linear=transform%linear
        s%transform_drag%offset=transform%offset
        s%transform_drag%numeric=.true.
        call s%surface%update()
    end subroutine

    logical function begin_transform_drag(s,x,y) result(hit)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: x,y
        type(camera_t) :: camera
        integer :: axis,kind,i
        integer,allocatable :: variants(:)
        real(dp) :: axes(2,3),pivot(3),center(3)
        logical :: ready

        hit=.false.
        if(s%transform_mode<1.or.s%transform_mode>3)return
        call selected_transform_target(s,kind,variants,ready)
        if(.not.ready.or..not.prepare_camera(s,camera))return
        pivot=transform_gizmo_pivot(s)
        center=camera%project(pivot)
        if(.not.camera%is_visible(center(3)))return
        axes=gizmo_screen_axes(camera,s%document%frames%current(),pivot)
        axis=hit_gizmo(s,axes,center(:2),s%transform_mode,[x,y])
        if(axis==0)return
        call capture_transform_target(s,kind,variants,pivot)
        s%transform_drag%grid_spacing=s%grid_spacing
        s%transform_drag%axis=axis
        if(.not.s%widgets%transform_inputs(1)%isNull())then
            s%transform_drag%typed_values=[(s%widgets%transform_inputs(i)%value(),i=1,3)]
        end if
        s%transform_drag%viewport_size=[s%surface%width(),s%surface%height()]
        s%transform_drag%camera=camera
        s%transform_drag%screen=center(:2)
        s%transform_drag%start=[x,y]
        if(s%transform_mode==2)then
            s%transform_drag%plane=gizmo_ring_plane(axes,axis)
            s%transform_drag%spin_last=gizmo_angle(s%transform_drag%plane,[x,y]-center(:2))
        else
            s%transform_drag%plane(:,1)=axes(:,min(axis,3))
            if(s%transform_mode==3)s%transform_drag%amount=1.0_dp
        end if
        call s%surface%update()
        hit=.true.
    end function begin_transform_drag

    pure real(dp) function snap_increment(value,step) result(snapped)
        real(dp),intent(in) :: value,step
        snapped=value
        if(step>spacing(value))snapped=anint(value/step)*step
    end function

    subroutine update_transform_drag(s,x,y,temporary_snap)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: x,y
        logical,intent(in) :: temporary_snap
        real(dp) :: displacement(2),projected(2),amount,angle,angles(3)
        integer :: axis
        logical :: snap
        type(transform_t) :: transform
        real(dp) :: factors(3),spacing

        if(.not.transform_drag_matches(s))return
        if(.not.all(ieee_is_finite([x,y])))return
        spacing=s%transform_drag%grid_spacing
        axis=s%transform_drag%axis
        displacement=[x,y]-s%transform_drag%start
        if(norm2(displacement)<gizmo_slop)displacement=0.0_dp
        snap=s%snap_enabled.or.temporary_snap
        if(s%transform_drag%mode==1.and.spacing<=0)snap=.false.
        s%transform_drag%snapped=snap
        select case(s%transform_drag%mode)
        case(2)
            if(all(displacement==0.0_dp).and.s%transform_drag%spin_total==0.0_dp)return
            projected=[x,y]-s%transform_drag%screen
            if(norm2(projected)>9.0_dp)then
                angle=gizmo_angle(s%transform_drag%plane,projected)
                s%transform_drag%spin_total=s%transform_drag%spin_total+modulo(angle-s%transform_drag%spin_last+pi,2.0_dp*pi)-pi
                s%transform_drag%spin_last=angle
            end if
            amount=s%transform_drag%spin_total*(180.0_dp/pi)
            if(snap)amount=snap_increment(amount,s%options%value(opt_rotate))
            angles=0.0_dp; angles(axis)=amount
            transform%linear=rotation_matrix(angles)
            call update_transform_fields(s,angles)
        case(1)
            associate(d=>s%transform_drag)
                if(.not.screen_drag_offset(d%camera,d%frame,displacement,merge(0,axis,axis==4),transform%offset,d%pivot))return
            end associate
            if(snap)transform%offset=anint(transform%offset/spacing)*spacing
            if(axis==4)then
                amount=norm2(transform%offset)
            else
                amount=transform%offset(axis)
            end if
            call update_transform_fields(s,display_length(transform%offset,s%document%model_unit,s%document%display_unit))
        case(3)
            projected=[0.70710678_dp,-0.70710678_dp]
            if(axis<4)projected=s%transform_drag%plane(:,1)/norm2(s%transform_drag%plane(:,1))
            amount=1.0_dp+dot_product(displacement,projected)/s%options%value(opt_handle)
            if(snap)amount=snap_increment(amount,s%options%value(opt_scale))
            factors=amount
            if(axis<4)then
                factors=1.0_dp
                factors(axis)=amount
            end if
            call transform%set_scale(factors)
            call update_transform_fields(s,factors)
        case default
            return
        end select
        call transform%resolve_frame(s%transform_drag%frame)
        s%transform_drag%linear=transform%linear
        s%transform_drag%offset=transform%offset
        s%transform_drag%amount=amount
        call s%surface%update()
    end subroutine update_transform_drag

    subroutine finish_transform_drag(s,x,y,temporary_snap,linear,offset,pivot,changed)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: x,y
        logical,intent(in) :: temporary_snap
        real(dp),intent(out) :: linear(3,3),offset(3),pivot(3)
        logical,intent(out) :: changed

        changed=.false.
        if(transform_drag_matches(s))then
            call update_transform_drag(s,x,y,temporary_snap)
            linear=s%transform_drag%linear
            offset=s%transform_drag%offset
            pivot=s%transform_drag%pivot
            select case(s%transform_drag%mode)
            case(1); changed=any(offset/=0.0_dp)
            case(2); changed=modulo(s%transform_drag%amount,360.0_dp)/=0
            case default; changed=s%transform_drag%amount/=1
            end select
        end if
        call cancel_transform_drag(s)
    end subroutine finish_transform_drag

    subroutine update_transform_fields(s,values)
        type(studio_t),intent(in) :: s
        real(dp),intent(in) :: values(3)
        integer :: i

        if(s%widgets%transform_inputs(1)%isNull())return
        do i=1,3
            if(s%widgets%transform_inputs(i)%value()/=values(i))call s%widgets%transform_inputs(i)%setValue(values(i))
        end do
    end subroutine

    subroutine cancel_transform_drag(s)
        type(studio_t),intent(inout) :: s

        if(.not.transform_dragging(s).and..not.s%transform_drag%numeric)return
        if(transform_dragging(s).and.s%transform_mode==s%transform_drag%mode)call update_transform_fields(s,s%transform_drag%typed_values)
        s%transform_drag=viewport_transform_t(linear=world_axes)
        call s%surface%update()
    end subroutine cancel_transform_drag

    function transform_gizmo_hint(s) result(hint)
        type(studio_t),intent(in) :: s
        character(:),allocatable :: hint
        character(6),parameter :: modes(3)=[character(6)::'Move','Rotate','Scale']
        integer :: mode

        hint=''
        if(.not.s%display%geometry)return
        mode=s%transform_mode
        if(mode<1.or.mode>3)return
        if(.not.transform_drag_matches(s))then
            hint=trim(modes(mode))//' · Drag a handle or click an axis to enter a value'
            return
        end if
        if(s%transform_drag%numeric)then
            hint=trim(modes(mode))//' · Enter or click the canvas to finish'
            return
        end if
        hint=trim(modes(mode))//' · '//transform_readout(s)//' · '//s%document%frames%name_at(s%document%frames%active)
        if(s%transform_drag%snapped)hint=hint//' · Snap'
    end function transform_gizmo_hint

    function transform_readout(s) result(text)
        type(studio_t),intent(in) :: s
        character(:),allocatable :: text
        integer :: unit,axis
        real(dp) :: amount

        amount=s%transform_drag%amount
        axis=s%transform_drag%axis
        select case(s%transform_mode)
        case(1)
            unit=s%document%display_unit
            if(unit==unitless)unit=s%document%model_unit
            amount=display_length(amount,s%document%model_unit,unit)
            text=trim(compact_scalar(amount)//' '//unit_symbol(unit))
        case(2)
            text=compact_scalar(amount)//'°'
        case default
            text=compact_scalar(amount)//'×'
        end select
        if(axis>=1.and.axis<=3)text=gizmo_axes(axis:axis)//'  '//text
    end function

    subroutine paint_transform_readout(painter,s,center)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        real(dp),intent(in) :: center(2)
        type(QFontMetrics) :: metrics
        character(:),allocatable :: text
        real(dp) :: bounds(4),x,y,width,height

        bounds=workspace_view_bounds(s)
        text=transform_readout(s)
        metrics=painter%fontMetrics()
        width=real(metrics%horizontalAdvance(text),dp)+18
        height=real(metrics%height(),dp)+8
        call metrics%delete()
        if(width>bounds(3)-bounds(1)-8.or.height>bounds(4)-bounds(2)-8)return
        x=max(bounds(1)+4,min(center(1)-width/2,bounds(3)-4-width))
        y=center(2)-s%options%value(opt_handle)-height-18
        if(y<bounds(2)+4)y=center(2)+s%options%value(opt_handle)+18
        y=max(bounds(2)+4,min(y,bounds(4)-4-height))
        call painter%setPen(QPen(QColor('#76d8d4'),1.0_dp))
        call painter%setBrush(QColor('#15333e'))
        call painter%drawRect(x,y,width,height)
        call painter%setPen(QColor('#e5fcfa'))
        call painter%drawText(x,y,width,height,Qt_AlignCenter,text)
    end subroutine

    subroutine paint_working_frame(painter,s,camera)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        type(frame_t) :: frame
        if(s%document%frames%active==0)return
        frame=s%document%frames%current()
        call paint_frame_axes(painter,camera,frame,frame%origin)
    end subroutine paint_working_frame

    subroutine paint_frame_axes(painter,camera,frame,origin,axis)
        type(QPainter),intent(inout) :: painter
        type(camera_t),intent(in) :: camera
        type(frame_t),intent(in) :: frame
        real(dp),intent(in) :: origin(3)
        integer,optional,intent(in) :: axis
        real(dp) :: projected(3),axes(2,3),tip(2)
        integer :: i

        projected=camera%project(origin)
        if(.not.camera%is_visible(projected(3)))return
        if(.not.all(ieee_is_finite(projected)))return
        if(any(abs(projected(:2))>0.5_dp*huge(1)))return
        axes=gizmo_screen_axes(camera,frame,origin)
        call painter%save()
        do i=1,3
            if(present(axis))then
                if(i/=axis)cycle
            end if
            tip=projected(:2)+30.0_dp*axes(:,i)
            call painter%setPen(QPen(QColor(gizmo_colors(1,i),gizmo_colors(2,i),gizmo_colors(3,i)),1.6_dp))
            call painter%drawLine(projected(1),projected(2),tip(1),tip(2))
            if(present(axis).or.norm2(axes(:,i))>0.25_dp)call painter%drawText(tip(1)+2.0_dp,tip(2),gizmo_axes(i:i))
        end do
        call painter%restore()
    end subroutine paint_frame_axes

    subroutine paint_transform_gizmo(painter,s,camera,preview)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        logical,intent(in) :: preview
        integer,parameter :: steps=72
        real(dp) :: pivot(3),projected(3),center(2),axes(2,3),point(2),side(2),direction(2),base(2),path(2,steps+1)
        type(QColor) :: color
        integer :: axis,i,alpha,mode

        if(.not.transform_gizmo_available(s))return
        mode=s%transform_mode
        if(mode<1.or.mode>3)return
        if(preview)then
            pivot=s%transform_drag%pivot+s%transform_drag%offset
        else
            pivot=transform_gizmo_pivot(s)
        end if
        projected=camera%project(pivot)
        if(.not.camera%is_visible(projected(3)))return
        center=projected(:2)
        axes=gizmo_screen_axes(camera,s%document%frames%current(),pivot)
        call painter%setFont(QFont(family='Noto Sans',pointSize=8.5_dp,bold=.true.))
        do axis=1,3
            if(.not.gizmo_point(s,axes,center,mode,axis,1.0_dp,point))cycle
            alpha=255
            if(preview.and.transform_dragging(s).and.axis/=s%transform_drag%axis)alpha=132
            color=QColor(gizmo_colors(1,axis),gizmo_colors(2,axis),gizmo_colors(3,axis),alpha)
            if(mode==2)then
                do i=1,steps+1
                    if(.not.gizmo_point(s,axes,center,mode,axis,real(i-1,dp)/steps,path(:,i)))exit
                end do
                call painter%setPen(QPen(QColor(11,20,29,165),4.4_dp))
                call painter%drawPolyline(path(1,:),path(2,:))
                call painter%setPen(QPen(color,merge(2.8_dp,1.8_dp,preview.and.axis==s%transform_drag%axis)))
                call painter%drawPolyline(path(1,:),path(2,:))
                if(gizmo_point(s,axes,center,mode,axis,0.125_dp,point))then
                    call painter%setPen(QPen(color,1.3_dp))
                    call painter%setBrush(QColor('#152531'))
                    call draw_dot(painter,point,8.0_dp)
                    call painter%drawText(point(1)-3.5_dp,point(2)+4.0_dp,gizmo_axes(axis:axis))
                end if
            else
                direction=(point-center)/s%options%value(opt_handle)
                side=[-direction(2),direction(1)]
                call painter%setPen(QPen(QColor(12,20,29,195),4.4_dp))
                call painter%drawLine(center(1),center(2),point(1),point(2))
                call painter%setPen(QPen(color,2.0_dp))
                call painter%drawLine(center(1),center(2),point(1),point(2))
                call painter%setPen(QPen(QColor('#16232d'),1.2_dp))
                call painter%setBrush(color)
                if(mode==1)then
                    base=point-11.0_dp*direction
                    call painter%drawPolygon([point(1),base(1)+5.0_dp*side(1),base(1)-5.0_dp*side(1)], &
                        [point(2),base(2)+5.0_dp*side(2),base(2)-5.0_dp*side(2)])
                else
                    call painter%drawRect(point(1)-4.5_dp,point(2)-4.5_dp,9.0_dp,9.0_dp)
                end if
                call painter%setPen(color)
                point=point+11.0_dp*direction
                call painter%drawText(point(1)-3.0_dp,point(2)+3.0_dp,gizmo_axes(axis:axis))
            end if
        end do
        call painter%setPen(QPen(QColor('#cad9e4'),1.5_dp))
        call painter%setBrush(QColor('#233645'))
        if(mode==3)then
            call painter%drawRect(center(1)-5.5_dp,center(2)-5.5_dp,11.0_dp,11.0_dp)
        else
            call draw_dot(painter,center,merge(5.0_dp,2.7_dp,mode==1))
        end if
        if(preview.and.transform_dragging(s))call paint_transform_readout(painter,s,center)
    end subroutine paint_transform_gizmo

end module forcad_studio_viewport_transform

module studio_viewport_camera
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qt, only: QIcon,QPoint,QTimer,QWidget,Qt_LeftButton,Qt_MiddleButton,Qt_RightButton
    use studio_icons, only: line_icon,icon_camera_front,icon_camera_back,icon_camera_left,icon_camera_right, &
        icon_camera_top,icon_camera_bottom
    use studio_status_hints, only: set_status_hint
    use studio_viewport_latency, only: begin_latency_input,end_latency_input,latency_wheel
    use studio_state, only: studio_t, dp, studio_mesh_count, mesh_layer, mesh_lattice, scene_patch_drawn, scene_mesh_drawn
    use studio_commands, only: quality_fast
    use studio_selection, only: selection_target_t, selection_patch, selection_assembly, selection_control, selection_mesh
    use studio_workspace_selection, only: selection_mesh_records
    use studio_units, only: model_length
    use studio_forcad, only: rk
    use studio_forcad_mesh, only: read_mesh_part_bounds
    use studio_scene, only: scene_yaw, scene_pitch, frame_studio_scene, studio_scene_control_position
    implicit none(type, external)
    private

    public :: viewport_camera, live_yaw_offset, live_pitch_offset
    public :: workspace_view_bounds, workspace_view_hit, prepare_camera, rotate_for_view, project_vertex, in_drawable_view
    public :: mesh_drawable, mesh_volume_limits, fit_workspace_selection, fit_mesh_selection, fit_around_panels, fit_framed_scene_in_clear_area
    public :: zoom_live_viewport, reset_live_viewport_zoom, frame_workspace_scene, live_viewport_point
    public :: orbit_live_viewport, wrap_view_angle, viewport_zoom_range
    public :: fit_viewport_bounds, viewport_axis_drag, viewport_axis_min_projection, viewport_workplane_point
    public :: viewport_local_plane_point,view_drawing_plane
    public :: camera_names, camera_icons, set_viewport_orientation, sync_viewport_orientation
    public :: connect_viewport_zoom_quality,set_interactive_quality,viewport_zoom_active,viewport_multisampling,viewport_raster_step
    public :: settle_camera_frame,camera_drag_active,capture_review_framing,restore_review_framing
    public :: viewport_thread_count
    public :: viewport_box_visible,project_viewport_box,viewport_clip_intersects,viewport_preview_raster,viewport_navigation_active

    real(dp), parameter :: viewport_axis_min_projection=0.18_dp
    real(dp), parameter :: live_yaw_offset=scene_yaw, live_pitch_offset=scene_pitch
    real(dp), parameter :: scene_top=80.0_dp, scene_bottom=38.0_dp, scene_margin=12.0_dp
    real(dp), parameter :: pi=acos(-1.0_dp), orbit_rate=0.006_dp, zoom_step=1.16_dp
    real(dp), parameter :: camera_yaw(7)=[live_yaw_offset,0.0_dp,pi,0.5_dp*pi,-0.5_dp*pi,0.0_dp,0.0_dp]
    real(dp), parameter :: camera_pitch(7)=[live_pitch_offset,0.0_dp,0.0_dp,0.0_dp,0.0_dp,0.5_dp*pi,-0.5_dp*pi]
    real(dp), parameter :: orientation_tolerance=64.0_dp*epsilon(1.0_dp)
    integer, parameter :: free_orbit_icon=28
    integer, parameter :: camera_icons(7)=[25,icon_camera_front,icon_camera_back,icon_camera_left, &
        icon_camera_right,icon_camera_top,icon_camera_bottom]
    character(14), parameter :: camera_names(7)=[character(14):: &
        'Isometric view','Front view','Back view','Left view','Right view','Top view','Bottom view']
    integer, parameter :: zoom_quality_idle_ms=200, interactive_raster_area=300000

    type :: viewport_camera
        real(dp) :: center(3), screen(2), radius, scale, floor
        real(dp) :: yaw_sin, yaw_cos, pitch_sin, pitch_cos
    end type viewport_camera

contains

    function workspace_view_bounds(s) result(bounds)
        type(studio_t), intent(in) :: s
        real(dp) :: bounds(4)
        type(QPoint) :: origin

        bounds=0.0_dp
        if(s%surface%isNull())return
        bounds(3:4)=real([s%surface%width(),s%surface%height()],dp)
        if(s%viewport_aperture%isNull())return
        if(.not.s%viewport_aperture%isVisible())return
        origin=s%viewport_aperture%mapTo(s%surface,QPoint(0,0))
        bounds(:2)=real([origin%x,origin%y],dp)
        bounds(3:4)=bounds(:2)+real([s%viewport_aperture%width(),s%viewport_aperture%height()],dp)
    end function workspace_view_bounds

    logical function workspace_view_hit(s,x,y) result(available)
        type(studio_t), intent(in) :: s
        real(dp), intent(in) :: x,y
        integer :: panel

        available=.false.
        if(.not.in_drawable_view(real(s%surface%width(),dp),real(s%surface%height(),dp),x,y))return
        if(covers(s%command_ribbon).or.covers(s%viewport_controls).or.covers(s%lower_row))return
        if(covers(s%assistant_overlay).or.covers(s%deformation%panel))return
        do panel=1,size(s%panels)
            if(panel==4.or.panel==6.or.panel==7)cycle
            if(covers(s%panels(panel)))return
        end do
        available=.true.
    contains
        logical function covers(widget) result(hit)
            class(QWidget),intent(in)::widget
            type(QPoint)::origin

            hit=.false.
            if(widget%isNull())return
            if(.not.widget%isVisible())return
            origin=widget%mapTo(s%surface,QPoint(0,0))
            hit=x>=origin%x.and.x<origin%x+widget%width().and.y>=origin%y.and.y<origin%y+widget%height()
        end function covers
    end function workspace_view_hit

    logical function prepare_camera(s,camera) result(ready)
        type(studio_t), intent(in) :: s
        type(viewport_camera), intent(out) :: camera
        real(dp) :: yaw,pitch,draw_height,draw_width,canvas_center,span(2),lower(3),upper(3),plane_scale
        integer :: id

        ready=.false.
        if(s%mesh_only.and.s%document%scene%framed.and..not.allocated(s%construction))then
            if(.not.any([(mesh_drawable(s,id),id=1,studio_mesh_count(s))]))return
        end if
        ! Panels only affect hit testing and HUD placement. Keep world-to-screen
        ! coordinates independent of their sizes and visibility.
        canvas_center=0.5_dp*real(s%surface%width(),dp)
        draw_width=2.0_dp*(canvas_center-scene_margin)
        draw_height=real(s%surface%height(),dp)-scene_top-scene_bottom
        if (draw_width<=0.0_dp.or.draw_height<=0.0_dp) return
        camera%screen=[canvas_center+s%pan_x,scene_top+0.5_dp*draw_height+s%pan_y]
        yaw=live_yaw_offset+s%yaw
        pitch=live_pitch_offset+s%pitch
        camera%yaw_cos=cos(yaw); camera%yaw_sin=sin(yaw)
        camera%pitch_cos=cos(pitch); camera%pitch_sin=sin(pitch)
        if(s%document%scene%framed)then
            camera%center=s%document%scene%center
            camera%radius=s%document%scene%radius
            camera%floor=s%document%scene%floor
            span=s%document%scene%span
        else
            if(.not.visible_mesh_bounds(s,lower,upper))then
                if(allocated(s%construction))then
                    lower=s%construction%lower
                    upper=s%construction%upper
                else if(s%box_draw%phase>0.or.s%curve_sketch%active.or.s%canvas_primitive%active)then
                    plane_scale=model_length(1.0_dp,s%document%model_unit,s%document%display_unit)
                    lower=plane_scale*[-5.0_dp,-5.0_dp,0.0_dp]
                    upper=plane_scale*[5.0_dp,5.0_dp,5.0_dp]
                else
                    return
                end if
            end if
            camera%center=lower+0.5_dp*(upper-lower)
            camera%radius=max(sqrt(tiny(1.0_dp)),norm2(0.5_dp*(upper-lower)))
            camera%floor=lower(3)-0.06_dp*camera%radius
            span=mesh_view_span(camera,0.5_dp*(upper-lower))
        end if
        camera%scale=0.88_dp*s%zoom*min(draw_width/span(1),draw_height/span(2))
        ready=camera%scale>0.0_dp.and.ieee_is_finite(camera%scale).and.all(ieee_is_finite(camera%screen))
    end function prepare_camera

    subroutine capture_review_framing(s,focus,span,captured)
        type(studio_t),intent(in) :: s
        real(dp),intent(out) :: focus(3),span
        logical,intent(out) :: captured
        type(viewport_camera) :: camera
        real(dp) :: bounds(4),extent(2),xy(2),ahead

        captured=.false.
        focus=0.0_dp
        span=0.0_dp
        if(.not.prepare_camera(s,camera))return
        bounds=workspace_view_bounds(s)
        extent=bounds(3:)-bounds(:2)
        if(any(extent<=0.0_dp))return
        ! Invert XY on the view plane through the camera centre (view depth zero).
        xy=(bounds(:2)+0.5_dp*extent-camera%screen)/camera%scale
        ahead=-camera%pitch_sin*xy(2)
        focus=camera%center+[camera%yaw_cos*xy(1)+camera%yaw_sin*ahead, &
            -camera%yaw_sin*xy(1)+camera%yaw_cos*ahead,-camera%pitch_cos*xy(2)]
        span=minval(extent)/camera%scale
        captured=all(ieee_is_finite([focus,span])).and.span>0.0_dp
    end subroutine capture_review_framing

    subroutine restore_review_framing(s,focus,span,restored)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: focus(3),span
        logical,intent(out) :: restored
        type(viewport_camera) :: camera
        real(dp) :: bounds(4),extent(2),scale,zoom,screen(3),pan(2),limits(2)

        restored=.false.
        if(.not.all(ieee_is_finite([focus,span])).or.span<=0.0_dp)return
        if(.not.prepare_camera(s,camera))return
        bounds=workspace_view_bounds(s)
        extent=bounds(3:)-bounds(:2)
        if(any(extent<=0.0_dp))return
        scale=minval(extent)/span
        zoom=s%zoom*(scale/camera%scale)
        limits=viewport_zoom_range(s)
        if(.not.ieee_is_finite(zoom).or.zoom<limits(1).or.zoom>limits(2))return
        camera%scale=scale
        screen=project_vertex(camera,focus)
        pan=[s%pan_x,s%pan_y]+bounds(:2)+0.5_dp*extent-screen(:2)
        if(.not.all(ieee_is_finite(pan)))return
        s%zoom=zoom
        s%pan_x=pan(1)
        s%pan_y=pan(2)
        restored=.true.
    end subroutine restore_review_framing

    logical function visible_mesh_bounds(s,lower,upper,id) result(found)
        type(studio_t), intent(in) :: s
        real(dp), intent(out) :: lower(3),upper(3)
        integer, intent(in), optional :: id
        integer :: first,last,mesh,part
        real(rk) :: bounds(2,3)

        found=.false.
        lower=huge(1.0_dp); upper=-huge(1.0_dp)
        first=1; last=studio_mesh_count(s)
        if(present(id))then
            if(id<first.or.id>last)return
            first=id; last=id
        end if
        do mesh=first,last
            if(.not.mesh_drawable(s,mesh))cycle
            do part=1,size(s%document%meshes(mesh)%parts)
                if(.not.read_mesh_part_bounds(s%document%meshes(mesh)%parts(part),bounds))cycle
                lower=min(lower,real(bounds(1,:),dp))
                upper=max(upper,real(bounds(2,:),dp))
                found=.true.
            end do
        end do
    end function visible_mesh_bounds

    pure function mesh_view_span(camera,half) result(span)
        type(viewport_camera), intent(in) :: camera
        real(dp), intent(in) :: half(3)
        real(dp) :: span(2),corner(3),rotated(3)
        integer :: i,axis

        span=0.0_dp
        do i=0,7
            corner=half*[(merge(1.0_dp,-1.0_dp,btest(i,axis-1)),axis=1,3)]
            rotated=rotate_for_view(camera,corner)
            span=max(span,2.0_dp*abs(rotated(:2)))
        end do
        span=max(span,max(sqrt(tiny(1.0_dp)),0.12_dp*norm2(half)))
    end function mesh_view_span

    logical function fit_workspace_selection(s,targets,isolated_scene) result(fitted)
        type(studio_t), intent(inout) :: s
        type(selection_target_t), intent(in), optional :: targets(:)
        logical, intent(in), optional :: isolated_scene
        type(viewport_camera) :: camera
        type(selection_target_t), allocatable :: fitting(:)
        integer, allocatable :: mesh_ids(:)
        real(dp) :: lower(2), upper(2), view(4), available(2), span(2), factor, zoom, pan(2), position(3)
        integer :: index, member, id
        logical :: found

        fitted=.false.
        if(.not.prepare_camera(s,camera))return
        if(present(targets))then
            fitting=targets
        else if(present(isolated_scene))then
            if(isolated_scene.and.s%isolation%count()>0)then
                fitting=pack(s%isolation%items,s%isolation%items%category==selection_patch)
                do id=1,studio_mesh_count(s)
                    if(mesh_drawable(s,id))fitting=[fitting,selection_target_t(selection_mesh,id)]
                end do
            end if
        end if
        if(.not.allocated(fitting).and.s%selection%count()>0)fitting=s%selection%items
        if(.not.allocated(fitting))return
        view=clear_fit_bounds(s)
        available=view(3:)-view(:2)
        if(any(available<=0.0_dp))return

        lower=huge(1.0_dp)
        upper=-huge(1.0_dp)
        found=.false.
        do index=1,size(fitting)
            associate(target=>fitting(index))
                select case(target%category)
                case(selection_patch)
                    call include_patch(target%rank,target%id,.true.)
                case(selection_assembly)
                    if(.not.allocated(s%document%multipatches%groups))cycle
                    if(target%id<1.or.target%id>size(s%document%multipatches%groups))cycle
                    associate(definition=>s%document%multipatches%groups(target%id)%definition)
                        do member=1,size(definition%members)
                            call include_patch(definition%kind,definition%members(member),.true.)
                        end do
                    end associate
                case(selection_control)
                    if(.not.s%layers(4).or..not.scene_patch_drawn(s,target%rank,target%id))cycle
                    if(studio_scene_control_position(s%document%scene,target%rank,target%id,target%item,position,s%document%patches))then
                        call include_position(position)
                    end if
                case(selection_mesh)
                    call include_mesh(target)
                case default
                    cycle
                end select
            end associate
        end do
        if(s%mesh_only)then
            mesh_ids=selection_mesh_records(s,fitting)
            do index=1,size(mesh_ids)
                id=mesh_ids(index)
                if(any(fitting%category==selection_mesh.and.fitting%id==id))cycle
                call include_mesh(selection_target_t(selection_mesh,id))
            end do
        end if
        if(.not.found)return

        span=upper-lower
        factor=1.0_dp
        if(maxval(span)>sqrt(epsilon(1.0_dp))*camera%radius)then
            span=max(span,0.01_dp*maxval(span))
            factor=0.88_dp*minval(available/span)/camera%scale
        end if
        zoom=s%zoom*factor
        pan=[s%pan_x,s%pan_y] + 0.5_dp*(view(:2)+view(3:)) - camera%screen - factor*camera%scale*(lower+0.5_dp*(upper-lower))
        if(.not.ieee_is_finite(zoom).or.zoom<=0.0_dp.or..not.all(ieee_is_finite(pan)))return
        s%zoom=zoom
        s%pan_x=pan(1)
        s%pan_y=pan(2)
        fitted=.true.
    contains
        subroutine include_position(point)
            real(dp), intent(in) :: point(3)
            real(dp) :: projected(3)

            if(.not.all(ieee_is_finite(point)))return
            projected=rotate_for_view(camera,point-camera%center)
            lower=min(lower,projected(:2))
            upper=max(upper,projected(:2))
            found=.true.
        end subroutine include_position

        subroutine include_patch(rank,id,controls)
            integer, intent(in) :: rank,id
            logical, intent(in) :: controls
            integer :: point

            if(.not.scene_patch_drawn(s,rank,id))return
            associate(patch=>s%document%scene%catalog(rank)%entries(id)%patch)
                if(.not.patch%valid)return
                do point=1,size(patch%points,2)
                    call include_position(patch%points(:,point))
                end do
                if(.not.controls.or..not.any(s%layers(3:4)))return
                if(.not.allocated(patch%controls))return
                do point=1,size(patch%controls,2)
                    call include_position(patch%controls(:,point))
                end do
            end associate
        end subroutine include_patch

        subroutine include_mesh(target)
            type(selection_target_t), intent(in) :: target
            integer :: first,last,part,point,coords,axis,layer_min(3),layer_max(3),stride,at,node
            real(dp) :: xyz(3)

            if(.not.mesh_drawable(s,target%id))return
            associate(mesh=>s%document%meshes(target%id))
                first=1
                last=size(mesh%parts)
                if(target%item>0)then
                    if(target%part<first.or.target%part>last)return
                    first=target%part
                    last=target%part
                end if
                do part=first,last
                    associate(data=>mesh%parts(part))
                        coords=size(data%points,2)
                        if(coords<1.or.coords>3)cycle
                        if(target%item>0)then
                            if(target%item>size(data%cells,1))cycle
                            if(mesh%kind==3.and..not.mesh_cell_drawable(s,data%samples,data%cells(target%item,:)))cycle
                            do point=1,size(data%cells,2)
                                xyz=0.0_dp
                                xyz(:coords)=real(data%points(data%cells(target%item,point),:),dp)
                                call include_position(xyz)
                            end do
                            cycle
                        end if
                        axis=max(1,min(3,s%mesh_layer_axis))
                        call mesh_volume_limits(s,data%samples,layer_min,layer_max)
                        stride=product(data%samples(:axis-1))
                        do node=1,size(data%points,1)
                            if(mesh%kind==3.and.s%mesh_view==mesh_layer)then
                                at=modulo((node-1)/stride,data%samples(axis))
                                if(at<layer_min(axis).or.at>layer_max(axis))cycle
                            end if
                            xyz=0.0_dp
                            xyz(:coords)=real(data%points(node,:),dp)
                            call include_position(xyz)
                        end do
                    end associate
                end do
            end associate
        end subroutine include_mesh
    end function fit_workspace_selection

    logical function mesh_cell_drawable(s,counts,nodes) result(visible)
        type(studio_t), intent(in) :: s
        integer, intent(in) :: counts(3),nodes(:)
        integer :: axis,at(size(nodes)),lower(3),upper(3),stride
        logical :: face

        visible=.false.
        if(any(counts<2))return
        call mesh_volume_limits(s,counts,lower,upper)
        face=.false.
        do axis=1,3
            stride=product(counts(:axis-1))
            at=modulo((nodes-1)/stride,counts(axis))
            if(any(at<lower(axis)).or.any(at>upper(axis)))return
            face=face.or.any(at==lower(axis)).or.any(at==upper(axis))
        end do
        visible=face.or.s%mesh_view==mesh_lattice
    end function mesh_cell_drawable

    subroutine mesh_volume_limits(s,counts,lower,upper)
        type(studio_t), intent(in) :: s
        integer, intent(in) :: counts(3)
        integer, intent(out) :: lower(3),upper(3)
        integer :: axis,layer

        lower=0
        upper=counts-1
        if(s%mesh_view/=mesh_layer.or.any(counts<2))return
        axis=max(1,min(3,s%mesh_layer_axis))
        layer=max(1,min(counts(axis)-1,s%mesh_layer_index))
        lower(axis)=layer-1
        upper(axis)=layer
    end subroutine mesh_volume_limits

    logical function fit_mesh_selection(s,id) result(fitted)
        type(studio_t), intent(inout) :: s
        integer, intent(in) :: id
        real(dp) :: lower(3),upper(3)

        fitted=.false.
        if(.not.visible_mesh_bounds(s,lower,upper,id))return
        call fit_viewport_bounds(s,lower,upper,.true.,fitted)
    end function fit_mesh_selection

    subroutine fit_viewport_bounds(s,lower,upper,clear_area,fitted)
        type(studio_t), intent(inout) :: s
        real(dp), intent(in) :: lower(3),upper(3)
        logical, intent(in) :: clear_area
        logical, intent(out), optional :: fitted
        type(viewport_camera) :: camera
        real(dp) :: center(3),span(2),bounds(4),available(2),factor,pan(2)

        if(present(fitted))fitted=.false.
        if(.not.prepare_camera(s,camera))return
        if(clear_area)then
            bounds=clear_fit_bounds(s)
        else
            bounds=[scene_margin,scene_top,real(s%surface%width(),dp)-scene_margin,real(s%surface%height(),dp)-scene_bottom]
        end if
        available=bounds(3:)-bounds(:2)
        if(any(available<=0.0_dp))return
        span=mesh_view_span(camera,0.5_dp*(upper-lower))
        center=project_vertex(camera,lower+0.5_dp*(upper-lower))
        factor=0.88_dp*minval(available/span)/camera%scale
        pan=[s%pan_x,s%pan_y]+0.5_dp*(bounds(:2)+bounds(3:))-camera%screen-factor*(center(:2)-camera%screen)
        s%zoom=s%zoom*factor
        s%pan_x=pan(1); s%pan_y=pan(2)
        if(present(fitted))fitted=.true.
    end subroutine fit_viewport_bounds

    subroutine fit_around_panels(s)
        type(studio_t), intent(inout) :: s
        real(dp) :: lower(3),upper(3)

        if(s%isolation%count()>0)then
            if(fit_workspace_selection(s,isolated_scene=.true.))call s%surface%update()
            return
        end if
        if(s%mesh_only)then
            if(visible_mesh_bounds(s,lower,upper))call fit_viewport_bounds(s,lower,upper,.true.)
            return
        end if
        call frame_workspace_scene(s)
        call fit_framed_scene_in_clear_area(s)
    end subroutine fit_around_panels

    function clear_fit_bounds(s) result(bounds)
        type(studio_t), intent(in) :: s
        real(dp) :: bounds(4)
        type(QPoint) :: origin

        bounds=workspace_view_bounds(s)
        bounds(:2)=bounds(:2)+[scene_margin,42.0_dp]
        if(.not.s%viewport_controls%isNull())then
            if(s%viewport_controls%isVisible())then
                origin=s%viewport_controls%mapTo(s%surface,QPoint(0,0))
                bounds(2)=max(bounds(2),real(origin%y+s%viewport_controls%height()+scene_margin,dp))
            end if
        end if
        if(.not.s%deformation%panel%isNull())then
            if(s%deformation%panel%isVisible())bounds(3)=bounds(3)-s%deformation%panel%width()-scene_margin
        end if
        bounds(3:)=bounds(3:)-[scene_margin,scene_bottom]
    end function clear_fit_bounds

    subroutine fit_framed_scene_in_clear_area(s)
        type(studio_t), intent(inout) :: s
        type(viewport_camera) :: camera
        real(dp) :: bounds(4),available(2),center(2),span(2),lower(3),upper(3)

        call reset_live_viewport_zoom(s)
        if(.not.prepare_camera(s,camera))return
        bounds=clear_fit_bounds(s)
        available=bounds(3:)-bounds(:2)
        if(any(available<=0.0_dp))return
        center=0.5_dp*(bounds(:2)+bounds(3:))
        span=s%document%scene%span
        if(.not.s%document%scene%framed)then
            if(.not.visible_mesh_bounds(s,lower,upper))return
            span=mesh_view_span(camera,0.5_dp*(upper-lower))
        end if
        s%zoom=0.88_dp*minval(available/span)/camera%scale
        s%pan_x=center(1)-camera%screen(1)
        s%pan_y=center(2)-camera%screen(2)
    end subroutine fit_framed_scene_in_clear_area

    pure real(dp) function wrap_view_angle(angle) result(wrapped)
        real(dp),intent(in) :: angle

        wrapped=modulo(angle,2.0_dp*pi)
        if(wrapped>pi)wrapped=wrapped-2.0_dp*pi
    end function wrap_view_angle

    subroutine set_viewport_orientation(s,orientation)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: orientation

        if(orientation<1.or.orientation>size(camera_yaw))return
        s%yaw=camera_yaw(orientation)-live_yaw_offset
        s%pitch=camera_pitch(orientation)-live_pitch_offset
        call sync_viewport_orientation(s)
    end subroutine set_viewport_orientation

    subroutine sync_viewport_orientation(s)
        type(studio_t),intent(inout) :: s
        type(QIcon) :: icon
        character(:),allocatable :: hint
        integer :: orientation,i,glyph

        if(s%widgets%viewport_orientation%isNull().or.s%widgets%free_orbit_action%isNull())return
        orientation=viewport_orientation(s%yaw,s%pitch)
        if(orientation==s%widgets%displayed_viewport_orientation)return
        s%widgets%displayed_viewport_orientation=orientation
        do i=1,size(s%widgets%camera_view_actions)
            call s%widgets%camera_view_actions(i)%setChecked(i==orientation)
        end do
        call s%widgets%free_orbit_action%setChecked(orientation==0)
        hint='View orientation · Free orbit'
        glyph=free_orbit_icon
        if(orientation>0)then
            hint='View orientation · '//trim(camera_names(orientation))
            glyph=camera_icons(orientation)
        end if
        icon=line_icon(glyph)
        call s%widgets%viewport_orientation%setIcon(icon)
        call icon%delete()
        call s%widgets%viewport_orientation%setAccessibleName(hint)
        call set_status_hint(s%widgets%viewport_orientation,hint)
    end subroutine sync_viewport_orientation

    pure integer function viewport_orientation(yaw,pitch) result(orientation)
        real(dp),intent(in) :: yaw,pitch
        integer :: i

        orientation=0
        do i=1,size(camera_yaw)
            if(abs(wrap_view_angle(live_yaw_offset+yaw-camera_yaw(i)))>orientation_tolerance)cycle
            if(abs(wrap_view_angle(live_pitch_offset+pitch-camera_pitch(i)))>orientation_tolerance)cycle
            orientation=i
            return
        end do
    end function viewport_orientation

    subroutine orbit_live_viewport(s,dx,dy)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: dx,dy

        s%yaw=wrap_view_angle(live_yaw_offset+s%yaw+orbit_rate*dx)-live_yaw_offset
        s%pitch=wrap_view_angle(live_pitch_offset+s%pitch+orbit_rate*dy)-live_pitch_offset
        call sync_viewport_orientation(s)
    end subroutine orbit_live_viewport

    function viewport_zoom_range(s) result(limits)
        type(studio_t),intent(in) :: s
        real(dp) :: limits(2),precision_at_canvas

        precision_at_canvas=epsilon(1.0_dp)
        if(.not.s%surface%isNull())then
            precision_at_canvas=spacing(real(max(1,s%surface%width(),s%surface%height()),dp))
        end if
        limits=[precision_at_canvas,1.0_dp/precision_at_canvas]
    end function viewport_zoom_range

    subroutine connect_viewport_zoom_quality(s)
        type(studio_t),intent(inout),target :: s

        if(.not.s%zoom_quality_timer%isNull())return
        s%zoom_quality_timer=QTimer(s%surface)
        call s%zoom_quality_timer%setSingleShot(.true.)
        call s%zoom_quality_timer%timeout%connect(on_zoom_settled,s)
    end subroutine connect_viewport_zoom_quality

    subroutine on_zoom_settled(data)
        class(*),intent(inout),optional :: data

        select type(s=>data)
        type is(studio_t)
            call end_latency_input(s%viewport_latency,latency_wheel)
            call settle_camera_frame(s)
        end select
    end subroutine on_zoom_settled

    subroutine settle_camera_frame(s)
        type(studio_t),intent(inout) :: s

        if(s%viewport_frame_is_preview.and..not.viewport_navigation_active(s))then
            call s%surface%update()
        else
            call s%surface%QWidget%update()
        end if
    end subroutine settle_camera_frame

    subroutine set_interactive_quality(s,enabled)
        type(studio_t),intent(inout) :: s
        logical,intent(in) :: enabled

        s%interactive_quality=enabled
        call s%surface%update()
    end subroutine set_interactive_quality

    logical function viewport_zoom_active(s) result(active)
        type(studio_t),intent(in) :: s

        active=.false.
        if(.not.s%zoom_quality_timer%isNull())active=s%zoom_quality_timer%isActive()
    end function viewport_zoom_active

    logical function viewport_multisampling(s) result(enabled)
        type(studio_t),intent(in) :: s

        enabled=s%viewport_quality/=quality_fast.and..not.viewport_navigation_active(s)
        if(s%interactive_quality.and.s%control_dragging)enabled=.false.
    end function viewport_multisampling

    integer function viewport_thread_count() result(threads)
        interface
            function omp_get_max_threads() bind(c, name="omp_get_max_threads") result(count)
                use, intrinsic :: iso_c_binding, only: c_int
                implicit none(type,external)
                integer(c_int) :: count
            end function omp_get_max_threads
        end interface

        threads=1
        !$ threads=min(4,int(omp_get_max_threads()))
    end function viewport_thread_count

    integer function viewport_raster_step(s,extent) result(step)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: extent(2)

        step=1
        if(product(real(extent,dp))<=interactive_raster_area)return
        if(viewport_preview_raster(s))step=2
    end function viewport_raster_step

    logical function viewport_preview_raster(s) result(preview)
        type(studio_t),intent(in) :: s

        preview=s%viewport_quality==quality_fast.or.viewport_navigation_active(s)
    end function viewport_preview_raster

    logical function viewport_navigation_active(s) result(active)
        type(studio_t),intent(in) :: s
        active=s%interactive_quality.and.(viewport_zoom_active(s).or.camera_drag_active(s))
    end function viewport_navigation_active

    logical function camera_drag_active(s) result(active)
        type(studio_t),intent(in) :: s

        active=.false.
        if(.not.s%dragging.or..not.s%canvas_gesture%pointer_displaced)return
        active=any(s%canvas_gesture%pointer_button==[Qt_RightButton,Qt_MiddleButton])
        if(s%canvas_gesture%pointer_button==Qt_LeftButton)then
            active=s%surface_tool==2.and.s%transform_mode==0.and..not.s%mesh_pick.and. &
                s%canvas_gesture%area_count==0.and..not.s%canvas_gesture%probe_dragging.and..not.s%control_dragging
        end if
    end function camera_drag_active

    subroutine zoom_live_viewport(s,steps,x,y,measure)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: steps
        real(dp),intent(in),optional :: x,y
        logical,intent(in),optional :: measure
        type(viewport_camera) :: camera
        real(dp) :: limits(2),zoom,log_zoom,anchor(2),center(2),pan(2)

        if(s%control_dragging.or..not.ieee_is_finite(steps).or.steps==0.0_dp)return
        if(.not.ieee_is_finite(s%zoom).or.s%zoom<=0.0_dp)return
        limits=viewport_zoom_range(s)
        log_zoom=log(s%zoom)+log(zoom_step)*steps
        if(log_zoom<=log(limits(1)))then
            zoom=limits(1)
        else if(log_zoom>=log(limits(2)))then
            zoom=limits(2)
        else
            zoom=exp(log_zoom)
        end if
        if(zoom==s%zoom)return
        if(prepare_camera(s,camera))then
            center=camera%screen-[s%pan_x,s%pan_y]
            anchor=center
            if(present(x))anchor(1)=x
            if(present(y))anchor(2)=y
            if(.not.all(ieee_is_finite(anchor)))return
            pan=anchor-center+(zoom/s%zoom)*(camera%screen-anchor)
            if(.not.all(ieee_is_finite(pan)))return
            s%pan_x=pan(1)
            s%pan_y=pan(2)
        end if
        if(present(measure))then
            if(measure)call begin_latency_input(s%viewport_latency,latency_wheel)
        end if
        s%zoom=zoom
        if(.not.s%zoom_quality_timer%isNull())call s%zoom_quality_timer%start(zoom_quality_idle_ms)
        call s%surface%update()
    end subroutine zoom_live_viewport

    subroutine reset_live_viewport_zoom(s)
        type(studio_t),intent(inout) :: s

        if(.not.s%zoom_quality_timer%isNull())call s%zoom_quality_timer%stop()
        s%zoom=1.0_dp
        s%pan_x=0.0_dp; s%pan_y=0.0_dp
        call s%surface%update()
    end subroutine reset_live_viewport_zoom

    subroutine frame_workspace_scene(s)
        type(studio_t),intent(inout) :: s
        integer :: target(2)
        real(dp) :: lower(3),upper(3)

        call sync_viewport_orientation(s)
        if(s%isolation%count()>0)then
            if(fit_workspace_selection(s,isolated_scene=.true.))call s%surface%update()
            return
        end if
        if(s%mesh_only)then
            if(visible_mesh_bounds(s,lower,upper))call fit_viewport_bounds(s,lower,upper,.false.)
            return
        end if
        target=[s%live_scene%dimension,s%live_scene%variant]
        call frame_studio_scene(s%document%scene,s%yaw,s%pitch,include_controls=any(s%layers(3:4)).and.s%selected_multipatch==0, &
                                control_target=target)
    end subroutine frame_workspace_scene

    pure function rotate_for_view(camera,xyz) result(rotated)
        type(viewport_camera), intent(in) :: camera
        real(dp), intent(in) :: xyz(3)
        real(dp) :: rotated(3),ahead
        ahead=camera%yaw_sin*xyz(1)+camera%yaw_cos*xyz(2)
        rotated(1)=camera%yaw_cos*xyz(1)-camera%yaw_sin*xyz(2)
        rotated(2)=-camera%pitch_sin*ahead-camera%pitch_cos*xyz(3)
        rotated(3)=-camera%pitch_cos*ahead+camera%pitch_sin*xyz(3)
    end function rotate_for_view

    pure function project_vertex(camera,xyz) result(projected)
        type(viewport_camera), intent(in) :: camera
        real(dp), intent(in) :: xyz(3)
        real(dp) :: projected(3)
        projected=rotate_for_view(camera,xyz-camera%center)
        projected(:2)=camera%screen+camera%scale*projected(:2)
    end function project_vertex

    ! Invert the orthographic projection on a horizontal plane; edge-on views have no unique hit.
    pure subroutine viewport_local_plane_point(camera,sample,basis,origin,local,valid)
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: sample(2),basis(3,3),origin(3)
        real(dp),intent(out) :: local(3)
        logical,intent(out) :: valid
        real(dp) :: projected(3),u(3),v(3),at(2),det

        valid=.false.
        local=0.0_dp
        if(camera%scale<=0.0_dp.or..not.all(ieee_is_finite(sample)))return
        projected=project_vertex(camera,origin)
        u=rotate_for_view(camera,basis(:,1))
        v=rotate_for_view(camera,basis(:,2))
        det=u(1)*v(2)-u(2)*v(1)
        if(abs(det)<viewport_axis_min_projection)return
        at=(sample-projected(:2))/camera%scale
        local(1)=(v(2)*at(1)-v(1)*at(2))/det
        local(2)=(u(1)*at(2)-u(2)*at(1))/det
        valid=all(ieee_is_finite(local))
        if(.not.valid)local=0.0_dp
    end subroutine viewport_local_plane_point

    subroutine view_drawing_plane(s,normal)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: normal(3)

        ! Face the plane squarely. A vertical view retains the previous yaw.
        if(norm2(normal(:2))>sqrt(epsilon(1.0_dp)))then
            s%yaw=wrap_view_angle(atan2(-normal(1),-normal(2))-live_yaw_offset)
        end if
        s%pitch=asin(max(-1.0_dp,min(1.0_dp,normal(3))))-live_pitch_offset
        call sync_viewport_orientation(s)
        call s%surface%update()
    end subroutine view_drawing_plane

    pure subroutine viewport_workplane_point(camera,sample,z,point,valid)
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: sample(2),z
        real(dp),intent(out) :: point(3)
        logical,intent(out) :: valid
        real(dp) :: xy(2),ahead
        valid=.false.
        point=0.0_dp
        if(.not.all(ieee_is_finite([sample,z,camera%scale,camera%pitch_sin])))return
        if(camera%scale<=0.0_dp.or.abs(camera%pitch_sin)<viewport_axis_min_projection)return
        xy=(sample-camera%screen)/camera%scale
        ahead=(-xy(2)-camera%pitch_cos*(z-camera%center(3)))/camera%pitch_sin
        point(1)=camera%center(1)+camera%yaw_cos*xy(1)+camera%yaw_sin*ahead
        point(2)=camera%center(2)-camera%yaw_sin*xy(1)+camera%yaw_cos*ahead
        point(3)=z
        valid=all(ieee_is_finite(point))
        if(.not.valid)point=0.0_dp
    end subroutine viewport_workplane_point

    ! Convert pointer motion to a signed model-space distance along a projected unit axis.
    pure subroutine viewport_axis_drag(displacement,projected_axis,scale,distance,valid)
        real(dp), intent(in) :: displacement(2),projected_axis(2),scale
        real(dp), intent(out) :: distance
        logical, intent(out) :: valid
        real(dp) :: length_squared

        valid=.false.
        distance=0.0_dp
        if(.not.all(ieee_is_finite([displacement,projected_axis,scale])))return
        if(scale<=0.0_dp)return
        length_squared=sum(projected_axis**2)
        if(length_squared<viewport_axis_min_projection**2)return
        distance=(dot_product(displacement,projected_axis)/length_squared)/scale
        valid=ieee_is_finite(distance)
        if(.not.valid)distance=0.0_dp
    end subroutine viewport_axis_drag

    pure logical function viewport_box_visible(camera,controls,clip) result(visible)
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: controls(:,:),clip(4)

        visible=.true.
        if(size(controls,1)/=3.or.size(controls,2)==0)return
        visible=viewport_clip_intersects(project_viewport_box(camera,minval(controls,dim=2),maxval(controls,dim=2)),clip)
    end function viewport_box_visible

    pure function project_viewport_box(camera,lower,upper) result(bounds)
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: lower(3),upper(3)
        real(dp) :: bounds(4),half(3),center(3),reach(2)

        half=0.5_dp*upper-0.5_dp*lower
        center=project_vertex(camera,lower+half)
        reach=camera%scale*[abs(camera%yaw_cos)*half(1)+abs(camera%yaw_sin)*half(2), &
            abs(camera%pitch_sin)*(abs(camera%yaw_sin)*half(1)+abs(camera%yaw_cos)*half(2))+abs(camera%pitch_cos)*half(3)]
        bounds=[center(:2)-reach,center(:2)+reach]
    end function project_viewport_box

    pure logical function viewport_clip_intersects(bounds,clip) result(visible)
        real(dp),intent(in) :: bounds(4),clip(4)
        real(dp) :: margin(2)

        visible=.true.
        if(.not.all(ieee_is_finite(bounds)))return
        margin=8.0_dp+16.0_dp*epsilon(1.0_dp)*max(abs(bounds(:2)),abs(bounds(3:)))
        visible=all(bounds(3:)+margin>=clip(:2)).and.all(bounds(:2)-margin<=clip(3:))
    end function viewport_clip_intersects

    logical function mesh_drawable(s,id) result(visible)
        type(studio_t), intent(in) :: s
        integer, intent(in) :: id

        visible=scene_mesh_drawn(s,id)
    end function mesh_drawable

    subroutine live_viewport_point(s,position,x,y)
        type(studio_t), intent(in) :: s
        real(dp), intent(in) :: position(3)
        real(dp), intent(out) :: x,y
        type(viewport_camera) :: camera
        real(dp) :: point(3)

        x=-1.0_dp; y=-1.0_dp
        if (.not.prepare_camera(s,camera)) return
        point=project_vertex(camera,position)
        x=point(1); y=point(2)
    end subroutine live_viewport_point

    pure logical function in_drawable_view(width,height,x,y) result(inside)
        real(dp), intent(in) :: width,height,x,y

        inside=x>=0.0_dp.and.x<width.and.y>=0.0_dp.and.y<height
    end function in_drawable_view
end module studio_viewport_camera

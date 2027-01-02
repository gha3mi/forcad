module forcad_studio_viewport_camera
    use forcad_studio_view_options, only: opt_idle,opt_orbit,opt_zoom,opt_minimum
    use forcad_core, only: frame_t => frame, world_frame, rk
    use forcad_studio_project_view, only: camera_lens
    use forcad_render, only: camera_t => camera, default_camera
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qt, only: QIcon,QPoint,QTimer,QWidget,Qt_LeftButton,Qt_MiddleButton,Qt_RightButton
    use forcad_studio_icons, only: line_icon,camera_icons,icon_orbit
    use forcad_studio_status_hints, only: set_status_hint
    use forcad_studio_state, only: studio_t, dp, mesh_layer, mesh_lattice, scene_patch_drawn, scene_mesh_drawn, viewport_wireframe
    use forcad_studio_selection, only: selection_target_t, selection_patch, selection_assembly, selection_control, selection_mesh
    use forcad_studio_workspace_select, only: selection_mesh_records
    use forcad_studio_scene, only: scene_yaw, scene_pitch,view_basis, frame_studio_scene, studio_scene_control_position
    implicit none(type, external)
    private

    public :: live_yaw_offset, live_pitch_offset, projected_selection_bounds
    public :: clear_fit_bounds, workspace_view_bounds, workspace_view_hit, prepare_camera, rotate_for_view, in_drawable_view
    public :: mesh_drawable, mesh_volume_limits, fit_workspace_selection, fit_mesh_selection, fit_around_panels, fit_framed_scene_in_clear_area
    public :: zoom_live_viewport, reset_live_viewport_zoom, frame_workspace_scene, live_viewport_point
    public :: pan_live_viewport, orbit_live_viewport, wrap_view_angle, viewport_zoom_range
    public :: fit_viewport_bounds
    public :: camera_projection,world_camera_angles,viewport_orientation,grid_plane_names,camera_keys
    public :: set_grid_plane,set_camera_reference
    public :: camera_names, camera_icons, set_viewport_orientation, sync_viewport_orientation,look_normal_to_frame
    public :: connect_viewport_zoom_quality,viewport_zoom_active,viewport_sample_count,viewport_raster_step
    public :: settle_camera_frame,camera_drag_active
    public :: viewport_thread_count,project_mesh_vertices,active_field_mesh
    public :: project_viewport_box,viewport_clip_intersects,viewport_quad_intersects,viewport_preview_raster,viewport_navigation_active

    real(dp), parameter :: live_yaw_offset=scene_yaw, live_pitch_offset=scene_pitch
    real(dp), parameter :: scene_top=80.0_dp, scene_bottom=38.0_dp, scene_margin=12.0_dp
    real(dp), parameter :: pi=acos(-1.0_dp)
    real(dp), parameter :: camera_yaw(7)=[live_yaw_offset,0.0_dp,pi,0.5_dp*pi,-0.5_dp*pi,0.0_dp,0.0_dp]
    real(dp), parameter :: camera_pitch(7)=[live_pitch_offset,0.0_dp,0.0_dp,0.0_dp,0.0_dp,0.5_dp*pi,-0.5_dp*pi]
    real(dp), parameter :: orientation_tolerance=64.0_dp*epsilon(1.0_dp)
    character(14), parameter :: camera_names(7)=[character(14):: &
        'Isometric view','Front view','Back view','Left view','Right view','Top view','Bottom view']
    character(2),parameter :: grid_plane_names(3)=['XY','XZ','YZ']
    character(9),parameter :: camera_keys(7)=[character(9)::'isometric','front','back','left','right','top','bottom']

    public :: gizmo_screen_axes,screen_drag_offset
    real(dp),parameter,public :: min_axis_projection=0.18_dp

    public :: get_viewport_lens,set_viewport_lens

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
        if(covers(s%tool_strip))return
        if(covers(s%assistant_overlay))return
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

    ! Lens angles use radians. The view stores the pose once through
    ! the orbit basis, its target and the eye distance.
    subroutine get_viewport_lens(s,perspective,sensor,focal,fov,eye,target,up)
        type(studio_t),intent(in) :: s
        logical,intent(out) :: perspective
        real(dp),intent(out) :: sensor,focal,fov,eye(3),target(3),up(3)
        type(camera_t) :: camera
        real(dp) :: distance
        logical :: empty

        perspective=s%lens%perspective
        sensor=s%lens%sensor
        focal=s%lens%focal
        fov=default_camera%field_of_view(sensor,focal)
        distance=s%lens%distance
        if(distance>0)then
            target=s%lens%target
            camera%basis=camera_projection(s,target)
        else
            if(.not.prepare_camera(s,camera,empty))then
                camera=default_camera
                camera%basis=camera_projection(s)
            end if
            target=camera%center
            distance=automatic_distance(s,camera)
        end if
        up=-camera%basis(2,:)
        eye=target+distance*camera%basis(3,:)
    end subroutine

    subroutine set_viewport_lens(s,error,perspective,sensor,focal,fov,eye,target,up)
        type(studio_t),intent(inout),target :: s
        character(:),allocatable,intent(out) :: error
        logical,optional,intent(in) :: perspective
        real(dp),optional,intent(in) :: sensor,focal,fov,eye(3),target(3),up(3)
        type(camera_lens) :: lens
        type(camera_t) :: camera
        real(dp) :: basis(3,3),angle
        logical :: valid,empty,pose

        lens=s%lens
        pose=present(eye).or.present(target).or.present(up)
        error='Specify eye, target and up together.'
        if(pose.and..not.(present(eye).and.present(target).and.present(up)))return
        error='Set either focal length or horizontal field of view.'
        if(present(focal).and.present(fov))return
        if(present(perspective))lens%perspective=perspective
        if(present(sensor))lens%sensor=sensor
        if(present(focal))lens%focal=focal
        if(present(fov))lens%focal=default_camera%focal_length(lens%sensor,fov)
        error='Use positive finite lens dimensions and a field of view between 0 and pi radians (180 degrees).'
        angle=default_camera%field_of_view(lens%sensor,lens%focal)
        if(angle<=0.or.angle>=pi)return
        if(.not.prepare_camera(s,camera,empty))then
            error='Open a viewport to set the camera.'
            return
        end if
        if(pose)then
            error='Use distinct finite eye and target points and a nonparallel up direction.'
            call default_camera%pose(eye,target,up,basis,lens%distance,valid)
            if(.not.valid)return
            lens%target=target
        else if(lens%distance==0.and.lens%perspective)then
            lens%target=camera%center
            lens%distance=automatic_distance(s,camera)
        end if
        if(lens%distance>0)then
            call camera%perspective(lens%distance,real(s%surface%width(),dp),lens%sensor,lens%focal,valid)
            error='The lens scale is outside the representable range.'
            if(.not.valid)return
        end if
        if(pose)then
            ! view_basis(0,0) looks along local Y, with Z up.
            s%camera_frame=world_frame
            s%camera_frame%axes(:,1)=basis(1,:)
            s%camera_frame%axes(:,2)=-basis(3,:)
            s%camera_frame%axes(:,3)=-basis(2,:)
            s%yaw=-live_yaw_offset
            s%pitch=-live_pitch_offset
            call reset_live_viewport_zoom(s)
        end if
        s%lens=lens
        if(.not.lens%perspective)s%output_settings%aperture=0
        s%fitted_view=0
        call sync_viewport_orientation(s)
        call s%surface%update()
        error=''
    end subroutine

    real(dp) function automatic_distance(s,camera) result(distance)
        !! Preserve the fitted span and digital zoom when switching lenses.
        !! Allow for the nearest point of the scene before perspective division.
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        real(dp) :: width
        distance=camera%distance
        if(distance>0)return
        width=max(1.0_dp,real(s%surface%width(),dp))
        distance=camera%radius+(width*s%zoom/camera%scale)*(s%lens%focal/s%lens%sensor)
        distance=max(distance,1.01_dp*camera%radius)
    end function

    subroutine fit_camera_box(s,camera,lower,upper,bounds)
        !! Fit a view-space box, leaving the full extent in front of the eye.
        type(studio_t),intent(inout) :: s
        type(camera_t),intent(in) :: camera
        real(dp),intent(in) :: lower(3),upper(3),bounds(4)
        real(dp) :: half(3),pan(2),distance,available(2),width

        available=bounds(3:)-bounds(:2)
        half=0.5_dp*upper-0.5_dp*lower
        width=real(s%surface%width(),dp)
        distance=half(3)+(width/(0.44_dp)*s%lens%focal/s%lens%sensor)*maxval(half(:2)/available)
        if(distance<=0)distance=camera%distance
        distance=max(distance,half(3)*1.01_dp)
        if(.not.ieee_is_finite(distance))return
        s%lens%target=camera%center+matmul(transpose(camera%basis),lower+half)
        s%lens%distance=distance
        pan=[s%pan_x,s%pan_y]+0.5_dp*(bounds(:2)+bounds(3:))-camera%screen
        s%pan_x=pan(1)
        s%pan_y=pan(2)
        s%zoom=1
    end subroutine

    logical function prepare_camera(s,camera,empty) result(ready)
        type(studio_t), intent(in) :: s
        type(camera_t), intent(out) :: camera
        logical,optional,intent(out) :: empty
        real(dp) :: draw_height,draw_width,canvas_center,span(2),lower(3),upper(3),distance
        integer :: id

        ready=.false.
        if(present(empty))empty=.false.
        if(.not.s%display%geometry.and.s%document%scene%framed)then
            if(.not.any([(mesh_drawable(s,id),id=1,s%document%mesh_count())]))then
                if(.not.present(empty))return
                empty=.true.
            end if
        end if
        ! Panels only affect hit testing and HUD placement. Keep world-to-screen
        ! coordinates independent of their sizes and visibility.
        canvas_center=0.5_dp*real(s%surface%width(),dp)
        draw_width=2.0_dp*(canvas_center-scene_margin)
        draw_height=real(s%surface%height(),dp)-scene_top-scene_bottom
        if (draw_width<=0.0_dp.or.draw_height<=0.0_dp) return
        camera%screen=[canvas_center+s%pan_x,scene_top+0.5_dp*draw_height+s%pan_y]
        if(s%document%scene%framed)then
            camera%center=s%document%scene%center
            camera%radius=s%document%scene%radius
            span=s%document%scene%span
        else
            if(.not.visible_mesh_bounds(s,lower,upper))then
                if(s%display%geometry.and.allocated(s%construction))then
                    lower=s%construction%lower
                    upper=s%construction%upper
                else
                    if(.not.present(empty))return
                    empty=.true.
                    lower=-5.0_dp
                    upper=5.0_dp
                end if
            end if
            camera%center=lower+0.5_dp*(upper-lower)
            camera%radius=max(sqrt(tiny(1.0_dp)),norm2(0.5_dp*(upper-lower)))
            span=mesh_view_span(view_basis(scene_yaw,scene_pitch),0.5_dp*(upper-lower))
        end if
        camera%scale=0.88_dp*s%zoom*min(draw_width/span(1),draw_height/span(2))
        if(s%lens%distance>0)camera%center=s%lens%target
        camera%basis=camera_projection(s,camera%center)
        if(s%lens%perspective)then
            if(s%lens%distance>0)then
                distance=s%lens%distance
            else
                distance=automatic_distance(s,camera)
            end if
            call camera%perspective(distance,2*canvas_center*s%zoom,s%lens%sensor,s%lens%focal,ready)
            if(.not.ready)return
        end if
        ready=camera%scale>0.0_dp.and.ieee_is_finite(camera%scale).and.all(ieee_is_finite(camera%screen))
    end function prepare_camera

    logical function visible_mesh_bounds(s,lower,upper,id) result(found)
        type(studio_t), intent(in) :: s
        real(dp), intent(out) :: lower(3),upper(3)
        integer, intent(in), optional :: id
        integer :: first,last,mesh,part,coords,field_id
        real(dp) :: part_lower(3),part_upper(3)
        logical :: deformed

        found=.false.
        lower=huge(1.0_dp); upper=-huge(1.0_dp)
        field_id=active_field_mesh(s)
        first=1; last=s%document%mesh_count()
        if(present(id))then
            if(id<first.or.id>last)return
            first=id; last=id
        end if
        do mesh=first,last
            if(.not.mesh_drawable(s,mesh))cycle
            do part=1,size(s%document%meshes(mesh)%parts)
                associate(points=>s%document%meshes(mesh)%parts(part)%points)
                    if(size(points,1)==0)cycle
                    coords=size(points,2)
                    deformed=mesh==field_id
                    if(deformed)deformed=allocated(s%document%field_view%parts(part)%displacement)
                    if(deformed)then
                        part_lower=s%document%field_view%parts(part)%lower
                        part_upper=s%document%field_view%parts(part)%upper
                    else
                        part_lower=0.0_dp; part_upper=0.0_dp
                        part_lower(:coords)=minval(points,dim=1)
                        part_upper(:coords)=maxval(points,dim=1)
                    end if
                    lower=min(lower,part_lower)
                    upper=max(upper,part_upper)
                    found=.true.
                end associate
            end do
        end do
    end function visible_mesh_bounds

    pure function mesh_view_span(basis,half) result(span)
        real(dp), intent(in) :: basis(3,3),half(3)
        real(dp) :: span(2)

        span=2.0_dp*matmul(abs(basis(:2,:)),half)
        span=max(span,max(sqrt(tiny(1.0_dp)),0.12_dp*norm2(half)))
    end function mesh_view_span

    logical function fit_workspace_selection(s,targets,isolated_scene) result(fitted)
        type(studio_t), intent(inout) :: s
        type(selection_target_t), intent(in), optional :: targets(:)
        logical, intent(in), optional :: isolated_scene
        type(camera_t) :: camera
        type(selection_target_t), allocatable :: fitting(:)
        real(dp) :: lower(2), upper(2), view(4), available(2), span(2), factor, zoom, pan(2),box(3,2)
        integer :: id

        fitted=.false.
        if(.not.prepare_camera(s,camera))return
        if(present(targets))then
            fitting=targets
        else if(present(isolated_scene))then
            if(isolated_scene.and.s%isolation%count()>0)then
                associate(items=>s%isolation%items())
                    fitting=pack(items,items%category==selection_patch)
                end associate
                do id=1,s%document%mesh_count()
                    if(mesh_drawable(s,id))fitting=[fitting,selection_target_t(selection_mesh,id)]
                end do
            end if
        end if
        if(.not.allocated(fitting).and.s%selection%count()>0)fitting=s%selection%items()
        if(.not.allocated(fitting))return
        view=clear_fit_bounds(s)
        available=view(3:)-view(:2)
        if(any(available<=0.0_dp))return

        if(camera%distance>0)then
            fitted=projected_selection_bounds(s,camera,fitting,lower,upper,box)
            if(fitted)call fit_camera_box(s,camera,box(:,1),box(:,2),view)
            return
        end if
        if(.not.projected_selection_bounds(s,camera,fitting,lower,upper))return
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
    end function fit_workspace_selection

    logical function projected_selection_bounds(s,camera,fitting,lower,upper,box) result(found)
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        type(selection_target_t),intent(in) :: fitting(:)
        real(dp),intent(out) :: lower(2),upper(2)
        real(dp),optional,intent(out) :: box(3,2)
        integer,allocatable :: mesh_ids(:)
        integer :: index,member,id
        real(dp) :: position(3)

        lower=huge(1.0_dp)
        upper=-huge(1.0_dp)
        if(present(box))then
            box(:,1)=huge(1.0_dp)
            box(:,2)=-huge(1.0_dp)
        end if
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
        if(.not.s%display%geometry)then
            mesh_ids=selection_mesh_records(s,fitting)
            do index=1,size(mesh_ids)
                id=mesh_ids(index)
                if(any(fitting%category==selection_mesh.and.fitting%id==id))cycle
                call include_mesh(selection_target_t(selection_mesh,id))
            end do
        end if
    contains
        subroutine include_position(point)
            real(dp), intent(in) :: point(3)
            real(dp) :: projected(3)

            if(.not.all(ieee_is_finite(point)))return
            projected=rotate_for_view(camera,point-camera%center)
            if(present(box))then
                box(:,1)=min(box(:,1),projected)
                box(:,2)=max(box(:,2),projected)
            else if(camera%distance>0)then
                if(.not.camera%is_visible(projected(3)))return
                projected(:2)=projected(:2)/camera%projection_weight(projected(3))
            end if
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
            logical :: deformed
            integer :: field_id

            if(.not.mesh_drawable(s,target%id))return
            field_id=active_field_mesh(s)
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
                        deformed=target%id==field_id
                        if(deformed)deformed=allocated(s%document%field_view%parts(part)%displacement)
                        coords=size(data%points,2)
                        if(coords<1.or.coords>3)cycle
                        if(target%item>0)then
                            if(target%item>size(data%cells,1))cycle
                            if(mesh%kind==3.and..not.mesh_cell_drawable(s,data%samples,data%cells(target%item,:)))cycle
                            do point=1,size(data%cells,2)
                                xyz=0.0_dp
                                node=data%cells(target%item,point)
                                xyz(:coords)=real(data%points(node,:),dp)
                                if(deformed)xyz=xyz+s%document%field_view%parts(part)%displacement(:,node)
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
                            if(deformed)xyz=xyz+s%document%field_view%parts(part)%displacement(:,node)
                            call include_position(xyz)
                        end do
                    end associate
                end do
            end associate
        end subroutine include_mesh
    end function projected_selection_bounds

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
        type(camera_t) :: camera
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
        if(camera%distance>0)then
            call fit_camera_box(s,camera,matmul(camera%basis,0.5_dp*lower+0.5_dp*upper-camera%center)- &
                matmul(abs(camera%basis),0.5_dp*(upper-lower)), &
                matmul(camera%basis,0.5_dp*lower+0.5_dp*upper-camera%center)+matmul(abs(camera%basis),0.5_dp*(upper-lower)),bounds)
            if(present(fitted))fitted=.true.
            return
        end if
        span=mesh_view_span(camera%basis,0.5_dp*(upper-lower))
        center=camera%project(lower+0.5_dp*(upper-lower))
        factor=1.0_dp
        if(any(upper>lower))factor=0.88_dp*minval(available/span)/camera%scale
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
        if(.not.s%display%geometry)then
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
        bounds(3:)=bounds(3:)-[scene_margin,scene_bottom]
    end function clear_fit_bounds

    subroutine fit_framed_scene_in_clear_area(s,opening)
        type(studio_t), intent(inout) :: s
        logical, optional, intent(in) :: opening
        type(camera_t) :: camera
        real(dp) :: bounds(4),available(2),center(2),span(2),lower(3),upper(3)

        ! Automatic distance with neutral navigation requests a fit to the available
        ! canvas. Preserve saved camera positions, pans and zooms on ordinary opens.
        if (present(opening)) then
            if (opening .and. allocated(s%document%view) .and. .not.allocated(s%document%sample_title)) then
                associate (v => s%document%view)
                    if (v%lens%distance/=0 .or. v%zoom/=1 .or. v%pan_x/=0 .or. v%pan_y/=0) return
                end associate
            end if
        end if
        call reset_live_viewport_zoom(s)
        s%lens%distance=0
        if(.not.prepare_camera(s,camera))return
        bounds=clear_fit_bounds(s)
        available=bounds(3:)-bounds(:2)
        if(any(available<=0.0_dp))return
        center=0.5_dp*(bounds(:2)+bounds(3:))
        span=s%document%scene%span
        if(.not.s%document%scene%framed)then
            if(.not.visible_mesh_bounds(s,lower,upper))return
            span=mesh_view_span(camera%basis,0.5_dp*(upper-lower))
        end if
        if(camera%distance>0)then
            call fit_camera_box(s,camera,-[0.5_dp*span,camera%radius],[0.5_dp*span,camera%radius],bounds)
        else
            s%zoom=0.88_dp*minval(available/span)/camera%scale
            s%pan_x=center(1)-camera%screen(1)
            s%pan_y=center(2)-camera%screen(2)
        end if
        s%fitted_view=[s%yaw,s%pitch,s%zoom,s%pan_x,s%pan_y]
    end subroutine fit_framed_scene_in_clear_area

    pure real(dp) function wrap_view_angle(angle) result(wrapped)
        real(dp),intent(in) :: angle

        wrapped=modulo(angle,2.0_dp*pi)
        if(wrapped>pi)wrapped=wrapped-2.0_dp*pi
    end function wrap_view_angle

    function camera_projection(s,center) result(basis)
        use forcad_render, only: frame_plan
        type(studio_t),intent(in) :: s
        real(dp),optional,intent(inout) :: center(3)
        real(dp) :: basis(3,3)
        type(frame_plan) :: motion
        type(camera_t) :: original,frame
        logical :: ok

        basis=view_basis(live_yaw_offset+s%yaw,live_pitch_offset+s%pitch,s%camera_frame%axes)
        if(s%playhead<=0)return
        motion=s%orbit
        original%basis=basis
        if(present(center))original%center=center
        if(s%orbit_relative)then
            motion%axis=-basis(2,:)
            motion%pivot=original%center
        end if
        call motion%camera_at(original,s%playhead,frame,ok)
        if(.not.ok)return
        basis=frame%basis
        if(present(center))center=frame%center
    end function

    subroutine world_camera_angles(s,yaw,pitch)
        use forcad_studio_state, only: viewport_world_axes
        type(studio_t),intent(in) :: s
        real(dp),intent(out) :: yaw,pitch
        real(dp) :: basis(3,3),horizontal
        yaw=s%yaw+live_yaw_offset
        pitch=s%pitch+live_pitch_offset
        if(all(s%camera_frame%axes==viewport_world_axes))return
        basis=camera_projection(s)
        horizontal=norm2(basis(3,:2))
        if(horizontal>orientation_tolerance)then
            yaw=atan2(-basis(3,1),-basis(3,2))
        else
            yaw=atan2(-basis(1,2),basis(1,1))
        end if
        pitch=atan2(basis(3,3),horizontal)
    end subroutine

    subroutine set_grid_plane(s,plane)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: plane
        if(plane<1.or.plane>size(grid_plane_names).or.plane==s%grid_plane)return
        s%grid_plane=plane
        if(.not.s%widgets%ribbon%grid_plane%isNull())call s%widgets%ribbon%grid_plane%setCurrentIndex(plane-1)
        call s%surface%update()
    end subroutine

    subroutine set_camera_reference(s,working)
        type(studio_t),intent(inout) :: s
        logical,intent(in) :: working
        if(s%working_views.eqv.working)return
        s%working_views=working
        if(.not.s%widgets%ribbon%camera_reference%isNull())call s%widgets%ribbon%camera_reference%setCurrentIndex(merge(1,0,working))
        call sync_viewport_orientation(s)
    end subroutine

    subroutine look_normal_to_frame(s)
        type(studio_t),intent(inout) :: s
        type(frame_t) :: frame
        frame=s%document%frames%current()
        s%camera_frame=frame%on_plane(s%grid_plane)
        s%yaw=camera_yaw(6)-live_yaw_offset
        s%pitch=camera_pitch(6)-live_pitch_offset
        call sync_viewport_orientation(s)
    end subroutine

    subroutine set_viewport_orientation(s,orientation)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: orientation

        if(orientation<1.or.orientation>size(camera_yaw))return
        s%camera_frame=world_frame
        if(s%working_views)s%camera_frame=s%document%frames%current()
        s%yaw=camera_yaw(orientation)-live_yaw_offset
        s%pitch=camera_pitch(orientation)-live_pitch_offset
        call sync_viewport_orientation(s)
    end subroutine set_viewport_orientation

    subroutine sync_viewport_orientation(s)
        type(studio_t),intent(inout) :: s
        type(QIcon) :: icon
        character(:),allocatable :: hint,reference
        integer :: orientation,i,glyph

        if(s%widgets%viewport_orientation%isNull().or.s%widgets%free_orbit_action%isNull())return
        orientation=viewport_orientation(s)
        if(orientation==s%widgets%displayed_viewport_orientation.and.(s%working_views.eqv.s%widgets%displayed_working_views))return
        s%widgets%displayed_working_views=s%working_views
        s%widgets%displayed_viewport_orientation=orientation
        reference=trim(merge('Working','World  ',s%working_views))
        call s%widgets%viewport_orientation_heading%setText(reference//' views')
        do i=1,size(s%widgets%camera_view_actions)
            call s%widgets%camera_view_actions(i)%setChecked(i==orientation)
        end do
        call s%widgets%free_orbit_action%setChecked(orientation==0)
        call s%widgets%free_orbit_action%setProperty('visible',orientation==0)
        hint='Free orbit · '//reference//' views'
        glyph=icon_orbit
        if(orientation>0)then
            hint=reference//' · '//trim(camera_names(orientation))
            glyph=camera_icons(orientation)
        end if
        icon=line_icon(glyph)
        call s%widgets%viewport_orientation%setIcon(icon)
        call icon%delete()
        call s%widgets%viewport_orientation%setAccessibleName(hint)
        call set_status_hint(s%widgets%viewport_orientation,hint)
    end subroutine sync_viewport_orientation

    integer function viewport_orientation(s) result(orientation)
        type(studio_t),intent(in) :: s
        type(frame_t) :: reference
        real(dp) :: basis(3,3)
        integer :: i

        reference=world_frame
        if(s%working_views)reference=s%document%frames%current()
        basis=camera_projection(s)
        orientation=0
        do i=1,size(camera_yaw)
            if(maxval(abs(basis-view_basis(camera_yaw(i),camera_pitch(i),reference%axes)))>orientation_tolerance)cycle
            orientation=i
            return
        end do
    end function viewport_orientation

    subroutine pan_live_viewport(s, dx, dy)
        type(studio_t), intent(inout) :: s
        real(dp), intent(in) :: dx, dy

        type(camera_t) :: camera
        logical :: valid

        ! Render's principal point relative to the canvas center. No scene
        ! projection is needed to move it by a fixed number of pixels.
        camera%screen = [s%pan_x, s%pan_y]
        call camera%pan([dx, dy], valid)
        if (.not. valid) return
        s%pan_x = camera%screen(1)
        s%pan_y = camera%screen(2)
    end subroutine pan_live_viewport

    subroutine orbit_live_viewport(s,dx,dy)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: dx,dy

        real(dp) :: orbit_rate

        orbit_rate=s%options%value(opt_orbit)*(pi/180.0_dp)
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
            ! A slow paint can consume the entire idle interval. Give queued wheel
            ! events one short turn before launching the full-detail redraw.
            if(s%viewport_frame_is_preview.and.s%viewport_quality%auto_fps.and. &
               s%canvas_gesture%frame_time_ms>=nint(s%options%value(opt_idle)))then
                if(s%options%value(opt_idle)>1.and.s%zoom_quality_timer%interval()==nint(s%options%value(opt_idle)))then
                    call s%zoom_quality_timer%start(max(1,nint(s%options%value(opt_idle))/4))
                    return
                end if
            end if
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

    logical function viewport_zoom_active(s) result(active)
        type(studio_t),intent(in) :: s

        active=.false.
        if(.not.s%zoom_quality_timer%isNull())active=s%zoom_quality_timer%isActive()
    end function viewport_zoom_active

    integer function viewport_sample_count(s) result(samples)
        type(studio_t),intent(in) :: s

        samples=merge(s%viewport_quality%render_samples,s%viewport_quality%samples,s%display%render)
        if(viewport_preview_raster(s))samples=1
    end function viewport_sample_count

    integer function viewport_thread_count(work,grain) result(threads)
        ! A work unit is a patch, a mesh part or a screen row. Never start a
        ! team larger than the requested OpenMP team or the available CPUs.
        integer,intent(in) :: work
        integer,intent(in),optional :: grain
        integer :: jobs
        interface
            function omp_get_max_threads() bind(c, name="omp_get_max_threads") result(count)
                use, intrinsic :: iso_c_binding, only: c_int
                implicit none(type,external)
                integer(c_int) :: count
            end function omp_get_max_threads
            function omp_get_num_procs() bind(c, name="omp_get_num_procs") result(count)
                use, intrinsic :: iso_c_binding, only: c_int
                implicit none(type,external)
                integer(c_int) :: count
            end function omp_get_num_procs
        end interface

        jobs=max(1,work)
        if(present(grain))jobs=1+(jobs-1)/max(1,grain)
        threads=1
        !$ if(jobs>1)threads=min(jobs,int(omp_get_max_threads()),int(omp_get_num_procs()))
    end function viewport_thread_count

    integer function viewport_raster_step(s,extent) result(step)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: extent(2)

        step=1
        if(viewport_navigation_active(s))step=max(1,min(minval(extent),min(nint(s%navigation_scale),int(100.0_dp/s%options%value(opt_minimum)))))
    end function viewport_raster_step

    logical function viewport_preview_raster(s) result(preview)
        type(studio_t),intent(in) :: s

        preview=viewport_navigation_active(s).and.(s%navigation_scale>1.0_dp.or.s%display%render)
    end function viewport_preview_raster

    logical function viewport_navigation_active(s) result(active)
        type(studio_t),intent(in) :: s
        active=s%viewport_quality%auto_fps.and..not.s%display_cache%capturing.and. &
            (viewport_zoom_active(s).or.camera_drag_active(s))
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

    subroutine zoom_live_viewport(s,steps,x,y)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: steps
        real(dp),intent(in),optional :: x,y
        type(camera_t) :: camera
        real(dp) :: limits(2),zoom,log_zoom,anchor(2),center(2)
        logical :: valid

        if(s%control_dragging.or..not.ieee_is_finite(steps).or.steps==0.0_dp)return
        if(.not.ieee_is_finite(s%zoom).or.s%zoom<=0.0_dp)return
        limits=viewport_zoom_range(s)
        log_zoom=log(s%zoom)+log(s%options%value(opt_zoom))*steps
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
            camera%screen = camera%screen - center
            call camera%zoom(zoom/s%zoom, valid, anchor-center)
            if (.not. valid) return
            s%pan_x = camera%screen(1)
            s%pan_y = camera%screen(2)
        end if
        s%zoom=zoom
        if(.not.s%zoom_quality_timer%isNull())call s%zoom_quality_timer%start(nint(s%options%value(opt_idle)))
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
        if(.not.s%display%geometry)then
            if(visible_mesh_bounds(s,lower,upper))call fit_viewport_bounds(s,lower,upper,.false.)
            return
        end if
        s%lens%distance=0
        target=[s%live_scene%dimension,s%live_scene%variant]
        call frame_studio_scene(s%document%scene,camera_projection(s),include_controls=any(s%layers(3:4)).and.s%selected_multipatch==0, &
                                control_target=target)
    end subroutine frame_workspace_scene

    pure function gizmo_screen_axes(camera,frame,origin) result(axes)
        type(frame_t),intent(in) :: frame
        type(camera_t),intent(in) :: camera
        real(dp),optional,intent(in) :: origin(3)
        real(dp) :: axes(2,3),projected(3)
        integer :: axis

        if(present(origin).and.camera%distance>0)then
            axes=camera%projected_axes(frame%axes,origin)
            return
        end if
        do axis=1,3
            projected=rotate_for_view(camera,frame%axes(:,axis))
            axes(:,axis)=projected(:2)
        end do
    end function gizmo_screen_axes

    logical function screen_drag_offset(camera,frame,displacement,axis,offset,origin) result(visible)
        type(camera_t),intent(in) :: camera
        type(frame_t),intent(in) :: frame
        real(dp),intent(in) :: displacement(2),origin(3)
        integer,intent(in) :: axis
        real(dp),intent(out) :: offset(3)
        call camera%drag_in_frame(frame%axes,origin,displacement,axis,min_axis_projection,offset,visible)
    end function

    pure function rotate_for_view(camera,xyz) result(rotated)
        type(camera_t), intent(in) :: camera
        real(dp), intent(in) :: xyz(3)
        real(dp) :: rotated(3)
        rotated=matmul(camera%basis,xyz)
    end function rotate_for_view

    pure subroutine project_mesh_vertices(camera,points,projected)
        type(camera_t),intent(in) :: camera
        real(rk),intent(in) :: points(:,:)
        real(dp),intent(out) :: projected(3,size(points,1))
        real(dp) :: position(3)
        integer :: i

        do i=1,size(points,1)
            position=real(points(i,1:3),dp)
            projected(:,i)=camera%project(position)
        end do
    end subroutine project_mesh_vertices

    pure function project_viewport_box(camera,lower,upper) result(bounds)
        type(camera_t),intent(in) :: camera
        real(dp),intent(in) :: lower(3),upper(3)
        real(dp) :: bounds(4),half(3),center(3),reach(2),corners(3,8)
        integer :: i

        if(camera%distance>0)then
            do i=0,7
                corners(:,i+1)=camera%project(merge(upper,lower,btest(i,[0,1,2])))
            end do
            bounds=camera%projected_bounds(corners)
            return
        end if
        half=0.5_dp*upper-0.5_dp*lower
        center=camera%project(lower+half)
        reach=camera%scale*matmul(abs(camera%basis(:2,:)),half)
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

    pure logical function viewport_quad_intersects(camera,points,face,clip) result(visible)
        type(camera_t),intent(in) :: camera
        real(dp),intent(in) :: points(:,:),clip(4)
        integer,intent(in) :: face(4)
        real(dp) :: bounds(4)

        if(camera%distance>0)then
            if(.not.camera%is_visible(maxval(points(3,face))))then
                bounds=camera%projected_bounds(points(:,face))
                visible=all(bounds(3:)>=clip(:2)).and.all(bounds(:2)<=clip(3:))
                return
            end if
        end if
        visible=maxval(points(1,face))>=clip(1).and.minval(points(1,face))<=clip(3).and. &
            maxval(points(2,face))>=clip(2).and.minval(points(2,face))<=clip(4)
    end function viewport_quad_intersects

    integer function active_field_mesh(s) result(id)
        type(studio_t), intent(in) :: s

        id = 0
        if (s%document%field_view%mesh == 0 .or. .not. s%display%meshes) return
        if (s%viewport_style == viewport_wireframe .or. .not. s%mesh_shaded) return
        if (.not. s%document%field_visible()) return
        if (mesh_drawable(s,s%document%field_view%mesh)) id = s%document%field_view%mesh
    end function active_field_mesh

    logical function mesh_drawable(s,id) result(visible)
        type(studio_t), intent(in) :: s
        integer, intent(in) :: id

        visible=scene_mesh_drawn(s,id)
    end function mesh_drawable

    subroutine live_viewport_point(s,position,x,y)
        type(studio_t), intent(in) :: s
        real(dp), intent(in) :: position(3)
        real(dp), intent(out) :: x,y
        type(camera_t) :: camera
        real(dp) :: point(3)

        x=-1.0_dp; y=-1.0_dp
        if (.not.prepare_camera(s,camera)) return
        point=camera%project(position)
        x=point(1); y=point(2)
    end subroutine live_viewport_point

    pure logical function in_drawable_view(width,height,x,y) result(inside)
        real(dp), intent(in) :: width,height,x,y

        inside=x>=0.0_dp.and.x<width.and.y>=0.0_dp.and.y<height
    end function in_drawable_view
end module forcad_studio_viewport_camera

! Project the session's native patch samples into one Qt viewport.
module forcad_studio_live_viewport
    use forcad_studio_progressive, only: output_active,save_output
    use forcad_studio_field_controls, only: paint_field_history
    use forcad_studio_view_options,only: view_options_t,opt_top,opt_bottom,opt_grid_count,opt_grid_major,opt_grid_color, &
        opt_grid_width,opt_grid_alpha,opt_axes,opt_axes_x,opt_axes_y,opt_labels,opt_point_size,opt_point_color,opt_shared_color
    use forcad_studio_system_memory, only: operation_memory_budget
    use forcad_studio_viewport_depth, only: viewport_image_t
    use forcad_studio_display_cache,only: viewport_light_cache,viewport_pass
    use forcad_studio_refinement,only: prepare_viewport_capture
    use forcad_studio_viewport_camera, only: viewport_thread_count, live_yaw_offset, live_pitch_offset, &
        workspace_view_bounds, workspace_view_hit, prepare_camera, projected_selection_bounds, rotate_for_view, &
        fit_mesh_selection, fit_around_panels, fit_framed_scene_in_clear_area, zoom_live_viewport, reset_live_viewport_zoom, &
        frame_workspace_scene, live_viewport_point, viewport_sample_count, viewport_navigation_active
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_core, only: cad_grid => grid, frame_t => frame
    use forcad_studio_ruler_extract,only: ruler_current
    use forcad_studio_viewport_joins,only: paint_interfaces,paint_interface_focus
    use forcad_studio_interface_display,only: interface_path,patch_color
    use forcad_studio_scene,only: get_studio_material
    use forcad_studio_canvas_features,only: paint_feature_handles
    use qt, only: QLinearGradient,QPainter_TextAntialiasing,QPainter_SmoothPixmapTransform, &
        QColor, QFont, QImage, QPainter, QPainterPath, QPen, QPainter_Antialiasing, Qt_AlignCenter, Qt_DashLine, Qt_DotLine, &
        Qt_NoPen, Qt_SolidLine
    use forcad_studio_background, only: save_capture_image
    use forcad_studio_state, only: studio_t, dp,mesh_layer,viewport_wireframe,viewport_workload_t,viewport_stages_t,viewport_radiance_t
    use forcad_studio_create_draft, only: draft_outline
    use forcad_studio_edit_history, only: document_undo_stamp
    use forcad_studio_commands, only: parameter_lines_layer, construction_command, grid_snap
    use forcad_studio_selection, only: patch_edge_boundaries,selection_control,pick_control_points
    use forcad_studio_workspace_select, only: control_in_selection,primary_workspace_target
    use forcad_studio_measure_dialog, only: paint_measurement_annotation
    use forcad_studio_physical_knots, only: physical_knot_grid, read_physical_knot_grid
    use forcad_studio_viewport_shapes, only: project_points, preview_transform, draw_dot, paint_tensor_lines,append_tensor_path,volume_face_front, &
        draw_projected_path
    use forcad_studio_viewport_scene, only: projected_patch, project_scene, has_slice, show_volume_slice, active_patch_visible, &
        projected_control_patch,project_selected_controls,project_shared_controls,viewport_control_position,project_control_dependencies, &
        pick_scene_patch, pick_live_viewport,opaque_patch_depth, begin_live_control_drag, update_live_control_drag, viewport_feature_text, &
        pick_automatic, pick_face, pick_edge, pick_vertex, edge_total, projected_edge, projected_face_axes
    use forcad_studio_viewport_mesh, only: projected_mesh_part, project_visible_meshes, paint_mesh_layer_guides, paint_mesh_sizing_handles, &
        paint_mesh_details, paint_field_legend, pick_sample_mesh_cell=>pick_mesh_cell,mesh_covered_patches
    use forcad_studio_viewport_geometry, only: paint_viewport_geometry,paint_highlights
    use forcad_studio_core_create, only: extrude_operation, revolve_operation
    use forcad_studio_units,only: model_length
    use forcad_studio_viewport_transform, only: paint_frame_axes, transform_gizmo_available, transform_gizmo_pivot, transform_gizmo_point, &
        transform_gizmo_hint, begin_transform_drag, update_transform_drag, finish_transform_drag, cancel_transform_drag, &
        transform_dragging, transform_drag_matches, paint_transform_gizmo,paint_working_frame
    use forcad_render, only: camera_t => camera, &
        default_raster
    implicit none(type, external)
    private

    public :: save_viewport_image,backdrop,paint_cached_view
    public :: paint_live_viewport, paint_viewport_hud, pick_live_viewport, live_viewport_point, live_yaw_offset, live_pitch_offset
    public :: begin_live_control_drag, update_live_control_drag
    public :: pick_scene_patch, zoom_live_viewport, reset_live_viewport_zoom, viewport_feature_text, frame_workspace_scene
    public :: workspace_view_bounds, workspace_view_hit, fit_around_panels, fit_framed_scene_in_clear_area
    public :: pick_mesh_cell, fit_mesh_selection
    public :: transform_gizmo_available, transform_gizmo_pivot, transform_gizmo_point, transform_gizmo_hint
    public :: begin_transform_drag, update_transform_drag, finish_transform_drag, cancel_transform_drag, transform_dragging
    public :: pick_automatic, pick_face, pick_edge, pick_vertex

contains

    subroutine pick_mesh_cell(s,x,y,mesh,part,cell,face,value)
        real(dp),optional,intent(out) :: value
        type(studio_t),intent(in) :: s
        real(dp),intent(in) :: x,y
        integer,intent(out) :: mesh,part,cell,face
        real(dp) :: depth

        call pick_sample_mesh_cell(s,x,y,mesh,part,cell,face,view_depth=depth,value=value)
        if(mesh<=0.or..not.s%display%geometry)return
        if(opaque_patch_depth(s,x,y)<=depth)return
        mesh=0; part=0; cell=0; face=0
    end subroutine pick_mesh_cell

    subroutine backdrop(p,w,h,options)
        type(QPainter), intent(inout) :: p
        real(dp), intent(in) :: w,h
        type(view_options_t), intent(in), optional :: options
        type(QLinearGradient) :: g
        integer :: top(3),middle(3),bottom(3)

        g=QLinearGradient(0.0_dp,0.0_dp,0.0_dp,h)
        if(present(options))then
            top=options%rgb(opt_top)
            bottom=options%rgb(opt_bottom)
            ! Preserve the soft upper half of the viewport gradient.
            middle=ceiling((5*top+3*bottom)/8.0_dp)
            call g%setColorAt(0.0_dp,QColor(top(1),top(2),top(3)))
            call g%setColorAt(0.52_dp,QColor(middle(1),middle(2),middle(3)))
            call g%setColorAt(1.0_dp,QColor(bottom(1),bottom(2),bottom(3)))
        else
            call g%setColorAt(0.0_dp,QColor(16,24,31))
            call g%setColorAt(1.0_dp,QColor(21,30,38))
        end if
        call p%fillRect(0.0_dp,0.0_dp,w,h,g)
        call g%delete()
        call p%setRenderHint(QPainter_Antialiasing)
        call p%setRenderHint(QPainter_TextAntialiasing)
        call p%setFont(QFont(family='Noto Sans',pointSize=10.0_dp))
    end subroutine backdrop

    logical function current_viewport_frame(s) result(current)
        type(studio_t),intent(in) :: s

        current=.false.
        if(s%viewport_frame%isNull().or.s%viewport_frame_is_preview.or.viewport_navigation_active(s))return
        if(s%surface%boolProperty('studioSceneNeedsPaint').or.allocated(s%display_cache%pass))return
        if(s%display_cache%dirty.or.s%display_cache%redraw_requested.or.associated(s%display_cache%rays))return
        if(s%viewport_frame_scale/=s%surface%devicePixelRatio())return
        current=all(nint([s%surface%width(),s%surface%height()]*s%viewport_frame_scale)== &
            [s%viewport_frame%width(),s%viewport_frame%height()])
    end function

    logical function save_viewport_image(s,path,max_dimension) result(saved)
        type(studio_t), intent(inout) :: s
        type(viewport_light_cache),allocatable,target :: lights
        character(*), intent(in) :: path
        integer, optional, intent(in) :: max_dimension
        type(QImage) :: image
        type(QPainter) :: painter
        real(dp) :: bounds(4),factor,w,h
        integer :: width,height,bottom(3)

        if(output_active(s))then
            saved=save_output(s,path,max_dimension)
            return
        end if
        saved=.false.
        bounds=workspace_view_bounds(s)
        width=nint(bounds(3)-bounds(1))
        height=nint(bounds(4)-bounds(2))
        if(width<=0.or.height<=0)return
        factor=1.0_dp
        if(present(max_dimension))factor=min(factor,real(max_dimension,dp)/max(width,height))
        image=QImage(max(1,nint(width*factor)),max(1,nint(height*factor)))
        if(image%isNull())return
        ! A capture requested during refinement must use the final index,
        ! never the interim frame or a second copy of the world geometry.
        call prepare_viewport_capture(s)
        w=real(s%surface%width(),dp)
        h=real(s%surface%height(),dp)
        bottom=s%options%rgb(opt_bottom)
        call image%fill(QColor(bottom(1),bottom(2),bottom(3)))
        painter=QPainter(image)
        if(painter%isActive())then
            call painter%scale(factor,factor)
            call painter%translate(-bounds(1),-bounds(2))
            ! The scene image excludes the Assistant, dock widgets and cursor.
            ! Compose the current viewport annotations separately, as on screen.
            if(current_viewport_frame(s))then
                call painter%setRenderHint(QPainter_SmoothPixmapTransform)
                call paint_cached_view(painter,s,w,h)
            else
                call move_alloc(s%display_cache%lights,lights)
                if(allocated(lights))lights%background=.false.
                call backdrop(painter,w,h,s%options)
                call paint_live_viewport(painter,s,w,h,lights=lights)
                call move_alloc(lights,s%display_cache%lights)
            end if
            call painter%setRenderHint(QPainter_Antialiasing)
            call painter%setRenderHint(QPainter_TextAntialiasing)
            call paint_viewport_hud(painter,s)
            call painter%end()
            saved=save_capture_image(s,path,image)
        end if
        call image%delete()
    end function save_viewport_image

    subroutine paint_live_viewport(painter,s,width,height,frame_camera,paths,workload,stages,radiance,lights,pass,indexed)
        logical,optional,intent(in) :: indexed
        type(viewport_pass),optional,intent(inout) :: pass
        type(viewport_light_cache),optional,target,intent(inout) :: lights
        type(viewport_light_cache),target :: local_lights
        type(viewport_light_cache),pointer :: cache
        type(viewport_radiance_t),optional,intent(inout) :: radiance
        type(viewport_stages_t),optional,intent(out) :: stages
        type(viewport_workload_t),optional,intent(out) :: workload
        type(interface_path),allocatable,optional,intent(out) :: paths(:)
        type(QPainter), intent(inout) :: painter
        type(studio_t), intent(in) :: s
        real(dp), intent(in) :: width,height
        real(dp),optional,intent(out) :: frame_camera(3)
        type(camera_t) :: camera
        type(projected_patch), allocatable :: objects(:)
        type(projected_mesh_part), allocatable :: mesh_parts(:)
        integer(int64) :: patch_points,display_quads,start,split,finish
        integer :: object, side,opacity
        logical,allocatable :: mesh_coverage(:,:)
        logical :: separate,preview,empty,resume,transparent

        separate=.false.
        transparent=.false.
        if(present(pass))then
            separate=pass%separate
            transparent=pass%transparent_base
        end if
        if(present(frame_camera))frame_camera=0.0_dp
        if(.not.prepare_camera(s,camera,empty))then
            if(present(pass))then
                if(allocated(pass%done))deallocate(pass%done)
            end if
            return
        end if
        if(present(frame_camera))frame_camera=[camera%screen,camera%scale]
        cache=>local_lights
        if(present(lights))cache=>lights
        if(s%display%render.and.s%document%scene%lights%environment%value%enabled)then
            call paint_environment(painter,s,camera,nint([width,height]),cache,pass)
        else
            if(allocated(cache%illumination%sky))deallocate(cache%illumination%sky)
            cache%sky_failed=.false.
        end if
        if(empty.and..not.(s%display%geometry.and.allocated(s%tool%grid%points)))then
            if(present(pass))then
                if(allocated(pass%done))deallocate(pass%done)
            end if
            if(s%world_grid.and..not.transparent)then
                call painter%save()
                call paint_ground_grid(painter,s,camera,width)
                call painter%restore()
            end if
            return
        end if
        ! A direct still needs the camera, environment, lights and materials.
        ! No projected or sampled display grids are inputs to its primary rays.
        if(s%options%nurbs().and.allocated(cache%output))then
            allocate(objects(0),mesh_parts(0))
            call paint_viewport_geometry(painter,s,camera,objects,mesh_parts,nint(width),nint(height), &
                display_quads=display_quads,lights=cache)
            return
        end if
        preview=transform_drag_matches(s)
        if(present(stages))call system_clock(start)
        ! A yielded frame still owns its immutable projection. An edit, resize,
        ! camera change or new sample grid discards the entire pass in forcad_studio_render.
        resume=.false.
        if(present(pass))resume=allocated(pass%objects)
        if(resume)then
            call move_alloc(pass%objects,objects)
            call move_alloc(pass%meshes,mesh_parts)
            call move_alloc(pass%coverage,mesh_coverage)
            patch_points=pass%patch_points
            if(present(stages))split=start
        else
            call project_visible_meshes(s,camera,preview,mesh_parts,clip=[0.0_dp,0.0_dp,width,height],display=indexed)
            if(s%mesh_shaded.and.s%display%geometry)then
                do object=1,size(mesh_parts)
                    associate(part=>mesh_parts(object),mesh=>s%document%meshes(mesh_parts(object)%mesh))
                        if(.not.part%overlay)cycle
                        call get_studio_material(s%document%scene,mesh%kind,mesh%parts(part%part)%variant,part%source_rgb,opacity)
                    end associate
                end do
            end if
            call mesh_covered_patches(s,mesh_coverage)
            if(present(stages))call system_clock(split)
            if(s%viewport_style/=viewport_wireframe.and.s%selected_multipatch==0.and. &
                .not.(s%physical_knots.or.s%layers(2)).and.any(mesh_coverage))then
                call project_scene(s,camera,objects,preview,clip=[0.0_dp,0.0_dp,width,height],display=.true., &
                    covered=mesh_coverage,projected_points=patch_points,indexed=indexed)
            else
                call project_scene(s,camera,objects,preview,clip=[0.0_dp,0.0_dp,width,height],display=.true.,projected_points=patch_points,indexed=indexed)
            end if
        end if
        if(present(stages))then
            call system_clock(finish)
            stages%mesh=split-start
            stages%patches=finish-split
        end if
        if(.not.resume.and.s%join_view%colors.and.s%join_view%group>0.and.s%join_view%group==s%selected_multipatch)then
            do object=1,size(objects)
                associate(patch=>objects(object))
                    if(patch%group_member)then
                        patch%diagnostic=.true.
                        patch%material%rgb=patch_color(s%join_view,patch%variant,patch%material%rgb)
                        patch%material%metallic=-1
                        patch%material%roughness=-1
                        if(allocated(patch%faces))then
                            do side=1,6
                                patch%faces(side)%rgb=patch%material%rgb
                            end do
                            patch%faces%metallic=-1
                            patch%faces%roughness=-1
                        end if
                    end if
                end associate
            end do
            do object=1,size(mesh_parts)
                associate(part=>mesh_parts(object),mesh=>s%document%meshes(mesh_parts(object)%mesh))
                    if(mesh%kind/=s%document%multipatches%groups(s%selected_multipatch)%definition%kind)cycle
                    part%source_rgb=patch_color(s%join_view,mesh%parts(part%part)%variant,[-1,-1,-1])
                end associate
            end do
        end if

        call painter%save()
        call painter%setClipRect(0.0_dp,0.0_dp,width,height)
        if(s%world_grid.and..not.transparent)call paint_ground_grid(painter,s,camera,width)
        call painter%save()
        if(s%viewport_style==viewport_wireframe.or.viewport_sample_count(s)==1)then
            call painter%setRenderHint(QPainter_Antialiasing,.false.)
        end if
        if(s%mesh_view==mesh_layer)call paint_mesh_layer_guides(camera,painter,s,mesh_parts)
        if(present(stages))call system_clock(start)
        call paint_viewport_geometry(painter,s,camera,objects,mesh_parts,nint(width),nint(height),mesh_coverage, &
            display_quads,stages,radiance,cache,pass)
        if(present(pass))then
            if(allocated(pass%done))then
                call move_alloc(objects,pass%objects)
                call move_alloc(mesh_parts,pass%meshes)
                call move_alloc(mesh_coverage,pass%coverage)
                pass%patch_points=patch_points
                if(present(stages))then
                    call system_clock(split)
                    stages%geometry=split-start-stages%raster
                end if
                call painter%restore()
                call painter%restore()
                return
            end if
        end if
        if(present(stages))call system_clock(split)
        if(present(workload))then
            workload%projected_points=patch_points
            do object=1,size(mesh_parts)
                workload%projected_points=workload%projected_points+size(mesh_parts(object)%points,2,kind=int64)
            end do
            workload%display_quads=display_quads
        end if
        call painter%restore()
        if(.not.separate)call paint_guides(painter,s,camera,objects,mesh_parts,mesh_coverage,preview,paths)
        call painter%restore()
        if(present(stages))then
            call system_clock(finish)
            stages%geometry=split-start-stages%raster
            stages%overlay=finish-split
        end if
    end subroutine paint_live_viewport

    subroutine paint_guides(painter,s,camera,objects,mesh_parts,mesh_coverage,preview,paths)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        type(projected_patch),intent(in) :: objects(:)
        type(projected_mesh_part),intent(in) :: mesh_parts(:)
        logical,intent(in) :: mesh_coverage(:,:),preview
        type(interface_path),allocatable,optional,intent(out) :: paths(:)
        real(dp),allocatable :: slice(:,:)
        integer :: counts(3),dimension,object
        logical :: active_visible,show_guides(size(objects))

        dimension=s%live_scene%dimension
        counts=s%live_scene%sample_counts
        show_guides=.true.
        if(s%section%mode>0)then
            do object=1,size(objects)
                if(objects(object)%kind/=3.or.objects(object)%variant==0)cycle
                show_guides(object)=.not.mesh_coverage(objects(object)%variant,3)
            end do
        end if
        active_visible=any(objects%selected.and.objects%selection_marked.and.show_guides)
        call painter%save()
        if(s%viewport_style==viewport_wireframe.or.viewport_sample_count(s)==1)call painter%setRenderHint(QPainter_Antialiasing,.false.)
        do object=1,size(objects)
            if(show_guides(object))call paint_scene_lines(camera,painter,s,objects(object))
        end do
        if(s%physical_knots.and.s%display%geometry)call paint_physical_knot_grid(painter,s,camera,objects,preview,show_guides)
        call paint_mesh_details(camera,painter,s,mesh_parts)
        if(s%display%geometry.and.s%selected_multipatch>0)call paint_interfaces(camera,painter,s,objects,show_guides,paths)
        if(allocated(s%refinement_preview_patches))call paint_refinement_preview(camera,painter,s,objects,show_guides)
        call painter%restore()

        if (active_visible.and.dimension==3.and.has_slice(s,counts).and.show_volume_slice(s)) then
            call project_points(s,camera,slice,s%live_slice,preview)
            call paint_slice(camera,painter,s,slice,[counts(s%slice_axes()),1])
        end if
    end subroutine

    subroutine paint_cached_view(painter,s,w,h)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: w,h
        type(camera_t) :: camera
        type(viewport_image_t) :: sky
        type(projected_patch),allocatable :: objects(:)
        type(projected_mesh_part),allocatable :: parts(:)
        type(interface_path),allocatable :: paths(:)
        logical,allocatable :: coverage(:,:)
        integer(int64) :: started,finished
        logical :: ready,moving,all_meshes,marked
        real(dp) :: clip(4)

        ready=.false.
        if(s%display_cache%separate)ready=prepare_camera(s,camera)
        if(s%display_cache%transparent_base)then
            call backdrop(painter,w,h,s%options)
            if(allocated(s%display_cache%sky_pixels))then
                call sky%create(shape(s%display_cache%sky_pixels))
                if(associated(sky%pixels))then
                    associate(image=>s%display_cache%sky_pixels)
                        sky%pixels(:size(image,1),:size(image,2))=image
                        call sky%draw(painter,[0,0],shape(image),1)
                    end associate
                end if
                call sky%release()
            end if
            if(ready.and.s%world_grid)then
                call painter%save()
                call paint_ground_grid(painter,s,camera,w)
                call painter%restore()
            end if
        end if
        call painter%drawImage(0.0_dp,0.0_dp,w,h,s%viewport_frame)
        if(.not.ready.or.allocated(s%display_cache%pass))return
        if(allocated(s%interface_paths))deallocate(s%interface_paths)
        marked=s%selection%count()>0.or.s%selected_multipatch>0.or.s%selected_mesh>0.or. &
            any(s%canvas_gesture%viewport_hover/=0).or.any(s%canvas_gesture%viewport_mesh_hover/=0)
        if(.not.s%selection%is_set())marked=marked.or.s%live_scene%valid
        all_meshes=s%display%meshes.and.s%document%mesh_count()>0
        if(all_meshes.and.s%mesh_shaded)all_meshes=any(s%document%meshes%kind==1)
        if(.not.(marked.or.s%layers(2).or.all_meshes.or.allocated(s%refinement_preview_patches)))return

        if(allocated(s%display_cache%events))then
            call system_clock(started)
            associate(e=>s%display_cache%events)
                e%overlays=e%overlays+1
                if(marked.and..not.allocated(s%display_cache%visible%depth))e%fallback=e%fallback+1
            end associate
        end if
        moving=transform_drag_matches(s)
        clip=[0.0_dp,0.0_dp,w,h]
        call project_scene(s,camera,objects,moving,clip=clip,display=.true.,indexed=.true., &
            marked_only=.not.(s%layers(2).or.allocated(s%refinement_preview_patches)))
        call project_visible_meshes(s,camera,moving,parts,clip=clip,display=.true.,marked_only=.not.all_meshes)
        call mesh_covered_patches(s,coverage)
        call painter%save()
        call painter%setClipRect(0.0_dp,0.0_dp,w,h)
        if(marked)call paint_highlights(painter,s,camera,objects,parts,coverage,nint([w,h]))
        call paint_guides(painter,s,camera,objects,parts,coverage,moving,paths)
        call painter%restore()
        call move_alloc(paths,s%interface_paths)
        if(allocated(s%display_cache%events))then
            call system_clock(finished)
            s%display_cache%events%guide_ticks=s%display_cache%events%guide_ticks+(finished-started)
        end if
    end subroutine

    subroutine paint_control_overlay(painter,s,camera)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        logical,allocatable :: mesh_coverage(:,:)
        real(dp),allocatable :: controls(:,:)
        real(dp) :: marker(3),clip(4),radius
        integer :: point

        if(.not.s%display%geometry.or..not.any(s%layers(3:4)))return
        if(.not.s%live_scene%valid.and.s%selected_multipatch==0)return
        call mesh_covered_patches(s,mesh_coverage)
        clip=[0.0_dp,0.0_dp,real(s%surface%width(),dp),real(s%surface%height(),dp)]
        call painter%save()
        call painter%setClipRect(0.0_dp,0.0_dp,clip(3),clip(4))
        call paint_control_guides(painter,s,camera,clip,transform_drag_matches(s),mesh_coverage,controls)
        if (allocated(controls).and.s%layers(4).and.s%surface_tool==1) then
            call painter%setPen(QPen(QColor('#b9fbf3'),1.6_dp))
            call painter%setBrush(QColor('#264d53'))
            if(s%selected_multipatch==0)then
                do point=1,size(controls,2)
                    if(point==s%selected_control)cycle
                    if(.not.camera%is_visible(controls(3,point)))cycle
                    if(control_in_selection(s,point))call draw_dot(painter,controls(:2,point),s%options%value(opt_point_size)+2.0_dp)
                end do
            end if
            point=s%selected_control
            if(point>=1.and.point<=size(controls,2))then
                if(s%control_dragging)then
                    if(viewport_control_position(s,point,marker))then
                        marker=camera%project(marker)
                        call painter%setPen(QPen(QColor(119,218,211,160),1.3_dp,Qt_DotLine))
                        call draw_projected_path(painter,camera,reshape([marker,controls(:,point)],[3,2]))
                    end if
                end if
                if(camera%is_visible(controls(3,point)))call paint_selected_control()
            end if
        end if
        call painter%restore()
    contains
        subroutine paint_selected_control()
            if(s%control_dragging.and.s%control_snapped)then
                marker(1:2)=controls(:2,point)
                call painter%setPen(QPen(QColor('#b7f7d1'),1.9_dp))
                call painter%setBrush(QColor('#2ba980'))
                radius=s%options%value(opt_point_size)+4.6_dp
                call painter%drawPolygon(marker(1)+[0.0_dp,radius,0.0_dp,-radius], &
                    marker(2)+[-radius,0.0_dp,radius,0.0_dp])
            else
                call painter%setPen(QPen(QColor(185,251,243),1.6_dp))
                call painter%setBrush(QColor(39,163,160))
                call draw_dot(painter,controls(:2,point),s%options%value(opt_point_size)+2.6_dp)
            end if
        end subroutine
    end subroutine paint_control_overlay

    subroutine paint_environment(painter,s,camera,extent,cache,pass)
        type(viewport_pass),optional,intent(inout) :: pass
        integer :: status
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        integer,intent(in) :: extent(2)
        type(viewport_light_cache),intent(inout) :: cache
        type(viewport_image_t) :: frame
        integer(int64) :: budget
        integer :: row
        logical :: ok

        cache%sky_failed=.true.
        if(.not.allocated(cache%illumination%sky))allocate(cache%illumination%sky)
        associate(sky=>s%document%scene%lights%environment,image=>s%document%scene%radiance)
            if(sky%image==0)then
                call cache%illumination%sky%prepare(sky%value,ok)
            else
                if(image%id/=sky%image.or..not.allocated(image%pixels))return
                budget=0
                if(.not.cache%illumination%sky%is_current(image%pixels,image%revision))budget=operation_memory_budget()
                call cache%illumination%sky%prepare(sky%value,ok,image%pixels,image%revision,budget)
            end if
            if(.not.ok)return
            cache%sky_failed=.false.
            if(.not.sky%value%background.or.any(extent<1))return
        end associate
        if(present(pass))then
            if(allocated(pass%sky_pixels))return
        end if
        call frame%create(extent)
        if(associated(frame%pixels))then
            if(camera%distance<=0)then
                ! Parallel camera rays have a common world direction. The sky
                ! depends only on that direction, including for a panorama.
                call default_raster%environment_row(cache%illumination%sky,camera,s%document%scene%light,1,frame%pixels(:1,1))
                frame%pixels(:extent(1),:extent(2))=frame%pixels(1,1)
            else
                !$omp parallel do default(none) schedule(static) shared(cache,camera,s,frame,extent) &
                !$omp if(product(extent)>65536) num_threads(viewport_thread_count(extent(2),64))
                do row=1,extent(2)
                    call default_raster%environment_row(cache%illumination%sky,camera,s%document%scene%light,row,frame%pixels(:extent(1),row))
                end do
                !$omp end parallel do
            end if
            if(present(pass))then
                if(pass%transparent_base)then
                    allocate(pass%sky_pixels(extent(1),extent(2)),stat=status)
                    if(status==0)then
                        pass%sky_pixels=frame%pixels(:extent(1),:extent(2))
                        call frame%release()
                        return
                    end if
                    pass%transparent_base=.false.
                end if
            end if
            call frame%draw(painter,[0,0],extent,1)
        else
            cache%sky_failed=.true.
        end if
        call frame%release()
    end subroutine

    subroutine paint_probe_marker(painter,s,camera)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        real(dp) :: marker(3)
        logical :: analyzing

        if(.not.s%live_probe%valid.or.s%selected_multipatch>0.or.s%selected_mesh>0)return
        if(s%mesh_tool%active.or.s%section%mode/=0.or.s%control_dragging.or.s%selected_control>0)return
        if(.not.active_patch_visible(s))return
        analyzing=any(s%layers(3:))
        if(.not.s%domain%isNull())analyzing=analyzing.or.s%domain%isVisible()
        if(.not.s%basis%isNull())analyzing=analyzing.or.s%basis%isVisible()
        if(.not.analyzing)return
        marker=s%live_probe%point
        if(transform_drag_matches(s))marker=preview_transform(s%transform_drag,marker)
        marker=camera%project(marker)
        if(.not.camera%is_visible(marker(3)))return
        call painter%save()
        call painter%setPen(QPen(QColor(13,43,53),1.8_dp))
        call painter%setBrush(QColor(247,252,255))
        call draw_dot(painter,marker(:2),6.0_dp)
        call painter%restore()
    end subroutine paint_probe_marker

    logical function annotation_visible(s) result(visible)
        use forcad_studio_state, only: scene_patch_drawn
        type(studio_t),intent(in) :: s
        integer :: i

        visible=.false.
        if(.not.allocated(s%annotation%text))return
        if(s%mesh_tool%active.or.s%transform_mode/=0.or.s%tool%command/=0.or.s%control_dragging)return
        if(allocated(s%deformation%draft).or.allocated(s%construction).or.ruler_current(s))return
        if(s%selection%is_set())then
            if(.not.s%annotation%matches(s%document,s%selection%items()))return
        else
            if(.not.s%annotation%matches(s%document,[primary_workspace_target(s)]))return
        end if
        do i=1,size(s%annotation%targets)
            associate(target=>s%annotation%targets(i))
                if(.not.scene_patch_drawn(s,target%rank,target%id))return
            end associate
        end do
        visible=.true.
    end function annotation_visible

    subroutine paint_assistant_focus(painter,s,camera)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        real(dp) :: lower(2),upper(2),corner(2),step(2)
        integer :: i,j

        if(s%assistant_focus%count()==0)return
        if(.not.projected_selection_bounds(s,camera,s%assistant_focus%items(),lower,upper))return
        lower=camera%screen+camera%scale*lower-7.0_dp
        upper=camera%screen+camera%scale*upper+7.0_dp
        call painter%save()
        call painter%setPen(QPen(QColor(102,234,217),2.0_dp))
        do i=-1,1,2
            do j=-1,1,2
                corner=merge(lower,upper,[i,j]>0)
                step=[i,j]*min(15.0_dp,0.35_dp*(upper-lower))
                call painter%drawLine(corner(1),corner(2),corner(1)+step(1),corner(2))
                call painter%drawLine(corner(1),corner(2),corner(1),corner(2)+step(2))
            end do
        end do
        call painter%restore()
    end subroutine paint_assistant_focus

    subroutine paint_viewport_hud(painter,s)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(camera_t) :: camera
        real(dp) :: bounds(4)
        character(:),allocatable :: empty_title
        integer :: axis,id
        real(dp) :: position(3)
        type(frame_t) :: frame

        bounds=workspace_view_bounds(s)
        call painter%save()
        if(prepare_camera(s,camera))then
            call paint_control_overlay(painter,s,camera)
            call paint_field_legend(painter,s)
            call paint_field_history(painter,s,bounds)
            if(s%display%geometry.and.allocated(s%construction).and.s%tool%command==0)then
                if(s%construction%stamp==document_undo_stamp(s%document))call paint_construction(painter,s,camera,s%construction)
            end if
            if(s%display%geometry.and.s%tool%stamp==document_undo_stamp(s%document).and.s%tool%document==s%document%document_revision)then
                if(allocated(s%tool%feature_draft))call paint_construction(painter,s,camera,s%tool%feature_draft)
                call paint_feature_handles(painter,s,camera)
            end if
            call paint_triad(painter,camera,bounds,s%document%frames%active/=0,s%options)
            call paint_working_frame(painter,s,camera)
            if(s%display%geometry)call paint_probe_marker(painter,s,camera)
            call paint_assistant_focus(painter,s,camera)
            if(s%display%geometry.and.annotation_visible(s))call paint_measurement_annotation(painter,s,camera,s%annotation)
            if(s%display%meshes.and.s%mesh_tool%active)call paint_mesh_sizing_handles(painter,s,camera)
            if(s%display%geometry.and.ruler_current(s))call paint_extraction(painter,s,camera)
            if(s%display%geometry)call paint_profile_handle(painter,s,camera)
            axis=s%control_constraint
            if(s%control_dragging)axis=s%control_drag%constraint
            if(s%display%geometry.and.axis>0.and.s%layers(4).and..not.allocated(s%deformation%draft))then
                if(viewport_control_position(s,s%selected_control,position))then
                    frame=s%document%frames%current()
                    if(s%control_dragging)then
                        frame=s%control_drag%frame
                        position=s%control_drag%origin
                    end if
                    if(axis==4)then
                        call paint_frame_axes(painter,camera,frame,position,1)
                        call paint_frame_axes(painter,camera,frame,position,2)
                    else
                        call paint_frame_axes(painter,camera,frame,position,axis)
                    end if
                end if
            end if
            if(s%transform_mode>0)call paint_transform_gizmo(painter,s,camera,transform_drag_matches(s))
        else if(s%tool%command==0)then
            empty_title='Choose a tool in Create'
            ranks: do axis=1,3
                do id=1,s%document%patches%patch_count(axis)
                    if(.not.s%document%has_patch(axis,id))cycle
                    empty_title='No visible geometry'
                    exit ranks
                end do
            end do ranks
            if(.not.s%display%geometry)empty_title='No visible meshes'
            if(.not.(s%display%geometry.or.s%display%meshes))empty_title='Geometry and meshes are hidden'
            call painter%setPen(QPen(QColor('#c3d6e1')))
            call painter%setFont(QFont(family='Noto Sans',pointSize=13.0_dp,bold=.true.))
            call painter%drawText(bounds(1),0.5_dp*(bounds(2)+bounds(4))-15.0_dp,bounds(3)-bounds(1),30.0_dp, &
                Qt_AlignCenter,empty_title)
        end if
        call painter%restore()
        if(s%display%geometry)call paint_interface_focus(painter,s)
    end subroutine paint_viewport_hud

    subroutine paint_profile_handle(painter,s,camera)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        real(dp) :: center(3),tip(3),screen(2),direction(2),distance
        integer :: op

        associate(t=>s%tool)
            op=t%command-construction_command+1
            if(.not.any(op==[extrude_operation,revolve_operation]))return
            if(.not.allocated(t%sources))return
            if(size(t%sources)==0)return
            call painter%save()
            call painter%setPen(QPen(QColor('#69e2dd'),2.0_dp))
            call painter%setBrush(QColor(0,0,0,0))
            if(op==revolve_operation)then
                center=camera%project(t%frame%origin)
                if(.not.camera%is_visible(center(3)))return
                call draw_dot(painter,center(:2),38.0_dp)
                screen=center(:2)+38.0_dp*[cosd(t%amount),-sind(t%amount)]
            else
                center=camera%project(t%anchor)
                if(.not.camera%is_visible(center(3)))return
                distance=model_length(t%amount,s%document%model_unit,t%unit)
                tip=camera%project(t%anchor+t%direction*distance)
                if(.not.camera%is_visible(tip(3)))return
                direction=matmul(camera%basis(:2,:),t%direction)
                if(camera%distance>0)direction=direction+(center(:2)-camera%screen)* &
                    (dot_product(camera%basis(3,:),t%direction)/(camera%scale*camera%distance))
                if(norm2(direction)<0.18_dp)direction=[0.0_dp,-1.0_dp]
                screen=tip(:2)+sign(13.0_dp,t%amount)*direction/norm2(direction)
            end if
            call painter%drawLine(center(1),center(2),screen(1),screen(2))
            call painter%setBrush(QColor('#69e2dd'))
            call draw_dot(painter,screen,5.0_dp)
            call painter%restore()
        end associate
    end subroutine

    subroutine paint_extraction(painter,s,camera)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        real(dp),allocatable :: p(:,:)
        integer :: i
        call painter%save()
        call painter%setPen(QPen(QColor('#ffbf68'),2.0_dp))
        do i=1,s%extraction%handles
            associate(g=>s%extraction%guides(i))
                if(.not.allocated(g%points))cycle
                call project_points(s,camera,p,g%points)
                if(size(p,2)==1)then
                    if(camera%is_visible(p(3,1)))call draw_dot(painter,p(:2,1),6.0_dp)
                else
                    call paint_tensor_lines(painter,p,g%counts,g%counts>1,3,.false.,camera=camera)
                end if
            end associate
        end do
        call painter%restore()
    end subroutine

    subroutine paint_construction(painter,s,camera,draft)
        use forcad_studio_create_draft,only: construction_draft
        use forcad_studio_interface_preview, only: ambiguous,missing,wrong_orientation,continuity_mismatch,unconstrained,interface_status
        use forcad_studio_core_assembly, only: multipatch_side_label
        use forcad_studio_labels, only: integer_text
        type(construction_draft),intent(in) :: draft
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        real(dp),allocatable :: p(:,:),markers(:,:)
        integer :: i,side,axis,stride(3),pos(3),j,k,n,d,tag,rank,mid
        character(:),allocatable :: label
        do i=1,size(draft%outlines)
            associate(o=>draft%outlines(i))
                call project_points(s,camera,p,o%points)
                rank=count(o%counts>1)
                stride=[1,o%counts(1),product(o%counts(:2))]
                call painter%setPen(QPen(QColor('#60d4e5'),1.2_dp))
                call paint_tensor_lines(painter,p,o%counts,o%counts>1,3,.true.,camera=camera)
                if(allocated(o%sections))call paint_section_guides(painter,s,camera,o,rank)
                if(allocated(o%trim_points))then
                    call painter%setPen(QPen(QColor('#ffcc77'),1.8_dp))
                    do j=1,size(o%trim_points,3)
                        call project_points(s,camera,markers,o%trim_points(:,:,j))
                        if(camera%is_visible(markers(3,1)))call draw_dot(painter,markers(:2,1),3.0_dp)
                        if(camera%is_visible(markers(3,2)))call draw_dot(painter,markers(:2,2),3.0_dp)
                    end do
                    call painter%setPen(QPen(QColor('#60d4e5'),1.2_dp))
                end if
                if(s%tool%command==0)then
                    mid=1+sum((o%counts/2)*stride)
                    if(camera%is_visible(p(3,mid)))call painter%drawText(p(1,mid),p(2,mid)-5,trim(draft%names(i)))
                end if
                do side=1,2*rank
                    tag=o%status(side)
                    if(tag==0.and.o%side_sources(side)==0)cycle
                    axis=(side+1)/2
                    n=merge(1,o%counts(axis),mod(side,2)==1)
                    select case(tag)
                    case(unconstrained)
                        call painter%setPen(QPen(QColor('#9fb5c7'),2.0_dp,Qt_DashLine))
                    case(ambiguous)
                        call painter%setPen(QPen(QColor('#ffbf60'),2.3_dp,Qt_DashLine))
                    case(missing,wrong_orientation,continuity_mismatch)
                        call painter%setPen(QPen(QColor('#ff8282'),2.3_dp,Qt_DashLine))
                    case default
                        call painter%setPen(QPen(QColor('#89e4a5'),2.0_dp))
                    end select
                    do j=1,size(p,2)
                        pos=mod((j-1)/stride,o%counts)+1
                        if(pos(axis)/=n)cycle
                        do d=1,rank
                            if(d==axis.or.pos(d)>=o%counts(d))cycle
                            if(rank==3)then
                                k=6-axis-d
                                if(pos(k)/=1.and.pos(k)/=o%counts(k))cycle
                            end if
                            call draw_projected_path(painter,camera,p(:,[j,j+stride(d)]))
                        end do
                    end do
                    pos=1+o%counts/2
                    pos(axis)=n
                    j=1+sum((pos-1)*stride)
                    if(.not.camera%is_visible(p(3,j)))cycle
                    call draw_dot(painter,p(:2,j),3.0_dp)
                    label=trim(draft%names(i))//' '//multipatch_side_label(rank,side)
                    if(o%side_sources(side)>0)then
                        label=multipatch_side_label(rank,side)//' · input '//integer_text(o%side_sources(side))
                        do d=1,rank-1
                            k=o%side_axes(d,side)
                            label=label//' '//merge('+','-',k>0)//merge('u','v',abs(k)==1)
                        end do
                    end if
                    if(tag>=ambiguous)label=label//' · '//trim(interface_status(tag))
                    call painter%drawText(p(1,j)+4,p(2,j)+merge(13,-6,mod(side,2)==0),label)
                end do
            end associate
        end do
    end subroutine

    subroutine paint_section_guides(painter,s,camera,outline,rank)
        use forcad_studio_labels, only: integer_text
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        type(draft_outline),intent(in) :: outline
        integer,intent(in) :: rank
        character(5),parameter :: sweep_labels(3)=['Start','Mid  ','End  ']
        real(dp),allocatable :: points(:,:)
        integer :: i,j,counts(3)
        character(:),allocatable :: label
        counts=outline%counts
        counts(rank)=1
        call painter%setPen(QPen(QColor('#ffcc77'),1.8_dp))
        do i=1,size(outline%sections,3)
            call project_points(s,camera,points,outline%sections(:,:,i))
            call paint_tensor_lines(painter,points,counts,counts>1,1,.true.,camera=camera)
            if(outline%sweep)then
                label=trim(sweep_labels(i))
            else
                label=integer_text(i)
            end if
            if(camera%is_visible(points(3,1)))then
                call draw_dot(painter,points(:2,1),2.5_dp)
                call painter%drawText(points(1,1)+4,points(2,1)-5,label)
            end if
            if(outline%sweep)cycle
            j=1+counts(1)/2
            call mark_direction(j,1,'+U')
            if(rank==3)then
                j=1+counts(1)*(counts(2)/2)
                call mark_direction(j,counts(1),'+V')
            end if
        end do
        call painter%setPen(QPen(QColor('#60d4e5'),1.2_dp))
    contains
        subroutine mark_direction(tip,stride,label)
            integer,intent(in) :: tip,stride
            character(*),intent(in) :: label
            real(dp) :: edge(2),side(2),base(2),length
            if(.not.camera%is_visible(maxval(points(3,[tip,tip-stride]))))return
            edge=points(:2,tip)-points(:2,tip-stride)
            length=norm2(edge)
            if(length<1.0_dp)return
            edge=edge/length
            side=[-edge(2),edge(1)]*min(3.0_dp,length/3)
            base=points(:2,tip)-edge*min(6.0_dp,length)
            call painter%drawLine(base(1)+side(1),base(2)+side(2),points(1,tip),points(2,tip))
            call painter%drawLine(base(1)-side(1),base(2)-side(2),points(1,tip),points(2,tip))
            call painter%drawText(points(1,tip)+3,points(2,tip)-3,label)
        end subroutine
    end subroutine

    subroutine paint_control_guides(painter,s,camera,clip,preview,mesh_coverage,focused)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        real(dp),intent(in) :: clip(4)
        logical,intent(in) :: preview,mesh_coverage(:,:)
        real(dp),allocatable,intent(out) :: focused(:,:)
        type(projected_control_patch),allocatable :: patches(:)
        real(dp),allocatable :: shared(:,:)
        logical,allocatable :: shared_visible(:)
        integer,allocatable :: patch_index(:,:)
        integer :: i,active,index,point
        real(dp) :: device_scale
        logical :: motion,subdued

        call project_selected_controls(s,camera,clip,patches,preview,mesh_coverage)
        if(size(patches)==0)return
        motion=viewport_navigation_active(s)
        device_scale=s%surface%devicePixelRatio()
        subdued=s%mesh_tool%active.and.s%feature_pick_mode/=pick_control_points.and..not.s%control_dragging
        if(s%layers(3))call paint_control_nets(camera,painter,patches,motion,device_scale==1.0_dp,subdued)
        if(.not.s%layers(4))return
        call project_shared_controls(s,camera,patches,shared,shared_visible,preview)
        if(camera%distance>0)then
            where(shared(3,:)>camera%distance-camera%near)shared_visible=.false.
        end if
        call paint_control_points(camera,painter,patches,clip,motion,device_scale,shared,shared_visible,subdued,s%options,s%shared_controls%copies)
        if(s%control_dragging)call paint_control_dependencies(painter,s,camera,clip,shared_visible,mesh_coverage)
        if(size(shared_visible)>0)then
            if(s%surface_tool==1.and.allocated(s%selected_shared_controls))then
                call painter%setPen(QPen(QColor('#b9fbf3'),1.6_dp))
                call painter%setBrush(QColor('#264d53'))
                do i=1,size(s%selected_shared_controls)
                    point=s%selected_shared_controls(i)
                    if(point<1.or.point>size(shared_visible).or.point==s%selected_control)cycle
                    if(shared_visible(point))call draw_dot(painter,shared(:2,point),s%options%value(opt_point_size)+2.0_dp)
                end do
            end if
            point=s%canvas_gesture%viewport_shared_hover
            if(point>=1.and.point<=size(shared_visible).and..not.s%control_dragging.and..not.motion)then
                if(shared_visible(point))then
                    call painter%setPen(QPen(QColor('#ffcf87'),1.7_dp))
                    call painter%setBrush(QColor(0,0,0,0))
                    call draw_dot(painter,shared(:2,point),s%options%value(opt_point_size)+4.6_dp)
                end if
            end if
            i=s%selected_control
            if(i>=1.and.i<=size(shared_visible))then
                if(shared_visible(i))call move_alloc(shared,focused)
            end if
            return
        end if
        active=0
        do i=1,size(patches)
            if(.not.patches(i)%focused)cycle
            active=i
            exit
        end do
        if(s%surface_tool==1.and.s%selection%is_set())then
            if(s%selection%count(selection_control)>0)then
                allocate(patch_index(maxval(patches%id),3),source=0)
                do i=1,size(patches)
                    patch_index(patches(i)%id,patches(i)%kind)=i
                end do
                call painter%setPen(QPen(QColor('#b9fbf3'),1.6_dp))
                call painter%setBrush(QColor('#264d53'))
                do i=1,s%selection%count()
                    associate(target=>s%selection%at(i))
                        if(target%category/=selection_control)cycle
                        if(target%rank<1.or.target%rank>3.or.target%id<1.or.target%id>size(patch_index,1))cycle
                        index=patch_index(target%id,target%rank)
                        if(index==0.or.index==active)cycle
                        if(target%item<1.or.target%item>size(patches(index)%points,2))cycle
                        if(.not.camera%is_visible(patches(index)%points(3,target%item)))cycle
                        call draw_dot(painter,patches(index)%points(:2,target%item),s%options%value(opt_point_size)+2.0_dp)
                    end associate
                end do
            end if
        end if
        if(active>0)call move_alloc(patches(active)%points,focused)
    end subroutine paint_control_guides

    subroutine paint_control_dependencies(painter,s,camera,clip,shared_visible,mesh_coverage)
        type(QPainter), intent(inout) :: painter
        type(studio_t), intent(in) :: s
        type(camera_t), intent(in) :: camera
        real(dp), intent(in) :: clip(4)
        logical, intent(in) :: shared_visible(:),mesh_coverage(:,:)
        real(dp), allocatable :: points(:,:)
        logical, allocatable :: visible(:)
        real(dp) :: radius
        integer :: i

        radius=s%options%value(opt_point_size)+3.1_dp
        call project_control_dependencies(s,camera,shared_visible,mesh_coverage,points,visible)
        if(.not.any(visible))return
        call painter%save()
        call painter%setPen(QPen(QColor('#613715'),1.7_dp))
        call painter%setBrush(QColor('#ffd18d'))
        do i=1,size(visible)
            if(.not.visible(i))cycle
            if(any(points(:2,i)<clip(:2)-radius).or.any(points(:2,i)>clip(3:)+radius))cycle
            if(.not.camera%is_visible(points(3,i)))cycle
            call draw_dot(painter,points(:2,i),radius)
        end do
        call painter%restore()
    end subroutine paint_control_dependencies

    subroutine paint_control_nets(camera,painter,patches,motion,native_scale,subdued)
        type(camera_t),intent(in) :: camera
        type(QPainter),intent(inout) :: painter
        type(projected_control_patch),intent(in) :: patches(:)
        logical,intent(in) :: motion,native_scale,subdued
        type(QPainterPath) :: path
        type(QPen) :: pen
        real(dp) :: width
        integer :: i
        logical :: batched,axes(3)

        batched=motion.or.native_scale
        width=merge(1.0_dp,1.1_dp,native_scale)
        if(motion)width=0.0_dp
        pen=QPen(QColor(133,187,248,merge(53,155,subdued)),width)
        call painter%save()
        if(motion)call painter%setRenderHint(QPainter_Antialiasing,.false.)
        if(batched)then
            path=QPainterPath()
        else
            call painter%setPen(pen)
        end if
        do i=1,size(patches)
            associate(patch=>patches(i))
                axes=[.true.,patch%kind>=2,patch%kind==3]
                if(batched)then
                    call append_tensor_path(path,patch%points,patch%counts,axes,camera)
                    if(.not.motion)call flush_guide_path(painter,path,pen)
                else
                    call paint_tensor_lines(painter,patch%points,patch%counts,axes,maxval(patch%counts),boundary_only=.false.,camera=camera)
                end if
            end associate
        end do
        if(batched)then
            call painter%strokePath(path,pen)
            call path%delete()
        end if
        call painter%restore()
    end subroutine paint_control_nets

    subroutine paint_control_points(camera,painter,patches,clip,motion,device_scale,shared,shared_visible,subdued,options,shared_copies)
        type(camera_t),intent(in) :: camera
        type(QPainter),intent(inout) :: painter
        type(projected_control_patch),intent(in) :: patches(:)
        real(dp),intent(in) :: clip(4)
        logical,intent(in) :: motion
        real(dp),intent(in) :: device_scale,shared(:,:)
        logical,intent(in) :: shared_visible(:)
        integer,optional,intent(in) :: shared_copies(:)
        logical,intent(in) :: subdued
        type(view_options_t),intent(in) :: options
        integer,parameter :: phase_count=8
        real(dp) :: radius,margin,spacing,motion_center
        type(QImage) :: markers(2),stamps(0:phase_count-1,0:phase_count-1,2)
        type(QColor) :: border(2),fill(2)
        logical,allocatable :: occupied(:,:)
        real(dp) :: lower(2),upper(2)
        integer :: i,j,k,point,cells(2),stamp_origin,stamp_size,palette
        integer :: motion_size,regular(3),joint(3)

        radius=options%value(opt_point_size)
        margin=radius+1.6_dp
        spacing=max(2.0_dp,radius+0.6_dp)
        motion_size=2*ceiling(radius+0.5_dp)+1
        motion_center=0.5_dp*motion_size
        if(subdued)radius=radius*(1.9_dp/3.4_dp)
        regular=options%rgb(opt_point_color)
        joint=options%rgb(opt_shared_color)
        border=[QColor(10,35,57,merge(140,255,subdued)),QColor(11,54,59,merge(160,255,subdued))]
        fill=[QColor(regular(1),regular(2),regular(3),merge(136,255,subdued)), &
            QColor(joint(1),joint(2),joint(3),merge(162,255,subdued))]
        lower=clip(:2)-margin
        upper=clip(3:)+margin
        call painter%save()
        if(motion)then
            cells=floor((upper-lower)/spacing)
            allocate(occupied(0:cells(1),0:cells(2)),source=.false.)
        else
            stamp_origin=ceiling(margin*device_scale)
            stamp_size=2*stamp_origin+1
            if(device_scale/=1.0_dp)call painter%scale(1.0_dp/device_scale,1.0_dp/device_scale)
        end if
        do i=1,size(patches)
            associate(patch=>patches(i))
                if(allocated(patch%shared_ids))cycle
                do point=1,size(patch%points,2)
                    if(.not.camera%is_visible(patch%points(3,point)))cycle
                    call paint_marker(patch%points(:2,point),patch%focused,1)
                end do
            end associate
        end do
        do point=1,size(shared_visible)
            if(.not.shared_visible(point))cycle
            palette=1
            if(present(shared_copies))then
                if(shared_copies(point)>1)palette=2
            end if
            call paint_marker(shared(:2,point),.false.,palette)
        end do
        if(motion)then
            do k=1,size(markers)
                call markers(k)%delete()
            end do
        else
            do k=1,size(stamps,3)
                do j=0,phase_count-1
                    do i=0,phase_count-1
                        call stamps(i,j,k)%delete()
                    end do
                end do
            end do
        end if
        call painter%restore()
    contains
        subroutine paint_marker(pos,focused,palette)
            real(dp),intent(in) :: pos(2)
            logical,intent(in) :: focused
            integer,intent(in) :: palette
            integer :: cell(2),phase(2),pixel(2)

            if(.not.(all(pos>=lower).and.all(pos<=upper)))return
            if(motion)then
                cell=floor((pos-lower)/spacing)
                if(occupied(cell(1),cell(2)).and..not.focused)return
                occupied(cell(1),cell(2))=.true.
                if(markers(palette)%isNull())call render_marker(markers(palette),motion_size,[motion_center,motion_center],1.0_dp,palette)
                call painter%drawImage(nint(pos(1)-motion_center),nint(pos(2)-motion_center),markers(palette))
            else
                pixel=nint(pos*device_scale*phase_count)
                phase=modulo(pixel,phase_count)
                pixel=(pixel-phase)/phase_count-stamp_origin
                associate(stamp=>stamps(phase(1),phase(2),palette))
                    if(stamp%isNull())call render_marker(stamp,stamp_size,stamp_origin+real(phase,dp)/phase_count,device_scale,palette)
                    call painter%drawImage(pixel(1),pixel(2),stamp)
                end associate
            end if
        end subroutine paint_marker

        subroutine render_marker(image,extent,center,scale,palette)
            type(QImage),intent(out) :: image
            integer,intent(in) :: extent,palette
            real(dp),intent(in) :: center(2),scale
            type(QPainter) :: marker_painter

            image=QImage(extent,extent)
            call image%fill(QColor(0,0,0,0))
            marker_painter=QPainter(image)
            call marker_painter%setRenderHint(QPainter_Antialiasing)
            call marker_painter%setPen(QPen(border(palette),scale))
            call marker_painter%setBrush(fill(palette))
            call draw_dot(marker_painter,center,radius*scale)
            call marker_painter%end()
        end subroutine render_marker
    end subroutine paint_control_points

    subroutine paint_ground_grid(painter,s,camera,width)
        use forcad_core, only: plane_axes
        type(frame_t) :: frame,work
        type(QPainter), intent(inout) :: painter
        type(studio_t), intent(in) :: s
        type(camera_t), intent(in) :: camera
        real(dp), intent(in) :: width
        real(dp) :: extent,step,origin(2),level,decade,scaled,cursor(3),ray(3),right(3),down(3),point(3),denominator
        integer :: i,n,plane,axis,major,phase(2),rgb(3),alpha
        integer,parameter :: colors(3,3)=reshape([192,109,104,100,169,137,123,150,225],[3,3])
        logical :: grid_active
        real(dp) :: spacing,divisions,line_width
        type(QPen) :: minor_pen,major_pen

        alpha=s%options%alpha(opt_grid_alpha)
        if(camera%scale<=0.0_dp.or.width<=0.0_dp.or.alpha==0)return
        divisions=s%options%value(opt_grid_count)
        major=int(s%options%value(opt_grid_major))
        line_width=s%options%value(opt_grid_width)
        rgb=s%options%rgb(opt_grid_color)
        minor_pen=QPen(QColor(rgb(1),rgb(2),rgb(3),alpha),line_width)
        rgb=min(255,nint(1.12_dp*rgb))
        major_pen=QPen(QColor(rgb(1),rgb(2),rgb(3),min(255,nint(alpha*51.0_dp/28))),1.2_dp*line_width)
        extent=0.86_dp*width/camera%scale
        decade=10.0_dp**floor(log10(extent/divisions))
        scaled=extent/(divisions*decade)
        step=decade
        if(scaled>2.0_dp)step=2.0_dp*decade
        if(scaled>5.0_dp)step=5.0_dp*decade
        grid_active=s%snap_enabled.and.s%snap_target==grid_snap
        spacing=s%grid_spacing
        work=s%document%frames%current()
        plane=s%grid_plane
        if(s%control_dragging)then
            grid_active=s%control_drag%snap_target==grid_snap.and.(s%snap_enabled.or.s%control_snapped)
            work=s%control_drag%frame
            plane=s%control_drag%grid_plane
            spacing=s%control_drag%grid_spacing
        end if
        frame=work%on_plane(plane)
        level=0.0_dp
        if(s%control_dragging.and.grid_active)then
            point=frame%point_to_local(s%control_preview)
            level=point(3)
        end if
        if(grid_active)then
            ! At distant zoom levels draw an integral multiple of the physical snap spacing.
            if(spacing>=step)then
                step=spacing
            else if(step/huge(step)<spacing)then
                step=max(1.0_dp,anint(step/spacing))*spacing
            end if
        end if
        if(camera%distance>0)then
            call camera%ray(camera%screen-[s%pan_x,s%pan_y],cursor,ray)
        else
            right=camera%basis(1,:)
            down=camera%basis(2,:)
            ray=camera%basis(3,:)
            cursor=camera%center-(s%pan_x*right+s%pan_y*down)/camera%scale
        end if
        point=frame%point_to_local(cursor)
        denominator=dot_product(ray,frame%axes(:,3))
        if(abs(denominator)>0.15_dp)then
            cursor=cursor+ray*((level-point(3))/denominator)
            point=frame%point_to_local(cursor)
        end if
        origin=point(:2)-mod(point(:2),step)
        ! Reduce the world-grid index before converting to an integer. A pan
        ! changes the first visible line, not which lines are major.
        phase=nint(modulo(anint(origin/step),real(major,dp)))
        n=1+ceiling(min(2.5_dp*divisions+1.0_dp,extent/step))
        if(step>2.0_dp*extent)n=1
        do i=-n,n
            call draw_grid_line(1,origin(2)+real(i,dp)*step,mod(i+phase(2),major)==0)
            call draw_grid_line(2,origin(1)+real(i,dp)*step,mod(i+phase(1),major)==0)
        end do
        alpha=min(255,nint(alpha*86.0_dp/28))
        do i=1,2
            axis=plane_axes(i,plane)
            call painter%setPen(QPen(QColor(colors(1,axis),colors(2,axis),colors(3,axis),alpha),line_width/0.75_dp))
            if(abs(point(3-i))<=extent)call draw_grid_line(i,0.0_dp)
        end do

    contains

        subroutine draw_grid_line(axis,value,strong)
            integer, intent(in) :: axis
            real(dp), intent(in) :: value
            logical, intent(in), optional :: strong
            real(dp) :: first(3),last(3),a(3),b(3)
            logical :: visible
            integer :: fixed

            fixed=3-axis
            if(abs(value-point(fixed))>extent)return
            first=[point(:2),level]; last=first
            first(fixed)=value; last(fixed)=value
            first(axis)=point(axis)-extent
            last(axis)=point(axis)+extent
            a=camera%project(frame%point_to_world(first))
            b=camera%project(frame%point_to_world(last))
            call camera%clip_segment(a,b,visible)
            if(.not.visible)return
            if(present(strong))then
                if(strong)then
                    call painter%setPen(major_pen)
                else
                    call painter%setPen(minor_pen)
                end if
            end if
            call painter%drawLine(a(1),a(2),b(1),b(2))
        end subroutine draw_grid_line

    end subroutine paint_ground_grid

    subroutine paint_physical_knot_grid(painter,s,camera,objects,moving,show_guides)
        type(QPainter), intent(inout) :: painter
        type(studio_t), intent(in) :: s
        type(camera_t), intent(in) :: camera
        type(projected_patch), intent(in) :: objects(:)
        logical, intent(in) :: moving,show_guides(:)
        type(physical_knot_grid), pointer :: grid
        real(dp), allocatable :: points(:,:)
        real(dp) :: width
        logical :: skin,front(0:6),navigating,batched
        integer :: i,line,point,side,pen_kind,node
        type(QPen) :: line_pen,marker_pen
        type(QPainterPath) :: path

        navigating=viewport_navigation_active(s)
        batched=camera%distance==0.and..not.navigating.and.s%surface%devicePixelRatio()==1.0_dp
        width=merge(1.0_dp,1.55_dp,batched)
        if(navigating)width=0.0_dp
        line_pen=QPen(QColor(151,250,205,235),width)
        if(batched)path=QPainterPath()
        marker_pen=QPen(QColor('#143940'),1.35_dp)
        pen_kind=0
        call painter%save()
        call painter%setBrush(QColor('#9af4c9'))
        do i=1,size(objects)
            if(.not.show_guides(i))cycle
            associate(object=>objects(i))
                if(.not.(object%selection_marked.or.object%group_member).or.object%is_point)cycle
                call read_physical_knot_grid(object%kind,object%variant,grid,catalog=s%document%patches,cached_only=navigating)
                if(.not.associated(grid))cycle
                call project_points(s,camera,points,real(grid%points,dp), &
                    moving.and.(object%selected.or.(s%selected_multipatch>0.and.object%group_member)))
                if(object%kind==1)then
                    if(pen_kind/=1)call painter%setPen(marker_pen)
                    pen_kind=1
                    do point=1,size(points,2)
                        if(.not.camera%is_visible(points(3,point)))cycle
                        call draw_dot(painter,points(:2,point),4.7_dp)
                    end do
                    cycle
                end if
                skin=object%kind==3.and.s%layers(1).and.object%opaque
                if(skin)then
                    front(0)=.false.
                    front(1:)=[(volume_face_front(camera,object%points,object%counts,side),side=1,6)]
                end if
                if(.not.batched.and.pen_kind/=2)call painter%setPen(line_pen)
                pen_kind=2
                do line=1,size(grid%lines,1)
                    if(skin)then
                        if(.not.any(front(grid%faces(:,line))))cycle
                    end if
                    if(.not.batched)then
                        call draw_projected_path(painter,camera,points(:,grid%lines(line,:)))
                        cycle
                    end if
                    node=grid%lines(line,1)
                    call path%moveTo(points(1,node),points(2,node))
                    do point=2,size(grid%lines,2)
                        node=grid%lines(line,point)
                        call path%lineTo(points(1,node),points(2,node))
                    end do
                end do
            end associate
            if(batched)call flush_guide_path(painter,path,line_pen)
        end do
        if(batched)then
            call painter%strokePath(path,line_pen)
            call path%delete()
        end if
        call painter%restore()
    end subroutine paint_physical_knot_grid

    subroutine flush_guide_path(painter,path,pen)
        type(QPainter), intent(inout) :: painter
        type(QPainterPath), intent(inout) :: path
        type(QPen), intent(in) :: pen
        integer, parameter :: batch_elements=16384

        if(path%elementCount()<batch_elements)return
        call painter%strokePath(path,pen)
        call path%delete()
        path=QPainterPath()
    end subroutine flush_guide_path

    subroutine paint_scene_lines(camera,painter,s,object)
        type(camera_t),intent(in) :: camera
        type(QPainter), intent(inout) :: painter
        type(studio_t), intent(in) :: s
        type(projected_patch), intent(in) :: object
        logical :: front(0:6),wireframe,guides
        integer :: side,limit,axes(2),counts(2)

        guides=(object%selection_marked.or.object%group_member).and.s%layers(parameter_lines_layer)
        if(object%kind==1)then
            if(guides.and..not.object%is_point)call paint_curve_parameter_marks(camera,painter,object%points)
            return
        end if
        wireframe=s%layers(2)
        if(.not.(wireframe.or.guides))return
        limit=merge(8,5,wireframe)
        call painter%setPen(QPen(QColor(124,190,212,merge(109,171,wireframe)),0.85_dp))
        front(0)=.false.
        front(1:)=.true.
        if(object%kind==3.and..not.wireframe.and.s%layers(1).and.object%opaque)then
            front(1:)=[(volume_face_front(camera,object%points,object%counts,side),side=1,6)]
        end if
        if(object%kind==2)then
            call paint_face_isocurves(camera,painter,object%points,object%counts(:2),limit)
        else
            do side=1,6
                if(.not.front(side))cycle
                call projected_face_axes(object,side,axes,counts)
                call paint_face_isocurves(camera,painter,object%boundary(:,object%offset(side-1)+1:object%offset(side)),counts,limit)
            end do
        end if
    end subroutine paint_scene_lines

    subroutine paint_face_isocurves(camera,painter,points,counts,limit)
        type(camera_t),intent(in) :: camera
        type(QPainter), intent(inout) :: painter
        real(dp), intent(in) :: points(:,:)
        integer, intent(in) :: counts(2),limit
        integer :: axis,across,steps(2),lines,line,first,last

        steps=[1,counts(1)]
        do axis=1,2
            across=3-axis
            lines=min(limit,counts(across)-1)
            if(counts(axis)<2)cycle
            do line=1,lines-1
                first=1+(line*(counts(across)-1)/lines)*steps(across)
                last=first+(counts(axis)-1)*steps(axis)
                call draw_projected_path(painter,camera,points(:,first:last:steps(axis)))
            end do
        end do
    end subroutine paint_face_isocurves

    subroutine paint_refinement_preview(camera,painter,s,objects,show_guides)
        type(camera_t),intent(in) :: camera
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(projected_patch),intent(in) :: objects(:)
        logical,intent(in) :: show_guides(:)
        real(dp),allocatable :: points(:,:)
        logical :: front(0:6)
        integer :: i,edge,side,sides(2)

        call painter%save()
        call painter%setPen(QPen(QColor('#ffbf64'),2.8_dp))
        do i=1,size(objects)
            if(.not.show_guides(i))cycle
            associate(object=>objects(i))
                if(object%kind/=s%refinement_preview_kind)cycle
                if(object%variant<1.or.object%variant>size(s%refinement_preview_patches))cycle
                if(.not.s%refinement_preview_patches(object%variant))cycle
                if(object%kind==1)then
                    call draw_projected_path(painter,camera,object%points(:,:))
                    cycle
                end if
                front(0)=.false.
                front(1:)=.true.
                if(object%kind==3.and.s%layers(1).and.object%opaque)then
                    front(1:)=[(volume_face_front(camera,object%points,object%counts,side),side=1,6)]
                end if
                do edge=1,edge_total(object%kind)
                    sides=patch_edge_boundaries(object%kind,edge)
                    if(.not.any(front(sides)))cycle
                    points=projected_edge(object,edge,sides)
                    call draw_projected_path(painter,camera,points(:,:))
                end do
            end associate
        end do
        call painter%restore()
    end subroutine paint_refinement_preview

    subroutine paint_curve_parameter_marks(camera,painter,path)
        type(camera_t),intent(in) :: camera
        type(QPainter), intent(inout) :: painter
        real(dp), intent(in) :: path(:,:)
        real(dp) :: arrow(2),tail(2),wing(2),direction(2),length
        integer :: point,step

        step=max(1,(size(path,2)-1)/10)
        call painter%setPen(QPen(QColor(18,58,73),1.0_dp))
        call painter%setBrush(QColor(171,226,240))
        do point=1,size(path,2),step
            if(.not.camera%is_visible(path(3,point)))cycle
            call draw_dot(painter,path(:2,point),2.3_dp)
        end do

        if(size(path,2)<2)return
        point=max(1,2*(size(path,2)-1)/3)
        if(.not.camera%is_visible(maxval(path(3,point:point+1))))return
        arrow=path(:2,point+1)
        direction=arrow-path(:2,point)
        length=norm2(direction)
        if(length<0.1_dp)return
        direction=direction/length
        tail=arrow-8.0_dp*direction
        wing=4.0_dp*[-direction(2),direction(1)]
        call painter%setPen(QPen(QColor(230,250,253),1.55_dp))
        call painter%drawLine(arrow(1),arrow(2),tail(1)+wing(1),tail(2)+wing(2))
        call painter%drawLine(arrow(1),arrow(2),tail(1)-wing(1),tail(2)-wing(2))
    end subroutine paint_curve_parameter_marks

    subroutine paint_slice(camera,painter,s,slice,counts)
        type(camera_t),intent(in) :: camera
        type(QPainter), intent(inout) :: painter
        type(studio_t), intent(in) :: s
        real(dp), intent(in) :: slice(:,:)
        integer, intent(in) :: counts(3)
        integer :: offsets(4),i,j,base,nu,nv,vertices(4),n
        real(dp) :: polygon(3,8)
        if (.not.any(s%layers([1,2,parameter_lines_layer]))) return
        nu=counts(1); nv=counts(2)
        offsets=cad_grid%quad_offsets(nu)
        if(s%viewport_style/=viewport_wireframe)then
            call painter%save()
            call painter%setRenderHint(QPainter_Antialiasing,.false.)
            call painter%setPen(QPen(style=Qt_NoPen))
            call painter%setBrush(QColor(118,236,229,70))
            do j=1,nv-1
                do i=1,nu-1
                    base=(j-1)*nu+i
                    vertices=base+offsets
                    if(camera%distance>0)then
                        call camera%clip_polygon(slice(:,vertices),polygon,n)
                        if(n>=3)call painter%drawPolygon(polygon(1,:n),polygon(2,:n))
                    else
                        call painter%drawPolygon(slice(1,vertices),slice(2,vertices))
                    end if
                end do
            end do
            call painter%restore()
        end if
        if (s%layers(parameter_lines_layer)) then
            call painter%setPen(QPen(QColor(135,244,234,184),0.9_dp))
            call paint_tensor_lines(painter,slice,counts,[.true.,.true.,.false.],4,boundary_only=.false.,camera=camera)
        end if
        call painter%setPen(QPen(QColor(156,252,237),1.7_dp))
        call paint_tensor_lines(painter,slice,counts,[.true.,.true.,.false.],1,boundary_only=.false.,camera=camera)
    end subroutine paint_slice

    subroutine paint_triad(painter,camera,bounds,label_world,options)
        type(QPainter), intent(inout) :: painter
        type(camera_t), intent(in) :: camera
        real(dp), intent(in) :: bounds(4)
        real(dp), parameter :: unit(3,3)=reshape([1.0_dp,0.0_dp,0.0_dp, 0.0_dp,1.0_dp,0.0_dp, 0.0_dp,0.0_dp,1.0_dp],[3,3])
        integer, parameter :: colors(3,3)=reshape([241,122,121, 123,175,244, 110,210,156],[3,3])
        character(len=3), parameter :: names='XYZ'
        logical, intent(in) :: label_world
        type(view_options_t), intent(in) :: options
        real(dp) :: origin(2),direction(3),tip(2),label(2),extent,available(2),margin(2),travel(2)
        integer :: axis
        logical :: labels

        available=bounds(3:)-bounds(:2)
        extent=min(options%value(opt_axes),0.5_dp*minval(available))
        if(extent<=0.0_dp)return
        labels=options%value(opt_labels)>0
        margin=min(0.5_dp*available,extent+[11.0_dp,3.0_dp])
        travel=available-2*margin
        if(label_world.and.labels)travel(1)=max(0.0_dp,travel(1)-42.0_dp)
        origin=[bounds(1),bounds(4)]+[1.0_dp,-1.0_dp]*(margin+travel*options%value([opt_axes_x,opt_axes_y])/100)
        call painter%setFont(QFont(family='Noto Sans',pointSize=8.5_dp))
        do axis=1,3
            direction=rotate_for_view(camera,unit(:,axis))
            if (norm2(direction(:2))<0.16_dp) cycle
            tip=origin+extent*direction(:2)
            label=origin+(extent+8.0_dp)*direction(:2)
            call painter%setPen(QPen(QColor(colors(1,axis),colors(2,axis),colors(3,axis)),1.65_dp))
            call painter%drawLine(origin(1),origin(2),tip(1),tip(2))
            if(labels)call painter%drawText(label(1)-3.0_dp,label(2)+3.0_dp,names(axis:axis))
        end do
        call painter%setPen(QPen(style=Qt_NoPen))
        call painter%setBrush(QColor(224,235,242))
        call draw_dot(painter,origin,2.0_dp)
        if(label_world.and.labels)then
            call painter%setPen(QPen(QColor(192,208,221)))
            call painter%drawText(origin(1)+extent+13.0_dp,origin(2)+4.0_dp,'World')
        end if
    end subroutine paint_triad

end module forcad_studio_live_viewport

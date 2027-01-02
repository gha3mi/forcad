!> A borrowed view of the application's active document. Coordinates passed
!> to picking and navigation use logical pixels of the complete Qt canvas.
!> The application owns the canvas, geometry and Render caches.
module forcad_studio_viewport
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_camera_controls, only: sync_camera_bar
    use forcad_studio_view_controls, only: set_view_options
    use forcad_studio_view_options, only: view_fields, view_options_t, option_valid
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fordebug, only: debug_error
    use qt, only: QMainWindow
    use forcad_core, only: diagnostic, frame_t => frame
    use forcad_studio_mesh_section, only: section_fixed
    use forcad_studio_viewport_mesh, only: mesh_section_position, set_workspace_field_view, set_workspace_time
    use forcad_studio_ui, only: set_workspace_mesh_view, set_workspace_mesh_section, selected_mesh_section_frame, &
        set_parameter_probe, invoke_command, select_targets, selection_target_available, set_workspace_grid_spacing
    use forcad_studio_canvas_input, only: min_domain_zoom, max_domain_zoom, domain_pitch_limit
    use forcad_studio_domain_projection, only: cube_yaw, cube_pitch
    use forcad_studio_units, only: radians_per_degree
    use forcad_render, only: camera_t => camera, default_camera, render_settings, frame_plan, ray_hit
    use forcad_studio_state, only: studio_t, dp, area_box, area_lasso, mesh_layer, mesh_modes, section_axes
    use forcad_studio_selection, only: selection_set_t, selection_target_t, selection_replace, move_unique_targets
    use forcad_studio_workspace_select, only: selected_targets
    use forcad_studio_commands, only: geometry_display_command, meshes_display_command, render_display_command, &
        viewport_layer_base, fit_scene_command, snap_commands, snap_modes, control_drag_base, control_drag_names, &
        physical_knots_command, world_grid_command, geometry_edges_command, viewport_style_commands, &
        viewport_shaded, viewport_wireframe, knots_u_command, &
        basis_derivative_command, basis_functions_command, basis_legend_command, basis_probe_command
    use forcad_studio_viewport_camera, only: fit_around_panels, fit_workspace_selection, prepare_camera, &
        set_viewport_lens, set_camera_reference, set_viewport_orientation, camera_keys, look_normal_to_frame, &
        orbit_live_viewport, pan_live_viewport, zoom_live_viewport, viewport_zoom_range, sync_viewport_orientation, &
        viewport_sample_count, viewport_raster_step, set_grid_plane, grid_plane_names, active_field_mesh
    use forcad_studio_viewport_selection, only: collect_viewport_region
    use forcad_studio_viewport_scene, only: pick_scene_patch, pick_selected_control, pick_shared_control, &
        multipatch_control_scope
    use forcad_studio_sampling_policy, only: quality_settings_t
    use forcad_studio_quality_controls, only: set_viewport_quality
    use forcad_studio_live_viewport, only: save_viewport_image, pick_mesh_cell
    use forcad_studio_refinement, only: display_refinement_pending
    use forcad_studio_progressive, only: start_output, stop_output, output_active, output_state, &
        save_output, set_output_paused, output_filter, output_motion, set_output_settings
    implicit none(type, external)
    private

    public :: bind_viewport, unbind_viewport

    type, public :: viewport
        type(studio_t), pointer, private :: state => null()
        type(QMainWindow), private :: owner
        type(diagnostic) :: err
    contains
        procedure :: ready
        procedure :: fit
        procedure :: orbit
        procedure :: pan
        procedure :: zoom
        procedure :: camera
        procedure :: set_camera
        procedure :: set_orientation
        procedure :: navigation
        procedure :: set_navigation
        procedure :: layers
        procedure :: set_layers
        procedure :: set_nurbs
        procedure :: sampling
        procedure :: set_sampling
        procedure :: options, set_options
        procedure :: guides
        procedure :: set_guides
        procedure :: mesh_view, set_mesh_view
        procedure :: field_view, set_field_view, probe_field
        procedure :: set_step, set_time, play, pause, playback, follow_results
        procedure :: probe, set_probe
        procedure :: parameter_view, set_parameter_view
        procedure :: interaction
        procedure :: set_interaction
        procedure :: output, set_output
        procedure :: pause_render
        procedure :: resume_render
        procedure :: samples
        procedure :: draw
        procedure :: settled
        procedure :: capture
        procedure :: pick
        procedure :: pick_cell
        procedure :: pick_control
        procedure :: region
        procedure :: selection
        procedure :: select
        procedure :: start_render
        procedure :: render_active
        procedure :: render_state
        procedure :: stop_render
    end type viewport

contains

    subroutine bind_viewport(view, state)
        type(viewport), intent(out) :: view
        type(studio_t), target, intent(inout) :: state

        view%owner = state%window
        view%state => state
    end subroutine bind_viewport

    subroutine unbind_viewport(view)
        type(viewport), intent(inout) :: view

        nullify(view%state)
        call view%err%reset()
    end subroutine unbind_viewport

    logical function ready(self)
        class(viewport), intent(in) :: self

        ! Qt's object serial also invalidates copied views on window deletion.
        ready = .false.
        if (self%owner%isNull()) return
        if (.not. associated(self%state)) return
        ready = .not. self%state%surface%isNull()
    end function ready

    logical function begin_operation(self, operation) result(valid)
        class(viewport), intent(inout) :: self
        character(*), intent(in) :: operation

        call self%err%reset()
        valid = self%ready()
        if (valid) then
            valid = .not. self%state%project_busy(self%err, operation)
        else
            call self%err%set(code=2240, category='viewport', location=operation, severity=debug_error, &
                message='The viewport is closed.', suggestion='Open a Studio workspace and use its current view.')
        end if
    end function begin_operation

    logical function readable(self)
        class(viewport), intent(in) :: self

        readable = self%ready()
        if (readable) readable = .not. self%state%project_busy()
    end function readable

    subroutine fit(self, selection, around_panels)
        class(viewport), intent(inout) :: self
        type(selection_set_t), optional, intent(in) :: selection
        logical, optional, intent(in) :: around_panels
        logical :: fitted
        integer :: i

        if (.not. begin_operation(self, 'fit')) return
        if (present(around_panels)) then
            if (present(selection)) then
                call self%err%set(code=2241, category='viewport', location='fit', severity=debug_error, &
                    message='Conflicting fit targets.', suggestion='Supply a selection or choose the canvas area.')
                return
            end if
            if (.not. around_panels) then
                call invoke_command(self%state, fit_scene_command)
                return
            end if
        end if
        if (present(selection)) then
            fitted = selection%count() > 0
            do i = 1, selection%count()
                fitted = selection_target_available(self%state, selection%at(i))
                if (.not. fitted) exit
            end do
            if (fitted) fitted = fit_workspace_selection(self%state, selection%items())
            if (.not. fitted) then
                call self%err%set(code=2241, category='viewport', location='fit', severity=debug_error, &
                    message='Cannot fit the requested selection.', suggestion='Select a visible target.')
                return
            end if
            call self%state%surface%update()
        else
            call fit_around_panels(self%state)
        end if
    end subroutine fit

    subroutine orbit(self, dx, dy)
        class(viewport), intent(inout) :: self
        real(dp), intent(in) :: dx, dy

        if (.not. begin_operation(self, 'orbit')) return
        if (.not. finite_input(self, [dx, dy], 'orbit')) return
        call orbit_live_viewport(self%state, dx, dy)
        call self%state%surface%update()
    end subroutine orbit

    subroutine pan(self, dx, dy)
        class(viewport), intent(inout) :: self
        real(dp), intent(in) :: dx, dy

        if (.not. begin_operation(self, 'pan')) return
        if (.not. finite_input(self, [dx, dy], 'pan')) return
        call pan_live_viewport(self%state, dx, dy)
        call self%state%surface%update()
    end subroutine pan

    subroutine zoom(self, steps, x, y)
        class(viewport), intent(inout) :: self
        real(dp), intent(in) :: steps
        real(dp), optional, intent(in) :: x, y

        if (.not. begin_operation(self, 'zoom')) return
        if (.not. finite_input(self, [steps], 'zoom')) return
        if (present(x)) then
            if (.not. finite_input(self, [x], 'zoom')) return
        end if
        if (present(y)) then
            if (.not. finite_input(self, [y], 'zoom')) return
        end if
        call zoom_live_viewport(self%state, steps, x, y)
    end subroutine zoom

    logical function finite_input(self, values, operation) result(valid)
        class(viewport), intent(inout) :: self
        real(dp), intent(in) :: values(:)
        character(*), intent(in) :: operation

        valid = all(ieee_is_finite(values))
        if (.not. valid) call self%err%set(code=2242, category='viewport', location=operation, severity=debug_error, &
            message='Nonfinite navigation input.', suggestion='Supply finite angles, pixel offsets and zoom values.')
    end function finite_input

    function camera(self) result(view)
        class(viewport), intent(in) :: self
        type(camera_t) :: view

        view = default_camera
        if (.not. readable(self)) return
        if (.not. prepare_camera(self%state, view)) view = default_camera
    end function camera

    !> Sensor and focal length in mm, horizontal field of view in radians.
    !> The world pose, when supplied, consists of eye, target and up together.
    subroutine set_camera(self, perspective, sensor, focal, fov, eye, target, up)
        class(viewport), intent(inout) :: self
        logical, optional, intent(in) :: perspective
        real(dp), optional, intent(in) :: sensor, focal, fov, eye(3), target(3), up(3)
        character(:), allocatable :: error

        if (.not. begin_operation(self, 'set_camera')) return
        call set_viewport_lens(self%state, error, perspective, sensor, focal, fov, eye, target, up)
        if (len(error) > 0) call self%err%set(code=2243, category='viewport', location='set_camera', &
            severity=debug_error, message=error, suggestion='Check the projection, lens and camera pose.')
    end subroutine set_camera

    subroutine set_orientation(self, name, working)
        class(viewport), intent(inout) :: self
        character(*), intent(in) :: name
        logical, optional, intent(in) :: working
        integer :: index

        if (.not. begin_operation(self, 'set_orientation')) return
        index = findloc(camera_keys, name, dim=1)
        if (index == 0 .and. name /= 'normal_to_grid') then
            call self%err%set(code=2244, category='viewport', location='set_orientation', severity=debug_error, &
                message='Unknown camera orientation.', &
                suggestion='Choose isometric, front, back, left, right, top, bottom or normal_to_grid.')
            return
        end if
        if (present(working)) then
            if (index == 0 .and. .not. working) then
                call self%err%set(code=2244, category='viewport', location='set_orientation', severity=debug_error, &
                    message='Normal to grid uses the working grid.', suggestion='Omit working or set it to true.')
                return
            end if
            call set_camera_reference(self%state, working)
        end if
        if (index == 0) then
            call look_normal_to_frame(self%state)
        else
            call set_viewport_orientation(self%state, index)
        end if
        call self%state%surface%update()
    end subroutine set_orientation

    !> Orbit offsets in radians relative to the current camera frame.
    !> This small snapshot restores navigation without re-fitting the model.
    subroutine navigation(self, angles, zoom, pan)
        class(viewport), intent(in) :: self
        real(dp), intent(out) :: angles(2), zoom, pan(2)

        angles = 0.0_dp
        zoom = 1.0_dp
        pan = 0.0_dp
        if (.not. self%ready()) return
        associate(s => self%state)
            angles = [s%yaw, s%pitch]
            zoom = s%zoom
            pan = [s%pan_x, s%pan_y]
        end associate
    end subroutine navigation

    subroutine set_navigation(self, angles, zoom, pan)
        class(viewport), intent(inout) :: self
        real(dp), intent(in) :: angles(2), zoom, pan(2)
        real(dp) :: limits(2)

        if (.not. begin_operation(self, 'set_navigation')) return
        if (.not. finite_input(self, [angles, zoom, pan], 'set_navigation')) return
        limits = viewport_zoom_range(self%state)
        if (zoom < limits(1) .or. zoom > limits(2)) then
            call self%err%set(code=2245, category='viewport', location='set_navigation', severity=debug_error, &
                message='Zoom is outside the viewport precision range.', suggestion='Use a positive representable zoom.')
            return
        end if
        associate(s => self%state)
            s%yaw = angles(1)
            s%pitch = angles(2)
            s%zoom = zoom
            s%pan_x = pan(1)
            s%pan_y = pan(2)
            call sync_viewport_orientation(s)
            call s%surface%update()
        end associate
    end subroutine set_navigation

    !> Current visibility of geometry, meshes, rendering and control points.
    function layers(self) result(enabled)
        class(viewport), intent(in) :: self
        logical :: enabled(4)

        enabled = .false.
        if (.not. self%ready()) return
        associate(s => self%state)
            enabled = [s%display%geometry, s%display%meshes, s%display%render, s%layers(4)]
        end associate
    end function layers

    subroutine set_layers(self, geometry, meshes, render, controls)
        class(viewport), intent(inout) :: self
        logical, optional, intent(in) :: geometry, meshes, render, controls
        logical :: current(4), requested(4)
        integer, parameter :: commands(*) = [geometry_display_command, meshes_display_command, &
            render_display_command, viewport_layer_base + 3]
        integer :: i

        if (.not. begin_operation(self, 'set_layers')) return
        current = self%layers()
        requested = current
        if (present(geometry)) requested(1) = geometry
        if (present(meshes)) requested(2) = meshes
        if (present(render)) requested(3) = render
        if (present(controls)) requested(4) = controls
        ! Use the same command paths as the toolbar, including release of
        ! hidden drag handles, hover state and the cell/point pick modes.
        do i = 1, size(commands)
            if (requested(i) .neqv. current(i)) call invoke_command(self%state, commands(i))
        end do
    end subroutine set_layers

    !> Choose native CAD ray intersections without changing display sampling or the document.
    subroutine set_nurbs(self, enabled)
        use forcad_studio_view_controls, only: set_direct_nurbs
        class(viewport), intent(inout) :: self
        logical, intent(in) :: enabled

        if (.not. begin_operation(self, 'set_nurbs')) return
        call set_direct_nurbs(self%state, enabled)
    end subroutine set_nurbs

    !> Requested settings. Use samples() for the effective count during interaction.
    subroutine sampling(self, spacing, tolerance, samples, render_samples, adaptive, auto_fps, target_fps, nurbs, &
            rendered_samples, raster_step, nurbs_state, refinement_mib, refinement_point_limit)
        use forcad_studio_viewport_scene, only: cad_pick_state
        class(viewport), intent(inout) :: self
        real(dp), optional, intent(out) :: spacing, tolerance, target_fps
        integer, optional, intent(out) :: samples, render_samples, rendered_samples, raster_step
        integer, optional, intent(out) :: refinement_mib, refinement_point_limit
        character(:), allocatable, optional, intent(out) :: nurbs_state
        logical, optional, intent(out) :: adaptive, auto_fps, nurbs

        if (.not. begin_operation(self, 'sampling')) return
        associate (q => self%state%viewport_quality)
            if (present(spacing)) spacing = q%spacing
            if (present(tolerance)) tolerance = q%tolerance
            if (present(samples)) samples = q%samples
            if (present(render_samples)) render_samples = q%render_samples
            if (present(adaptive)) adaptive = q%adaptive
            if (present(auto_fps)) auto_fps = q%auto_fps
            if (present(target_fps)) target_fps = q%target_fps
            if (present(nurbs)) nurbs = self%state%options%nurbs()
            if (present(nurbs_state)) nurbs_state = trim(cad_pick_state(self%state))
            if (present(rendered_samples)) rendered_samples = self%state%frame_workload%samples
            if (present(raster_step)) raster_step = self%state%frame_workload%pixel_step
            if (present(refinement_mib)) refinement_mib = q%refinement_mib
            if (present(refinement_point_limit)) refinement_point_limit = self%state%display_cache%view%point_limit
        end associate
    end subroutine sampling

    !> Parameter-space orbit angles are absolute yaw and pitch in degrees.
    subroutine parameter_view(self, zoom, pan, angles, axis, fixed_axis)
        class(viewport), intent(inout) :: self
        real(dp), optional, intent(out) :: zoom, pan(2), angles(2)
        integer, optional, intent(out) :: axis, fixed_axis

        if (.not. begin_operation(self, 'parameter_view')) return
        associate (s => self%state)
            if (present(zoom)) zoom = s%domain_zoom
            if (present(pan)) pan = [s%domain_pan_x,s%domain_pan_y]
            if (present(angles)) angles = [modulo((cube_yaw+s%domain_yaw)/radians_per_degree,360.0_dp), &
                (cube_pitch+s%domain_pitch)/radians_per_degree]
            if (present(axis)) axis = s%knot_axis
            if (present(fixed_axis)) fixed_axis = s%fixed_axis
        end associate
    end subroutine parameter_view

    subroutine set_parameter_view(self, zoom, pan, angles, axis, fixed_axis)
        class(viewport), intent(inout) :: self
        real(dp), optional, intent(in) :: zoom, pan(2), angles(2)
        integer, optional, intent(in) :: axis, fixed_axis
        logical :: valid

        if (.not. begin_operation(self, 'set_parameter_view')) return
        associate (s => self%state)
            valid = s%live_scene%valid .and. s%selected_mesh == 0 .and. s%selected_multipatch == 0 .and. &
                s%selection%count() <= 1
            if (present(zoom)) then
                if (.not. finite_input(self,[zoom],'set_parameter_view')) return
                valid = valid .and. zoom >= min_domain_zoom .and. zoom <= max_domain_zoom
            end if
            if (present(pan)) then
                if (.not. finite_input(self,pan,'set_parameter_view')) return
            end if
            if (present(angles)) then
                if (.not. finite_input(self,angles,'set_parameter_view')) return
                valid = valid .and. s%entity_kind == 3 .and. abs(angles(2)) <= domain_pitch_limit/radians_per_degree
            end if
            if (present(axis)) valid = valid .and. axis >= 1 .and. axis <= s%entity_kind
            if (present(fixed_axis)) valid = valid .and. s%entity_kind == 3 .and. fixed_axis >= 1 .and. fixed_axis <= 3
            if (.not. valid) then
                call self%err%set(code=2246, category='viewport', location='set_parameter_view', severity=debug_error, &
                    message='Incompatible parameter view.', suggestion='Check the active patch, axes, zoom and orbit limits.')
                return
            end if
            if (present(zoom)) s%domain_zoom = zoom
            if (present(pan)) then
                s%domain_pan_x = pan(1)
                s%domain_pan_y = pan(2)
            end if
            if (present(angles)) then
                s%domain_yaw = modulo(angles(1),360.0_dp)*radians_per_degree-cube_yaw
                s%domain_pitch = angles(2)*radians_per_degree-cube_pitch
            end if
            if (present(axis)) then
                if (axis /= s%knot_axis) call invoke_command(s,knots_u_command+axis-1)
            end if
            if (present(fixed_axis)) then
                if (fixed_axis /= s%fixed_axis) call set_parameter_probe(s,[s%u,s%v,s%w],fixed_axis)
            end if
            call s%domain%update()
        end associate
    end subroutine set_parameter_view

    !> Normalized parameter coordinates on the active patch.
    subroutine probe(self, normalized)
        class(viewport), intent(inout) :: self
        real(dp), allocatable, intent(out) :: normalized(:)
        real(dp) :: uvw(3)

        if (.not. begin_operation(self, 'probe')) return
        associate (s => self%state)
            uvw = [s%u, s%v, s%w]
            normalized = uvw(:merge(s%live_scene%dimension, 0, s%live_scene%valid))
        end associate
    end subroutine probe

    subroutine set_probe(self, normalized)
        class(viewport), intent(inout) :: self
        real(dp), intent(in) :: normalized(:)
        real(dp) :: uvw(3)

        if (.not. begin_operation(self, 'set_probe')) return
        if (.not. finite_input(self, normalized, 'set_probe')) return
        associate (s => self%state)
            if (.not. s%live_scene%valid .or. size(normalized) /= s%live_scene%dimension .or. &
                any(normalized < 0 .or. normalized > 1)) then
                call self%err%set(code=2246, category='viewport', location='set_probe', severity=debug_error, &
                    message='Invalid probe location.', suggestion='Provide one value from 0 to 1 per active direction.')
                return
            end if
            uvw = [s%u, s%v, s%w]
            if (all(uvw(:size(normalized)) == normalized)) return
            uvw(:size(normalized)) = normalized
            call set_parameter_probe(s, uvw)
        end associate
    end subroutine set_probe

    !> Show a result on an existing mesh. An empty name clears the view.
    subroutine set_field_view(self, item, name, component, palette, lower, upper, deformation, scale, mesh, global_range)
        class(viewport), intent(inout) :: self
        type(selection_target_t), intent(in) :: item
        character(*), intent(in) :: name
        integer, optional, intent(in) :: component
        character(*), optional, intent(in) :: palette, deformation
        real(dp), optional, intent(in) :: lower, upper, scale
        type(selection_target_t), optional, intent(in) :: mesh

        logical, optional, intent(in) :: global_range
        if (.not. begin_operation(self, 'set_field_view')) return
        call set_workspace_field_view(self%state, item, name, component, palette, lower, upper, deformation, scale, self%err, mesh, global_range)
    end subroutine set_field_view

    subroutine set_step(self,step)
        class(viewport), intent(inout) :: self
        integer, intent(in) :: step
        if(begin_operation(self,'set_step'))call set_workspace_time(self%state,self%err,step=step)
    end subroutine set_step

    subroutine set_time(self,time,interpolate,global_range)
        class(viewport), intent(inout) :: self
        real(dp), intent(in) :: time
        logical, optional, intent(in) :: interpolate,global_range
        if(.not.begin_operation(self,'set_time'))return
        call set_workspace_time(self%state,self%err,time=time,interpolate=interpolate,global_range=global_range)
    end subroutine set_time

    subroutine play(self,speed,loop,interpolate)
        class(viewport), intent(inout) :: self
        real(dp), optional, intent(in) :: speed
        logical, optional, intent(in) :: loop,interpolate
        if(.not.begin_operation(self,'play'))return
        call set_workspace_time(self%state,self%err,playing=.true.,speed=speed,loop=loop,interpolate=interpolate)
    end subroutine play

    subroutine pause(self)
        class(viewport), intent(inout) :: self
        if(begin_operation(self,'pause'))call set_workspace_time(self%state,self%err,playing=.false.)
    end subroutine pause

    subroutine follow_results(self,follow)
        class(viewport), intent(inout) :: self
        logical, intent(in) :: follow
        if(begin_operation(self,'follow_results'))call set_workspace_time(self%state,self%err,follow=follow)
    end subroutine follow_results

    subroutine playback(self,step,time,steps,playing,speed,loop,interpolate,global_range,live,follow)
        class(viewport), intent(inout) :: self
        integer, optional, intent(out) :: step,steps
        real(dp), optional, intent(out) :: time,speed
        logical, optional, intent(out) :: playing,loop,interpolate,global_range,live,follow
        if(.not.begin_operation(self,'playback'))return
        associate(clock=>self%state%document%timeline)
            if(present(step))step=clock%step
            if(present(time))time=clock%time
            if(present(steps))then
                steps=0
                if(clock%index>0.and.self%state%document%field_visible()) then
                  steps=self%state%document%fields%entries(clock%index)%data%step_count()
                end if
            end if
            if(present(playing))playing=clock%playing
            if(present(speed))speed=clock%speed
            if(present(loop))loop=clock%loop
            if(present(interpolate))interpolate=clock%interpolate
            if(present(global_range))global_range=clock%global_range
            if(present(live))live=clock%live
            if(present(follow))follow=clock%follow
            self%err=self%state%result_error
        end associate
    end subroutine playback

    !> Inspect the active result. A missing or stale field returns an empty target and name.
    subroutine field_view(self, item, name, component, palette, lower, upper, deformation, scale, units, mesh, automatic)
        class(viewport), intent(inout) :: self
        type(selection_target_t), optional, intent(out) :: item, mesh
        logical, optional, intent(out) :: automatic
        character(:), optional, allocatable, intent(out) :: name, palette, deformation, units
        integer, optional, intent(out) :: component
        real(dp), optional, intent(out) :: lower, upper, scale

        if (present(automatic)) automatic = .false.
        if (present(name)) name = ''
        if (present(palette)) palette = ''
        if (present(deformation)) deformation = ''
        if (present(units)) units = ''
        if (present(component)) component = 0
        if (present(lower)) lower = 0
        if (present(upper)) upper = 0
        if (present(scale)) scale = 0
        if (.not. begin_operation(self, 'field_view')) return
        if (.not. self%state%document%field_visible()) return
        associate (field => self%state%document%field_view)
            if (present(item)) item = field%target
            if (present(mesh)) call mesh%mesh(field%mesh)
            if (present(automatic)) automatic = field%automatic
            if (present(name)) name = field%name
            if (present(palette)) palette = field%palette
            if (present(component)) component = field%component
            if (present(lower)) lower = field%lower
            if (present(upper)) upper = field%upper
            if (present(deformation) .and. allocated(field%deformation)) deformation = field%deformation
            if (present(scale)) scale = field%scale
            if (present(units) .and. allocated(field%units)) units = field%units
        end associate
    end subroutine field_view

    !> Sample the plotted scalar, before color clipping, at a logical canvas position.
    subroutine probe_field(self, x, y, value, hit)
        class(viewport), intent(in) :: self
        real(dp), intent(in) :: x, y
        real(dp), intent(out) :: value
        logical, intent(out) :: hit
        integer :: mesh, part, cell, face

        hit = .false.
        value = 0
        if (.not. readable(self) .or. .not. all(ieee_is_finite([x, y]))) return
        if (active_field_mesh(self%state) == 0) return
        call pick_mesh_cell(self%state, x, y, mesh, part, cell, face, value)
        hit = mesh == self%state%document%field_view%mesh
        if (.not. hit) value = 0
    end subroutine probe_field

    !> Distances in model units. The effective cut point and normal are in World coordinates.
    subroutine mesh_view(self, mode, axis, layer, section, percent, distance, exact, positive, point, normal)
        class(viewport), intent(inout) :: self
        character(:), optional, allocatable, intent(out) :: mode, section
        integer, optional, intent(out) :: axis, layer, percent
        logical, optional, intent(out) :: exact, positive
        real(dp), optional, intent(out) :: distance, point(3), normal(3)
        real(dp) :: offset
        type(frame_t) :: basis
        integer :: direction

        if (.not. begin_operation(self, 'mesh_view')) return
        associate (s => self%state)
            if (present(mode)) mode = trim(mesh_modes(s%mesh_view))
            if (present(axis)) axis = s%mesh_layer_axis
            if (present(layer)) layer = s%mesh_layer_index
            if (present(section)) section = trim(section_axes(s%section%mode))
            if (present(percent)) percent = nint(s%section%fraction*100)
            if (present(exact)) exact = s%section%exact
            if (present(positive)) positive = s%section%positive
            if (.not. (present(point) .or. present(normal) .or. present(distance))) return
            call mesh_section_position(s, basis, direction, offset)
            if (present(distance)) distance = offset
            if (present(point)) point = merge(basis%origin + offset*basis%axes(:,3), 0.0_dp, direction > 0)
            if (present(normal)) normal = merge(basis%axes(:,3), 0.0_dp, direction > 0)
        end associate
    end subroutine mesh_view

    subroutine set_mesh_view(self, mode, axis, layer, section, percent, distance, positive, point, normal)
        class(viewport), intent(inout) :: self
        character(*), optional, intent(in) :: mode, section
        integer, optional, intent(in) :: axis, layer, percent
        real(dp), optional, intent(in) :: distance, point(3), normal(3)
        logical, optional, intent(in) :: positive
        type(frame_t), allocatable :: fixed
        real(dp), allocatable :: offset
        integer :: style, direction, position
        logical :: valid, cut
        character(:), allocatable :: error

        if (.not. begin_operation(self, 'set_mesh_view')) return
        associate (s => self%state)
            style = s%mesh_view
            if (present(mode)) style = findloc(mesh_modes, mode, dim=1)-1
            direction = s%section%mode
            position = nint(100*s%section%fraction)
            if (present(percent)) position = percent
            cut = present(section) .or. present(point) .or. present(positive) .or. present(distance) .or. present(percent)
            valid = (present(point) .eqv. present(normal)) .and. .not. (present(section) .and. present(point))
            valid = valid .and. .not. (present(distance) .and. present(percent))
            if (present(axis) .or. present(layer)) valid = valid .and. style == mesh_layer
            if (present(section)) then
                direction = findloc(section_axes, section, dim=1)-1
                if (section == 'face') then
                    allocate(fixed)
                    call selected_mesh_section_frame(s, fixed, error)
                    valid = valid .and. len(error) == 0
                    direction = section_fixed
                end if
            end if
            if (present(point) .and. valid) then
                allocate(fixed)
                call fixed%from_normal(point, normal, valid)
                direction = section_fixed
            end if
            if (direction == 0 .and. (present(positive) .or. present(distance) .or. present(percent))) valid = .false.
            if (.not. valid) then
                error = 'Supply compatible presentation and section settings.'
            else
                if (direction > 0 .and. .not. present(percent)) then
                    if (s%section%exact) offset = s%section%distance
                    if (allocated(fixed)) offset = 0.0_dp
                    if (present(distance)) offset = distance
                end if
                if (present(mode) .or. present(axis) .or. present(layer)) then
                    if (cut) then
                        call set_workspace_mesh_view(s,style,axis,layer,error,direction,position,offset,fixed,positive)
                    else
                        call set_workspace_mesh_view(s,style,axis,layer,error)
                    end if
                else if (cut) then
                    call set_workspace_mesh_section(s,direction,position,error,offset,fixed,positive)
                else
                    return
                end if
            end if
        end associate
        if (len(error)>0) call self%err%set(code=2246, category='viewport', location='set_mesh_view', severity=debug_error, &
            message=error, suggestion='Check the visible volume mesh, layer and section plane.')
    end subroutine set_mesh_view

    !> Settings in the same order as the options editor. Packed sRGB uses -1 for automatic contrast.
    subroutine options(self, keys, values)
        class(viewport), intent(inout) :: self
        character(:), allocatable, intent(out) :: keys(:)
        real(dp), allocatable, intent(out) :: values(:)

        if (.not. begin_operation(self, 'options')) return
        allocate(character(len(view_fields(1)%key)) :: keys(size(view_fields)))
        keys(:) = view_fields%key
        values = self%state%options%value
    end subroutine options

    !> Validate the whole group before applying any setting. Never copy a live view or its jobs.
    subroutine set_options(self, keys, values)
        class(viewport), intent(inout) :: self
        character(*), intent(in) :: keys(:)
        real(dp), intent(in) :: values(:)
        type(view_options_t) :: next
        logical :: seen(size(view_fields)), valid
        integer :: i, field

        if (.not. begin_operation(self, 'set_options')) return
        next = self%state%options
        seen = .false.
        valid = size(keys) == size(values) .and. size(keys) <= size(view_fields)
        if (valid) then
            do i = 1, size(keys)
                field = findloc(view_fields%key, keys(i), dim=1)
                valid = field /= 0
                if (.not. valid) exit
                valid = .not. seen(field) .and. option_valid(field, values(i))
                if (.not. valid) exit
                seen(field) = .true.
                next%value(field) = values(i)
            end do
        end if
        if (.not. valid) then
            call self%err%set(code=2246, category='viewport', location='set_options', severity=debug_error, &
                message='Invalid viewport settings.', suggestion='Supply one valid value for each distinct option name.')
            return
        end if
        if (any(next%value /= self%state%options%value)) call set_view_options(self%state, next)
    end subroutine set_options

    subroutine interaction(self, plane, spacing, snap, constraint, working)
        class(viewport), intent(inout) :: self
        integer, optional, intent(out) :: plane, constraint
        real(dp), optional, intent(out) :: spacing
        character(:), allocatable, optional, intent(out) :: snap
        logical, optional, intent(out) :: working

        if (.not. begin_operation(self, 'interaction')) return
        associate (s => self%state)
            if (present(plane)) plane = s%grid_plane
            if (present(spacing)) spacing = s%grid_spacing
            if (present(snap)) snap = trim(snap_modes(merge(s%snap_target, 1, s%snap_enabled)))
            if (present(constraint)) constraint = s%control_constraint
            if (present(working)) working = s%working_views
        end associate
    end subroutine interaction

    !> Grid plane in the active frame, spacing in model units and control drag constraint.
    subroutine set_interaction(self, plane, spacing, snap, constraint, working)
        class(viewport), intent(inout) :: self
        integer, optional, intent(in) :: plane, constraint
        real(dp), optional, intent(in) :: spacing
        character(*), optional, intent(in) :: snap
        logical, optional, intent(in) :: working
        integer :: mode
        logical :: valid

        if (.not. begin_operation(self, 'set_interaction')) return
        mode = 0
        if (present(snap)) mode = findloc(snap_modes, snap, dim=1)
        valid = .not. present(snap) .or. mode /= 0
        if (present(plane)) valid = valid .and. plane >= 1 .and. plane <= size(grid_plane_names)
        if (present(spacing)) then
            if (.not. finite_input(self, [spacing], 'set_interaction')) return
            valid = valid .and. spacing > 0
        end if
        if (present(constraint)) valid = valid .and. constraint >= 0 .and. constraint <= ubound(control_drag_names,1)
        if (.not. valid) then
            call self%err%set(code=2246, category='viewport', location='set_interaction', severity=debug_error, &
                message='Invalid grid, snap or control constraint.', &
                suggestion='Use a grid plane, positive spacing, off/vertex/closest/grid and constraint 0 to 4.')
            return
        end if
        associate (s => self%state)
            if (present(plane)) call set_grid_plane(s, plane)
            if (present(spacing)) then
                if (spacing /= s%grid_spacing) call set_workspace_grid_spacing(s, spacing)
            end if
            if (present(snap)) then
                if (mode /= merge(s%snap_target, 1, s%snap_enabled)) call invoke_command(s, snap_commands(mode))
            end if
            if (present(constraint)) then
                if (constraint /= s%control_constraint) call invoke_command(s, control_drag_base+constraint)
            end if
            if (present(working)) call set_camera_reference(s, working)
        end associate
    end subroutine set_interaction

    subroutine guides(self, wireframe, edges, face_grid, net, lines, knots, grid, legend, derivative, probe)
        class(viewport), intent(inout) :: self
        logical, optional, intent(out) :: wireframe, edges, face_grid, net, lines, knots, grid, legend, derivative, probe

        if (.not. begin_operation(self, 'guides')) return
        associate (s => self%state)
            if (present(wireframe)) wireframe = s%viewport_style == viewport_wireframe
            if (present(edges)) edges = s%geometry_edges
            if (present(face_grid)) face_grid = s%layers(2)
            if (present(net)) net = s%layers(3)
            if (present(lines)) lines = s%layers(5)
            if (present(knots)) knots = s%physical_knots
            if (present(grid)) grid = s%world_grid
            if (present(legend)) legend = s%basis_legend
            if (present(derivative)) derivative = s%basis_derivative
            if (present(probe)) probe = s%basis_probe_guide
        end associate
    end subroutine guides

    subroutine set_guides(self, wireframe, edges, face_grid, net, lines, knots, grid, legend, derivative, probe)
        class(viewport), intent(inout) :: self
        logical, optional, intent(in) :: wireframe, edges, face_grid, net, lines, knots, grid, legend, derivative, probe

        if (.not. begin_operation(self, 'set_guides')) return
        associate (s => self%state)
            if (present(knots)) then
                if ((knots .neqv. s%physical_knots) .and. .not. s%display%geometry) then
                    call self%err%set(code=2246, category='viewport', location='set_guides', severity=debug_error, &
                        message='Geometry is hidden.', suggestion='Show geometry before changing knot boundaries.')
                    return
                end if
            end if
            if (present(wireframe)) then
                if (wireframe .neqv. (s%viewport_style == viewport_wireframe)) call invoke_command(s, &
                    merge(viewport_style_commands(viewport_wireframe), viewport_style_commands(viewport_shaded), wireframe))
            end if
            if (present(edges)) then
                if (edges .neqv. (s%geometry_edges)) call invoke_command(s, &
                    geometry_edges_command)
            end if
            if (present(face_grid)) then
                if (face_grid .neqv. (s%layers(2))) call invoke_command(s, &
                    viewport_layer_base+1)
            end if
            if (present(net)) then
                if (net .neqv. (s%layers(3))) call invoke_command(s, &
                    viewport_layer_base+2)
            end if
            if (present(lines)) then
                if (lines .neqv. (s%layers(5))) call invoke_command(s, &
                    viewport_layer_base+4)
            end if
            if (present(knots)) then
                if (knots .neqv. (s%physical_knots)) call invoke_command(s, &
                    physical_knots_command)
            end if
            if (present(grid)) then
                if (grid .neqv. (s%world_grid)) call invoke_command(s, &
                    world_grid_command)
            end if
            if (present(legend)) then
                if (legend .neqv. (s%basis_legend)) call invoke_command(s, &
                    basis_legend_command)
            end if
            if (present(derivative)) then
                if (derivative .neqv. (s%basis_derivative)) call invoke_command(s, &
                    merge(basis_derivative_command, basis_functions_command, derivative))
            end if
            if (present(probe)) then
                if (probe .neqv. (s%basis_probe_guide)) call invoke_command(s, &
                    basis_probe_command)
            end if
        end associate
    end subroutine set_guides

    subroutine set_sampling(self, spacing, tolerance, samples, render_samples, adaptive, auto_fps, target_fps, refinement_mib)
        class(viewport), intent(inout) :: self
        real(dp), optional, intent(in) :: spacing, tolerance, target_fps
        integer, optional, intent(in) :: samples, render_samples, refinement_mib
        logical, optional, intent(in) :: adaptive, auto_fps
        type(quality_settings_t) :: next

        if (.not. begin_operation(self, 'set_sampling')) return
        next = self%state%viewport_quality
        if (present(refinement_mib)) next%refinement_mib = refinement_mib
        if (present(spacing)) next%spacing = spacing
        if (present(tolerance)) next%tolerance = tolerance
        if (present(samples)) next%samples = samples
        if (present(render_samples)) next%render_samples = render_samples
        if (present(adaptive)) next%adaptive = adaptive
        if (present(auto_fps)) next%auto_fps = auto_fps
        if (present(target_fps)) next%target_fps = target_fps
        if (.not. next%valid()) then
            call self%err%set(code=2246, category='viewport', location='set_sampling', severity=debug_error, &
                message='Invalid viewport sampling settings.', &
                suggestion='Use positive spacing, tolerance and FPS with valid sample counts and a nonnegative refinement budget.')
            return
        end if
        call set_viewport_quality(self%state, next)
    end subroutine set_sampling

    integer function samples(self)
        class(viewport), intent(in) :: self

        samples = 0
        if (self%ready()) samples = viewport_sample_count(self%state)
    end function samples

    !> Queue one native canvas update. The Qt event loop coalesces requests.
    subroutine draw(self)
        class(viewport), intent(inout) :: self

        if (.not. begin_operation(self, 'draw')) return
        call self%state%surface%update()
    end subroutine draw

    logical function settled(self)
        class(viewport), intent(in) :: self

        settled = .false.
        if (.not. readable(self)) return
        associate(s => self%state)
            if (s%viewport_frame%isNull() .or. s%viewport_frame_is_preview) return
            if (s%surface%boolProperty('studioSceneNeedsPaint') .or. display_refinement_pending(s)) return
            settled = viewport_raster_step(s, [s%surface%width(), s%surface%height()]) == 1
        end associate
    end function settled

    subroutine capture(self, path, max_dimension, linear)
        class(viewport), intent(inout) :: self
        character(*), intent(in) :: path
        integer, optional, intent(in) :: max_dimension
        logical, optional, intent(in) :: linear
        logical :: saved

        if (.not. begin_operation(self, 'capture')) return
        saved = len_trim(path) > 0
        if (present(max_dimension)) saved = saved .and. max_dimension > 0
        if (saved) then
            if (self%render_active()) then
                saved = save_output(self%state, path, max_dimension, linear)
            else
                if (present(linear)) saved = .not. linear
                if (saved) saved = save_viewport_image(self%state, path, max_dimension)
            end if
        end if
        if (.not. saved) call self%err%set(code=2247, category='viewport', location='capture', severity=debug_error, &
            message='Could not save the requested image.', &
            suggestion='Check the path and dimensions. Linear HDR requires a progressive render.')
    end subroutine capture

    !> Native patch feature at a canvas pixel. No hit returns an empty target.
    !> After the view has settled, a direct face pick also returns original CAD parameters.
    function pick(self, x, y, details) result(hit)
        class(viewport), intent(in) :: self
        real(dp), intent(in) :: x, y
        type(selection_target_t) :: hit
        type(ray_hit), optional, intent(out) :: details
        integer :: rank, id, feature, item

        if (present(details)) details = ray_hit()
        if (.not. readable(self) .or. .not. all(ieee_is_finite([x, y]))) return
        call pick_scene_patch(self%state, x, y, rank, id, feature, item, details=details)
        if (id == 0) return
        call hit%patch(rank, id)
        hit%item = item
        hit%feature = feature
    end function pick

    function pick_cell(self, x, y) result(hit)
        class(viewport), intent(in) :: self
        real(dp), intent(in) :: x, y
        type(selection_target_t) :: hit
        integer :: mesh, part, cell, face

        if (.not. readable(self) .or. .not. all(ieee_is_finite([x, y]))) return
        call pick_mesh_cell(self%state, x, y, mesh, part, cell, face)
        call hit%cell(mesh, part, cell, face)
    end function pick_cell

    function pick_control(self, x, y) result(hit)
        class(viewport), intent(in) :: self
        real(dp), intent(in) :: x, y
        type(selection_target_t) :: hit
        integer :: rank, id, point

        if (.not. readable(self) .or. .not. all(ieee_is_finite([x, y]))) return
        if (multipatch_control_scope(self%state)) then
            point = pick_shared_control(self%state, x, y)
            if (point > 0) call hit%shared_control(self%state%selected_multipatch, point)
        else
            call pick_selected_control(self%state, x, y, rank, id, point)
            call hit%control(rank, id, point)
        end if
    end function pick_control

    !> Two pixel positions form a box. Three or more form a lasso.
    function region(self, points) result(targets)
        class(viewport), intent(in) :: self
        real(dp), intent(in) :: points(:, :)
        type(selection_set_t) :: targets
        type(selection_target_t), allocatable :: hits(:)

        if (.not. readable(self)) return
        call collect_viewport_region(self%state, points, merge(area_box, area_lasso, size(points, 2) == 2), hits)
        call move_unique_targets(hits, targets)
    end function region

    function selection(self) result(targets)
        class(viewport), intent(in) :: self
        type(selection_set_t) :: targets
        type(selection_target_t), allocatable :: hits(:)

        if (.not. readable(self)) return
        call selected_targets(self%state, hits)
        call move_unique_targets(hits, targets)
    end function selection

    subroutine select(self, targets)
        class(viewport), intent(inout) :: self
        type(selection_set_t), intent(in) :: targets
        character(:), allocatable :: error

        if (.not. begin_operation(self, 'select')) return
        call select_targets(self%state, targets%items(), selection_replace, error)
        if (len(error) > 0) call self%err%set(code=2248, category='viewport', location='select', severity=debug_error, &
            message=error, suggestion='Inspect the active document and select valid targets.')
    end subroutine select

    !> Read current image settings and orbit. Filter describes the active output.
    subroutine output(self, settings, motion, filter, applied_filter, relative)
        class(viewport), intent(inout) :: self
        type(render_settings), optional, intent(out) :: settings
        type(frame_plan), optional, intent(out) :: motion
        character(:), allocatable, optional, intent(out) :: filter, applied_filter
        logical, optional, intent(out) :: relative

        if (.not. begin_operation(self, 'output')) return
        associate (s => self%state)
            if (present(settings)) settings = s%output_settings
            if (present(relative)) relative = s%orbit_relative
            if (present(motion)) motion = output_motion(s)
            if (present(filter)) filter = output_filter(s)
            if (present(applied_filter)) applied_filter = output_filter(s, applied=.true.)
            if (.not. output_active(s)) return
            associate (job => s%display_cache%lights%output)
                if (present(settings)) settings = job%settings
            end associate
        end associate
    end subroutine output

    ! Configure without reserving a folder, stopping a render or writing a file.
    subroutine set_output(self, settings, motion, bytes, filter)
        class(viewport), intent(inout) :: self
        type(render_settings), intent(in) :: settings
        type(frame_plan), optional, intent(in) :: motion
        integer(int64), optional, intent(out) :: bytes
        integer, optional, intent(in) :: filter
        character(:), allocatable :: error

        if (present(bytes)) bytes = 0
        if (.not. begin_operation(self, 'set_output')) return
        associate (s => self%state)
            call set_output_settings(s, settings, error, motion, bytes, filter=filter)
            if (len(error)>0) then
                call self%err%set(code=2249, category='viewport', location='set_output', severity=debug_error, &
                    message=error, suggestion='Check the settings, frame plan and available resources.')
                return
            end if
            call sync_camera_bar(s,.true.)
        end associate
    end subroutine set_output

    subroutine pause_render(self)
        class(viewport), intent(inout) :: self

        call change_pause(self, .true.)
    end subroutine pause_render

    subroutine resume_render(self)
        class(viewport), intent(inout) :: self

        call change_pause(self, .false.)
    end subroutine resume_render

    subroutine change_pause(self, paused)
        class(viewport), intent(inout) :: self
        logical, intent(in) :: paused
        character(:), allocatable :: error

        if (.not. begin_operation(self, 'change_pause')) return
        call set_output_paused(self%state, paused, error)
        if (len(error) > 0) call self%err%set(code=2249, category='viewport', location='change_pause', &
            severity=debug_error, message=error, suggestion='Start a frame sequence first.')
    end subroutine change_pause

    subroutine start_render(self, settings, motion, folder, filter)
        class(viewport), intent(inout) :: self
        type(render_settings), intent(in) :: settings
        type(frame_plan), optional, intent(in) :: motion
        character(*), optional, intent(in) :: folder
        integer, optional, intent(in) :: filter
        character(:), allocatable :: error

        if (.not. begin_operation(self, 'start_render')) return
        call start_output(self%state, settings, error, motion, folder, filter)
        if (len(error) > 0) call self%err%set(code=2249, category='viewport', location='start_render', &
            severity=debug_error, message=error, suggestion='Check Render settings, layers and available resources.')
    end subroutine start_render

    logical function render_active(self)
        class(viewport), intent(in) :: self

        render_active = .false.
        if (self%ready()) render_active = output_active(self%state)
    end function render_active

    function render_state(self) result(state)
        class(viewport), intent(in) :: self
        character(:), allocatable :: state

        if (self%ready()) then
            state = output_state(self%state)
        else
            state = 'closed'
        end if
    end function render_state

    subroutine stop_render(self)
        class(viewport), intent(inout) :: self

        if (.not. begin_operation(self, 'stop_render')) return
        call stop_output(self%state)
    end subroutine stop_render

end module forcad_studio_viewport

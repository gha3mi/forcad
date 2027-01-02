module test_studio_viewport_api
    use forcad_core, only: rk
    use test_studio_checks, only: check_result, require_result, fail_case, poll_events
    use forunittest, only: unit_tests
    implicit none(type, external)
    private
    integer, parameter, public :: viewport_api_checks = 66
    character(*), parameter :: check_group = 'studio_viewport_api'
    public :: run_viewport_api_tests
    real(rk), allocatable :: reference_nodes(:,:)
    integer, allocatable :: reference_cells(:,:)
    logical :: unchanged

contains

    subroutine inspect_mesh(points,cells,node_offset,cell_offset,revision)
        use, intrinsic :: iso_fortran_env, only: int64
        real(rk), intent(in) :: points(:,:)
        integer, intent(in) :: cells(:,:),node_offset,cell_offset
        integer(int64), intent(in) :: revision

        if(node_offset/=0.or.cell_offset/=0.or.revision<0)return
        if(allocated(reference_nodes))then
            unchanged=all(shape(reference_nodes)==shape(points)).and.all(shape(reference_cells)==shape(cells))
            if(unchanged)unchanged=all(points==reference_nodes).and.all(cells==reference_cells)
        else
            reference_nodes=points
            reference_cells=cells
        end if
    end subroutine inspect_mesh

    ! The worker advances only its private snapshot. The GUI may miss
    ! intermediate repaints, but the recorder must retain its chosen samples.
    subroutine read_gradient(fields,time,available,finished)
        use forcad_core, only: analysis_data
        type(analysis_data), intent(inout) :: fields
        real(rk), intent(out) :: time
        logical, intent(out) :: available,finished
        real(rk) :: i

        i=fields%value(fields%field_id('Gradient'),1,1)+1
        call fields%update_field('Gradient',i+[0,1,1,2])
        time=i**2
        available=.true.
        finished=i>=8
    end subroutine read_gradient

    subroutine run_viewport_api_tests(ut, ti)
        use, intrinsic :: iso_fortran_env, only: int64
        use qt, only: QTemporaryDir, QApplication_processEvents
        use forcad_core, only: volume
        use forcad_render, only: camera_t => camera, render_settings, ray_hit, frame_plan
        use forcad_studio, only: application, document_t => document, viewport, selection_t => selection, &
            target_t => target
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(application) :: app
        type(document_t), pointer :: doc
        type(viewport) :: view
        type(volume) :: block
        type(ray_hit) :: info
        type(target_t) :: patch, mesh, hit, missing
        type(selection_t) :: selected, current, bad
        type(camera_t) :: lens
        type(QTemporaryDir) :: temp
        type(render_settings) :: requested
        character(:), allocatable :: snap, keys(:), filter, applied, direct_state
        real(rk), allocatable :: options(:), restored(:)
        integer :: plane, direction, axis, layer, rendered_samples, raster_step
        type(frame_plan) :: motion
        integer(int64) :: bytes
        real(rk) :: location(3), normal(3), position
        real(rk), allocatable :: probe(:)
        logical :: exact, positive
        real(rk) :: step
        real(rk), parameter :: point(3) = [15.0_rk, 30.0_rk, 5.0_rk]
        real(rk) :: xyz(3), box(2, 2), angles(2), pan(2), zoom, original_scale
        logical :: ok, exists
        character(:), allocatable :: path

        temp = QTemporaryDir()
        if (.not. require_result(ut, ti, check_group, 'Create viewport test directory', &
            temp%isValid())) return
        call app%initialize()
        call app%new_project(temp%path())
        call QApplication_processEvents()
        doc => app%document()
        if (.not. require_result(ut, ti, check_group, 'Get active document', &
            associated(doc))) return
        view = app%view
        call check_result(ut, ti, check_group, 'A public view borrows the active Studio canvas', view%ready())

        call block%box([20.0_rk, 40.0_rk, 5.0_rk], [2, 2, 2])
        call doc%add(block, patch, 'Viewport box')
        call doc%generate_mesh(patch, [2, 2, 1], mesh)
        call app%refresh()
        call QApplication_processEvents()
        call check_result(ut, ti, check_group, 'Refresh publishes the native box and its mesh', &
            app%err%ok .and. doc%err%ok .and. patch%rank == 3 .and. doc%exists(patch) .and. doc%count(3) == 1 .and. mesh%id == 1)

        call view%set_layers(geometry=.true., meshes=.false., render=.false., controls=.false.)
        call view%set_sampling(samples=2, render_samples=4, adaptive=.false., auto_fps=.false.)
        call check_result(ut, ti, check_group, 'The geometry layer uses its own raster quality', &
            all(view%layers() .eqv. [.true., .false., .false., .false.]) .and. view%samples() == 2)
        call view%set_sampling(samples=4, target_fps=0.0_rk)
        call check_result(ut, ti, check_group, 'Bad sampling settings preserve the entire prior configuration', &
            view%err%has_error() .and. view%samples() == 2)

        call view%options(keys, options)
        call view%set_options([character(12)::'mesh_color','snap_px'],[255.0_rk,-1.0_rk])
        ok=view%err%has_error()
        call view%options(keys,restored)
        ok=ok.and.all(restored==options)
        call view%set_options([character(12)::'mesh_color','snap_px'],[-1.0_rk,8.0_rk])
        ok=ok.and.view%err%ok
        call view%set_options(keys,options)
        ok=ok.and.view%err%ok
        call view%options(keys,restored)
        call check_result(ut,ti,check_group,'An invalid last option preserves every value and grouped restore is exact', &
            ok.and.all(restored==options))
        call view%set_interaction(plane=2, spacing=2.5_rk, snap='grid', working=.true.)
        call view%set_interaction(plane=1, spacing=-1.0_rk, snap='off')
        ok = view%err%has_error()
        call view%interaction(plane, step, snap)
        call check_result(ut, ti, check_group, 'A rejected grid update preserves the entire interaction state', &
            ok .and. plane == 2 .and. step == 2.5_rk .and. snap == 'grid')
        call view%set_orientation('normal_to_grid', working=.false.)
        ok = view%err%has_error()
        call view%interaction(working=exists)
        call check_result(ut, ti, check_group, 'Rejecting a World normal preserves the working reference', ok .and. exists)
        call view%set_interaction(plane=1, snap='off', working=.false.)
        call view%set_camera(perspective=.false.)
        call view%set_orientation('top')
        call view%fit()
        call view%draw()
        call QApplication_processEvents()
        lens = view%camera()
        xyz = lens%project(point)
        hit = view%pick(xyz(1), xyz(2))
        call check_result(ut, ti, check_group, 'Render projection and Studio picking agree on the volume face', &
            hit%rank == 3 .and. hit%id == patch%id .and. hit%item > 0)

        box(:, 1) = xyz(:2) + [3.0_rk, -3.0_rk]
        box(:, 2) = xyz(:2) + [-3.0_rk, 3.0_rk]
        current = view%region(box)
        call check_result(ut, ti, check_group, 'The crossing box identifies the volume', current%contains(patch))
        call selected%add(patch)
        call view%select(selected)
        current = view%selection()
        call check_result(ut, ti, check_group, 'Read back exactly the selected targets', current%matches(selected))
        ok = .true.
        do direction=1,3
            call view%set_parameter_view(fixed_axis=direction)
            ok = ok .and. view%err%ok
            call view%set_probe([0.25_rk,0.5_rk,0.75_rk])
            ok = ok .and. view%err%ok
            call view%parameter_view(fixed_axis=axis)
            call view%probe(probe)
            ok = ok .and. axis==direction .and. all(probe==[0.25_rk,0.5_rk,0.75_rk])
        end do
        call check_result(ut,ti,check_group,'Each fixed volume axis retains the normalized three-dimensional probe',ok)
        bad = selected
        call missing%patch(3, 99)
        call bad%add(missing)
        call view%select(bad)
        current = view%selection()
        call check_result(ut, ti, check_group, 'A stale target cannot change a partial selection', view%err%has_error() .and. &
            current%matches(selected))

        call missing%cell(mesh%id,1,4)
        call bad%replace(missing)
        call view%select(bad)
        current=view%selection()
        call check_result(ut, ti, check_group, 'Hidden cell stays in the document and cannot affect selection', &
            doc%exists(missing).and.view%err%has_error().and.current%matches(selected))
        call view%set_layers(controls=.true.)
        lens = view%camera()
        xyz = lens%project([0.0_rk, 0.0_rk, 5.0_rk])
        hit = view%pick_control(xyz(1), xyz(2))
        call check_result(ut, ti, check_group, 'Coincident projected controls pick the nearer control', &
            hit%rank == 3 .and. hit%id == patch%id .and. hit%item == 5)
        call view%set_layers(geometry=.false., meshes=.true., controls=.false.)
        call view%set_mesh_view(mode='layer',axis=2,layer=2)
        ok=view%err%ok
        call view%set_mesh_view(mode='layer',axis=3,layer=2)
        ok=ok.and.view%err%has_error()
        call view%mesh_view(axis=axis,layer=layer)
        call check_result(ut,ti,check_group,'An out-of-range W layer cannot replace a valid V layer', &
            ok.and.axis==2.and.layer==2)
        call view%set_mesh_view(mode='exterior',point=[0.0_rk,0.0_rk,0.0_rk],normal=[0.0_rk,0.0_rk,2.0_rk], &
            distance=2.375_rk,positive=.true.)
        ok=view%err%ok
        call view%set_mesh_view(positive=.false.)
        ok=ok.and.view%err%ok
        call view%mesh_view(point=location,normal=normal,distance=position,exact=exact,positive=positive)
        call check_result(ut,ti,check_group,'Changing the retained side preserves the exact cut', &
            ok.and.exact.and..not.positive.and.position==2.375_rk.and.location(3)==position.and.normal(3)==1)
        call view%set_mesh_view(section='off')
        call check_field_display()
        lens = view%camera()
        xyz = lens%project(point)
        hit = view%pick_cell(xyz(1), xyz(2))
        call settle()
        call selected%clear()
        call selected%add(hit)
        call view%select(selected)
        current = view%selection()
        call check_result(ut, ti, check_group, 'Selecting the fourth hex preserves the settled mesh frame', &
            hit%id == mesh%id .and. hit%part == 1 .and. hit%item == 4 .and. view%err%ok .and. &
            current%matches(selected) .and. view%settled())

        call view%set_camera(perspective=.true., sensor=36.0_rk, focal=18.0_rk)
        lens = view%camera()
        original_scale = lens%scale
        call view%set_camera(fov=lens%field_of_view(36.0_rk, 50.0_rk))
        lens = view%camera()
        call check_result(ut, ti, check_group, 'Studio accepts the Render field of view in radians', &
            view%err%ok .and. abs(lens%scale - original_scale * 50 / 18) < 1.0e-12_rk * original_scale)
        xyz = lens%project(point)
        call view%set_camera(fov=acos(-1.0_rk))
        lens = view%camera()
        call check_result(ut, ti, check_group, 'A field of view of pi preserves the previous camera', &
            view%err%has_error() .and. all(lens%project(point) == xyz))
        hit = view%pick_cell(xyz(1), xyz(2))
        call check_result(ut, ti, check_group, 'Perspective retains the exact off-axis hex identifier', &
            lens%distance > 0 .and. hit%id == mesh%id .and. hit%item == 4)
        call view%set_camera(eye=point, target=point, up=[0.0_rk, 0.0_rk, 1.0_rk])
        lens = view%camera()
        call check_result(ut, ti, check_group, 'An invalid pose leaves the previous projection intact', &
            view%err%has_error() .and. all(lens%project(point) == xyz))

        call view%navigation(angles, zoom, pan)
        call view%orbit(6.0_rk, -3.0_rk)
        call view%pan(2.0_rk, 3.0_rk)
        call view%zoom(1.0_rk)
        lens = view%camera()
        ok = any(lens%project(point) /= xyz)
        call view%set_navigation(angles, zoom, pan)
        lens = view%camera()
        call check_result(ut, ti, check_group, 'Restoring navigation reproduces the projection', ok .and. &
            all(lens%project(point) == xyz))

        call view%set_layers(geometry=.true., meshes=.false., render=.true.)
        path = temp%path()//'/viewport.png'
        call view%capture(path, max_dimension=256)
        inquire(file=path, exist=exists)
        call check_result(ut, ti, check_group, 'Capture uses the active Render layer', view%err%ok .and. exists .and. &
            view%samples() == 4)
        motion=frame_plan(frames=2,numerator=30000,denominator=1001,include_endpoint=.false., &
            axis=[1.0_rk,2.0_rk,3.0_rk],pivot=point,translation=[0.0_rk,1.0_rk,2.0_rk],rotation=1.5_rk)
        call view%set_output(render_settings(samples=1,bounces=0),motion,bytes,filter=2)
        ok=view%err%ok.and.bytes>0
        call view%set_output(render_settings(samples=3),frame_plan(frames=2,numerator=0))
        ok=ok.and.view%err%has_error()
        call view%output(settings=requested,motion=motion,filter=filter,applied_filter=applied)
        call check_result(ut,ti,check_group,'Planning a sequence is atomic and never starts a write', &
            ok.and..not.view%render_active().and.motion%numerator==30000.and.motion%denominator==1001.and. &
            .not.motion%include_endpoint.and.requested%samples==1.and.filter=='temporal'.and.applied=='raw')
        call check_result(ut,ti,check_group,'The camera plan retains its World transform', &
            all(motion%axis==[1,2,3]).and.all(motion%pivot==point).and.all(motion%translation==[0,1,2]).and.motion%rotation==1.5_rk)
        call view%start_render(render_settings(samples=1, bounces=0))
        call view%start_render(render_settings(samples=2, bounces=0), frame_plan(frames=0), temp%path())
        ok = view%err%has_error()
        call view%output(settings=requested)
        call check_result(ut, ti, check_group, 'A rejected sequence leaves the still running with its original settings', &
            ok .and. view%render_active() .and. requested%samples == 1)
        call view%set_output(render_settings(samples=4,bounces=0),motion,bytes)
        ok=view%err%has_error().and.bytes==0
        call view%start_render(render_settings(samples=4,bounces=0))
        ok=ok.and.view%err%has_error()
        call view%output(settings=requested)
        call check_result(ut,ti,check_group,'Reconfiguration and a second start cannot replace active work', &
            ok.and.view%render_active().and.requested%samples==1)
        ok = view%render_active()
        call view%stop_render()
        call check_result(ut, ti, check_group, 'A progressive render starts and stops on the same canvas', ok .and. &
            view%render_state() == 'idle')

        call view%start_render(render_settings(samples=2, bounces=0), frame_plan(frames=2), temp%path())
        call view%pause_render()
        call view%pause_render()
        ok = view%err%ok .and. view%render_state() == 'paused'
        call view%resume_render()
        call view%resume_render()
        call check_result(ut, ti, check_group, 'Repeated pause and resume requests are idempotent', &
            ok .and. view%err%ok .and. view%render_active() .and. view%render_state() /= 'paused')
        call view%stop_render()
        call view%set_nurbs(.true.)
        call settle()
        call view%sampling(rendered_samples=rendered_samples,raster_step=raster_step,nurbs_state=direct_state)
        call check_result(ut,ti,check_group,'Settled sampling reports the rendered frame and exact pick readiness', &
            direct_state=='ready'.and.rendered_samples==4.and.raster_step==1)
        lens=view%camera()
        xyz=lens%project(point)
        hit=view%pick(xyz(1),xyz(2),info)
        call check_result(ut,ti,check_group,'Direct face queries expose original CAD parameters through the public view', &
            info%direct.and.hit%rank==3.and.hit%id==patch%id.and.hit%item==6.and.norm2(info%point-point)<1.0e-8_rk)
        call view%set_nurbs(.false.)
        call check_saved_view()
        nullify(doc)
        call check_annulus()
        call mixed()
        call app%close()
        call view%draw()
        call check_result(ut, ti, check_group, 'Closing the application invalidates copied views', .not. view%ready() .and. &
            view%err%has_error())
        call check_preferences_on_restart()
        call temp%delete()

    contains
        subroutine check_preferences_on_restart()
            real(rk) :: fps
            integer :: samples

            call app%initialize(remember_workspace=.true.)
            call app%new_project(temp%path())
            call app%view%set_sampling(samples=8,target_fps=39.0_rk)
            call app%view%set_options([character(16)::'background_top','snap_px'],[255.0_rk,21.0_rk])
            call app%show_home()
            call app%close()
            call app%initialize(remember_workspace=.true.)
            call app%new_project(temp%path())
            call app%view%options(keys,restored)
            call app%view%sampling(samples=samples,target_fps=fps)
            call check_result(ut,ti,check_group,'Closing from Home retains user controls across restarts', &
                fps==39.and.restored(findloc(keys,'snap_px',dim=1))==21)
            call check_result(ut,ti,check_group,'A fresh Studio session does not inherit the previous project appearance', &
                samples==2.and.restored(findloc(keys,'background_top',dim=1))/=255)
            call app%close()
        end subroutine check_preferences_on_restart

        ! Probe a line and a quad in the same scene, switching the active field.
        subroutine mixed()
            use forcad_core, only: curve, surface
            type(curve) :: line
            type(surface) :: panel
            type(target_t) :: owner, wire, grid
            real(rk) :: value
            logical :: found

            call app%new_project(temp%path())
            doc => app%document()
            call line%define(points=reshape([0,2,3,3,0,0]*0.5_rk,[2,3]))
            call doc%add(line, owner, 'Bar')
            call doc%generate_mesh(owner, [2], wire)
            call doc%add_field(wire, 'Tension', 'node', [0,5,10]*1.0_rk)
            call panel%rectangle([1.0_rk,1.0_rk],[2,2])
            call doc%add(panel, owner, 'Panel')
            call doc%generate_mesh(owner, [1,1], grid)
            call doc%add_field(grid, 'Gradient', 'node', [0,1,1,2]*1.0_rk)
            call app%refresh()
            view = app%view
            call view%set_layers(geometry=.false., meshes=.true., render=.false., controls=.false.)
            call view%set_orientation('top')
            call view%fit()
            call view%set_field_view(wire, 'Tension')
            call settle()
            lens = view%camera()
            xyz = lens%project([0.25_rk,1.5_rk,0.0_rk])
            call view%probe_field(xyz(1), xyz(2), value, found)
            call check_result(ut, ti, check_group, 'A mesh segment probes between adjacent nodal values', &
                found .and. abs(value-2.5_rk) < 1.0e-9_rk)
            call view%set_field_view(grid, 'Gradient')
            call settle()
            xyz = lens%project([0.25_rk,0.25_rk,0.0_rk])
            call view%probe_field(xyz(1), xyz(2), value, found)
            call check_result(ut, ti, check_group, 'A surface result uses the native quad interpolation', &
                found .and. abs(value-0.5_rk) < 1.0e-9_rk)
            call feed(grid)
            call app%save_as(temp%path()//'/field-results.fcad')
            nullify(doc)
        end subroutine mixed

        subroutine feed(grid)
            use forcad_core, only: analysis_data
            type(target_t), intent(in) :: grid
            type(analysis_data) :: data
            integer(int64) :: rev,before,recorded,started
            integer :: count,k
            real(rk) :: lower,upper,t,value
            logical :: live,playing,found,accepted,following

            call doc%analysis(grid,data,rev,snapshot=.true.)
            before=doc%revision()
            call app%connect_results(grid,read_gradient,rev+1)
            call check_result(ut,ti,check_group,'Stale mesh revisions cannot start a live reader',app%err%has_error())
            call app%connect_results(grid,read_gradient,rev,capacity=3,interval=2,stride=2)
            accepted=app%err%ok
            call view%follow_results(.false.)
            call view%playback(live=live,follow=following)
            call check_result(ut,ti,check_group,'Pausing follow leaves the reader active',accepted.and.live.and..not.following)
            call view%follow_results(.true.)
            started=0
            do while(poll_events(started))
                call view%playback(steps=count,live=live)
                if(.not.live)exit
            end do
            recorded=doc%revision()
            call check_result(ut,ti,check_group,'The live recorder keeps one bounded sequence', &
                view%err%ok.and..not.live.and.count==3.and.before/=recorded)
            call doc%analysis(grid,data)
            call check_result(ut,ti,check_group,'Recording stride is independent of viewport timing', &
                all([data%step_time(1),data%step_time(2),data%step_time(3)]==[9,25,49]).and. &
                data%value(data%field_id('Gradient'),1,1)==7)
            call view%set_time(17.0_rk,interpolate=.true.,global_range=.true.)
            accepted=view%err%ok
            call view%field_view(lower=lower,upper=upper)
            call view%probe_field(xyz(1),xyz(2),value,found)
            call check_result(ut,ti,check_group,'An interpolated viewport probe uses the recorded global range', &
                accepted.and.found.and.abs(value-4.5_rk)<1e-9_rk.and.lower==3.and.upper==9)
            call view%set_step(4)
            accepted=view%err%has_error()
            call view%playback(step=k,time=t)
            call check_result(ut,ti,check_group,'A rejected seek preserves the last valid time',accepted.and.k==1.and.t==17)
            call view%play(speed=2.0_rk,loop=.true.)
            call view%pause()
            call view%playback(playing=playing)
            call check_result(ut,ti,check_group,'Pause preserves the current result',view%err%ok.and..not.playing)
            call view%play(speed=1.0e6_rk,loop=.false.)
            started=0
            do while(poll_events(started))
                call view%playback(step=k,playing=playing)
                if(.not.playing)exit
            end do
            call check_result(ut,ti,check_group,'Late playback presents the final sample and stops', &
                view%err%ok.and..not.playing.and.k==3)
            call check_result(ut,ti,check_group,'Playback and scrubbing do not edit the document',doc%revision()==recorded)
            call doc%undo()
            call doc%analysis(grid,data)
            call check_result(ut,ti,check_group,'One Undo removes a recording and restores the static field', &
                data%step_count()==0.and.data%value(1,1,1)==0)
        end subroutine feed

        subroutine check_field_display()
            type(target_t) :: owner, displayed
            real(rk), allocatable :: displacement(:, :)
            real(rk) :: value, lower, upper
            character(:), allocatable :: name, palette, units
            logical :: found, automatic, accepted

            call doc%visit_mesh(mesh, inspect_mesh)
            if (.not. require_result(ut, ti, check_group, 'Read native mesh nodes and cells for plotting', &
                doc%err%ok .and. allocated(reference_nodes) .and. allocated(reference_cells))) return
            allocate(displacement(size(reference_nodes, 1), 3), source=0.0_rk)
            displacement(:, 1) = 2.5_rk
            call doc%add_field(mesh, 'Shift', 'node', displacement)
            call doc%add_field(mesh, 'Phase', 'cell', [4, 3, 2, 1]*1.0_rk)
            call doc%add_field(mesh, 'X plus Z', 'node', reference_nodes(:, 1) + reference_nodes(:, 3), unit='mm')
            call doc%add_field(patch, 'Spline X', 'coefficient', [0, 20, 0, 20, 0, 20, 0, 20]*1.0_rk)
            call app%refresh()
            call view%set_layers(geometry=.true., meshes=.false.)
            call view%set_field_view(mesh, 'X plus Z', palette='viridis', lower=0.0_rk, upper=10.0_rk)
            accepted = view%err%ok
            call view%set_field_view(mesh, 'X plus Z', palette='missing-palette')
            accepted = accepted .and. view%err%has_error()
            call view%draw()
            call settle()
            call view%field_view(owner, name, palette=palette, lower=lower, upper=upper, units=units, automatic=automatic)
            lens = view%camera()
            xyz = lens%project(point)
            call view%probe_field(xyz(1), xyz(2), value, found)
            call check_result(ut, ti, check_group, 'A refused palette keeps the range and the unclipped nodal probe', &
                accepted .and. found .and. owner%is_mesh() .and. owner%id == mesh%id .and. units == 'mm' .and. &
                name == 'X plus Z' .and. palette == 'viridis' .and. .not. automatic .and. &
                lower == 0 .and. upper == 10 .and. abs(value-20) < 1.0e-9_rk)

            call view%set_mesh_view(mode='exterior', point=[0, 0, 0]*1.0_rk, normal=[0, 0, 1]*1.0_rk, &
                distance=2.375_rk, positive=.false.)
            call view%draw()
            call settle()
            call view%probe_field(xyz(1), xyz(2), value, found)
            call check_result(ut, ti, check_group, 'A cut samples physical edge fractions before color mapping', &
                found .and. abs(value-17.375_rk) < 1.0e-9_rk)
            call view%set_field_view(mesh, 'Phase')
            call view%draw()
            call settle()
            call view%probe_field(xyz(1), xyz(2), value, found)
            call check_result(ut, ti, check_group, 'The same section preserves the owner cell value', found .and. value == 1)

            call view%set_mesh_view(section='off')
            call view%set_field_view(mesh, 'X plus Z', deformation='Shift', scale=2.0_rk)
            call view%draw()
            call settle()
            xyz = lens%project([18, 30, 5]*1.0_rk)
            hit = view%pick_cell(xyz(1), xyz(2))
            call view%probe_field(xyz(1), xyz(2), value, found)
            unchanged = .false.
            call doc%visit_mesh(mesh, inspect_mesh)
            call check_result(ut, ti, check_group, 'Deformation moves the probe and pick without changing the model', &
                found .and. abs(value-18) < 1.0e-9_rk .and. hit%item == 4 .and. &
                doc%err%ok .and. unchanged)
            deallocate(reference_nodes, reference_cells)

            call view%set_field_view(patch, 'Spline X', mesh=mesh)
            accepted = view%err%ok
            call view%draw()
            call settle()
            call view%field_view(owner, name, mesh=displayed)
            xyz = lens%project(point)
            call view%probe_field(xyz(1), xyz(2), value, found)
            call check_result(ut, ti, check_group, 'An IGA result uses its patch and the existing display mesh', &
                accepted .and. found .and. abs(value-15) < 1.0e-9_rk .and. name == 'Spline X' .and. &
                owner%rank == 3 .and. owner%id == patch%id .and. displayed%is_mesh() .and. displayed%id == mesh%id)
            call view%set_field_view(mesh, '')
            call view%field_view(name=name)
            call view%probe_field(xyz(1), xyz(2), value, found)
            call check_result(ut, ti, check_group, 'Clearing the result clears the displayed probe', &
                view%err%ok .and. len(name) == 0 .and. .not. found)
            call view%set_layers(geometry=.false., meshes=.true., controls=.false.)
        end subroutine check_field_display

        subroutine check_saved_view()
            type(document_t), target :: standalone
            real(rk) :: expected_angles(2), expected_pan(2), expected_zoom, fps
            integer :: samples, render_samples, limit
            logical :: auto, adaptive
            character(:), allocatable :: copy, saved, repeated
            integer :: unit, n, total

            path=temp%path()//'/viewport.fcad'
            copy=temp%path()//'/copy.fcad'
            call view%set_options([character(16)::'background_top','snap_px'],[255.0_rk,8.0_rk])
            call view%set_sampling(spacing=3.0_rk,samples=4,render_samples=8,adaptive=.false.,target_fps=42.0_rk)
            call view%set_interaction(plane=2,spacing=2.5_rk,working=.true.)
            call view%set_layers(geometry=.false.,meshes=.true.,render=.false.,controls=.false.)
            call view%set_mesh_view(mode='layer',axis=2,layer=2)
            call view%orbit(6.0_rk,-3.0_rk)
            call view%pan(5.0_rk,7.0_rk)
            call view%navigation(expected_angles,expected_zoom,expected_pan)
            call app%save_as(path)
            if (app%err%has_error()) then
                call fail_case(ut,ti,check_group,app%err%get_message())
                return
            end if
            ! The active document API and the GUI must serialize the same view.
            open(newunit=unit,file=path,status='old',access='stream',form='unformatted',action='read')
            inquire(unit,size=n)
            allocate(character(n)::saved)
            read(unit)saved
            close(unit)
            call view%set_options(['snap_px'],[17.0_rk])
            call view%set_sampling(auto_fps=.true.,target_fps=51.0_rk,refinement_mib=80)
            call doc%save()
            if(doc%err%has_error())then
                call fail_case(ut,ti,check_group,doc%err%get_message())
                return
            end if
            open(newunit=unit,file=path,status='old',access='stream',form='unformatted',action='read')
            inquire(unit,size=total)
            allocate(character(total)::repeated)
            read(unit)repeated
            close(unit)
            call check_result(ut,ti,check_group,'Personal preferences do not change a single byte in the project', &
                n==total.and.saved==repeated)
            nullify(doc)
            call app%new_project(temp%path())
            call view%options(keys,restored)
            call view%sampling(samples=samples,target_fps=fps)
            call check_result(ut,ti,check_group,'A new tab starts with default appearance and the same user controls', &
                app%err%ok.and.samples==2.and.fps==51.and.restored(findloc(keys,'snap_px',dim=1))==17.and. &
                restored(findloc(keys,'background_top',dim=1))/=255)
            call view%set_options(['snap_px'],[12.0_rk])
            call view%set_sampling(auto_fps=.true.,target_fps=48.0_rk,refinement_mib=96)
            call app%activate_project(1)
            call view%options(keys,restored)
            call check_result(ut,ti,check_group,'Switching tabs restores the project colors with the latest snap radius', &
                app%err%ok.and.restored(findloc(keys,'snap_px',dim=1))==12.and. &
                restored(findloc(keys,'background_top',dim=1))==255)
            call app%close_project(1)
            call standalone%open(path)
            call standalone%save(copy)
            call app%open(copy)
            if (.not.require_result(ut,ti,check_group,'Reopen a project after a standalone save', &
                standalone%err%ok.and.app%err%ok)) return
            call view%options(keys,restored)
            call view%sampling(spacing=step,samples=samples,render_samples=render_samples,adaptive=adaptive, &
                auto_fps=auto,target_fps=fps,refinement_mib=limit)
            call check_result(ut,ti,check_group,'Project sampling and colors travel without local performance settings', &
                step==3.and.samples==4.and.render_samples==8.and..not.adaptive.and.fps==48.and.auto.and.limit==96.and. &
                restored(findloc(keys,'background_top',dim=1))==255.and.restored(findloc(keys,'snap_px',dim=1))==12)
            call view%navigation(angles,zoom,pan)
            call view%interaction(plane,step,working=exists)
            lens=view%camera()
            call check_result(ut,ti,check_group,'Opening a project restores its camera, working grid and pan without a fit', &
                all(abs(angles-expected_angles)<1e-10_rk).and.all(abs(pan-expected_pan)<1e-10_rk).and. &
                zoom==expected_zoom.and.plane==2.and.step==2.5_rk.and.exists.and.lens%distance>0)
            call view%mesh_view(axis=axis,layer=layer)
            call check_result(ut,ti,check_group,'Mesh display and slice selection survive reopening', &
                axis==2.and.layer==2.and.all(view%layers().eqv.[.false.,.true.,.false.,.false.]))
            call view%set_sampling(auto_fps=.false.,refinement_mib=0)
        end subroutine check_saved_view

        subroutine check_annulus()
            type(document_t), target :: project
            type(volume) :: part
            type(target_t) :: solid, grid
            real(rk), parameter :: top(3) = [0.0_rk, 1.5_rk, 3.0_rk]
            real(rk) :: initial, measured
            logical :: reversed

            path = temp%path()//'/annulus.fcad'
            call project%initialize(temp%path())
            call project%set_units(model='m')
            call part%ring([0, 0, 0]*1.0_rk, 1.0_rk, 2.0_rk, 3.0_rk)
            call project%add(part, solid, 'Annulus')
            call project%generate_mesh(solid, [24, 2, 3], grid)
            call project%measure(solid, initial)
            call project%save(path)
            call app%open(path)
            doc => app%document()
            if (.not. require_result(ut, ti, check_group, 'Reopen the annulus and its hex mesh in a new tab', &
                project%err%ok .and. app%err%ok .and. associated(doc))) return
            call doc%measure(solid, measured, reversed)
            call check_result(ut, ti, check_group, 'Unsigned annulus volume, reversed orientation and mesh survive reopen', &
                doc%err%ok .and. reversed .and. abs(measured-9*acos(-1.0_rk)) < 1e-10_rk .and. &
                abs(measured-initial) < 1e-10_rk .and. doc%exists(grid))
            view = app%view
            call view%set_layers(geometry=.true., meshes=.false., render=.false., controls=.false.)
            call view%set_camera(perspective=.false.)
            call view%set_orientation('top')
            call view%fit()
            call view%set_nurbs(.true.)
            call view%draw()
            call settle()
            lens = view%camera()
            xyz = lens%project(top)
            hit = view%pick(xyz(1), xyz(2), info)
            call check_result(ut, ti, check_group, 'Annulus top pick has its original face, point and volume ID', &
                info%direct .and. hit%rank==3 .and. hit%id==solid%id .and. hit%item==6 .and. norm2(info%point-top)<1e-8_rk)
            xyz = lens%project([0.0_rk, 0.0_rk, 3.0_rk])
            hit = view%pick(xyz(1), xyz(2), info)
            call check_result(ut, ti, check_group, 'Picking the axial hole is a resolved miss', &
                hit%category == 0 .and. hit%id == 0 .and. .not. info%unresolved)
            call view%set_nurbs(.false.)
            nullify(doc)
        end subroutine check_annulus

        subroutine settle()
            integer(int64) :: started

            started = 0
            do while (poll_events(started))
                if (view%settled()) exit
            end do
        end subroutine settle
    end subroutine run_viewport_api_tests

end module test_studio_viewport_api

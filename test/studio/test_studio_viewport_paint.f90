module test_studio_viewport_paint
    use test_studio_checks, only: require_result, setup_failed
    use forcad_studio_commands, only: viewport_shaded
    use forcad_studio_view_options, only: opt_orbit, opt_top, view_fields, personal_options, project_options
    use forcad_studio_state, only: studio_t, initialize_state, viewport_workload_t
    use qt, only: QtfWidget, QScrollArea, QScrollBar, QTimer, QImage, QColor, QPainter, QApplication_processEvents, &
        QThread_msleep, QMainWindow, QTabWidget
    use forcad_studio_patch, only: studio_native_patch
    use forunittest, only: unit_tests
    use, intrinsic :: iso_fortran_env, only: int8, int64
    use forcad_studio_viewport_camera, only: settle_camera_frame, prepare_camera
    use forcad_studio_refinement, only: watch_panel_scroll, refined_frame_ready, connect_display_refinement, &
        request_display_refinement, finish_display_refinement, display_grid_current
    use, intrinsic :: iso_c_binding, only: c_double
    use forcad_studio_sampling_policy, only: quality_settings_t
    use forcad_studio_preferences, only: workspace_preferences_t, read_preferences, write_preferences
    use qt_core_classes, only: QSettings
    use forcad_studio_viewport_depth, only: viewport_depth_t
    use forcad_render, only: camera_t => camera, texture_t => texture
    use forcad_core, only: rk, curve_t => curve
    use forcad_studio_scene, only: refresh_studio_scene
    use forcad_studio_live_viewport, only: paint_live_viewport
    implicit none(type, external)
    private

    public :: check_personal_preferences, check_viewport_pixels, check_camera_settle, check_panel_scroll, &
        check_refinement_batches, check_edge_bands

    character(*), parameter :: check_group = 'studio_viewport_paint'

contains

    subroutine check_personal_preferences(ut, ti, path)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: path
        type(workspace_preferences_t) :: prefs, loaded
        type(QSettings) :: settings
        logical :: restored, clean
        integer :: owners(size(view_fields))

        owners=0
        owners(personal_options)=owners(personal_options)+1
        owners(project_options)=owners(project_options)+1
        call ut%test(ti)%check(name="Each viewport option has one owner", group=check_group, &
            res=all(owners==1), expected=.true.)
        ti=ti+1

        settings=QSettings(path)
        call settings%setValue('assistant/ask-before-studio-edits',.true.)
        call settings%setValue('workspace-v1/viewport-style',2)
        call settings%delete()
        prefs%options%value(opt_orbit) = 0.125_c_double
        prefs%options%value(opt_top) = int(z'112233')
        prefs%viewport_quality%spacing = 2.25_c_double
        prefs%viewport_quality%tolerance = 0.075_c_double
        prefs%viewport_quality%samples = 8
        prefs%viewport_quality%render_samples = 16
        prefs%viewport_quality%target_fps = 45.0_c_double
        prefs%viewport_quality%auto_fps = .true.
        prefs%viewport_quality%adaptive = .false.
        call write_preferences(prefs, path)
        call read_preferences(loaded, restored, path)
        settings=QSettings(path)
        clean=settings%boolValue('assistant/ask-before-studio-edits',.false.)
        call settings%beginGroup('workspace-v1')
        clean=clean.and..not.settings%contains('viewport-style').and..not.settings%contains('samples')
        clean=clean.and..not.settings%contains('viewport/'//trim(view_fields(opt_top)%key))
        call settings%delete()
        call ut%test(ti)%check(name="Writing preferences removes project keys and preserves Assistant settings", &
            group=check_group,res=clean.and.loaded%options%value(opt_top)==view_fields(opt_top)%initial.and. &
            loaded%viewport_quality%samples/=8.and.loaded%viewport_quality%render_samples/=16,expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name="Personal controls survive a settings round trip",group=check_group, &
            res=restored.and.loaded%options%value(opt_orbit)==0.125_c_double.and. &
            loaded%viewport_quality%target_fps==45.0_c_double.and.loaded%viewport_quality%auto_fps,expected=.true.)
        ti=ti+1
    end subroutine check_personal_preferences

    subroutine check_viewport_pixels(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(viewport_depth_t) :: buffer
        type(QImage) :: image
        type(QPainter) :: painter
        type(QColor) :: pixel
        real(c_double) :: quad(3,4)
        integer :: samples, edge_alpha(2)
        logical :: opaque, translucent

        opaque = .true.
        translucent = .true.
        do samples = 1, 2
            call buffer%initialize(16, 8, multisample=samples==2)
            quad(1,:) = [2.6_c_double, 7.0_c_double, 7.0_c_double, 2.6_c_double]
            quad(2,:) = [1, 1, 6, 6]
            quad(3,:) = 1
            call buffer%flat_quad(quad, [255.0_c_double, 0.0_c_double, 0.0_c_double], 128)
            quad(1,:) = quad(1,:) + 7
            call buffer%flat_quad(quad, [17.0_c_double, 90.0_c_double, 201.0_c_double], 255)
            image = QImage(16, 8)
            call image%fill(QColor(0, 0, 0, 0))
            painter = QPainter(image)
            call buffer%paint(painter)
            call painter%end()
            pixel = image%pixelColor(11, 3)
            opaque = opaque .and. all([pixel%r,pixel%g,pixel%b,pixel%a]==[17,90,201,255])
            pixel = image%pixelColor(4, 3)
            translucent = translucent .and. all([pixel%r,pixel%g,pixel%b,pixel%a]==[255,0,0,128])
            pixel = image%pixelColor(8, 3)
            translucent = translucent .and. pixel%a==0
            pixel = image%pixelColor(2, 3)
            edge_alpha(samples) = pixel%a
            call image%delete()
        end do
        call ut%test(ti)%check(name="Viewport preserves opaque RGB channels", group=check_group, &
            res=opaque, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Viewport preserves translucency and empty pixels", group=check_group, &
            res=translucent, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Viewport resolves partial coverage at a translucent edge", group=check_group, &
            res=all(edge_alpha==[0,64]), expected=.true.)
        ti = ti + 1
        call check_sample_bounds(ut,ti)
        call check_mapped_opacity(ut,ti)
    end subroutine check_viewport_pixels

    subroutine check_mapped_opacity(ut,ti)
        use forcad_studio_viewport_geometry, only: paint_viewport_geometry
        use forcad_studio_viewport_scene, only: projected_patch
        use forcad_studio_viewport_mesh, only: projected_mesh_part
        use forcad_studio_textures, only: intern_texture
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t) :: s
        type(projected_patch) :: face(1),layers(3)
        type(projected_mesh_part) :: parts(0)
        type(camera_t) :: camera
        type(texture_t) :: tile
        type(QPainter) :: painter
        type(QImage) :: image
        type(QColor) :: pixel
        character(:),allocatable :: error
        integer :: i,alpha(0:2),reflection(2),layer_alpha(3)
        integer(int64) :: quads,layer_quads

        call initialize_state(s)
        s%viewport_style=viewport_shaded
        s%geometry_edges=.false.
        associate(scene=>s%document%scene,p=>face(1))
            if(allocated(scene%catalog(2)%entries))deallocate(scene%catalog(2)%entries)
            allocate(scene%catalog(2)%entries(3),scene%library%items(1))
            scene%catalog(2)%entries(1)%material_id=1
            associate(finish=>scene%library%items(1))
                finish%name='Layer'
                finish%value%rgb=255
                allocate(tile%pixels(1,1),source=int(z'800000'))
                call intern_texture(scene%textures,tile,finish%texture,error)
                if (setup_failed(ut, ti, check_group, error)) return
                finish%detail%channel(3)=1
                finish%detail%albedo=.false.
                p%material=finish%value
            end associate
            ! A fully opaque base must still route mapped alpha through the sorted pass.
            p%kind=2
            p%variant=1
            p%counts=[2,2,1]
            p%source_counts=p%counts
            p%selected=.false.
            p%selection_marked=.false.
            p%group_member=.false.
            p%feature=0
            p%feature_number=0
            p%is_point=.false.
            allocate(p%points(3,4))
            p%points(1,:)=[2,14,2,14]
            p%points(2,:)=[2,2,14,14]
            p%points(3,:)=1
            image=QImage(16,16)
            do i=0,2
                s%display%render=i>0
                scene%light%hdr=i==2
                call image%fill(QColor(0,0,0,0))
                painter=QPainter(image)
                call paint_viewport_geometry(painter,s,camera,face,parts,16,16,display_quads=quads)
                call painter%end()
                pixel=image%pixelColor(8,8)
                alpha(i)=pixel%a
            end do
            ! A live surface in front of the mirror is absent from the primary
            ! draw list. Moving it outside the reflected path leaves a dark sky.
            scene%library%items(1)%texture=0
            scene%library%items(1)%detail%channel=0
            scene%library%items(1)%detail%albedo=.true.
            scene%library%items(1)%detail%reflection=1
            s%tool%kind=2
            s%tool%grid%counts=[2,2,1]
            s%tool%grid%points=p%points
            s%tool%grid%points(2,:)=-p%points(2,:)
            s%tool%grid%points(3,:)=3
            do i=1,2
                call image%fill(QColor(0,0,0,0))
                painter=QPainter(image)
                call paint_viewport_geometry(painter,s,camera,face,parts,16,16,display_quads=quads)
                call painter%end()
                pixel=image%pixelColor(8,8)
                reflection(i)=pixel%r+pixel%g+pixel%b
                s%tool%grid%points(1,:)=s%tool%grid%points(1,:)+30
            end do
            call image%delete()

            ! The opaque grid between translucent faces has no vertex color slot.
            s%viewport_quality=quality_settings_t(samples=1,render_samples=1,adaptive=.false.)
            scene%library%items(1)%detail%reflection=0
            do i=1,3
                layers(i)=p
                layers(i)%variant=i
                layers(i)%points(1,:)=p%points(1,:)+16*(i-1)
                layers(i)%opaque=i==2
                layers(i)%material%opacity=merge(255,64*i,i==2)
            end do
            image=QImage(48,16)
            call image%fill(QColor(0,0,0,0))
            painter=QPainter(image)
            call paint_viewport_geometry(painter,s,camera,layers,parts,48,16,display_quads=layer_quads)
            call painter%end()
            do i=1,3
                pixel=image%pixelColor(8+16*(i-1),8)
                layer_alpha(i)=pixel%a
            end do
            call image%delete()
        end associate
        call ut%test(ti)%check(name='Navigation preserves sparse opacity around an opaque grid', &
            group=check_group,res=all(layer_alpha==[64,255,192]).and.layer_quads==3,expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name='Standard and HDR rendering apply mapped opacity once', &
            group=check_group,res=alpha(0)==255.and.all(alpha(1:)==128).and.quads==1,expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name='Mirror tracks a live face even without a shadow light', &
            group=check_group,res=reflection(1)>0.and.reflection(2)==0,expected=.true.)
        ti=ti+1
    end subroutine check_mapped_opacity

    subroutine check_sample_bounds(ut,ti)
        use forcad_studio_viewport_camera,only: viewport_quad_intersects
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(viewport_depth_t) :: buffer
        type(camera_t) :: camera
        real(c_double),parameter :: clip(4)=[0,0,320,240]
        real(c_double) :: quad(3,4),offset,x,y
        integer :: samples,step,i
        logical :: ok

        ok=.true.
        do samples=1,2
            do step=1,3
                call buffer%initialize(19,15,7,11,multisample=samples==2,pixel_step=step)
                do i=1,samples
                    offset=0.5_c_double
                    if(samples==2)offset=0.25_c_double+0.5_c_double*(i-1)
                    x=7+(1+offset)*step
                    y=11+(2+offset)*step
                    quad(1,:)=[x,x+0.05_c_double,x+0.05_c_double,x]
                    quad(2,:)=[y-0.05_c_double,y-0.05_c_double,y,y]
                    quad(3,:)=0
                    ok=ok.and.buffer%may_cover(quad)
                    quad(1,:)=quad(1,:)+0.1_c_double
                    ok=ok.and..not.buffer%may_cover(quad)
                    quad(1,:)=x
                    quad(2,:)=quad(2,:)-0.1_c_double
                    ok=ok.and..not.buffer%may_cover(quad)
                end do
            end do
        end do
        call ut%test(ti)%check(name='Shifted and scaled grids retain subpixel sample boundaries', &
            group=check_group,res=ok,expected=.true.)
        ti=ti+1

        camera%screen=[160,120]
        camera%distance=10
        camera%near=2
        do i=1,2
            x=merge(240,10,i==1)
            quad(:,1)=camera%project_view([x,-5.0_c_double,0.0_c_double])
            quad(:,2)=camera%project_view([x, 5.0_c_double,0.0_c_double])
            quad(:,3)=camera%project_view([x, 5.0_c_double,12.0_c_double])
            quad(:,4)=camera%project_view([x,-5.0_c_double,12.0_c_double])
            if(i==1)ok=.not.viewport_quad_intersects(camera,quad,[1,2,3,4],clip)
            if(i==2)ok=ok.and.viewport_quad_intersects(camera,quad,[1,2,3,4],clip)
        end do
        call ut%test(ti)%check(name='Near clipping keeps visible mesh and CAD face crossings', &
            group=check_group,res=ok,expected=.true.)
        ti=ti+1
    end subroutine check_sample_bounds

    subroutine check_camera_settle(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t) :: studio

        type(camera_t) :: camera
        type(QImage) :: image
        type(QPainter) :: painter
        type(QColor) :: pixel
        type(viewport_workload_t) :: workload
        logical :: ok,empty
        integer :: x,y,i

        call initialize_state(studio)
        studio%surface%QtfWidget = QtfWidget()
        call studio%surface%resize(320,240)
        studio%world_grid=.true.
        ok=.not.prepare_camera(studio,camera)
        if (.not. require_result(ut, ti, check_group, 'Empty grid camera', &
            prepare_camera(studio,camera,empty))) return
        x=nint(camera%screen(1)); y=nint(camera%screen(2))
        image=QImage(320,240)
        call image%fill(QColor(0,0,0))
        painter=QPainter(image)
        studio%tool%kind=3
        studio%tool%grid%counts=[3,2,2]
        allocate(studio%tool%grid%points(3,12))
        do i=0,11
            studio%tool%grid%points(:,i+1)=real([mod(i,3),mod(i/3,2),i/6],c_double)
        end do
        call paint_live_viewport(painter,studio,320.0_c_double,240.0_c_double,workload=workload)
        call ut%test(ti)%check(name='Volume face copies reuse 12 projections for 10 display quads',group=check_group, &
            res=workload%projected_points==12.and.workload%display_quads==10,expected=.true.)
        ti=ti+1
        deallocate(studio%tool%grid%points)
        studio%tool%grid%counts=1
        studio%tool%kind=0
        call painter%end()
        call image%fill(QColor(0,0,0))
        painter=QPainter(image)
        call paint_live_viewport(painter,studio,320.0_c_double,240.0_c_double,workload=workload)
        call painter%end()
        call ut%test(ti)%check(name='Empty frame resets both display counts',group=check_group, &
            res=workload%projected_points==0.and.workload%display_quads==0,expected=.true.)
        ti=ti+1
        pixel=image%pixelColor(x,y)
        ok=ok.and.empty.and.max(pixel%r,pixel%g,pixel%b)>0
        call image%delete()
        call ut%test(ti)%check(name='Empty project shows its working grid without a pickable model',group=check_group,res=ok, &
            expected=.true.)
        ti=ti+1
        call studio%surface%setProperty('studioSceneNeedsPaint', .false.)
        call settle_camera_frame(studio)
        call ut%test(ti)%check(name="Settling a full-quality camera frame reuses it", group=check_group, &
            res=studio%surface%boolProperty('studioSceneNeedsPaint'), expected=.false.)
        ti = ti + 1
        call studio%surface%update()
        call settle_camera_frame(studio)
        call ut%test(ti)%check(name="Settling keeps an unpainted camera change", group=check_group, &
            res=studio%surface%boolProperty('studioSceneNeedsPaint'), expected=.true.)
        ti = ti + 1
        call studio%surface%setProperty('studioSceneNeedsPaint', .false.)
        studio%viewport_frame_is_preview = .true.
        call settle_camera_frame(studio)
        call ut%test(ti)%check(name="Settling a navigation preview requests full quality", group=check_group, &
            res=studio%surface%boolProperty('studioSceneNeedsPaint'), expected=.true.)
        ti = ti + 1
        call studio%surface%delete()
    end subroutine check_camera_settle

    subroutine check_panel_scroll(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target :: studio
        type(QScrollArea) :: panel
        type(QScrollBar) :: bar
        logical :: deferred

        call initialize_state(studio)
        panel = QScrollArea()
        studio%viewport_quality = quality_settings_t(spacing=1.5_rk,tolerance=0.021875_rk,samples=4)
        studio%display_cache%panel_scroll_timer = QTimer(panel)
        studio%display_cache%redraw_requested = .true.
        call watch_panel_scroll(studio, panel)
        bar = panel%verticalScrollBar()
        call bar%setRange(0, 100)
        call bar%setValue(12)
        deferred = .not.refined_frame_ready(studio)
        call studio%display_cache%panel_scroll_timer%stop()
        call ut%test(ti)%check(name="Panel scrolling defers a pending refined frame until idle", &
            group=check_group, res=deferred.and.refined_frame_ready(studio), expected=.true.)
        ti = ti + 1
        call panel%delete()
    end subroutine check_panel_scroll

    subroutine check_refinement_batches(ut, ti)
        use forcad_studio_viewport_scene,only: prepare_display_index,project_scene,projected_patch
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        ! Cover multiple assessment ranges as well as asynchronous sampling batches.
        integer, parameter :: n = 137
        type(studio_t), target :: studio
        type(studio_native_patch) :: members(n)
        type(curve_t) :: curve
        character(16) :: names(n)
        character(:), allocatable :: error
        integer :: i, kind, last, hidden, resolutions(3,n), rank, side
        integer(int64) :: started, now, rate, bytes
        logical :: complete, replaced
        type(camera_t) :: camera
        type(projected_patch),allocatable :: indexed(:),reference(:)

        call initialize_state(studio)
        call curve%define(knots_u=[0,0,0,1,1,1]*1.0_rk, points=reshape([0,1,2,0,2,0]*1.0_rk,[3,2]), degree=2)
        do i=1,n
            write(names(i),'(a,i0)') 'Curve ',i
            allocate(members(i)%geometry,source=curve)
        end do
        resolutions=1
        resolutions(1,:)=2
        call studio%document%patches%publish(members,names,kind,last,error,record=.false.,resolutions=resolutions)
        if (setup_failed(ut, ti, check_group, error)) return
        call refresh_studio_scene(studio%document%scene,studio%document%patches)
        studio%window=QMainWindow()
        studio%widgets%ribbon_tabs=QTabWidget(studio%window)
        studio%surface%QtfWidget=QtfWidget(studio%window)
        call studio%surface%resize(640,480)
        studio%viewport_quality=quality_settings_t(spacing=1.5_rk,tolerance=0.021875_rk,samples=4)
        call connect_display_refinement(studio)
        call request_display_refinement(studio)
        hidden=last-n+1
        replaced=.false.
        call system_clock(started,rate)
        do
            call QApplication_processEvents()
            if(.not.replaced.and.associated(studio%display_cache%batch))then
                studio%document%document_revision=studio%document%document_revision+1
                studio%document%scene%catalog(kind)%entries(hidden)%visible=.false.
                call request_display_refinement(studio)
                replaced=.true.
            end if
            ! A fast frame can be displayed between batches. Wait for the final grid.
            if(studio%display_cache%redraw_requested.and..not.associated(studio%display_cache%batch).and. &
                .not.studio%display_cache%timer%isActive())exit
            call system_clock(now)
            if(now-started>=10*rate)exit
            call QThread_msleep(1)
        end do
        complete=replaced.and.studio%display_cache%redraw_requested.and..not.display_grid_current(studio,kind,hidden)
        do i=hidden+1,last
            if(.not.display_grid_current(studio,kind,i))then
                complete=.false.
                exit
            end if
            associate(entry=>studio%display_cache%ranks(kind)%entries(i))
                complete=complete.and.entry%base(1)==2.and.entry%counts(1)>2.and.entry%error(1)>0.0_c_double
            end associate
        end do
        call ut%test(ti)%check(name="Replacing an active batch refines every visible coarse curve", &
            group=check_group,res=complete,expected=.true.)
        ti=ti+1
        bytes=0
        do rank=1,size(studio%display_cache%ranks)
            if(.not.allocated(studio%display_cache%ranks(rank)%entries))cycle
            associate(entries=>studio%display_cache%ranks(rank)%entries)
                do i=1,size(entries)
                    do side=1,size(entries(i)%grids)
                        if(.not.allocated(entries(i)%grids(side)%points))cycle
                        bytes=bytes+size(entries(i)%grids(side)%points,kind=int64)*(storage_size(0.0_c_double)/8)
                    end do
                end do
            end associate
        end do
        call ut%test(ti)%check(name="Viewport memory counts only installed refinement grids", &
            group=check_group,res=bytes>0.and.studio%display_cache%grid_bytes==bytes,expected=.true.)
        ti=ti+1
        call prepare_display_index(studio)
        if (.not. require_result(ut, ti, check_group, 'Curve display camera', &
            prepare_camera(studio,camera))) return
        call project_scene(studio,camera,reference,clip=[0,0,640,480]*1.0_rk,display=.true.)
        call project_scene(studio,camera,indexed,clip=[0,0,640,480]*1.0_rk,display=.true.,indexed=.true.)
        complete=size(indexed)==size(reference).and.size(reference)>0
        if(complete)complete=all(indexed%variant==reference%variant)
        call ut%test(ti)%check(name='Partial final groups preserve visible patch order', &
            group=check_group,res=complete,expected=.true.)
        ti=ti+1
        call finish_display_refinement(studio)
        call studio%window%delete()
    end subroutine check_refinement_batches

    subroutine check_edge_bands(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(viewport_depth_t) :: buffer
        type(QImage) :: images(2)
        type(QPainter) :: painter
        type(QColor) :: a,b
        real(c_double) :: points(3,4)
        real(c_double), parameter :: ink(3)=[65,145,217]
        integer(int8), parameter :: edges(2,4)=reshape([integer(int8) :: 1,1,0,1,1,0,0,0],[2,4])
        integer :: step,pass,y,x,height,node
        logical :: equal, painted

        points(1,:)=[3,19,4,18]
        points(2,:)=[2,18,19,3]
        points(3,:)=[1,2,2,1]
        equal=.true.
        do step=1,3
            height=(20+step-1)/step
            do pass=1,2
                call buffer%initialize(20,20,multisample=step==1,pixel_step=step)
                call buffer%cover_full_frame()
                if(pass==1)then
                    call buffer%grid_edges(points,edges,[1,2],ink,[180],1.4_c_double,0.0_c_double)
                    call buffer%line(points(:,1),points(:,1),ink,160,1.8_c_double,0.0_c_double)
                    do node=1,size(points,2)-1
                        call buffer%line(points(:,node),points(:,node+1),ink,160,1.8_c_double,0.0_c_double)
                    end do
                else
                    do y=1,height,3
                        call buffer%grid_edges(points,edges,[1,2],ink,[180],1.4_c_double,0.0_c_double,[y,y+2])
                        call buffer%polyline(points(:,:1),ink,160,1.8_c_double,0.0_c_double,[y,y+2])
                        call buffer%polyline(points,ink,160,1.8_c_double,0.0_c_double,[y,y+2])
                    end do
                end if
                images(pass)=QImage(20,20)
                call images(pass)%fill(QColor(0,0,0,0))
                painter=QPainter(images(pass))
                call buffer%paint(painter)
                call painter%end()
            end do
            painted=.false.
            do y=0,19
                do x=0,19
                    a=images(1)%pixelColor(x,y)
                    b=images(2)%pixelColor(x,y)
                    equal=equal.and.all([a%r,a%g,a%b,a%a]==[b%r,b%g,b%b,b%a])
                    painted=painted.or.a%a>0
                end do
            end do
            equal=equal.and.painted
            call images(1)%delete()
            call images(2)%delete()
        end do
        call ut%test(ti)%check(name="Mesh and patch strokes agree across bands at both detail levels", &
            group=check_group,res=equal,expected=.true.)
        ti=ti+1
    end subroutine check_edge_bands

end module test_studio_viewport_paint

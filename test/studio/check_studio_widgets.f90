module forcad_test_studio_widgets
    use forunittest, only: unit_tests
    use forcad_test_studio_canvas_entry, only: check_normal_canvas_entry
    use forcad_test_studio_canvas_input, only: check_canvas_action_states, check_keyboard_face_pull, &
        check_keyboard_box, check_viewport_latency, check_real_orbit_settle, check_live_grab_release
    use, intrinsic :: iso_fortran_env, only: int8
    use qt, only: QtfWidget, QScrollArea, QScrollBar, QTimer
    use studio_viewport_camera, only: settle_camera_frame, viewport_camera
    use studio_display_refinement, only: watch_panel_scroll, refined_frame_ready
    use, intrinsic :: iso_c_binding, only: c_double, c_int
    use qt, only: QApplication, QWidget, QStackedWidget, QToolButton, QAbstractButton, QImage, QColor, QPainter, QLabel, QLineEdit, &
        QTimer_singleShot, QApplication_activeModalWidget
    use studio_assistant_system, only: set_process_environment
    use studio_signals, only: connect_notification
    use qt, only: qt_string
    use studio_state, only: studio_t
    use studio_commands, only: studio_samples, viewport_shaded, viewport_wireframe, quality_presentation
    use studio_preferences, only: workspace_preferences_t, read_preferences, write_preferences
    use qt_core_classes, only: QSettings
    use studio_review_views, only: review_view_t,read_review_view,write_review_view,delete_review_view, &
        read_portable_review_view,write_portable_review_view,review_note_limit
    use studio_storage_paths, only: studio_sample_path
    use studio_project_widgets, only: build_project_home
    use studio_measure_dialog, only: show_geometry_measure
    use studio_measurements, only: measurement_t
    use studio_help_dialog, only: show_about_dialog
    use studio_presentation_text, only: studio_version
    use studio_units, only: unit_mm
    use studio_viewport_depth, only: viewport_depth_t
    use studio_viewport_geometry, only: paint_viewport_geometry
    use studio_viewport_scene, only: projected_patch
    use studio_viewport_mesh, only: projected_mesh_part
    use studio_viewport_primitives, only: screen_quad,tabulate_shared_grid_edge_counts
    implicit none
    private
    integer :: finding_mesh=0,finding_cell=0
    logical :: wired(size(studio_samples))
    public :: run_studio_widgets_tests

    ! Use the runtime's C ABI so the test does not require the compiler-specific omp_lib.mod.
    interface
        function omp_get_max_threads() bind(c, name='omp_get_max_threads') result(count)
            import :: c_int
            implicit none
            integer(c_int) :: count
        end function omp_get_max_threads

        subroutine omp_set_num_threads(count) bind(c, name='omp_set_num_threads')
            import :: c_int
            implicit none
            integer(c_int), value :: count
        end subroutine omp_set_num_threads
    end interface

contains

    subroutine run_studio_widgets_tests(ut, ti, output_dir)
        character(*), intent(in) :: output_dir
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(QApplication) :: app
        type(studio_t), target :: studio
        type(qt_string), target :: dialog_text
        integer, target :: notifications
        type(QLineEdit) :: field
        type(QToolButton) :: tile
        type(QImage) :: image
        type(measurement_t) :: measures(3)
        integer :: i, status
        logical :: present_tiles, thumbnails, captions

        status = set_process_environment('QT_QPA_PLATFORM','offscreen')
        if (status /= 0) error stop 'Cannot initialize the offscreen Qt test platform'
        app = QApplication()
        studio%pages = QStackedWidget()
        wired = .false.
        call build_project_home(studio, check_connection)
        present_tiles = .true.
        thumbnails = .true.
        captions = .true.
        do i = 1, size(studio_samples)
            call studio%home_page%findChild('studioSample_'//trim(studio_samples(i)%key), tile)
            if (tile%isNull()) then
                present_tiles = .false.
                cycle
            end if
            image = QImage(studio_sample_path('previews/'//trim(studio_samples(i)%key)//'.png'))
            thumbnails = thumbnails .and. .not.image%isNull()
            captions = captions .and. tile%text()==studio_samples(i)%title
            call image%delete()
        end do
        call ut%test(ti)%check(name="Home has a tile for every registered sample", group="studio_widgets", &
            res=present_tiles, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Bundled sample previews decode in Qt", group="studio_widgets", &
            res=thumbnails, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Sample names match their gallery entries", group="studio_widgets", &
            res=captions, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Each sample dispatches its own command", group="studio_widgets", &
            res=all(wired), expected=.true.)
        ti = ti + 1

        call check_face_extrusion_dialog(ut,ti,studio%home_page,output_dir)
        call check_section_directions(ut,ti,studio%home_page,output_dir)

        field = QLineEdit()
        notifications = 0
        call connect_notification(field%textChanged, count_changes, notifications)
        call field%setText('first')
        call field%setText('second')
        call field%setText('second')
        call field%delete()
        call ut%test(ti)%check(name="Text changes notify a slot that only uses its context", group="studio_widgets", &
            res=notifications, expected=2)
        ti = ti + 1

        dialog_text%s = ''
        call QTimer_singleShot(0, read_about, dialog_text)
        call show_about_dialog(studio%home_page)
        call ut%test(ti)%check(name="About displays the running version", group="studio_widgets", &
            res=dialog_text%s=='Version '//studio_version, expected=.true.)
        ti = ti + 1
        studio%document%display_unit = unit_mm
        studio%document%model_unit = unit_mm
        measures(3)%count = 1
        measures(3)%value = 24
        measures(3)%error = ''
        call QTimer_singleShot(0, read_measurement, dialog_text)
        call show_geometry_measure(studio%home_page, studio%document, measures,'Test box')
        call ut%test(ti)%check(name="Measurements displays the numeric volume and unit", group="studio_widgets", &
            res=dialog_text%s=='24 mm³', expected=.true.)
        ti = ti + 1
        call check_quality_finding(ut,ti)
        call check_edge_preferences(ut, ti, output_dir//'edge-settings.ini')
        call check_saved_review_views(ut,ti,output_dir//'review-views.ini')
        call check_portable_review_framing(ut,ti)
        call check_viewport_pixels(ut, ti)
        call check_edge_bands(ut, ti)
        call check_camera_settle(ut, ti, studio)
        call check_panel_scroll(ut, ti)
        call check_refinement_batches(ut, ti)
        call check_keyboard_face_pull(ut,ti)
        call check_keyboard_box(ut,ti)
        call check_canvas_action_states(ut,ti)
        call check_viewport_latency(ut,ti)
        call check_real_orbit_settle(ut,ti)
        call check_live_grab_release(ut,ti)
        call check_normal_canvas_entry(ut,ti)
        call studio%pages%delete()
        call app%delete()
    end subroutine run_studio_widgets_tests

    subroutine check_quality_finding(ut,ti)
        use qt, only: QJsonDocument,QJsonDocument_fromJson,QJsonObject,QPushButton
        use studio_assistant_transcript, only: assistant_transcript_t
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(assistant_transcript_t),target :: chat
        type(QScrollArea) :: view
        type(QScrollBar) :: bar
        type(QTimer) :: timer
        type(QPushButton) :: button
        type(QJsonDocument) :: json
        type(QJsonObject) :: result
        view=QScrollArea()
        bar=view%verticalScrollBar()
        timer=QTimer(view)
        call chat%attach(view,bar,timer)
        call chat%append_tool('Mesh quality','One finding')
        json=QJsonDocument_fromJson('{"mesh_id":7,"finding_revision":"test","findings":[{"cell":17,"patch_id":2,"issue":"inverted"}]}')
        result=json%object()
        call chat%add_cell_findings(result,record_finding)
        call view%findChild('studioMeshFinding17',button)
        if(.not.button%isNull())call button%click()
        call ut%test(ti)%check(name="Click mesh finding in conversation",group="studio_widgets",res=[finding_mesh,finding_cell],expected=[7,17])
        ti=ti+1
        call chat%release()
        call view%delete()
        call result%delete()
        call json%delete()
    end subroutine

    subroutine record_finding(mesh,cell,revision)
        integer,intent(in) :: mesh,cell
        character(*),intent(in) :: revision
        if(revision/='test')return
        finding_mesh=mesh
        finding_cell=cell
    end subroutine

    subroutine check_edge_preferences(ut, ti, path)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: path
        type(workspace_preferences_t) :: prefs
        type(QSettings) :: settings
        logical :: restored

        settings = QSettings(path)
        call settings%beginGroup('workspace-v1')
        call settings%setValue('version', 1)
        call settings%setValue('viewport-style', 2)
        call settings%delete()
        call read_preferences(prefs, restored, path)
        call ut%test(ti)%check(name="Saved shaded-with-edges mode opens as Shaded with Edges enabled", group="studio_widgets", &
            res=restored .and. prefs%viewport_style==viewport_shaded .and. prefs%geometry_edges, expected=.true.)
        ti = ti + 1

        prefs%viewport_style = viewport_wireframe
        prefs%geometry_edges = .false.
        call write_preferences(prefs, path)
        prefs = workspace_preferences_t()
        call read_preferences(prefs, restored, path)
        call ut%test(ti)%check(name="Wireframe retains the shaded edge preference when reopened", group="studio_widgets", &
            res=restored .and. prefs%viewport_style==viewport_wireframe .and. .not.prefs%geometry_edges, expected=.true.)
        ti = ti + 1
    end subroutine check_edge_preferences

    subroutine check_saved_review_views(ut,ti,path)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: path
        type(review_view_t) :: source,restored
        type(QSettings) :: settings
        logical :: written,found,other,deleted,still_present,valid,rejected,wrong_file

        settings=QSettings(path)
        source%name='Interface detail'
        source%note='Check clearance at the outlet seam.'
        source%yaw=0.25_c_double
        source%pan=[15.0_c_double,-20.0_c_double]
        source%zoom=1.5_c_double
        source%geometry=.false.
        source%mesh=.true.
        source%knots=.true.
        source%layers(3)=.true.
        source%section_axis=2
        source%section=0.75_c_double
        source%layer_axis=1
        source%layer_index=4
        source%focus=[5.0_c_double,7.0_c_double,9.0_c_double]
        source%framing_span=12.0_c_double
        source%model_unit=unit_mm
        source%model_framing=.true.
        call write_review_view(settings,'part/A.fcad',1,source,written)
        call settings%delete()
        settings=QSettings(path)
        call read_review_view(settings,'part/A.fcad',1,restored,found)
        valid=.false.
        if(found)then
            valid=restored%name==source%name.and.restored%note==source%note.and. &
                abs(restored%yaw-source%yaw)<1.0e-12_c_double.and. &
                all(abs(restored%pan-source%pan)<1.0e-12_c_double).and.abs(restored%zoom-source%zoom)<1.0e-12_c_double.and. &
                .not.restored%geometry.and.restored%mesh.and.restored%knots.and.all(restored%layers.eqv.source%layers).and. &
                restored%section_axis==2.and.abs(restored%section-source%section)<1.0e-12_c_double.and. &
                restored%layer_axis==1.and.restored%layer_index==4.and.restored%model_framing
        end if
        call ut%test(ti)%check(name='Saved view restores camera, layers and section',group='studio_widgets', &
            res=written.and.found.and.valid,expected=.true.)
        ti=ti+1
        call read_review_view(settings,'another/A.fcad',1,restored,other)
        call delete_review_view(settings,'part/A.fcad',1,deleted)
        call read_review_view(settings,'part/A.fcad',1,restored,still_present)
        call settings%delete()
        call ut%test(ti)%check(name='Review views are scoped to one project and can be deleted',group='studio_widgets', &
            res=.not.other.and.deleted.and..not.still_present,expected=.true.)
        ti=ti+1
        call write_portable_review_view(path//'.fcview.ini',source,written)
        call read_portable_review_view(path//'.fcview.ini',restored,found)
        valid=.false.
        if(found)then
            valid=restored%name==source%name.and.restored%note==source%note.and. &
                all(abs(restored%focus-source%focus)<1.0e-12_c_double).and.restored%section_axis==source%section_axis.and. &
                restored%model_framing.and.restored%model_unit==unit_mm.and. &
                abs(restored%framing_span-source%framing_span)<1.0e-12_c_double
        end if
        call ut%test(ti)%check(name='Portable view carries camera, section and handoff note',group='studio_widgets', &
            res=written.and.found.and.valid,expected=.true.)
        ti=ti+1
        call read_portable_review_view(path,restored,wrong_file)
        source%note=repeat('N',review_note_limit+1)
        call write_portable_review_view(path//'.fcview.ini',source,rejected)
        call read_portable_review_view(path//'.fcview.ini',restored,found)
        valid=.false.
        if(found)valid=restored%note=='Check clearance at the outlet seam.'
        call ut%test(ti)%check(name='Invalid portable review data leaves the saved file intact',group='studio_widgets', &
            res=.not.wrong_file.and..not.rejected.and.found.and.valid,expected=.true.)
        ti=ti+1
        source%note=''
        source%model_framing=.false.
        call write_portable_review_view(path//'-old.fcview.ini',source,written)
        call read_portable_review_view(path//'-old.fcview.ini',restored,found)
        call ut%test(ti)%check(name='Version 1 review files keep relative framing',group='studio_widgets', &
            res=written.and.found.and..not.restored%model_framing,expected=.true.)
        ti=ti+1
    end subroutine check_saved_review_views

    subroutine check_portable_review_framing(ut,ti)
        use qt, only: QApplication_processEvents
        use studio_state, only: initialize_state,dp
        use studio_ui, only: build_ui,select_entity
        use studio_forcad, only: rk,box_shape
        use studio_construction, only: construct_studio_primitive
        use studio_viewport_camera, only: workspace_view_bounds,viewport_camera,prepare_camera,project_vertex, &
            capture_review_framing,restore_review_framing
        use studio_edit_history, only: document_undo_stamp
        use studio_display_refinement, only: finish_display_refinement
        use, intrinsic :: iso_fortran_env, only: int64
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),target :: scene
        type(viewport_camera) :: camera
        character(:),allocatable :: error
        real(dp) :: focus(3),span,bounds(4),projected(3)
        integer :: kind,id,original_width
        integer(int64) :: before
        logical :: ready,saved,restored,valid

        call initialize_state(scene)
        call build_ui(scene,empty_document=.true.)
        call construct_studio_primitive(box_shape,'Review cube',[0.0_rk,0.0_rk,0.0_rk],[2.0_rk,1.0_rk,1.0_rk], &
            kind,id,error,catalog=scene%document%patches)
        if(len(error)>0)error stop error
        call select_entity(scene,kind,id)
        call scene%window%resize(1600,920)
        call scene%window%show()
        call QApplication_processEvents()
        original_width=scene%surface%width()
        scene%zoom=2.25_dp
        scene%pan_x=180.0_dp
        scene%pan_y=-35.0_dp
        before=document_undo_stamp(scene%document)
        call capture_review_framing(scene,focus,span,saved)
        call scene%window%resize(1200,750)
        call QApplication_processEvents()
        call restore_review_framing(scene,focus,span,restored)
        ready=prepare_camera(scene,camera)
        valid=.false.
        if(saved.and.restored.and.ready)then
            bounds=workspace_view_bounds(scene)
            projected=project_vertex(camera,focus)
            valid=scene%surface%width()/=original_width.and. &
                maxval(abs(projected(:2)-0.5_dp*(bounds(:2)+bounds(3:))))<1.0e-7_dp.and. &
                abs(minval(bounds(3:)-bounds(:2))/camera%scale-span)<=1.0e-8_dp*span.and. &
                document_undo_stamp(scene%document)==before
        end if
        call ut%test(ti)%check(name='Portable camera keeps model focus after a viewport resize',group='studio_widgets', &
            res=valid,expected=.true.)
        ti=ti+1
        call finish_display_refinement(scene)
        call scene%window%delete()
    end subroutine check_portable_review_framing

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
        call ut%test(ti)%check(name="Viewport preserves opaque RGB channels", group="studio_widgets", &
            res=opaque, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Viewport preserves translucency and empty pixels", group="studio_widgets", &
            res=translucent, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Viewport resolves partial coverage at a translucent edge", group="studio_widgets", &
            res=all(edge_alpha==[0,64]), expected=.true.)
        ti = ti + 1
    end subroutine check_viewport_pixels

    subroutine check_camera_settle(ut, ti, studio)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), intent(inout) :: studio

        studio%surface%QtfWidget = QtfWidget()
        call studio%surface%setProperty('studioSceneNeedsPaint', .false.)
        call settle_camera_frame(studio)
        call ut%test(ti)%check(name="Settling a full-quality camera frame reuses it", group="studio_widgets", &
            res=studio%surface%boolProperty('studioSceneNeedsPaint'), expected=.false.)
        ti = ti + 1
        call studio%surface%update()
        call settle_camera_frame(studio)
        call ut%test(ti)%check(name="Settling keeps an unpainted camera change", group="studio_widgets", &
            res=studio%surface%boolProperty('studioSceneNeedsPaint'), expected=.true.)
        ti = ti + 1
        call studio%surface%setProperty('studioSceneNeedsPaint', .false.)
        studio%viewport_frame_is_preview = .true.
        call settle_camera_frame(studio)
        call ut%test(ti)%check(name="Settling a navigation preview requests full quality", group="studio_widgets", &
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

        panel = QScrollArea()
        studio%viewport_quality = quality_presentation
        studio%display_cache%panel_scroll_timer = QTimer(panel)
        studio%display_cache%redraw_requested = .true.
        call watch_panel_scroll(studio, panel)
        bar = panel%verticalScrollBar()
        call bar%setRange(0, 100)
        call bar%setValue(12)
        deferred = .not.refined_frame_ready(studio)
        call studio%display_cache%panel_scroll_timer%stop()
        call ut%test(ti)%check(name="Panel scrolling defers a pending Presentation frame until idle", &
            group="studio_widgets", res=deferred.and.refined_frame_ready(studio), expected=.true.)
        ti = ti + 1
        call panel%delete()
    end subroutine check_panel_scroll

    subroutine check_refinement_batches(ut, ti)
        use forcad, only: nurbs_curve, rk
        use qt, only: QMainWindow, QTabWidget, QApplication_processEvents, QThread_msleep
        use studio_display_refinement, only: connect_display_refinement, request_display_refinement, finish_display_refinement, display_grid_current
        use studio_single_patch, only: studio_native_patch, publish_native_patches
        use studio_scene, only: refresh_studio_scene
        use, intrinsic :: iso_fortran_env, only: int64
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, parameter :: n = 41
        type(studio_t), target :: studio
        type(studio_native_patch) :: members(n)
        type(nurbs_curve) :: curve
        character(16) :: names(n)
        character(:), allocatable :: error
        integer :: i, kind, last, hidden, resolutions(3,n)
        integer(int64) :: started, now, rate
        logical :: complete, replaced

        call curve%set(knot=[0,0,0,1,1,1]*1.0_rk, Xc=reshape([0,1,2,0,2,0]*1.0_rk,[3,2]), degree=2)
        do i=1,n
            write(names(i),'(a,i0)') 'Curve ',i
            allocate(members(i)%geometry,source=curve)
        end do
        resolutions=1
        resolutions(1,:)=2
        call publish_native_patches(members,names,kind,last,error,record=.false.,resolutions=resolutions,catalog=studio%document%patches)
        if(len(error)>0)error stop error
        call refresh_studio_scene(studio%document%scene,studio%document%patches)
        studio%window=QMainWindow()
        studio%widgets%ribbon_tabs=QTabWidget(studio%window)
        studio%surface%QtfWidget=QtfWidget(studio%window)
        call studio%surface%resize(640,480)
        studio%viewport_quality=quality_presentation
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
            if(studio%display_cache%redraw_requested)exit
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
        call ut%test(ti)%check(name="Presentation refines every visible coarse curve after replacing an in-flight batch", &
            group="studio_widgets",res=complete,expected=.true.)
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
        type(screen_quad) :: mesh_faces(2)
        real(c_double) :: grid(3,6)
        integer(int8), parameter :: shared(2,6)=reshape([integer(int8) :: 1,1,1,2,0,1,1,0,1,0,0,0],[2,6])
        integer(int8) :: uses(2,6)
        integer :: step,pass,y,x,height,node
        logical :: equal, painted,regular,frame_equal

        points(1,:)=[3,19,4,18]
        points(2,:)=[2,18,19,3]
        points(3,:)=[1,2,2,1]
        grid(1,:)=[2,10,18,3,11,19]
        grid(2,:)=[2,3,2,18,19,18]
        grid(3,:)=3.0_c_double
        mesh_faces(1)%vertices=[1,2,5,4]
        mesh_faces(2)%vertices=[2,3,6,5]
        call tabulate_shared_grid_edge_counts(mesh_faces,[1,3],uses,regular)
        equal=regular.and.all(uses==shared)
        do step=1,3
            height=(20+step-1)/step
            do pass=1,2
                call buffer%initialize(20,20,multisample=step==1,pixel_step=step)
                call buffer%cover_full_frame()
                if(pass==1)then
                    call buffer%grid_edges(grid,shared,[1,3],ink,[180,233],0.85_c_double,0.0_c_double)
                    call buffer%grid_edges(points,edges,[1,2],ink,[180],1.4_c_double,0.0_c_double)
                    call buffer%line(points(:,1),points(:,1),ink,160,1.8_c_double,0.0_c_double)
                    do node=1,size(points,2)-1
                        call buffer%line(points(:,node),points(:,node+1),ink,160,1.8_c_double,0.0_c_double)
                    end do
                else
                    do y=1,height,3
                        call buffer%grid_edges(grid,uses,[1,3],ink,[180,233],0.85_c_double,0.0_c_double,[y,y+2])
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
        mesh_faces(2)%vertices=[1,5,6,2]
        call tabulate_shared_grid_edge_counts(mesh_faces,[1,3],uses,regular)
        call check_shared_mesh_frame(frame_equal)
        equal=equal.and..not.regular.and.frame_equal
        call ut%test(ti)%check(name="Mesh and patch strokes match across raster bands at full and navigation detail", &
            group="studio_widgets",res=equal,expected=.true.)
        ti=ti+1
    end subroutine check_edge_bands

    subroutine check_shared_mesh_frame(equal)
        logical,intent(out) :: equal
        integer,parameter :: nodes=21,side=424,cells=(nodes-1)**2
        type(studio_t) :: scene
        type(viewport_camera) :: camera
        type(projected_patch) :: patches(0)
        type(projected_mesh_part) :: parts(1)
        type(QImage) :: images(2)
        type(QPainter) :: painter
        type(QColor) :: a,b
        logical :: coverage(1,3),painted
        integer :: i,j,node,cell,variant,pass
        !$ integer(c_int) :: old_threads

        coverage=.false.
        camera%scale=1.0_c_double
        scene%viewport_quality=quality_presentation
        scene%interactive_quality=.false.
        scene%mesh_shaded=.true.
        allocate(scene%document%meshes(1))
        allocate(scene%document%meshes(1)%parts(1))
        scene%document%meshes(1)%kind=2
        scene%selected_mesh=0
        parts(1)%mesh=1
        parts(1)%part=1
        parts(1)%counts=[nodes,nodes,1]
        parts(1)%lower=1
        parts(1)%upper=parts(1)%counts
        allocate(parts(1)%points(3,nodes**2))
        allocate(scene%document%meshes(1)%parts(1)%cells(cells,4))
        do j=1,nodes
            do i=1,nodes
                node=i+nodes*(j-1)
                parts(1)%points(:,node)=[real(12+20*(i-1),c_double),real(12+20*(j-1),c_double),1.0_c_double]
                if(i==nodes.or.j==nodes)cycle
                cell=i+(nodes-1)*(j-1)
                scene%document%meshes(1)%parts(1)%cells(cell,:)=[node,node+1,node+nodes,node+nodes+1]
            end do
        end do

        equal=.true.
        !$ old_threads=omp_get_max_threads()
        do variant=1,2
            ! Ordinary full-detail edges use a shared table; a highlighted cell uses the quad path.
            scene%canvas_gesture%viewport_mesh_hover=0
            if(variant==2)scene%canvas_gesture%viewport_mesh_hover=[1,1,1]
            do pass=1,2
                !$ call omp_set_num_threads(merge(1_c_int,4_c_int,pass==1))
                images(pass)=QImage(side,side)
                call images(pass)%fill(QColor(0,0,0,0))
                painter=QPainter(images(pass))
                call paint_viewport_geometry(painter,scene,camera,patches,parts,side,side,coverage)
                call painter%end()
            end do
            painted=.false.
            do j=0,side-1
                do i=0,side-1
                    a=images(1)%pixelColor(i,j)
                    b=images(2)%pixelColor(i,j)
                    if(any([a%r,a%g,a%b,a%a]/=[b%r,b%g,b%b,b%a]))equal=.false.
                    if(a%a>0)painted=.true.
                end do
            end do
            equal=equal.and.painted
            call images(1)%delete()
            call images(2)%delete()
        end do
        !$ call omp_set_num_threads(old_threads)
    end subroutine check_shared_mesh_frame

    subroutine check_connection(button, studio, command)
        class(QAbstractButton), intent(inout) :: button
        type(studio_t), intent(inout), target :: studio
        integer, intent(in) :: command
        integer :: i
        do i=1, size(studio_samples)
            if (command == studio_samples(i)%command) wired(i) = .not.studio%home_page%isNull().and.button%text()==studio_samples(i)%title
        end do
    end subroutine check_connection

    subroutine count_changes(data)
        class(*), intent(inout), optional :: data
        select type (data)
        type is (integer)
            data = data + 1
        end select
    end subroutine count_changes

    subroutine check_face_extrusion_dialog(ut,ti,parent,directory)
        use studio_document,only: studio_document_t,set_document_project_directory
        use studio_project_file,only: reset_project_document
        use studio_construction,only: construct_studio_primitive
        use studio_construction_draft,only: construction_draft
        use studio_edit_history,only: document_undo_stamp
        use, intrinsic :: iso_fortran_env,only: int64
        use studio_construction_dialog,only: create_studio_construction
        use studio_forcad,only: box_shape,extrude_operation,rk
        use studio_selection,only: selection_set_t,selection_target_t,selection_patch,selection_replace,pick_face
        use studio_single_patch,only: single_patch_count
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(QWidget),intent(in) :: parent
        character(*),intent(in) :: directory
        type(studio_document_t),target :: project
        type(selection_set_t) :: selection
        character(:),allocatable :: error
        type(qt_string),target :: picked
        type(construction_draft),allocatable :: draft
        integer(int64) :: before
        logical :: ready
        integer :: kind,id,original
        call reset_project_document(project,.false.)
        call set_document_project_directory(project,directory)
        call construct_studio_primitive(box_shape,'Picked box',[0.0_rk,0.0_rk,0.0_rk],[1.0_rk,2.0_rk,3.0_rk],kind,id,error,project%patches)
        if(len(error)>0)error stop error
        original=single_patch_count(3,project%patches)
        call selection%change(selection_target_t(selection_patch,id,3,item=6,feature=pick_face),selection_replace)
        picked%s=''
        call QTimer_singleShot(0,apply_face_extrusion,picked)
        kind=create_studio_construction(parent,extrude_operation,3,id,first_variant=3,document=project,selection=selection)
        call ut%test(ti)%check(name='Extrude uses the picked volume face directly in the native dialog',group='studio_widgets', &
            res=kind==3.and.index(picked%s,'Face 6')>0.and.single_patch_count(3,project%patches)==original+1,expected=.true.)
        ti=ti+1

        picked%s='preview'
        before=document_undo_stamp(project)
        call QTimer_singleShot(0,apply_face_extrusion,picked)
        kind=create_studio_construction(parent,extrude_operation,3,id,first_variant=3,document=project,selection=selection,preview=draft)
        ready=allocated(draft).and.kind==0.and.document_undo_stamp(project)==before
        if(ready)ready=draft%ready.and.size(draft%patches)==1.and.size(draft%outlines)==1
        call ut%test(ti)%check(name='Preview a selected face in the native dialog without committing',group='studio_widgets', &
            res=ready,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine apply_face_extrusion(data)
        use qt,only: QComboBox,QPushButton
        class(*),intent(inout),optional :: data
        type(QWidget) :: dialog
        type(QComboBox) :: source
        type(QPushButton) :: apply
        dialog=QApplication_activeModalWidget()
        call dialog%findChild('studioConstructionSource',source)
        call dialog%findChild('studioConstructionApply',apply)
        select type(data)
        type is(qt_string)
            if(data%s=='preview')call dialog%findChild('studioConstructionPreview',apply)
            if(.not.source%isNull())data%s=source%currentText()
        end select
        if(.not.apply%isNull())call apply%click()
        if(dialog%isVisible())call dialog%close()
    end subroutine

    subroutine check_section_directions(ut,ti,parent,directory)
        use studio_document,only: studio_document_t,set_document_project_directory
        use studio_project_file,only: reset_project_document
        use studio_construction,only: construct_studio_primitive
        use studio_construction_dialog,only: create_studio_construction
        use studio_forcad,only: line_shape,point_shape,revolve_operation,loft_operation,evaluate_patch,rk
        use studio_selection,only: selection_set_t,selection_target_t,selection_patch,selection_replace,selection_add
        use studio_single_patch,only: single_patch_count,copy_single_patch_geometry
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(QWidget),intent(in) :: parent
        character(*),intent(in) :: directory
        type(studio_document_t),target :: project
        type(selection_set_t) :: selection
        type(qt_string),target :: choice
        character(:),allocatable :: error
        class(*),allocatable :: result
        real(rk),allocatable :: xyz(:)
        real(rk),parameter :: origin(3)=0.0_rk
        integer :: kind,source,other,id
        logical :: ready

        call reset_project_document(project,.false.)
        call set_document_project_directory(project,directory)
        call construct_studio_primitive(line_shape,'First section',[0.0_rk,1.0_rk,0.0_rk],[1.0_rk,1.0_rk,0.0_rk],kind,source,error,project%patches)
        if(len(error)>0)error stop error
        call selection%change(selection_target_t(selection_patch,source,1),selection_replace)
        call construct_studio_primitive(point_shape,'Axis start',origin,origin,kind,id,error,project%patches)
        if(len(error)>0)error stop error
        call selection%change(selection_target_t(selection_patch,id,1),selection_add)
        call construct_studio_primitive(point_shape,'Axis end',[1.0_rk,0.0_rk,0.0_rk],origin,kind,id,error,project%patches)
        if(len(error)>0)error stop error
        call selection%change(selection_target_t(selection_patch,id,1),selection_add)
        choice%s='axis'
        call QTimer_singleShot(0,apply_section_direction,choice)
        kind=create_studio_construction(parent,revolve_operation,1,id,first_variant=3,document=project,selection=selection)
        ready=kind==2.and.index(choice%s,'Two points')>0
        if(ready)then
            call copy_single_patch_geometry(2,single_patch_count(2,project%patches),result,project%patches)
            xyz=evaluate_patch(result,[0.0_rk,1.0_rk,0.0_rk],[0,0,0])
            ready=norm2(xyz-[0.0_rk,0.0_rk,1.0_rk])<1.0e-10_rk
        end if
        call ut%test(ti)%check(name='Revolve uses a two-point axis selected in the native dialog',group='studio_widgets',res=ready,expected=.true.)
        ti=ti+1

        call construct_studio_primitive(line_shape,'Second section',[1.0_rk,2.0_rk,0.0_rk],[0.0_rk,2.0_rk,0.0_rk],kind,other,error,project%patches)
        if(len(error)>0)error stop error
        call selection%change(selection_target_t(selection_patch,source,1),selection_replace)
        call selection%change(selection_target_t(selection_patch,other,1),selection_add)
        choice%s='loft'
        call QTimer_singleShot(0,apply_section_direction,choice)
        kind=create_studio_construction(parent,loft_operation,1,other,first_variant=3,document=project,selection=selection)
        ready=kind==2.and.choice%s=='Reverse'
        if(ready)then
            call copy_single_patch_geometry(2,single_patch_count(2,project%patches),result,project%patches)
            xyz=evaluate_patch(result,[0.0_rk,1.0_rk,0.0_rk],[0,0,0])
            ready=norm2(xyz-[0.0_rk,2.0_rk,0.0_rk])<1.0e-10_rk
        end if
        call ut%test(ti)%check(name='Matched loft reverses the selected section in the native dialog',group='studio_widgets',res=ready,expected=.true.)
        ti=ti+1
    end subroutine check_section_directions

    subroutine apply_section_direction(data)
        use qt,only: QComboBox,QListWidget,QPushButton
        class(*),intent(inout),optional :: data
        type(QWidget) :: dialog
        type(QComboBox) :: options
        type(QListWidget) :: sections
        type(QPushButton) :: apply
        dialog=QApplication_activeModalWidget()
        select type(data)
        type is(qt_string)
            if(data%s=='axis')then
                call dialog%findChild('studioConstructionAxisMode',options)
            else
                call dialog%findChild('studioConstructionSections',sections)
                if(.not.sections%isNull())call sections%setCurrentRow(1)
                call dialog%findChild('studioConstructionOrientation',options)
            end if
            if(.not.options%isNull())then
                call options%setCurrentIndex(1)
                data%s=options%currentText()
                call dialog%findChild('studioConstructionApply',apply)
                if(.not.apply%isNull())call apply%click()
            end if
        end select
        if(dialog%isVisible())call dialog%close()
    end subroutine apply_section_direction

    subroutine read_about(data)
        class(*), intent(inout), optional :: data
        type(QWidget) :: modal
        type(QLabel) :: version
        modal = QApplication_activeModalWidget()
        call modal%findChild('studioAboutVersion', version)
        select type (data)
        type is (qt_string)
            data%s = ''
            if (.not.version%isNull()) data%s = version%text()
        end select
        call modal%close()
    end subroutine read_about

    subroutine read_measurement(data)
        class(*), intent(inout), optional :: data
        type(QWidget) :: modal
        type(QLineEdit) :: value
        modal = QApplication_activeModalWidget()
        call modal%findChild('studioMeasureResult', value)
        select type (data)
        type is (qt_string)
            data%s = ''
            if (.not.value%isNull()) data%s = value%text()
        end select
        call modal%close()
    end subroutine read_measurement

end module forcad_test_studio_widgets

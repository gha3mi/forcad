module forcad_test_studio_widgets
    use forunittest, only: unit_tests
    use, intrinsic :: iso_fortran_env, only: int8
    use qt, only: QtfWidget, QScrollArea, QScrollBar, QTimer
    use studio_viewport_camera, only: settle_camera_frame
    use studio_display_refinement, only: watch_panel_scroll, refined_frame_ready
    use, intrinsic :: iso_c_binding, only: c_double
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
    implicit none
    private
    integer :: finding_mesh=0,finding_cell=0
    logical :: wired(size(studio_samples))
    public :: run_studio_widgets_tests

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
        call check_normal_canvas_entry(ut,ti)
        call studio%pages%delete()
        call app%delete()
    end subroutine run_studio_widgets_tests

    subroutine check_normal_canvas_entry(ut,ti)
        use forcad, only: nurbs_curve
        use qt, only: QApplication_processEvents, QPushButton, QMouseEvent, QEvent_MouseButtonPress, QEvent_MouseButtonRelease, &
            QCoreApplication_sendEvent,Qt_LeftButton,Qt_NoButton
        use studio_state, only: dp,sync_canvas_actions
        use studio_viewport_camera, only: viewport_camera,prepare_camera,project_vertex
        use studio_single_patch, only: single_patch_count,read_single_patch_controls,single_patch_controls, &
            copy_single_patch_geometry,single_patch_available
        use studio_ui, only: build_ui,show_home,new_studio_project,apply_workspace_selection,invoke_command,active_length_unit
        use studio_units, only: model_length
        use studio_commands, only: transform_done_command
        use studio_scene, only: get_studio_material
        use studio_viewport_transform, only: transform_gizmo_pivot
        use studio_selection, only: selection_target_t,selection_control,selection_patch,selection_replace
        use studio_viewport_mesh_sizing, only: mesh_ruler_geometry,cancel_canvas_mesh,refresh_live_mesh_estimate
        use, intrinsic :: iso_fortran_env, only: int64
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),target :: s
        type(QPushButton) :: create,undo,circle,apply_control
        type(single_patch_controls) :: controls
        type(viewport_camera) :: camera
        logical :: ready,navigable
        integer :: before,patch_id
        real(dp) :: start_x,start_weight

        call build_ui(s,empty_document=.true.)
        s%start_canvas_pending=.true.
        call show_home(s)
        call new_studio_project(s,'')
        call s%window%show()
        call QApplication_processEvents()
        ready=s%canvas_only.and..not.s%home_active.and..not.s%start_canvas_pending
        ready=ready.and.s%canvas_direct_view%isVisible().and.s%canvas_sketch%isVisible()
        ready=ready.and..not.s%command_ribbon%isVisible().and..not.s%canvas_expert_view%isVisible()
        call s%window%findChild('studioCanvasNew',create)
        ready=ready.and..not.create%isNull()
        if(ready)then
            call QTimer_singleShot(0, reject_unexpected_canvas_dialog,s)
            call create%click()
            call QApplication_processEvents()
            ready=s%project_tabs%active==2.and..not.allocated(s%document%project_directory).and.s%canvas_only
        end if
        if(ready)then
            before=single_patch_count(1,catalog=s%document%patches)
            call s%canvas_sketch%click()
            navigable=prepare_camera(s,camera)
            ready=s%curve_sketch%active.and.navigable
        end if
        if(ready)then
            call click_world([-1.0_dp,0.0_dp,0.0_dp])
            call click_world([0.0_dp,0.6_dp,0.0_dp])
            call click_world([1.0_dp,0.0_dp,0.0_dp])
            ready=s%canvas_review%isVisible().and.s%canvas_review%isEnabled()
        end if
        if(ready)then

            call s%canvas_review%click()
            ready=single_patch_count(1,catalog=s%document%patches)==before+1.and..not.allocated(s%construction)
        end if
        if(ready)then
            call s%window%findChild('studioCanvasUndo',undo)
            ready=.not.undo%isNull()
            patch_id=s%live_scene%variant
            if(ready)call check_inline_control()
            if(ready)call check_canvas_object_tools()
            if(ready)call undo%click()
            ready=ready.and.single_patch_count(1,catalog=s%document%patches)==before
        end if
        if(ready)call check_exact_drawing_plane()
        if(ready)then
            call s%canvas_primitive_open%click()
            call s%drawing_frame_button(1)%click()
            call s%window%findChild('studioCanvasPrimitiveCircle',circle)
            ready=s%canvas_primitive_panel%isVisible().and..not.circle%isNull()
        end if
        if(ready)then
            call circle%click()
            ready=prepare_camera(s,camera)
        end if
        if(ready)then
            call click_world([0.0_dp,0.0_dp,0.0_dp])
            call click_world([1.0_dp,0.0_dp,0.0_dp])

            ready=single_patch_count(1,catalog=s%document%patches)==before+1.and..not.allocated(s%construction)
        end if
        if(ready)then
            call check_live_mesh_ruler()
            if(ready)call undo%click()
            ready=ready.and.single_patch_count(1,catalog=s%document%patches)==before
        end if
        ready=ready.and.s%canvas_only.and..not.s%command_ribbon%isVisible().and..not.s%canvas_expert_view%isVisible()
        call ut%test(ti)%check(name='Live canvas commits shapes directly and automatically estimates cells on the model', &
            res=ready,expected=.true.,group='studio_widgets')
        ti=ti+1
        call s%window%delete()
    contains
        subroutine check_exact_drawing_plane()
            class(*),allocatable :: native
            real(dp),allocatable :: first(:),last(:)

            call s%canvas_sketch%click()
            call s%drawing_frame_button(2)%click()
            ready=s%drawing_panel%isVisible().and.trim(s%drawing_frame%caption)=='World XZ'
            if(.not.ready)return
            call s%drawing_origin(1)%setText('1')
            call s%drawing_origin(2)%setText('2')
            call s%drawing_origin(3)%setText('3')
            call s%drawing_set_origin%click()
            call s%drawing_coordinate(1)%setText('0')
            call s%drawing_coordinate(2)%setText('0')
            call s%drawing_add_point%click()
            call s%drawing_coordinate(1)%setText('2')
            call s%drawing_coordinate(2)%setText('1')
            call s%drawing_add_point%click()
            ready=s%canvas_review%isEnabled().and..not.s%drawing_frame_button(1)%isEnabled()
            if(.not.ready)return
            call s%canvas_review%click()
            patch_id=s%live_scene%variant
            call copy_single_patch_geometry(1,patch_id,native,catalog=s%document%patches)
            ready=.false.
            if(.not.allocated(native))return
            select type(curve=>native)
            type is(nurbs_curve)
                first=curve%cmp_Xg(0.0_dp)
                last=curve%cmp_Xg(1.0_dp)
                if(size(first)==3.and.size(last)==3)then
                    ready=maxval(abs(first-[1.0_dp,2.0_dp,3.0_dp]))<1.0e-10_dp.and. &
                        maxval(abs(last-[3.0_dp,2.0_dp,4.0_dp]))<1.0e-10_dp
                end if
            end select
            if(.not.ready)return
            call undo%click()
            ready=single_patch_count(1,catalog=s%document%patches)==before
        end subroutine check_exact_drawing_plane

        subroutine check_inline_control()
            call apply_workspace_selection(s,selection_target_t(selection_control,patch_id,1,item=1),selection_replace)
            call sync_canvas_actions(s)
            ready=s%canvas_control_edit%isVisible()
            if(.not.ready)return
            call read_single_patch_controls(1,controls,variant=patch_id,catalog=s%document%patches)
            ready=controls%valid
            if(.not.ready)return
            start_x=controls%points(1,1)
            start_weight=controls%weights(1)
            call QTimer_singleShot(0,reject_unexpected_canvas_dialog,s)
            call s%canvas_control_edit%click()
            call s%window%findChild('studioCanvasControlApply',apply_control)
            ready=s%canvas_control_active.and.s%canvas_control_panel%isVisible().and..not.apply_control%isNull()
            if(.not.ready)return
            call s%canvas_control_field(1)%setText('0.25')
            call s%canvas_control_field(4)%setText('2')
            call apply_control%click()
            call read_single_patch_controls(1,controls,variant=patch_id,catalog=s%document%patches)
            ready=controls%valid.and..not.s%canvas_control_active
            if(.not.ready)return
            ready=abs(controls%points(1,1)-0.25_dp)<1.0e-12_dp.and.abs(controls%weights(1)-2.0_dp)<1.0e-12_dp
            if(.not.ready)return
            call undo%click()
            call read_single_patch_controls(1,controls,variant=patch_id,catalog=s%document%patches)
            ready=controls%valid
            if(.not.ready)return
            ready=abs(controls%points(1,1)-start_x)<1.0e-12_dp.and.abs(controls%weights(1)-start_weight)<1.0e-12_dp
        end subroutine check_inline_control

        subroutine check_canvas_object_tools()
            type(QPushButton) :: apply_color,place
            integer :: old(3),rgb(3),opacity
            real(dp) :: pivot(3)

            call apply_workspace_selection(s,selection_target_t(selection_control,patch_id,1,item=1),selection_replace)
            call sync_canvas_actions(s)
            ready=s%canvas_whole%isVisible().and..not.s%canvas_delete%isVisible()
            if(.not.ready)return
            call s%canvas_whole%click()
            ready=s%canvas_color%isVisible().and.s%canvas_delete%isVisible().and.s%canvas_delete%isEnabled()
            if(.not.ready)return

            call get_studio_material(s%document%scene,1,patch_id,old,opacity)
            call s%canvas_color%click()
            call s%window%findChild('studioCanvasSetHexColor',apply_color)
            ready=s%canvas_color_row%isVisible().and..not.apply_color%isNull()
            if(.not.ready)return
            call s%canvas_color_hex%setText('#123abc')
            call apply_color%click()
            call get_studio_material(s%document%scene,1,patch_id,rgb,opacity)
            ready=all(rgb==[18,58,188])
            if(.not.ready)return
            call undo%click()
            call get_studio_material(s%document%scene,1,patch_id,rgb,opacity)
            ready=all(rgb==old)
            if(.not.ready)return

            call apply_workspace_selection(s,selection_target_t(selection_patch,patch_id,1),selection_replace)
            call s%canvas_move%click()
            ready=s%canvas_place_toggle%isVisible()
            if(.not.ready)return
            call s%canvas_place_toggle%click()
            call s%window%findChild('studioCanvasConfirmXYZ',place)
            ready=s%canvas_place_row%isVisible().and..not.place%isNull()
            if(.not.ready)return
            call s%canvas_place_xyz(1)%setText('0.12500001')
            call s%canvas_place_xyz(2)%setText('-0.25')
            call s%canvas_place_xyz(3)%setText('0.5')
            call place%click()
            pivot=transform_gizmo_pivot(s)
            ready=maxval(abs(pivot-model_length([0.12500001_dp,-0.25_dp,0.5_dp], &
                s%document%model_unit,active_length_unit(s))))<1.0e-10_dp
            if(.not.ready)return
            call invoke_command(s,transform_done_command)
            call undo%click()
            call apply_workspace_selection(s,selection_target_t(selection_patch,patch_id,1),selection_replace)
            call sync_canvas_actions(s)
            ready=s%canvas_delete%isVisible().and.s%canvas_delete%isEnabled()
            if(.not.ready)return
            call s%canvas_delete%click()
            ready=.not.single_patch_available(1,patch_id,s%document%patches)
            if(.not.ready)return
            call undo%click()
            ready=single_patch_available(1,patch_id,s%document%patches)
        end subroutine check_canvas_object_tools

        subroutine check_live_mesh_ruler()
            real(dp) :: origin(2),anchor(2)
            logical :: fits,linked
            integer(int64) :: first_count
            integer :: first_step

            patch_id=s%live_scene%variant
            call apply_workspace_selection(s,selection_target_t(selection_patch,patch_id,1),selection_replace)
            call sync_canvas_actions(s)
            ready=s%canvas_mesh%isVisible()
            if(.not.ready)return
            call s%canvas_mesh%click()
            call QApplication_processEvents()
            if(.not.allocated(s%mesh_plan))then
                ready=.false.
                return
            end if
            call mesh_ruler_geometry(s,origin,anchor,fits,linked)
            ready=fits.and.linked
            if(ready)then
                call click_screen(origin+[195.0_dp,64.0_dp])
                ready=s%mesh_plan%step>0
                call mesh_ruler_geometry(s,origin,anchor,fits,linked)
                ready=ready.and.fits.and.linked
            end if

            if(ready)then
                call refresh_live_mesh_estimate(s%callback)
                ready=allocated(s%mesh_plan%cells)
                if(ready)then
                    ready=s%mesh_plan%total>0.and..not.s%canvas_action_strip%isVisible()
                    first_count=s%mesh_plan%total
                    first_step=s%mesh_plan%step
                    call click_screen(origin+[53.0_dp,64.0_dp])
                    ready=ready.and.s%mesh_plan%step/=first_step.and..not.allocated(s%mesh_plan%cells)
                    call click_screen(origin+[195.0_dp,64.0_dp])
                    ready=ready.and.s%mesh_plan%step==first_step.and.allocated(s%mesh_plan%cells).and. &
                        s%mesh_plan%total==first_count
                end if
            end if
            call cancel_canvas_mesh(s)
        end subroutine check_live_mesh_ruler

        subroutine click_world(point)
            real(dp),intent(in) :: point(3)
            real(dp) :: projected(3)

            projected=project_vertex(camera,point)
            call click_screen(projected(:2))
        end subroutine click_world

        subroutine click_screen(screen)
            real(dp),intent(in) :: screen(2)
            type(QMouseEvent) :: event
            logical :: delivered

            event=QMouseEvent(QEvent_MouseButtonPress,screen(1),screen(2),Qt_LeftButton,Qt_LeftButton)
            delivered=QCoreApplication_sendEvent(s%surface,event)
            call event%delete()
            event=QMouseEvent(QEvent_MouseButtonRelease,screen(1),screen(2),Qt_LeftButton,Qt_NoButton)
            delivered=QCoreApplication_sendEvent(s%surface,event)
            call event%delete()
        end subroutine click_screen
    end subroutine check_normal_canvas_entry

    subroutine reject_unexpected_canvas_dialog(data)
        class(*),intent(inout),optional :: data
        type(QWidget) :: modal

        if(.not.present(data))return
        modal=QApplication_activeModalWidget()
        if(modal%isNull())return
        call modal%close()
    end subroutine reject_unexpected_canvas_dialog

    subroutine check_canvas_action_states(ut,ti)
        use qt, only: QPushButton
        use studio_state, only: sync_canvas_actions,dp
        use studio_selection, only: selection_target_t,selection_patch,selection_replace
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t) :: s
        logical :: ready

        s%home_active=.false.
        s%canvas_action_strip=QWidget()
        s%canvas_action_hint=QLabel('',s%canvas_action_strip)
        s%canvas_sketch=QPushButton('Sketch',s%canvas_action_strip)
        s%canvas_box=QPushButton('Draw box',s%canvas_action_strip)
        s%canvas_move=QPushButton('Move',s%canvas_action_strip)
        s%canvas_shape=QPushButton('Shape',s%canvas_action_strip)
        s%canvas_pull=QPushButton('Pull',s%canvas_action_strip)
        s%canvas_review=QPushButton('Review',s%canvas_action_strip)
        s%canvas_cancel=QPushButton('Cancel',s%canvas_action_strip)
        call s%canvas_action_strip%show()
        call sync_canvas_actions(s)
        ready=s%canvas_sketch%isVisible().and.s%canvas_box%isVisible().and..not.s%canvas_move%isVisible()
        call s%selection%change(selection_target_t(selection_patch,1,1),selection_replace)
        call sync_canvas_actions(s)
        ready=ready.and.s%canvas_move%isVisible().and.s%canvas_shape%isVisible()
        s%curve_sketch%active=.true.
        allocate(s%curve_sketch%sites(3,1),source=0.0_dp)
        call sync_canvas_actions(s)
        ready=ready.and.s%canvas_cancel%isVisible().and..not.s%canvas_sketch%isVisible()
        ready=ready.and.s%canvas_review%isVisible().and..not.s%canvas_review%isEnabled()
        deallocate(s%curve_sketch%sites)
        allocate(s%curve_sketch%sites(3,2),source=0.0_dp)
        call sync_canvas_actions(s)
        ready=ready.and.s%canvas_review%isEnabled()
        allocate(s%construction)
        call sync_canvas_actions(s)
        ready=ready.and..not.s%canvas_action_strip%isVisible()
        deallocate(s%construction)
        call s%canvas_action_strip%delete()
        call ut%test(ti)%check(name='Canvas actions switch from creating to modifying to review without a menu', &
            res=ready,expected=.true.,group='studio_widgets')
        ti=ti+1
    end subroutine check_canvas_action_states

    subroutine check_keyboard_face_pull(ut,ti)
        use qt, only: QMainWindow, QKeyEvent, QEvent_KeyPress, QCoreApplication_sendEvent, QApplication_processEvents, &
            Qt_NoModifier, Qt_Key_2, Qt_Key_5, Qt_Key_0, Qt_Key_Up, Qt_Key_Down, Qt_Key_Escape, Qt_Key_Return
        use, intrinsic :: iso_fortran_env, only: int64
        use studio_state, only: dp
        use studio_forcad, only: rk, box_shape
        use studio_canvas_input, only: connect_canvas_input, register_face_pull_handler
        use studio_construction, only: construct_studio_primitive
        use studio_selection, only: selection_target_t, selection_patch, pick_face
        use studio_single_patch, only: commit_single_patch_split
        use studio_multipatch, only: multipatch_draft, multipatch_join
        use studio_multipatch_collection, only: save_multipatch
        use studio_units, only: unit_m
        use studio_scene, only: refresh_studio_scene
        use studio_edit_history, only: document_undo_stamp
        use studio_viewport_face_pull, only: arm_face_pull
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),target :: s
        type(QWidget) :: root
        type(multipatch_draft) :: assembly
        type(selection_target_t) :: target
        integer :: kind,left,right,group
        integer(int64) :: before
        logical :: cancelled, staged
        character(:),allocatable :: problem

        call construct_studio_primitive(box_shape,'Pull test',[0.0_rk,0.0_rk,0.0_rk],[2.0_rk,1.0_rk,1.0_rk], &
            kind,left,problem,catalog=s%document%patches)
        if(len(problem)>0)error stop problem
        call commit_single_patch_split(kind,1,0.5_rk,right,problem,catalog=s%document%patches,patch_id=left)
        if(len(problem)>0)error stop problem
        assembly%name='Pull test assembly'
        assembly%kind=kind
        assembly%members=[left,right]
        assembly%joins=[multipatch_join(patch_a=left,side_a=2,patch_b=right,side_b=1)]
        group=0
        call save_multipatch(s%document%multipatches,group,assembly,problem,s%document%patches)
        if(len(problem)>0)error stop problem
        call refresh_studio_scene(s%document%scene,s%document%patches)
        s%document%scene%framed=.true.
        s%document%model_unit=unit_m
        s%document%display_unit=unit_mm
        before=document_undo_stamp(s%document)

        s%window=QMainWindow()
        root=QWidget(s%window)
        call s%window%setCentralWidget(root)
        call s%window%resize(640,480)
        s%surface%QtfWidget=QtfWidget(root)
        s%domain=QtfWidget(root)
        call s%domain%hide()
        call s%surface%resize(640,400)
        call s%status%build(s%window,root)
        call connect_canvas_input(s)
        call register_face_pull_handler(stage_test_pull)
        call s%window%show()
        call s%window%activateWindow()
        call s%surface%setFocus()
        call QApplication_processEvents()

        target=selection_target_t(selection_patch,right,3,item=2,feature=pick_face)
        call arm_face_pull(s,target,problem)
        if(len(problem)>0)error stop problem
        call press(Qt_Key_Up,'')
        call press(Qt_Key_Escape,'')
        cancelled=s%face_pull%group==0.and..not.allocated(s%construction)

        call arm_face_pull(s,target,problem)
        if(len(problem)>0)error stop problem
        call press(Qt_Key_2,'2')
        call press(Qt_Key_5,'5')
        call press(Qt_Key_0,'0')
        call press(Qt_Key_Up,'')
        call press(Qt_Key_Down,'')
        if(abs(s%face_pull%distance-0.25_dp)>epsilon(1.0_dp))error stop 'Canvas keys did not set the exact pull distance'
        call press(Qt_Key_Return,'')
        staged=.false.
        if(allocated(s%construction))staged=s%construction%ready.and.s%construction%extension_join%patch_a==right
        call ut%test(ti)%check(name='Canvas keys cancel and stage a joined pull without editing the model', &
            group='studio_widgets',res=cancelled.and.staged.and.document_undo_stamp(s%document)==before,expected=.true.)
        ti=ti+1
        call register_face_pull_handler()
        call s%window%delete()
    contains
        subroutine press(key,label)
            integer,intent(in) :: key
            character(*),intent(in) :: label
            type(QKeyEvent) :: event
            logical :: delivered
            event=QKeyEvent(QEvent_KeyPress,key,Qt_NoModifier,label)
            delivered=QCoreApplication_sendEvent(s%surface,event)
            if(.not.delivered.or..not.event%isAccepted())error stop 'Canvas did not accept a Pull key'
            call event%delete()
        end subroutine press
    end subroutine check_keyboard_face_pull

    subroutine check_keyboard_box(ut,ti)
        use qt, only: QMainWindow,QKeyEvent,QEvent_KeyPress,QCoreApplication_sendEvent,QApplication_processEvents, &
            Qt_NoModifier,Qt_Key_X,Qt_Key_Y,Qt_Key_Z,Qt_Key_0,Qt_Key_1,Qt_Key_2,Qt_Key_4,Qt_Key_5, &
            Qt_Key_Backspace,Qt_Key_Return,Qt_Key_Escape
        use, intrinsic :: iso_fortran_env, only: int64
        use studio_state, only: dp
        use studio_canvas_input, only: connect_canvas_input,register_box_draw_handler
        use studio_viewport_box_draw, only: arm_box_draw,box_height
        use studio_edit_history, only: document_undo_stamp
        use studio_units, only: unit_m
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),target :: s
        type(QWidget) :: root
        integer(int64) :: before
        logical :: rejected,staged,cancelled
        character(:),allocatable :: problem

        s%document%model_unit=unit_m
        s%document%display_unit=unit_mm
        before=document_undo_stamp(s%document)
        s%window=QMainWindow()
        root=QWidget(s%window)
        call s%window%setCentralWidget(root)
        call s%window%resize(640,480)
        s%surface%QtfWidget=QtfWidget(root)
        s%domain=QtfWidget(root)
        call s%domain%hide()
        call s%surface%resize(640,400)
        call s%status%build(s%window,root)
        call connect_canvas_input(s)
        call register_box_draw_handler(stage_test_box)
        call s%window%show()
        call s%window%activateWindow()
        call s%surface%setFocus()
        call QApplication_processEvents()

        call arm_box_draw(s,problem)
        if(len(problem)>0)error stop problem
        call press(Qt_Key_Escape,'')
        cancelled=s%box_draw%phase==0
        call arm_box_draw(s,problem)
        if(len(problem)>0)error stop problem
        ! Start from the same footprint the pointer stage leaves behind.
        s%box_draw%phase=box_height
        s%box_draw%start=[1.0_dp,0.0_dp,0.0_dp]
        s%box_draw%corner=[0.6_dp,0.2_dp,0.0_dp]
        s%box_draw%height=0.1_dp
        call press(Qt_Key_X,'x')
        call press(Qt_Key_4,'4')
        call press(Qt_Key_0,'0')
        call press(Qt_Key_0,'0')
        call press(Qt_Key_Y,'y')
        call press(Qt_Key_2,'2')
        call press(Qt_Key_5,'5')
        call press(Qt_Key_0,'0')
        call press(Qt_Key_Z,'z')
        call press(Qt_Key_0,'0')
        call press(Qt_Key_Return,'')
        rejected=.not.allocated(s%construction)
        call press(Qt_Key_Backspace,'')
        call press(Qt_Key_1,'1')
        call press(Qt_Key_2,'2')
        call press(Qt_Key_5,'5')
        call press(Qt_Key_Return,'')
        staged=.false.
        if(allocated(s%construction))then
            staged=s%construction%ready.and.all(abs(s%construction%lower-[0.6_dp,0.0_dp,0.0_dp])<1.0e-12_dp).and. &
                all(abs(s%construction%upper-[1.0_dp,0.25_dp,0.125_dp])<1.0e-12_dp)
        end if
        call ut%test(ti)%check(name='Box keys set display-unit dimensions, reject zero and preserve model history', &
            group='studio_widgets',res=cancelled.and.rejected.and.staged.and.document_undo_stamp(s%document)==before, &
            expected=.true.)
        ti=ti+1
        call register_box_draw_handler()
        call s%window%delete()
    contains
        subroutine press(key,label)
            integer,intent(in) :: key
            character(*),intent(in) :: label
            type(QKeyEvent) :: event
            logical :: delivered

            event=QKeyEvent(QEvent_KeyPress,key,Qt_NoModifier,label)
            delivered=QCoreApplication_sendEvent(s%surface,event)
            if(.not.delivered.or..not.event%isAccepted())error stop 'Canvas did not accept a Box key'
            call event%delete()
        end subroutine press
    end subroutine check_keyboard_box

    subroutine check_viewport_latency(ut,ti)
        use, intrinsic :: iso_fortran_env, only: int64
        use studio_viewport_latency, only: viewport_latency_t,latency_statistics_t,latency_drag,latency_wheel, &
            record_latency_input,record_latency_release,record_latency_paint,latency_statistics,stop_latency
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(viewport_latency_t) :: timing
        type(latency_statistics_t) :: response,settle
        integer :: i
        logical :: never_counted_coarse_as_settled,ignored_stale_cache

        timing%enabled=.true.
        timing%rate=1000_int64
        call record_latency_input(timing,latency_wheel,100_int64)
        call record_latency_paint(timing,115_int64,.false.,.false.)
        call record_latency_paint(timing,120_int64,.true.,.false.)
        call record_latency_input(timing,latency_wheel,130_int64)
        call record_latency_release(timing,latency_wheel,130_int64)
        call record_latency_paint(timing,142_int64,.false.,.true.)
        settle=latency_statistics(timing,.true.)
        ignored_stale_cache=settle%count==0
        call record_latency_paint(timing,151_int64,.true.,.false.)
        settle=latency_statistics(timing,.true.)
        never_counted_coarse_as_settled=settle%count==0
        call record_latency_paint(timing,180_int64,.true.,.true.)
        response=latency_statistics(timing,.false.)
        settle=latency_statistics(timing,.true.)
        call ut%test(ti)%check(name='Viewport timing distinguishes first paint and normal detail',group='studio_widgets', &
            res=ignored_stale_cache.and.never_counted_coarse_as_settled.and.response%count==1.and.settle%count==1.and. &
            abs(response%p50-20.0_c_double)<epsilon(1.0_c_double).and.abs(settle%p95-50.0_c_double)<epsilon(1.0_c_double), &
            expected=.true.)
        ti=ti+1

        ! A current normal frame rendered during full-detail navigation can be reused on release.
        call record_latency_input(timing,latency_drag,190_int64)
        call record_latency_paint(timing,191_int64,.true.,.true.)
        call record_latency_release(timing,latency_drag,192_int64)
        call record_latency_paint(timing,193_int64,.false.,.true.)
        settle=latency_statistics(timing,.true.)
        call ut%test(ti)%check(name='Viewport settle may reuse the current normal frame',group='studio_widgets', &
            res=settle%count==2.and.abs(settle%p50-1.0_c_double)<epsilon(1.0_c_double),expected=.true.)
        ti=ti+1

        do i=1,70
            call record_latency_input(timing,latency_drag,200_int64+100_int64*i)
            call record_latency_release(timing,latency_drag,202_int64+100_int64*i)
            call record_latency_paint(timing,210_int64+100_int64*i,.true.,.true.)
        end do
        call stop_latency(timing)
        call record_latency_input(timing,latency_drag,10000_int64)
        call record_latency_paint(timing,10001_int64,.true.,.true.)
        response=latency_statistics(timing,.false.)
        settle=latency_statistics(timing,.true.)
        call ut%test(ti)%check(name='Viewport timing bounds samples and keeps results after Stop',group='studio_widgets', &
            res=response%count==64.and.settle%count==64.and. &
            abs(response%p95-10.0_c_double)<epsilon(1.0_c_double).and.abs(settle%p95-8.0_c_double)<epsilon(1.0_c_double), &
            expected=.true.)
        ti=ti+1
    end subroutine check_viewport_latency

    subroutine check_real_orbit_settle(ut,ti)
        use qt, only: QMouseEvent,QWheelEvent,QPixmap,QCoreApplication_sendEvent,QApplication_processEvents, &
            QEvent_MouseButtonPress,QEvent_MouseMove,QEvent_MouseButtonRelease,Qt_RightButton,Qt_NoButton
        use studio_state, only: initialize_state,dp
        use studio_ui, only: build_ui,select_entity
        use studio_forcad, only: rk,box_shape
        use studio_construction, only: construct_studio_primitive
        use studio_viewport_camera, only: workspace_view_hit
        use studio_edit_history, only: document_undo_stamp
        use studio_viewport_latency, only: start_latency,stop_latency,latency_statistics,latency_statistics_t
        use studio_display_refinement, only: finish_display_refinement
        use, intrinsic :: iso_fortran_env, only: int64
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),target :: scene
        type(QMouseEvent) :: event
        type(QWheelEvent) :: wheel
        type(QPixmap) :: painted
        type(latency_statistics_t) :: response,settled
        character(:),allocatable :: error
        real(dp) :: x,y,original_yaw,original_zoom
        integer :: kind,id,i,j
        integer(int64) :: before
        logical :: ready,dispatched,during,after,wheel_preview,wheel_settled

        call initialize_state(scene)
        call build_ui(scene,empty_document=.true.)
        call construct_studio_primitive(box_shape,'Orbit cube',[0.0_rk,0.0_rk,0.0_rk],[1.0_rk,1.0_rk,1.0_rk], &
            kind,id,error,catalog=scene%document%patches)
        if(len(error)>0)error stop error
        call select_entity(scene,kind,id)
        scene%interactive_quality=.true.
        call scene%window%show()
        call QApplication_processEvents()
        painted=scene%surface%grab()
        call painted%delete()
        ready=.false.
        find_point: do j=2,8
            do i=2,8
                x=real(i*scene%surface%width(),dp)/10.0_dp
                y=real(j*scene%surface%height(),dp)/10.0_dp
                if(.not.workspace_view_hit(scene,x,y))cycle
                ready=.true.
                exit find_point
            end do
        end do find_point
        during=.false.
        after=.false.
        before=document_undo_stamp(scene%document)
        if(ready)then
            call start_latency(scene%viewport_latency)
            original_yaw=scene%yaw
            event=QMouseEvent(QEvent_MouseButtonPress,x,y,Qt_RightButton,Qt_RightButton)
            dispatched=QCoreApplication_sendEvent(scene%surface,event)
            call event%delete()
            event=QMouseEvent(QEvent_MouseMove,x+24.0_dp,y+8.0_dp,Qt_NoButton,Qt_RightButton)
            dispatched=QCoreApplication_sendEvent(scene%surface,event)
            call event%delete()
            painted=scene%surface%grab()
            call painted%delete()
            response=latency_statistics(scene%viewport_latency,.false.)
            settled=latency_statistics(scene%viewport_latency,.true.)
            during=scene%viewport_frame_is_preview.and.response%count==1.and.settled%count==0.and. &
                abs(scene%yaw-original_yaw)>epsilon(1.0_dp)
            event=QMouseEvent(QEvent_MouseButtonRelease,x+24.0_dp,y+8.0_dp,Qt_RightButton,Qt_NoButton)
            dispatched=QCoreApplication_sendEvent(scene%surface,event)
            call event%delete()
            painted=scene%surface%grab()
            call painted%delete()
            settled=latency_statistics(scene%viewport_latency,.true.)
            after=dispatched.and..not.scene%viewport_frame_is_preview.and.settled%count==1.and. &
                document_undo_stamp(scene%document)==before
            call stop_latency(scene%viewport_latency)
        end if
        call ut%test(ti)%check(name='Canvas mouse orbit paints a preview then settles without a model edit', &
            group='studio_widgets',res=ready.and.during.and.after,expected=.true.)
        ti=ti+1

        wheel_preview=.false.
        wheel_settled=.false.
        if(ready)then
            call start_latency(scene%viewport_latency)
            original_zoom=scene%zoom
            wheel=QWheelEvent(x,y,0,120)
            dispatched=QCoreApplication_sendEvent(scene%surface,wheel)
            call wheel%delete()
            painted=scene%surface%grab()
            call painted%delete()
            response=latency_statistics(scene%viewport_latency,.false.)
            settled=latency_statistics(scene%viewport_latency,.true.)
            wheel_preview=dispatched.and.scene%viewport_frame_is_preview.and.response%count==1.and.settled%count==0.and. &
                scene%zoom>original_zoom
            ! Fire the real idle signal on the next Qt event-loop iteration, not after a wall-clock sleep.
            call scene%zoom_quality_timer%start(0)
            call QApplication_processEvents()
            painted=scene%surface%grab()
            call painted%delete()
            settled=latency_statistics(scene%viewport_latency,.true.)
            wheel_settled=.not.scene%viewport_frame_is_preview.and.settled%count==1.and. &
                document_undo_stamp(scene%document)==before
            call stop_latency(scene%viewport_latency)
        end if
        call ut%test(ti)%check(name='Canvas wheel zoom settles on the idle signal without a model edit', &
            group='studio_widgets',res=wheel_preview.and.wheel_settled,expected=.true.)
        ti=ti+1
        call finish_display_refinement(scene)
        call scene%window%delete()
    end subroutine check_real_orbit_settle

    subroutine stage_test_box(s)
        use studio_viewport_box_draw, only: prepare_box_draw_draft
        use studio_construction_draft, only: construction_draft
        use studio_mcp_construction, only: display_construction_draft
        type(studio_t),intent(inout),target :: s
        type(construction_draft),allocatable :: draft
        character(:),allocatable :: problem

        call prepare_box_draw_draft(s,draft,problem)
        if(len(problem)==0)call display_construction_draft(s,draft)
    end subroutine stage_test_box

    subroutine stage_test_pull(s,pull)
        use studio_state, only: viewport_face_pull_t
        use studio_viewport_face_pull, only: prepare_face_pull_draft
        use studio_construction_draft, only: construction_draft
        use studio_mcp_construction, only: display_construction_draft
        type(studio_t),intent(inout),target :: s
        type(viewport_face_pull_t),intent(in) :: pull
        type(construction_draft),allocatable :: draft
        character(:),allocatable :: problem
        call prepare_face_pull_draft(s,pull,draft,problem)
        if(len(problem)>0)error stop problem
        call display_construction_draft(s,draft)
    end subroutine stage_test_pull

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
        call ut%test(ti)%check(name="Mesh and patch strokes match across raster bands at full and navigation detail", &
            group="studio_widgets",res=equal,expected=.true.)
        ti=ti+1
    end subroutine check_edge_bands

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

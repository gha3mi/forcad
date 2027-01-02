module test_studio_widgets
    use test_studio_checks, only: require_result
    use forcad_studio_state, only: studio_t, initialize_state
    use qt, only: QWidget, QLabel, QLineEdit, QTimer_singleShot, QApplication_activeModalWidget, qt_string, &
        QCoreApplication_sendEvent, QKeyEvent, Qt_Key_Return, QEvent_KeyPress, QMenu, Qt_Key_Down
    use forunittest, only: unit_tests
    use forcad_studio_viewport_camera, only: look_normal_to_frame
    use forcad_studio_signals, only: connect_notification
    use forcad_studio_project_widgets, only: choose_iges_unit
    use forcad_studio_measure_dialog, only: show_geometry_measure
    use forcad_studio_measurements, only: measurement_t
    use forcad_studio_help_dialog, only: show_about_dialog
    use forcad_studio_labels, only: studio_version
    use forcad_studio_units, only: unit_mm, unit_cm
    use forcad_core, only: rk, frame_t => frame
    use test_studio_widget_fixtures, only: open_test_window, read_measurement
    use test_studio_join_widgets, only: check_join_display, check_join_orientation
    use test_studio_lattice_widgets, only: check_lattice_coordinates
    use test_studio_viewport_paint, only: check_personal_preferences, check_viewport_pixels, check_camera_settle, &
        check_panel_scroll, check_refinement_batches, check_edge_bands
    use test_studio_construction_widgets, only: check_fill_bars, check_construction_inputs, check_frame_bar, &
        check_shared_control_table
    use test_studio_section_widgets, only: check_tilted_mesh_cut, check_multipatch_sections
    use test_studio_workspace_widgets, only: check_reset_controls, check_inline_units, check_viewport_actions, &
        check_compact_status, check_project_loading, check_compact_tools, check_inline_grid, check_quality_controls, &
        check_camera_controls
    use test_studio_dimension_widgets, only: check_linked_dimensions, inline_rectangle, inline_sections, &
        check_exact_box
    use test_studio_material_widgets, only: check_material_editor
    use test_studio_model_widgets, only: check_inline_rename, ribbon_copies, measure_and_isolate, &
        check_compact_workspace, exact_patch_inputs, patch_refinement, ruler_sections, lattice_drags, circle_weight, &
        pattern_copies, profile_corners
    implicit none(type, external)
    private

    integer, parameter, public :: widgets_checks = 611
    public :: run_widgets_tests

    character(*), parameter :: check_group = 'studio_widgets'

contains

    subroutine run_widgets_tests(ut, ti, output_dir)
        character(*), intent(in) :: output_dir
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(studio_t), target :: studio
        type(qt_string), target :: dialog_text
        integer, target :: notifications
        integer :: source
        logical :: accepted
        type(QLineEdit) :: field
        type(measurement_t) :: measures(3)
        type(QWidget), target :: parent

        call initialize_state(studio)
        call check_shared_control_table(ut,ti,output_dir)
        parent = QWidget()
        call check_frame_bar(ut,ti,output_dir)
        call check_tilted_mesh_cut(ut,ti,output_dir)
        call check_multipatch_sections(ut,ti,output_dir)
        call check_fill_bars(ut,ti,output_dir)
        call check_construction_inputs(ut,ti,output_dir)

        field = QLineEdit()
        notifications = 0
        call connect_notification(field%textChanged, count_changes, notifications)
        call field%setText('first')
        call field%setText('second')
        call field%setText('second')
        call field%delete()
        call ut%test(ti)%check(name="Text changes notify a slot that only uses its context", group=check_group, &
            res=notifications, expected=2)
        ti = ti + 1

        dialog_text%s = ''
        call QTimer_singleShot(0, read_about, dialog_text)
        call show_about_dialog(parent)
        call ut%test(ti)%check(name="About displays the running version", group=check_group, &
            res=dialog_text%s=='Version '//studio_version, expected=.true.)
        ti = ti + 1
        source = unit_mm
        call QTimer_singleShot(0, dismiss_iges_menu, parent)
        accepted = choose_iges_unit(parent, source)
        call ut%test(ti)%check(name="Dismissing the IGES unit menu keeps the proposed source unit", group=check_group, &
            res=.not.accepted.and.source==unit_mm, expected=.true.)
        ti = ti + 1
        call QTimer_singleShot(0, keep_iges_values, parent)
        accepted = choose_iges_unit(parent, source)
        call ut%test(ti)%check(name="The IGES unit menu offers unscaled input", group=check_group, &
            res=accepted.and.source==0, expected=.true.)
        ti = ti + 1
        studio%document%display_unit = unit_mm
        studio%document%model_unit = unit_mm
        measures(3)%count = 1
        measures(3)%value = 24
        call QTimer_singleShot(0, read_measurement, dialog_text)
        call show_geometry_measure(parent, studio%document, measures,'Test box')
        call ut%test(ti)%check(name="Measurements displays the numeric volume and unit", group=check_group, &
            res=dialog_text%s=='24 mm³', expected=.true.)
        ti = ti + 1
        call parent%delete()

        call check_personal_preferences(ut, ti, output_dir//'personal-settings.ini')
        call check_viewport_pixels(ut, ti)
        call check_edge_bands(ut, ti)
        call check_camera_settle(ut, ti)
        call check_panel_scroll(ut, ti)
        call check_refinement_batches(ut, ti)
        call check_lattice_coordinates(ut,ti,output_dir)
        call check_join_orientation(ut,ti)
        call check_join_display(ut,ti,output_dir)
        call check_viewport_workflow(ut,ti,output_dir)
    end subroutine run_widgets_tests

    subroutine dismiss_iges_menu(data)
        class(*),intent(inout),optional :: data
        type(QMenu) :: menu

        select type(parent=>data)
        type is(QWidget)
            call parent%findChild('studioIgesUnits',menu)
            call menu%close()
        end select
    end subroutine dismiss_iges_menu

    subroutine keep_iges_values(data)
        class(*),intent(inout),optional :: data
        type(QMenu) :: menu
        type(QKeyEvent) :: event
        integer,parameter :: keys(*)=[Qt_Key_Down,Qt_Key_Return]
        integer :: i
        logical :: delivered

        select type(parent=>data)
        type is(QWidget)
            call parent%findChild('studioIgesUnits',menu)
            do i=1,size(keys)
                event=QKeyEvent(QEvent_KeyPress,keys(i))
                delivered=QCoreApplication_sendEvent(menu,event)
                call event%delete()
            end do
            if(menu%isVisible())call menu%close()
        end select
    end subroutine keep_iges_values

    subroutine count_changes(data)
        class(*), intent(inout), optional :: data
        select type (data)
        type is (integer)
            data = data + 1
        end select
    end subroutine count_changes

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

    subroutine check_viewport_workflow(ut,ti,directory)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        type(studio_t),target :: w
        type(frame_t) :: f
        real(rk) :: lo(3),hi(3)
        integer :: box
        logical :: valid_frame
        call open_test_window(w, directory, 1200, 800)
        w%document%model_unit=unit_cm
        w%document%display_unit=unit_mm
        call check_inline_units(ut, ti, w)
        call f%define([3,4,5]*1.0_rk,[1,0,1]*1.0_rk,[-1,0,1]*1.0_rk,valid_frame)
        if (.not. require_result(ut, ti, check_group, 'Viewport working frame', &
            valid_frame .and. w%document%frames%append('Tilted',f))) return
        w%document%frames%active=w%document%frames%index_of('Tilted')
        call look_normal_to_frame(w)
        w%snap_enabled=.false.
        call check_quality_controls(ut, ti, w)
        call check_inline_grid(ut, ti, w)
        call check_compact_tools(ut, ti, w)
        call check_linked_dimensions(ut, ti, w, directory, f)
        call inline_rectangle(ut, ti, w, f)
        call inline_sections(ut, ti, w)
        call check_exact_box(ut, ti, w, f, box, lo, hi)
        call check_camera_controls(ut, ti, w, directory)
        call check_material_editor(ut, ti, w, directory, f, box)
        call ribbon_copies(ut, ti, w, f, box)
        call check_inline_rename(ut, ti, w, box)
        call measure_and_isolate(ut, ti, w, box)
        call check_compact_workspace(ut, ti, w, f, box, lo, hi)
        call exact_patch_inputs(ut, ti, w, box)
        call patch_refinement(ut, ti, w, box)
        call ruler_sections(ut, ti, w, f, box, lo, hi)
        call lattice_drags(ut, ti, w, box)
        call circle_weight(ut, ti, w)
        call pattern_copies(ut, ti, w, f, box)
        call profile_corners(ut, ti, w)
        call check_project_loading(ut, ti, w, directory)
        call check_viewport_actions(ut, ti, w)
        call check_compact_status(ut, ti, w)
        call check_reset_controls(ut, ti, w)
        call w%window%delete()
    end subroutine check_viewport_workflow

end module test_studio_widgets

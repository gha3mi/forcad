module test_studio_widget_fixtures
    use test_studio_checks, only: setup_failed, fail_case, poll_events
    use forunittest, only: unit_tests
    use forcad_studio_state, only: studio_t, initialize_state
    use qt, only: QWidget, QLineEdit, QApplication_activeModalWidget, qt_string, QApplication_processEvents, &
        QMouseEvent, QCoreApplication_sendEvent, QKeyEvent, QEvent_KeyPress, QCheckBox
    use forcad_studio_patch, only: studio_native_patch
    use forcad_studio_ui, only: build_ui, apply_workspace_selection
    use forcad_core, only: rk, curve_t => curve
    use forcad_studio_scene, only: refresh_studio_scene
    use forcad_studio_selection, only: selection_patch, selection_target_t, selection_replace
    implicit none(type, external)
    private
    character(*), parameter :: check_group = 'studio_widget_fixtures'

    public :: open_test_window, send_key, select_patch, send_mouse, wait_for_paint, add_corner_profile, &
        read_measurement

contains

    subroutine open_test_window(w, directory, width, height)
        type(studio_t), target, intent(inout) :: w
        character(*), intent(in) :: directory
        integer, intent(in) :: width, height

        call initialize_state(w)
        call build_ui(w, empty_document=.true.)
        call w%document%set_directory(directory)
        call w%window%resize(width, height)
        call w%window%show()
        call QApplication_processEvents()
    end subroutine open_test_window

    subroutine send_key(field,code)
        type(QLineEdit),intent(inout) :: field
        integer,intent(in) :: code
        type(QKeyEvent) :: event
        logical :: delivered
        call field%setFocus()
        call QApplication_processEvents()
        event=QKeyEvent(QEvent_KeyPress,code)
        delivered=QCoreApplication_sendEvent(field,event)
        call event%delete()
    end subroutine send_key

    subroutine select_patch(w, id,rank)
        type(studio_t), target, intent(inout) :: w
        integer,intent(in) :: id,rank
        call apply_workspace_selection(w,selection_target_t(selection_patch,id,rank),selection_replace)
    end subroutine select_patch

    subroutine send_mouse(receiver, event_type, point, button, buttons)
        class(QWidget), intent(in) :: receiver
        integer, intent(in) :: event_type, button, buttons
        real(rk), intent(in) :: point(2)
        type(QMouseEvent) :: event
        logical :: delivered

        event = QMouseEvent(event_type, point(1), point(2), button, buttons=buttons)
        delivered = QCoreApplication_sendEvent(receiver, event)
        call event%delete()
    end subroutine send_mouse

    subroutine wait_for_paint(ut, ti, w)
        use, intrinsic :: iso_fortran_env, only: int64
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        integer(int64) :: started

        started = 0
        do while (poll_events(started))
            if(.not.allocated(w%display_cache%pass).and..not.w%surface%boolProperty('studioSceneNeedsPaint'))return
        end do
        call fail_case(ut, ti, check_group, 'Viewport did not finish painting')
        return
    end subroutine wait_for_paint

    subroutine add_corner_profile(ut, ti, w,id)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t),intent(inout) :: w
        integer,intent(out) :: id
        type(studio_native_patch) :: source(1)
        type(curve_t) :: curve
        integer :: kind
        character(:),allocatable :: error
        real(rk) :: xyz(4,3)

        xyz(1,:)=[0,0,0]
        xyz(2,:)=[5,0,0]
        xyz(3,:)=[5,5,0]
        xyz(4,:)=[5,5,5]
        call curve%define([0.0_rk,0.0_rk,0.3_rk,0.7_rk,1.0_rk,1.0_rk],xyz,degree=1)
        allocate(source(1)%geometry,source=curve)
        call w%document%patches%publish(source,['Bent profile'],kind,id,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call refresh_studio_scene(w%document%scene,w%document%patches)
    end subroutine add_corner_profile

    subroutine read_measurement(data)
        class(*), intent(inout), optional :: data
        type(QCheckBox) :: pin
        type(QWidget) :: modal
        type(QLineEdit) :: value
        modal = QApplication_activeModalWidget()
        call modal%findChild('studioMeasureResult', value)
        call modal%findChild('studioShowMeasurement',pin)
        if(.not.pin%isNull())call pin%setChecked(.true.)
        select type (data)
        type is (qt_string)
            data%s = ''
            if (.not.value%isNull()) data%s = value%text()
        end select
        call modal%close()
    end subroutine read_measurement

end module test_studio_widget_fixtures

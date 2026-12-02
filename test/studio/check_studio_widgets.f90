module forcad_test_studio_widgets
    use forunittest, only: unit_tests
    use, intrinsic :: iso_c_binding, only: c_null_char, c_double
    use qt, only: QApplication, QWidget, QStackedWidget, QToolButton, QAbstractButton, QImage, QColor, QPainter, QLabel, QLineEdit, &
        QTimer_singleShot, QApplication_activeModalWidget
    use studio_assistant_system, only: set_process_environment
    use studio_signals, only: connect_notification
    use qt, only: qt_string
    use studio_state, only: studio_t
    use studio_commands, only: studio_samples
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
    logical :: wired(size(studio_samples))
    public :: run_studio_widgets_tests

contains

    subroutine run_studio_widgets_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(QApplication) :: app
        type(studio_t) :: studio
        type(qt_string), target :: dialog_text
        integer, target :: notifications
        type(QLineEdit) :: field
        type(QToolButton) :: tile
        type(QImage) :: image
        type(measurement_t) :: measures(3)
        integer :: i, status
        logical :: present_tiles, thumbnails, captions

        status = set_process_environment('QT_QPA_PLATFORM'//c_null_char,'offscreen'//c_null_char)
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
        call check_viewport_pixels(ut, ti)
        call studio%pages%delete()
        call app%delete()
    end subroutine run_studio_widgets_tests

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

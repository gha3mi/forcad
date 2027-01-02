!> Exercise native Qt events on the active Studio document.
program benchmark_studio
    use, intrinsic :: iso_fortran_env, only: compiler_version, output_unit, int64, dp => real64
    use qt, only: QApplication, QEvent_MouseButtonPress, QEvent_MouseButtonRelease, Qt_RightButton, Qt_NoButton
    use forcad_studio, only: target
    use forcad_render, only: ray_hit
    use benchmark_studio_options, only: integer_text, number_text
    use benchmark_studio_session, only: studio_session, frames, columns, rows, benchmark_peak_bytes
    use benchmark_studio_suite, only: run_suite
    use benchmark_statistics, only: percentiles
    implicit none(type, external)

    type(studio_session) :: run
    type(QApplication) :: app
    integer(int64) :: peak
    character(:), allocatable :: error

    call run%options%read()
    call run%initialize()
    if (len(run%options%suite) > 0) then
        app = QApplication()
        call run_suite(run%options, run%snapshot, run%directory%path(), run%threads, error)
        call app%delete()
        if (len(error) > 0) call run%fail(error)
        call run%directory%delete()
        stop 0, quiet = .true.
    end if

    call run%open_project()
    call run%open_outputs()
    print "(a)", compiler_version(), "OMP_NUM_THREADS="//trim(run%threads)
    associate (settings => run%options)
        print "(a)", "Spacing "//number_text(settings%quality%spacing)//" px, tolerance "// &
            number_text(settings%quality%tolerance)// &
            " px, samples/pixel "//integer_text(run%still_samples)//", adaptive "//trim(merge("on ", "off", &
                                                                                              settings%quality%adaptive))
        if (settings%quality%auto_fps) print "(a)", "Auto FPS target "//number_text(settings%quality%target_fps)
        print "(a,i0,a,i0,a,i0)", "Viewport ", run%width, " x ", run%height, "   Repeats ", settings%repeats
        print "(3a)", "Project ", run%project_name, run%setting_label
        if (.not. settings%meshes_only) then
            print "(4(a,i0))", "Visible patches ", sum(run%patches), "   Curves ", run%patches(1), &
                "   Surfaces ", run%patches(2), "   Volumes ", run%patches(3)
        end if
        if (settings%tracing) then
            print "(a,i0,a,i0,a,i0)", "Trace samples ", settings%trace_settings%samples, ", bounces ", &
                settings%trace_settings%bounces, &
                ", seed ", settings%trace_settings%seed
        else
            if (len(settings%interactions) == 0) print "(a)", "View     Action     Frames   Median ms      P95 ms          FPS"
        end if
    end associate
    flush (output_unit)
    if (run%options%filter /= "close") call run_view("fit")
    if (run%options%filter /= "fit") call run_view("close")
    if (len(run%options%csv) > 0) then
        close (run%unit)
        print "(a)", "Results saved to "//run%options%csv
    end if
    if (len(run%options%interactions) > 0) then
        close (run%interaction_unit)
        print "(a)", "Interaction timings saved to "//run%options%interactions
    end if
    if (len(run%options%stages) > 0) close (run%stage_unit)
    peak = benchmark_peak_bytes()
    if (peak >= 0) print "(a,f0.1,a)", "Peak resident memory ", real(peak, dp)/1048576, " MiB"
    call run%finish()

contains

    subroutine run_view(view)
        character(*), intent(in) :: view
        character(5), parameter :: actions(*) = [character(5)::"orbit", "zoom"]
        real(dp), allocatable :: elapsed(:, :, :)
        integer :: reference(4, columns, rows), picks(4, columns, rows)
        integer :: rep, action, i
        integer(int64) :: started, finished
        real(dp) :: x, y, ms, angles(2), scale, pan(2)

        if (.not. run%options%tracing .and. len(run%options%interactions) == 0) then
            allocate (elapsed(frames, run%options%repeats, 2))
        end if
        do rep = 0, run%options%repeats
            call system_clock(started)
            call run%studio%view%set_navigation(run%camera(:2), run%camera(3), run%camera(4:))
            call run%check_viewport()
            if (view == "close") then
                call run%studio%view%zoom(4.0_dp, 0.5_dp*run%width, 0.5_dp*run%height)
                call run%check_viewport()
            end if
            call run%settle()
            if (run%options%tracing) then
                call run%trace_still(view, rep)
                cycle
            else if (len(run%options%interactions) > 0) then
                call run%interact(view, rep)
                cycle
            end if
            ! Probe the settled camera separately. No picking occurs inside a timed gesture.
            call system_clock(finished)
            run%settle_ms = 1000.0_dp*(finished - started)/run%rate
            call system_clock(started)
            call sample_picks(picks)
            call system_clock(finished)
            run%pick_us = 1.0e6_dp*(finished - started)/run%rate/(columns*rows)
            call run%studio%view%navigation(angles, scale, pan)
            run%start_scale = scale/run%camera(3)
            x = 0.52_dp*run%width
            y = 0.60_dp*run%height
            call run%mouse(QEvent_MouseButtonPress, x, y, Qt_RightButton, Qt_RightButton)
            do action = 1, 2
                do i = 1, frames
                    call run%measure_frame(action, i, x, y, ms)
                    if (rep == 0) then
                        if (len(run%options%capture) > 0) call run%save_frame(view, trim(actions(action)), i)
                    else
                        elapsed(i, rep, action) = ms
                        if (len(run%options%csv) > 0) call run%record(view, trim(actions(action)), rep, i, ms)
                        if (len(run%options%stages) > 0) call run%record_stages(view, trim(actions(action)), rep, i, ms)
                    end if
                end do
                if (action == 1) call run%mouse(QEvent_MouseButtonRelease, x, y, Qt_RightButton, Qt_NoButton)
                call run%settle()
                if (rep == 0 .and. len(run%options%capture) > 0) call run%save_frame(view, "rest-"// &
                                                                                     trim(actions(action)), 1)
            end do
            call sample_picks(picks)
            if (rep == 0) then
                reference = picks
                if (len(run%options%capture) > 0) call save_picks(view, picks)
            else if (any(reference /= picks)) then
                call run%fail("Picking changed between passes")
            end if
        end do
        if (run%options%tracing .or. len(run%options%interactions) > 0) return
        do action = 1, 2
            call report(view, actions(action), reshape(elapsed(:, :, action), [frames*run%options%repeats]))
        end do
        print "(a,i0,a,i0,a)", trim(view)//" picks ", count(reference(1, :, :) > 0), " hits at ", columns*rows, &
            " positions, repeatable"
        flush (output_unit)
    end subroutine run_view

    subroutine sample_picks(picks)
        integer, intent(out) :: picks(4, columns, rows)
        type(target) :: hit
        type(ray_hit) :: details
        real(dp) :: x, y
        integer :: i, j

        do j = 1, rows
            y = real(run%height, dp)*j/(rows + 1)
            do i = 1, columns
                x = real(run%width, dp)*i/(columns + 1)
                if (run%options%meshes_only) then
                    hit = run%studio%view%pick_cell(x, y)
                    picks(:, i, j) = [hit%id, hit%part, hit%item, hit%feature]
                else
                    hit = run%studio%view%pick(x, y, details)
                    if (details%unresolved) call run%fail("Unresolved CAD pick")
                    picks(:, i, j) = [hit%rank, hit%id, hit%feature, hit%item]
                end if
            end do
        end do
    end subroutine sample_picks

    subroutine save_picks(view, picks)
        character(*), intent(in) :: view
        integer, intent(in) :: picks(4, columns, rows)
        integer :: io, file, i, j

        open (newunit=file, file=run%options%capture//"/"//view//"-picks.csv", status="new", action="write", &
              iostat=io)
        if (io /= 0) call run%fail("Cannot create pick results")
        if (run%options%meshes_only) then
            write (file, "(a)") "column,row,mesh,part,cell,face"
        else
            write (file, "(a)") "column,row,kind,variant,element,number"
        end if
        do j = 1, rows
            do i = 1, columns
                write (file, '(*(i0,:,","))') i, j, picks(:, i, j)
            end do
        end do
        close (file)
    end subroutine save_picks

    subroutine report(view, action, data)
        character(*), intent(in) :: view, action
        real(dp), intent(in) :: data(:)
        real(dp) :: latency(3)

        latency = percentiles(data)
        write (*, "(a,t10,a,t20,i6,3f13.2)") view, action, size(data), latency(:2), 1000.0_dp*size(data)/sum(data)
    end subroutine report
end program benchmark_studio

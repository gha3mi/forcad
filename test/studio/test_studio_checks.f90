module test_studio_checks
    use forunittest, only: unit_tests
    implicit none(type, external)
    private
    public :: check_result, require_result, setup_failed, fail_case, source_text, poll_events

contains

    ! Pump Qt until the caller observes its state. Reset started to zero
    ! for each wait. Bound wall time even when event processing is expensive.
    logical function poll_events(started) result(active)
        use, intrinsic :: iso_fortran_env, only: int64
        use qt, only: QApplication_processEvents, QThread_msleep
        integer(int64), intent(inout) :: started
        integer(int64) :: now, rate

        call system_clock(now, rate)
        if (started == 0) then
            started = now
        else
            active = now >= started .and. now - started < 10 * rate
            if (.not. active) return
            call QThread_msleep(2)
        end if
        call QApplication_processEvents()
        active = .true.
    end function poll_events

    function source_text(path) result(text)
        character(*), intent(in) :: path
        character(:), allocatable :: text
        integer :: unit, status, bytes

        open(newunit=unit, file=path, status="old", action="read", access="stream", form="unformatted", iostat=status)
        if (status == 0) then
            inquire(unit, size=bytes, iostat=status)
            if (status == 0) then
                allocate(character(max(0,bytes)) :: text)
                read(unit, iostat=status) text
            end if
            close(unit)
        end if
        if (status /= 0) text = ""
    end function source_text

    subroutine check_result(ut, ti, group, name, passed)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: group, name
        logical, intent(in) :: passed

        call ut%test(ti)%check(name=name, group=group, res=passed, expected=.true.)
        ti = ti + 1
    end subroutine check_result

    logical function require_result(ut, ti, group, name, passed) result(ready)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: group, name
        logical, intent(in) :: passed

        call check_result(ut, ti, group, name, passed)
        ready = passed
    end function require_result

    ! Report a broken fixture in place of its first unreachable assertion.
    subroutine fail_case(ut, ti, group, message)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: group, message

        call ut%test(ti)%check(name="Case prerequisite failed", group=group, msg=message, res=.false., expected=.true.)
        ti = ti + 1
    end subroutine fail_case

    logical function setup_failed(ut, ti, group, error, changed) result(failed)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: group, error
        logical, optional, intent(in) :: changed

        ! Some edits return an informational message even on success.
        if (present(changed)) then
            failed = .not. changed
        else
            failed = len(error) /= 0
        end if
        if (failed) call fail_case(ut, ti, group, error)
    end function setup_failed
end module test_studio_checks

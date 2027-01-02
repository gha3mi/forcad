!> Exercise a stateful host using the same two-node mesh buffer across runs.
module test_core_simulation
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use forcad_core, only: rk, analysis_data, simulation, mesh, curve
    use forunittest, only: unit_tests

    implicit none(type, external)
    private

    public :: run_simulation_tests
    integer, parameter, public :: simulation_checks = 13
    integer :: starts, polls, cancellations, releases
    real(rk) :: step_time, fraction
    logical :: has_result, last, fail_read

contains

    subroutine begin_run(fields)
        type(analysis_data), intent(inout) :: fields

        starts = starts + 1
        if (fields%set_id("root") == 0) call fields%update_set("root", [1])
    end subroutine begin_run

    subroutine read_result(fields, time, available, finished, progress)
        type(analysis_data), intent(inout) :: fields
        real(rk), intent(out) :: time, progress
        logical, intent(out) :: available, finished

        polls = polls + 1
        available = has_result
        finished = last
        time = step_time
        progress = fraction
        if (fail_read) then
            call fields%update_field("U", [0.0_rk])
        else if (available) then
            call fields%update_field("U", [0.0_rk, 2 * time])
        end if
    end subroutine read_result

    subroutine abort_run()
        cancellations = cancellations + 1
    end subroutine abort_run

    subroutine release_host()
        releases = releases + 1
    end subroutine release_host

    subroutine run_simulation_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(simulation) :: host, worker
        type(analysis_data) :: data, other
        type(curve) :: line
        type(mesh) :: grid
        real(rk) :: time, progress
        logical :: available, finished, ok

        starts = 0
        polls = 0
        cancellations = 0
        releases = 0
        has_result = .false.
        last = .false.
        fail_read = .false.
        fraction = -1.0_rk
        step_time = -2.0_rk
        call line%define(points = reshape([0.0_rk, 1.0_rk], [2, 1]))
        call grid%generate(line, [2], ok)
        call grid%analysis(data)
        call data%add_set("root", "node", [1])
        call data%add_field("U", "node", [0.0_rk, 0.0_rk])
        call host%update(data)
        call check("An unconnected simulation cannot start", ok .and. host%err%has_error() .and. .not. host%running())
        call host%connect(begin_run, read_result, abort_run, release_host)
        call host%connect(begin_run, read_result)
        ok = host%err%has_error()
        call host%move_to(worker)
        call host%disconnect()
        call check("An idle connection transfers without replacing or releasing callbacks", ok .and. releases == 0 &
            .and. worker%connected() .and. .not. host%connected())

        call worker%update(data)
        call worker%update(data)
        ok = worker%err%has_error()
        call worker%move_to(host)
        call check("An active run cannot overlap or transfer", ok .and. worker%err%has_error() .and. starts == 1 &
            .and. worker%running() .and. .not. host%connected())
        call worker%poll(data, time, available, finished, progress)
        call check("A pending poll permits unknown duration", worker%err%ok .and. .not. available .and. .not. finished &
            .and. progress == -1.0_rk)
        has_result = .true.
        fraction = 0.5_rk
        call worker%poll(data, time, available, finished, progress)
        ok = available .and. worker%err%ok .and. data%value(1, 2, 1) == -4.0_rk .and. progress == fraction
        step_time = 3.0_rk
        last = .true.
        fraction = 1.0_rk
        call worker%poll(data, time, available, finished, progress)
        call check("The last poll publishes a complete sample and preserves named sets", ok .and. worker%err%ok &
            .and. available .and. finished .and. .not. worker%running() .and. data%set_member(1, 1) == 1 &
            .and. data%value(1, 2, 1) == 6.0_rk .and. cancellations == 0)
        call worker%poll(data, time, available, finished, progress)
        call check("An inactive poll cannot replay a sample", worker%err%has_error() .and. .not. available .and. polls == 3)

        call worker%update(data)
        call worker%poll(data, time, available, finished, progress)
        call check("New static runs restart time", worker%err%ok .and. finished .and. available .and. starts == 2)
        last = .false.
        call worker%update(data)
        call worker%poll(data, time, available, finished, progress)
        call worker%poll(data, time, available, finished, progress)
        call check("Repeated sample times stop the run and suppress publication", worker%err%has_error() &
            .and. .not. available .and. finished .and. cancellations == 1)
        has_result = .false.
        fraction = ieee_value(0.0_rk, ieee_quiet_nan)
        call worker%update(data)
        call worker%poll(data, time, available, finished, progress)
        ok = worker%err%has_error() .and. finished
        fraction = 1.1_rk
        call worker%update(data)
        call worker%poll(data, time, available, finished, progress)
        call check("Progress must be finite and bounded", ok .and. worker%err%has_error() .and. finished)
        fraction = 1.0_rk
        last = .true.
        call worker%update(data)
        call worker%poll(data, time, available, finished, progress)
        call check("Completion without a sample is an error", worker%err%has_error() .and. finished .and. .not. available)

        call worker%update(data)
        call other%initialize(1, nodes = 3)
        call worker%poll(other, time, available, finished, progress)
        call check("An incompatible buffer aborts before polling the solver", worker%err%has_error() .and. finished &
            .and. polls == 9)
        fail_read = .true.
        has_result = .true.
        call worker%update(data)
        call worker%poll(data, time, available, finished, progress)
        call check("Host field errors reach the caller without publication", worker%err%has_error() .and. &
            .not. available .and. worker%err%get_code() == data%err%get_code())
        call data%err%reset()
        call worker%update(data)
        call worker%cancel()
        call worker%cancel()
        call worker%disconnect()
        call worker%disconnect()
        call check("Cancellation and release are idempotent", cancellations == 7 .and. releases == 1 &
            .and. .not. worker%running() .and. .not. worker%connected())

    contains

        subroutine check(name, passed)
            character(*), intent(in) :: name
            logical, intent(in) :: passed

            call ut%test(ti)%check(name = name, group = "core_simulation", res = passed, expected = .true.)
            ti = ti + 1
        end subroutine check
    end subroutine run_simulation_tests
end module test_core_simulation

!> Two host callbacks for a uniform rod. A real adapter would start a
!! solver and poll it for results in this same node order.
module example_solver_interface_callbacks
    use forcad_core, only: analysis_data, rk
    implicit none(type, external)
    private
    public :: start, read_temperature, cold, hot
    real(rk), parameter :: cold = 300, hot = 400  ! K

contains

    subroutine start(fields)
        type(analysis_data), intent(inout) :: fields
        real(rk) :: initial(fields%entity_count("node"))

        initial = cold
        call fields%add_field("Temperature", "node", initial, "K")
    end subroutine start

    subroutine read_temperature(fields, time, available, finished, progress)
        type(analysis_data), intent(inout) :: fields
        real(rk), intent(out) :: time, progress
        logical, intent(out) :: available, finished
        real(rk) :: temperature(fields%entity_count("node"))
        integer :: i

        ! For equally spaced nodes, (i-1)/(n-1) is the distance fraction.
        ! Steady conduction between 300 K and 400 K has a linear solution.
        do i = 1, size(temperature)
            temperature(i) = cold + (hot - cold) * (i - 1) / (size(temperature) - 1)
        end do
        call fields%update_field("Temperature", temperature)
        time = 0.0_rk
        progress = 1.0_rk
        available = .true.
        finished = .true.
    end subroutine read_temperature
end module example_solver_interface_callbacks

!> Receive a steady temperature field on an existing line mesh without Studio.
program example_solver_interface
    use forcad_core, only: rk, curve, mesh, analysis_data, simulation, diagnostic
    use example_solver_interface_callbacks, only: start, read_temperature, cold, hot
    implicit none(type, external)

    integer, parameter :: nodes = 9  ! Odd, so there is a midpoint node.
    type(curve) :: rod
    type(mesh) :: grid
    type(analysis_data) :: data
    type(simulation) :: solver
    type(diagnostic) :: issue
    real(rk) :: time, progress, midpoint
    logical :: ok, available, finished

    call rod%define(points=reshape([0.0_rk, 1.0_rk], [2, 1]))
    if (.not. rod%err%ok) error stop rod%err%get_message()
    call grid%generate(rod, [nodes], ok, issue)
    if (.not. ok) error stop issue%get_message()
    call grid%analysis(data)
    if (.not. data%err%ok) error stop data%err%get_message()

    call solver%connect(start, read_temperature)
    if (.not. solver%err%ok) error stop solver%err%get_message()
    call solver%update(data)
    if (.not. solver%err%ok) error stop solver%err%get_message()
    call solver%poll(data, time, available, finished, progress)
    if (.not. solver%err%ok) error stop solver%err%get_message()
    if (.not. available .or. .not. finished) error stop "Expected one steady result"
    call solver%disconnect()

    ! The received values stay with the analysis after disconnection.
    midpoint = data%value(data%field_id("Temperature"), (nodes + 1)/2, 1)
    if (abs(midpoint - (cold + hot)/2) > 1e-10_rk) error stop "Incorrect midpoint temperature"
    print "(a,f5.1,a)", "Midpoint temperature = ", midpoint, " K"
end program example_solver_interface

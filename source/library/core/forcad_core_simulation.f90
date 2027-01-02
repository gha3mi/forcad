!> One explicitly connected external solver. The host owns the solver state and
!! executes each callback serially. The same analysis buffer is reused from
!! update through the last poll. No mesh, geometry or result array is retained.
module forcad_core_simulation

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

    use fordebug, only: debug, debug_error

    use forcad_core_analysis, only: analysis_data
    use forcad_core_kinds, only: rk

    implicit none(type, external)
    private

    abstract interface
        subroutine solver_start(fields)
            import :: analysis_data
            implicit none(type, external)
            type(analysis_data), intent(inout) :: fields
        end subroutine solver_start

        subroutine solver_read(fields, time, available, finished, progress)
            import :: analysis_data, rk
            implicit none(type, external)
            type(analysis_data), intent(inout) :: fields
            real(rk), intent(out) :: time, progress
            logical, intent(out) :: available, finished
        end subroutine solver_read

        subroutine solver_action()
            implicit none(type, external)
        end subroutine solver_action
    end interface

    !> Register callbacks whose lifetime covers the entire connection. Use
    !! move_to to hand off the connection and disconnect to release it once.
    type, public :: simulation
        private
        type(debug), public :: err
        procedure(solver_start), pointer, nopass :: begin_run => null()
        procedure(solver_read), pointer, nopass :: read_result => null()
        procedure(solver_action), pointer, nopass :: abort_run => null(), release_host => null()
        logical :: active = .false., sampled = .false.
        real(rk) :: last_time = 0.0_rk
        integer :: layout(5) = 0
    contains
        procedure :: connect
        procedure :: connected
        procedure :: running
        procedure :: update
        procedure :: poll
        procedure :: cancel
        procedure :: disconnect
        procedure :: move_to
    end type simulation

contains

    !> Start and read report errors through fields%err. Neither callback may
    !! retain a reference to fields. Keep each call short to permit cancellation.
    subroutine connect(self, start, read, cancel, release)
        class(simulation), intent(inout) :: self
        procedure(solver_start) :: start
        procedure(solver_read) :: read
        procedure(solver_action), optional :: cancel, release

        call self%err%reset()
        if (self%connected()) then
            call self%err%set(code = 1816, category = "simulation", location = "connect", severity = debug_error, &
                message = "A solver is already connected.", suggestion = "Disconnect it before replacing the callbacks.")
            return
        end if
        self%begin_run => start
        self%read_result => read
        if (present(cancel)) self%abort_run => cancel
        if (present(release)) self%release_host => release
    end subroutine connect

    pure logical function connected(self)
        class(simulation), intent(in) :: self

        connected = associated(self%begin_run)
    end function connected

    pure logical function running(self)
        class(simulation), intent(in) :: self

        running = self%active
    end function running

    pure function extent(fields) result(layout)
        type(analysis_data), intent(in) :: fields
        integer :: layout(5)

        layout = [fields%rank(), fields%entity_count("node"), fields%entity_count("cell"), &
            fields%entity_count("coefficient"), fields%entity_count("element")]
    end function extent

    !> Begin a fresh run on an initialized mesh or spline analysis buffer.
    subroutine update(self, fields)
        class(simulation), intent(inout) :: self
        type(analysis_data), intent(inout) :: fields

        call self%err%reset()
        if (.not. self%connected() .or. self%active) then
            call self%err%set(code = 1817, category = "simulation", location = "update", severity = debug_error, &
                message = "A simulation requires an idle connection.", &
                suggestion = "Connect a solver and finish or cancel its previous run.")
            return
        end if
        if (.not. fields%err%ok) then
            self%err = fields%err
            return
        end if
        if (fields%rank() == 0) then
            call invalid_layout(self%err)
            return
        end if
        self%layout = extent(fields)
        self%sampled = .false.
        self%active = .true.
        call self%begin_run(fields)
        if (.not. fields%err%ok) then
            self%err = fields%err
        else if (any(extent(fields) /= self%layout)) then
            call invalid_layout(self%err)
        end if
        if (.not. self%err%ok) call abort_active(self)
    end subroutine update

    !> A completed static run returns a single sample. Transient sample times
    !! are in seconds. Progress is a fraction or -1 when the duration is unknown.
    subroutine poll(self, fields, time, available, finished, progress)
        class(simulation), intent(inout) :: self
        type(analysis_data), intent(inout) :: fields
        real(rk), intent(out) :: time, progress
        logical, intent(out) :: available, finished
        logical :: valid

        call self%err%reset()
        time = 0.0_rk
        progress = -1.0_rk
        available = .false.
        finished = .true.
        if (.not. self%active) then
            call self%err%set(code = 1818, category = "simulation", location = "poll", severity = debug_error, &
                message = "No simulation is running.", suggestion = "Begin a run before requesting results.")
            return
        end if
        if (any(extent(fields) /= self%layout)) then
            call invalid_layout(self%err)
            call abort_active(self)
            return
        end if

        call self%read_result(fields, time, available, finished, progress)
        if (.not. fields%err%ok) then
            self%err = fields%err
        else
            valid = ieee_is_finite(progress)
            if (valid) valid = progress == -1.0_rk .or. (progress >= 0.0_rk .and. progress <= 1.0_rk)
            if (.not. valid) then
                call self%err%set(code = 1819, category = "simulation", location = "poll", severity = debug_error, &
                    message = "Invalid solver progress.", suggestion = "Supply a fraction from zero to one or -1.")
            else if (available) then
                valid = ieee_is_finite(time)
                if (valid .and. self%sampled) valid = time > self%last_time
                if (.not. valid) then
                    call self%err%set(code = 1820, category = "simulation", location = "poll", severity = debug_error, &
                        message = "Invalid result time.", suggestion = "Use finite, strictly increasing times in seconds.")
                else if (fields%field_count() == 0 .or. any(extent(fields) /= self%layout)) then
                    call invalid_layout(self%err)
                else
                    self%sampled = .true.
                    self%last_time = time
                end if
            else if (finished .and. .not. self%sampled) then
                call self%err%set(code = 1821, category = "simulation", location = "poll", severity = debug_error, &
                    message = "The solver finished without a result.", suggestion = "Return at least one complete sample.")
            end if
        end if
        if (.not. self%err%ok) then
            available = .false.
            finished = .true.
            progress = -1.0_rk
            call abort_active(self)
        else if (finished) then
            self%active = .false.
        end if
    end subroutine poll

    subroutine invalid_layout(err)
        type(debug), intent(out) :: err

        call err%set(code = 1822, category = "simulation", location = "fields", severity = debug_error, &
            message = "Missing or incompatible simulation buffer.", &
            suggestion = "Use the same initialized owner and return at least one field.")
    end subroutine invalid_layout

    subroutine abort_active(self)
        class(simulation), intent(inout) :: self

        if (.not. self%active) return
        self%active = .false.
        if (associated(self%abort_run)) call self%abort_run()
    end subroutine abort_active

    !> Request termination once. Keep the connection available for another run.
    subroutine cancel(self)
        class(simulation), intent(inout) :: self

        call self%err%reset()
        call abort_active(self)
    end subroutine cancel

    subroutine disconnect(self)
        class(simulation), intent(inout) :: self

        call self%cancel()
        if (associated(self%release_host)) call self%release_host()
        nullify(self%begin_run, self%read_result, self%abort_run, self%release_host)
    end subroutine disconnect

    !> Transfer the callbacks without invoking their cancellation or release.
    subroutine move_to(self, destination)
        class(simulation), intent(inout) :: self
        type(simulation), intent(inout) :: destination

        call self%err%reset()
        if (.not. self%connected() .or. self%active .or. destination%connected()) then
            call self%err%set(code = 1823, category = "simulation", location = "move_to", severity = debug_error, &
                message = "Cannot transfer the solver connection.", &
                suggestion = "Use an idle connection and a disconnected destination.")
            return
        end if
        call destination%err%reset()
        destination%begin_run => self%begin_run
        destination%read_result => self%read_result
        destination%abort_run => self%abort_run
        destination%release_host => self%release_host
        nullify(self%begin_run, self%read_result, self%abort_run, self%release_host)
    end subroutine move_to

end module forcad_core_simulation

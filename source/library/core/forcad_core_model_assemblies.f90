!> Connected design results. Member identities are graph handles. The
!! local patch numbers of a connection index the ordered member list.
module forcad_core_model_assemblies

    use, intrinsic :: iso_fortran_env, only: int64

    use fordebug, only: debug, debug_error

    use forcad_core_connections, only: multipatch_connection, resolve_mesh_cells, valid_connection_metadata, &
        solve_control_correction, apply_control_correction
    use forcad_core_curve, only: nurbs_curve
    use forcad_core_kinds, only: rk
    use forcad_core_multipatch_curve, only: nurbs_multipatch_curve
    use forcad_core_multipatch_surface, only: nurbs_multipatch_surface
    use forcad_core_multipatch_volume, only: nurbs_multipatch_volume, structured_mesh_part, join_structured_mesh
    use forcad_core_surface, only: nurbs_surface
    use forcad_core_topology, only: disjoint_set_map, disjoint_set_union
    use forcad_core_volume, only: nurbs_volume

    implicit none(type, external)
    private

    public :: connected_group, connected_mesh, same_joins, write_joins, read_joins, fits_stream, group_error

    type :: connected_group
        integer :: definition_id = 0
        integer, allocatable :: members(:)
        type(nurbs_multipatch_curve), allocatable :: curves
        type(nurbs_multipatch_surface), allocatable :: surfaces
        type(nurbs_multipatch_volume), allocatable :: volumes
    contains

        procedure :: connect
        procedure :: edit_control
        procedure :: sample
    end type connected_group

    type :: connected_mesh
        real(rk), allocatable :: points(:, :)
        integer, allocatable :: cells(:, :), counts(:, :)
    end type connected_mesh

contains

    subroutine group_error(issue, code, location, message, suggestion)
        type(debug), intent(out) :: issue
        integer, intent(in) :: code
        character(*), intent(in) :: location, message, suggestion
        call issue%set(code = code, category = "multipatch", location = location, message = message, &
            suggestion = suggestion, severity = debug_error)
    end subroutine group_error

    ! Validate each interface with the native connect method. Test physical
    ! continuity once on the complete group, including nested trace spaces.
    subroutine connect(self, joins, error, diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        type(debug) :: issue
        class(connected_group), intent(inout) :: self
        type(multipatch_connection), intent(in) :: joins(:)
        character(:), allocatable, intent(out) :: error
        character(5), parameter :: sides(6) = [character(5) :: "u_min", "u_max", "v_min", "v_max", "w_min", "w_max"]
        character(5), parameter :: ends(2) = [character(5) :: "left", "right"]
        integer, allocatable :: parent(:), component(:)
        logical, allocatable :: used(:, :)
        real(rk), allocatable :: jet(:), transition(:, :, :, :), projective(:, :, :)
        real(rk), allocatable :: edge(:, :, :), factor(:, :)
        integer :: i, n, d, a, b, sa, sb, order
        logical :: reverse, geometric
        character(24) :: label

        n = size(self%members)
        d = 1
        if (allocated(self%surfaces)) d = 2
        if (allocated(self%volumes)) d = 3
        parent = [(i, i = 1, n)]
        allocate(used(2 * d, n), source = .false.)
        do i = 1, size(joins)
            associate (c => joins(i))
                if (.not. valid_connection_metadata(c, n, d) .or. (d < 3 .and. (c%is_swapped() .or. &
                    any(c%is_flipped([1, 2]))))) then
                    call invalid_join()
                    return
                end if
                a = c%patch_id_a()
                b = c%patch_id_b()
                sa = c%side_id_a()
                sb = c%side_id_b()
                order = c%continuity()
                if (order < 0 .or. (a == b .and. sa == sb)) then
                    call invalid_join()
                    return
                end if
                if (used(sa, a) .or. used(sb, b)) then
                    call group_error(issue, 1471, "assembly", "A boundary belongs to more than one join.", &
                        "Remove the duplicate join or select a free boundary.")
                    call join_failure()
                    return
                end if
                used(sa, a) = .true.
                used(sb, b) = .true.
                call disjoint_set_union(parent, a, b)
                reverse = c%is_reversed()
                geometric = c%is_geometric()
                if (geometric) then
                    jet = c%reparameterization()
                    if (size(jet) == 0) deallocate(jet)
                    if (c%has_transition_jet()) transition = c%transition_jet()
                    if (c%has_projective_jet()) projective = c%projective_jet()
                end if
                select case (d)
                case (1)
                    call self%curves%connect(a, ends(sa), b, ends(sb), order, reverse, geometric, jet)
                    if (self%curves%err%has_error()) then
                        issue = self%curves%err
                        call join_failure()
                        return
                    end if
                case (2)
                    if (allocated(transition)) edge = transition(:, 1, :, :)
                    if (allocated(projective)) factor = projective(:, 1, :)
                    call self%surfaces%connect(a, sides(sa), b, sides(sb), order, reverse, geometric, jet, edge, factor)
                    if (allocated(edge)) deallocate(edge)
                    if (allocated(factor)) deallocate(factor)
                    if (self%surfaces%err%has_error()) then
                        issue = self%surfaces%err
                        call join_failure()
                        return
                    end if
                case default
                    call self%volumes%connect(a, sides(sa), b, sides(sb), order, reverse, c%is_swapped(), &
                        c%is_flipped([1, 2]), geometric, jet, transition, projective)
                    if (self%volumes%err%has_error()) then
                        issue = self%volumes%err
                        call join_failure()
                        return
                    end if
                end select
                if (allocated(jet)) deallocate(jet)
                if (allocated(transition)) deallocate(transition)
                if (allocated(projective)) deallocate(projective)
            end associate
        end do
        call disjoint_set_map(parent, component)
        if (any(component /= component(1))) then
            call group_error(issue, 1472, "assembly", "The assembly contains disconnected members.", &
                "Connect every member of the assembly.")
        else
            if (allocated(self%curves)) call self%curves%check_interfaces(issue)
            if (allocated(self%surfaces)) call self%surfaces%check_interfaces(issue)
            if (allocated(self%volumes)) call self%volumes%check_interfaces(issue)
        end if
        error = trim(issue%get_message())
        if (present(diagnostic)) diagnostic = issue

    contains

        subroutine invalid_join()
            call group_error(issue, 1470, "assembly", "The join has an invalid orientation or continuity order.", &
                "Choose distinct boundaries with a valid orientation and continuity order.")
            call join_failure()
        end subroutine invalid_join

        subroutine join_failure()
            write(label, "(i0)") i
            error = "Join " // trim(label) // " - " // trim(issue%get_message())
            if (present(diagnostic)) diagnostic = issue
        end subroutine join_failure
    end subroutine connect

    ! Reassemble from exact controls, without mutating the driving patches.
    ! The compact map shares a single edit across every copy of a control.
    subroutine edit_control(self, member, index, values, joins, result, error, diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        class(connected_group), intent(in) :: self
        integer, intent(in) :: member, index
        real(rk), intent(in) :: values(:)
        type(multipatch_connection), intent(in) :: joins(:)
        type(connected_group), intent(out) :: result
        character(:), allocatable, intent(out) :: error
        integer, allocatable :: offsets(:), map(:), rows(:), columns(:)
        real(rk), allocatable :: work(:, :), coeff(:), delta(:, :)
        real(rk) :: origin(3), current
        logical, allocatable :: pinned(:)
        type(debug) :: status
        type(nurbs_curve) :: curve
        type(nurbs_surface) :: surface
        type(nurbs_volume) :: volume
        integer :: i, n, selected
        logical :: affected

        if (member < 1 .or. member > size(self%members) .or. index < 1) then
            call invalid_control()
            return
        end if
        if (allocated(self%curves)) then
            offsets = self%curves%dof_offsets()
            if (index > offsets(member + 1) - offsets(member)) then
                call invalid_control()
                return
            end if
            map = self%curves%dof_map()
            call self%curves%dof_constraint(rows, columns, coeff, field = .true., err = status)
            allocate(result%curves)
        else if (allocated(self%surfaces)) then
            offsets = self%surfaces%dof_offsets()
            if (index > offsets(member + 1) - offsets(member)) then
                call invalid_control()
                return
            end if
            map = self%surfaces%dof_map()
            call self%surfaces%dof_constraint(rows, columns, coeff, field = .true., err = status)
            allocate(result%surfaces)
        else
            offsets = self%volumes%dof_offsets()
            if (index > offsets(member + 1) - offsets(member)) then
                call invalid_control()
                return
            end if
            map = self%volumes%dof_map()
            call self%volumes%dof_constraint(rows, columns, coeff, field = .true., err = status)
            allocate(result%volumes)
        end if
        if (status%has_error()) then
            call reject_control()
            return
        end if
        if (any(map < 1)) then
            call group_error(status, 1474, "edit_control", "The assembly control map is incomplete.", &
                "Check the member connections before editing shared controls.")
            call reject_control()
            return
        end if
        selected = map(offsets(member) + index)
        n = maxval(map)
        allocate(work(n, 4), source = 0.0_rk)
        allocate(pinned(n), source = .false.)
        pinned(selected) = .true.
        origin = 0
        if (size(values) == 1) then
            ! With the pivot at the selected point a pure weight edit has
            ! zero coordinate increment in homogeneous coordinates.
            if (allocated(self%curves)) then
                curve = self%curves%patch(member)
                origin = curve%control_points(index)
                current = curve%weight(index)
            else if (allocated(self%surfaces)) then
                surface = self%surfaces%patch(member)
                origin = surface%control_points(index)
                current = surface%weight(index)
            else
                volume = self%volumes%patch(member)
                origin = volume%control_points(index)
                current = volume%weight(index)
            end if
            if (current == 0) current = 1
            if (current < 1) then
                if (values(1) > huge(current) * current) then
                    call group_error(status, 1475, "edit_control", "The weight ratio exceeds the supported range.", &
                        "Use a new weight closer to the current weight.")
                    call reject_control()
                    return
                end if
            end if
            work(selected, 4) = values(1) / current - 1
        else
            work(selected, :3) = values
        end if
        call solve_control_correction(rows, columns, coeff, map, pinned, work, delta, error, diagnostic = diagnostic)
        if (len(error) /= 0) return
        result%members = self%members
        do i = 1, size(self%members)
            affected = any(delta(map(offsets(i) + 1:offsets(i + 1)), :) /= 0)
            if (allocated(self%curves)) then
                curve = self%curves%patch(i)
                if (affected) call correct(curve, curve%control_points(), curve%stored_weights())
                call result%curves%add_patch(curve)
                if (result%curves%err%has_error()) then
                    status = result%curves%err
                    call reject_control()
                    return
                end if
            else if (allocated(self%surfaces)) then
                surface = self%surfaces%patch(i)
                if (affected) call correct(surface, surface%control_points(), surface%stored_weights())
                call result%surfaces%add_patch(surface)
                if (result%surfaces%err%has_error()) then
                    status = result%surfaces%err
                    call reject_control()
                    return
                end if
            else
                volume = self%volumes%patch(i)
                if (affected) call correct(volume, volume%control_points(), volume%stored_weights())
                call result%volumes%add_patch(volume)
                if (result%volumes%err%has_error()) then
                    status = result%volumes%err
                    call reject_control()
                    return
                end if
            end if
        end do
        call result%connect(joins, error, diagnostic)

    contains

        subroutine invalid_control()
            call group_error(status, 1473, "edit_control", "The assembly control does not exist.", &
                "Select a member and a control within its control net.")
            call reject_control()
        end subroutine invalid_control

        subroutine reject_control()
            error = trim(status%get_message())
            if (present(diagnostic)) diagnostic = status
        end subroutine reject_control

        subroutine correct(patch, x, w)
            class(*), intent(inout) :: patch
            real(rk), intent(in) :: x(:, :), w(:)
            real(rk), allocatable :: xyz(:, :), wc(:)
            integer :: j, id
            real(rk) :: increment(4)
            logical :: reweight

            xyz = x
            allocate(wc(size(x, 1)), source = 1.0_rk)
            if (size(w) > 0) wc = w
            reweight = .false.
            do j = 1, size(x, 1)
                id = map(offsets(i) + j)
                if (all(delta(id, :) == 0)) cycle
                increment = delta(id, :)
                call apply_control_correction(xyz(j, :), wc(j), increment, origin)
                if (delta(id, 4) /= 0) reweight = .true.
            end do
            select type(patch)
                type is(nurbs_curve)
                call patch%set_control_points(xyz)
                if (reweight .and. patch%err%ok) call patch%set_weights(wc)
                type is(nurbs_surface)
                call patch%set_control_points(xyz)
                if (reweight .and. patch%err%ok) call patch%set_weights(wc)
                type is(nurbs_volume)
                call patch%set_control_points(xyz)
                if (reweight .and. patch%err%ok) call patch%set_weights(wc)
            end select
        end subroutine correct
    end subroutine edit_control

    ! The geometry is immutable here. Estimate and synchronize before any
    ! grids are allocated, and keep only one temporary sampled patch alive.
    subroutine sample(self, joins, by_size, x, mesh, error, diagnostic)
        use forcad_core_connections, only: invalid_counts, sampling_limit
        type(debug), optional, intent(out) :: diagnostic
        class(connected_group), intent(in) :: self
        type(multipatch_connection), intent(in) :: joins(:)
        logical, intent(in) :: by_size
        real(rk), intent(in) :: x(:)
        type(connected_mesh), intent(out) :: mesh
        character(:), allocatable, intent(out) :: error
        type(structured_mesh_part), allocatable :: parts(:)
        type(nurbs_curve) :: curve
        type(nurbs_surface) :: surface
        type(nurbs_volume) :: volume
        type(debug) :: status
        integer, allocatable :: requested(:, :), resolved(:, :), segments(:)
        integer :: i, d, n

        n = size(self%members)
        d = 1
        if (allocated(self%surfaces)) d = 2
        if (allocated(self%volumes)) d = 3
        if (size(x) /= merge(1, d, by_size)) then
            call invalid_counts(status)
        else if (by_size) then
            select case (d)
            case (1)
                call self%curves%target_samples(x(1), segments, status)
                if (status%ok) requested = reshape(segments, [1, n])
            case (2)
                call self%surfaces%target_samples(x(1), requested, status)
            case default
                call self%volumes%target_samples(x(1), requested, status)
            end select
            if (status%ok) requested = requested - 1
        else if (.not. all(x >= 1.0_rk)) then
            call invalid_counts(status)
        else if (any(x >= real(huge(1), rk))) then
            call sampling_limit(status)
        else if (any(x /= aint(x))) then
            call invalid_counts(status)
        else
            requested = spread(int(x), 2, n)
        end if
        if (status%ok) call resolve_mesh_cells(d, n, joins, size(joins), requested, mesh%counts, status)
        if (.not. status%ok) then
            if (present(diagnostic)) diagnostic = status
            error = trim(status%get_message())
            return
        end if
        resolved = mesh%counts + 1
        allocate(parts(n))
        do i = 1, n
            parts(i)%samples(:d) = resolved(:, i)
            select case (d)
            case (1)
                curve = self%curves%patch(i)
                call curve%sample(counts = resolved(1, i))
                if (curve%err%has_error()) then
                    error = trim(curve%err%get_message())
                    if (present(diagnostic)) diagnostic = curve%err
                    return
                end if
                parts(i)%points = curve%samples()
                parts(i)%cells = curve%sample_cells()
            case (2)
                surface = self%surfaces%patch(i)
                call surface%sample(counts = [resolved(1, i), resolved(2, i)])
                if (surface%err%has_error()) then
                    error = trim(surface%err%get_message())
                    if (present(diagnostic)) diagnostic = surface%err
                    return
                end if
                parts(i)%points = surface%samples()
                parts(i)%cells = surface%sample_cells()
            case default
                volume = self%volumes%patch(i)
                call volume%sample(counts = [resolved(1, i), resolved(2, i), resolved(3, i)])
                if (volume%err%has_error()) then
                    error = trim(volume%err%get_message())
                    if (present(diagnostic)) diagnostic = volume%err
                    return
                end if
                parts(i)%points = volume%samples()
                parts(i)%cells = volume%sample_cells()
            end select
        end do
        call join_structured_mesh(d, parts, joins, mesh%points, mesh%cells, error, diagnostic = diagnostic)
    end subroutine sample

    ! Keep the checkpoint independent of the native connection's internal
    ! trace prolongation cache. Recompute it on the rebuilt knot spaces.
    function join_header(c) result(header)
        type(multipatch_connection), intent(in) :: c
        integer :: header(10)

        header = [c%patch_id_a(), c%side_id_a(), c%patch_id_b(), c%side_id_b(), c%continuity(), merge(1, 0, &
            [c%is_reversed(), c%is_swapped(), c%is_flipped([1, 2]), c%is_geometric()])]
    end function join_header

    logical function same_joins(a, b) result(same)
        type(multipatch_connection), intent(in) :: a(:), b(:)
        integer :: i

        same = .false.
        if (size(a) /= size(b)) return
        do i = 1, size(a)
            if (any(join_header(a(i)) /= join_header(b(i)))) return
            associate (x => a(i)%reparameterization(), y => b(i)%reparameterization())
                if (size(x) /= size(y)) return
                if (any(x /= y)) return
            end associate
            associate (x => a(i)%transition_jet(), y => b(i)%transition_jet())
                if (any(shape(x) /= shape(y))) return
                if (any(x /= y)) return
            end associate
            associate (x => a(i)%projective_jet(), y => b(i)%projective_jet())
                if (any(shape(x) /= shape(y))) return
                if (any(x /= y)) return
            end associate
        end do
        same = .true.
    end function same_joins

    subroutine write_joins(unit, joins, status)
        integer, intent(in) :: unit
        type(multipatch_connection), intent(in) :: joins(:)
        integer, intent(out) :: status
        integer :: i
        real(rk), allocatable :: r(:), t(:, :, :, :), p(:, :, :)

        write(unit, iostat = status) size(joins)
        do i = 1, size(joins)
            if (status /= 0) return
            write(unit, iostat = status) join_header(joins(i))
            if (status /= 0) return
            if (.not. joins(i)%is_geometric()) cycle
            ! Keep explicit arrays for native stream I/O across compilers.
            r = joins(i)%reparameterization()
            t = joins(i)%transition_jet()
            p = joins(i)%projective_jet()
            write(unit, iostat = status) size(r), shape(t), shape(p), r, t, p
            if (status /= 0) return
        end do
    end subroutine write_joins

    logical function fits_array(unit, dims) result(ok)
        integer, intent(in) :: unit, dims(:)
        integer(int64) :: bytes
        integer :: i

        ok = all(dims == 0)
        if (ok .or. any(dims <= 0)) return
        bytes = storage_size(0.0_rk) / 8
        do i = 1, size(dims)
            if (bytes > huge(bytes) / dims(i)) return
            bytes = bytes * dims(i)
        end do
        ok = fits_stream(unit, bytes)
    end function fits_array

    subroutine read_joins(unit, joins, status)
        integer, intent(in) :: unit
        type(multipatch_connection), allocatable, intent(out) :: joins(:)
        integer, intent(out) :: status
        integer :: n, i, h(10), nr, t(4), p(3), ios
        real(rk), allocatable :: jet(:), transition(:, :, :, :), projective(:, :, :)

        status = 1
        read(unit, iostat = ios) n
        if (ios /= 0) return
        if (n < 1 .or. .not. fits_stream(unit, 10_int64 * n * (storage_size(n) / 8))) return
        allocate(joins(n))
        do i = 1, n
            read(unit, iostat = ios) h
            if (ios /= 0) return
            if (any(h(6:) < 0) .or. any(h(6:) > 1)) return
            if (h(10) == 1) then
                read(unit, iostat = ios) nr, t, p
                if (ios /= 0) return
                if (.not. fits_array(unit, [nr]) .or. .not. fits_array(unit, t) .or. .not. fits_array(unit, p)) return
                if (nr > 0) then
                    allocate(jet(nr))
                    read(unit, iostat = ios) jet
                    if (ios /= 0) return
                end if
                if (t(1) > 0) then
                    allocate(transition(t(1), t(2), t(3), t(4)))
                    read(unit, iostat = ios) transition
                    if (ios /= 0) return
                end if
                if (p(1) > 0) then
                    allocate(projective(p(1), p(2), p(3)))
                    read(unit, iostat = ios) projective
                    if (ios /= 0) return
                end if
            end if
            call joins(i)%define(h(1), h(2), h(3), h(4), h(5), h(6) == 1, h(7) == 1, h(8:9) == 1, h(10) == 1, jet, &
                transition, projective)
            if (allocated(jet)) deallocate(jet)
            if (allocated(transition)) deallocate(transition)
            if (allocated(projective)) deallocate(projective)
        end do
        status = 0
    end subroutine read_joins

    logical function fits_stream(unit, n)
        integer, intent(in) :: unit
        integer(int64), intent(in) :: n
        integer(int64) :: bytes, pos
        integer :: status

        inquire(unit = unit, size = bytes, pos = pos, iostat = status)
        fits_stream = .false.
        if (status == 0) fits_stream = n >= 0 .and. bytes - pos + 1 >= n
    end function fits_stream
end module forcad_core_model_assemblies

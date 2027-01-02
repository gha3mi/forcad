!> Solver-neutral named regions and result fields. A collection owns only its
!! analysis data. Coordinates, connectivity and basis functions stay on the
!! original mesh or spline. Reinitialize after changing its numbering.
module forcad_core_analysis

    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

    use fordebug, only: debug, debug_error

    use forcad_core_grid, only: fill_uniform
    use forcad_core_kinds, only: rk
    use forcad_core_knots, only: active_span_count, knot_start, knot_end
    use forcad_core_splines, only: basis_bspline_der_all_active, tensor_basis_derivative_at, tensor_basis_derivative_local

    implicit none(type, external)
    private

    public :: analysis_data, spline_analysis, spline_field, sample_spline_field, mesh_field

    ! Sets and fields have separate namespaces but identical catalog operations.
    type :: entry
        character(:), allocatable :: name, unit
        character(11) :: location = ""
        integer, allocatable :: ids(:), sides(:)
        real(rk), allocatable :: values(:, :)
        integer :: offset = 0
    end type entry

    ! Retained samples own only result columns. Indexed samples own only a time.
    type :: sample
        real(rk) :: time = 0.0_rk
        real(rk), allocatable :: values(:)
    end type sample

    type :: timeline
        type(sample), allocatable :: steps(:)
        integer :: first = 1, count = 0, capacity = 0, width = 0
        character(:), allocatable :: path
        integer(int64) :: position = 0, stride = 0
        integer(int64), allocatable :: guard
    end type timeline

    !> IDs are one-based in the owner's numbering. Fields use
    !! values(entity,component). Names are case-sensitive within each catalog.
    !! Indices are valid until removal. Missing indices return zero or empty text.
    type :: analysis_data
        private
        type(debug), public :: err
        integer :: dimensions = 0, nodes = 0, cells = 0, coefficients = 0, elements = 0
        integer, allocatable :: controls(:), spans(:), numbering(:)
        type(entry), allocatable :: sets(:), fields(:)
        type(timeline), allocatable :: series
        real(rk), allocatable :: window(:, :)
    contains
        procedure :: initialize
        procedure :: clear
        procedure :: move_to
        procedure :: rank => data_rank
        procedure :: entity_count
        procedure :: global_id
        procedure :: add_set
        procedure :: update_set
        procedure :: rename_set
        procedure :: remove_set
        procedure :: move_set
        procedure :: get_set
        procedure :: visit_set
        procedure :: set_count
        procedure :: set_id
        procedure :: set_name
        procedure :: set_location
        procedure :: set_size
        procedure :: set_member
        procedure :: in_set
        procedure :: set_side
        procedure, private :: add_components, add_scalar
        generic :: add_field => add_components, add_scalar
        procedure, private :: update_components, update_scalar
        generic :: update_field => update_components, update_scalar
        procedure :: rename_field
        procedure :: remove_field
        procedure :: move_field
        procedure :: get_field
        procedure :: visit_field
        procedure :: field_count
        procedure :: field_id
        procedure :: field_name
        procedure :: field_location
        procedure :: field_unit
        procedure :: components
        procedure :: value
        procedure :: range => field_range
        procedure :: compatible
        procedure :: snapshot
        procedure :: copy_fields
        procedure :: exchange_fields
        procedure :: append_step
        procedure :: clear_steps
        procedure :: step_count
        procedure :: step_time
        procedure :: step_index
        procedure :: is_transient
        procedure :: select_step
        procedure :: set_time
        procedure :: read_step
        procedure :: history
        procedure :: series_range
        procedure :: index_series
        procedure :: write_steps
        procedure :: is_indexed
        procedure :: relink
        procedure :: materialize
    end type analysis_data

    abstract interface
        subroutine set_reader(ids, sides)
            implicit none(type, external)
            integer, intent(in) :: ids(:)
            integer, optional, intent(in) :: sides(:)
        end subroutine set_reader

        subroutine field_reader(values)
            import rk
            implicit none(type, external)
            real(rk), intent(in) :: values(:, :)
        end subroutine field_reader
    end interface

    interface
        module subroutine get_field(self, name, values, step, time, interpolate, row)
            implicit none(type, external)
            class(analysis_data), intent(inout) :: self
            character(*), intent(in) :: name
            real(rk), allocatable, intent(out) :: values(:, :)
            integer, optional, intent(in) :: step
            real(rk), optional, intent(in) :: time
            logical, optional, intent(in) :: interpolate
            integer, optional, intent(in) :: row
        end subroutine get_field

        pure module subroutine append_step(self, time, fields, capacity)
            implicit none(type, external)
            class(analysis_data), intent(inout) :: self
            real(rk), intent(in) :: time
            character(*), optional, intent(in) :: fields(:)
            integer, optional, intent(in) :: capacity
        end subroutine append_step

        pure module subroutine copy_fields(self, source)
            implicit none(type, external)
            class(analysis_data), intent(inout) :: self
            type(analysis_data), intent(in) :: source
        end subroutine copy_fields

        pure module subroutine exchange_fields(self, other, subset)
            implicit none(type, external)
            class(analysis_data), intent(inout) :: self
            type(analysis_data), intent(inout) :: other
            logical, optional, intent(in) :: subset
        end subroutine exchange_fields

        pure module subroutine snapshot(self, destination, fields, include_sets)
            implicit none(type, external)
            class(analysis_data), intent(in) :: self
            type(analysis_data), intent(out) :: destination
            character(*), optional, intent(in) :: fields(:)
            logical, optional, intent(in) :: include_sets
        end subroutine snapshot

        module subroutine select_step(self, step)
            implicit none(type, external)
            class(analysis_data), intent(inout) :: self
            integer, intent(in) :: step
        end subroutine select_step

        module subroutine set_time(self, time, interpolate)
            implicit none(type, external)
            class(analysis_data), intent(inout) :: self
            real(rk), intent(in) :: time
            logical, optional, intent(in) :: interpolate
        end subroutine set_time

        module subroutine read_step(self, destination, step, time, interpolate)
            implicit none(type, external)
            class(analysis_data), intent(in) :: self
            type(analysis_data), intent(inout) :: destination
            integer, optional, intent(in) :: step
            real(rk), optional, intent(in) :: time
            logical, optional, intent(in) :: interpolate
        end subroutine read_step

        module subroutine history(self, name, row, times, values, component, first, last, err)
            implicit none(type, external)
            class(analysis_data), intent(in) :: self
            character(*), intent(in) :: name
            integer, intent(in) :: row
            real(rk), allocatable, intent(out) :: times(:), values(:)
            integer, optional, intent(in) :: component, first, last
            type(debug), optional, intent(out) :: err
        end subroutine history

        module subroutine series_range(self, id, component, lower, upper, err)
            implicit none(type, external)
            class(analysis_data), intent(in) :: self
            integer, intent(in) :: id, component
            real(rk), intent(out) :: lower, upper
            type(debug), optional, intent(out) :: err
        end subroutine series_range

        module subroutine index_series(self, path, times, ids, first_pos, guard)
            implicit none(type, external)
            class(analysis_data), intent(inout) :: self
            character(*), intent(in) :: path
            integer, intent(in) :: ids(:)
            real(rk), intent(in) :: times(:)
            integer(int64), intent(in) :: first_pos
            integer(int64), optional, intent(in) :: guard
        end subroutine index_series

        module subroutine relink(self, path, first_pos, guard)
            implicit none(type, external)
            class(analysis_data), intent(inout) :: self
            character(*), intent(in) :: path
            integer(int64), intent(in) :: first_pos, guard
        end subroutine relink

        module subroutine materialize(self, err)
            implicit none(type, external)
            class(analysis_data), intent(inout) :: self
            type(debug), intent(out) :: err
        end subroutine materialize

        module subroutine write_steps(self, unit, err)
            implicit none(type, external)
            class(analysis_data), intent(in) :: self
            integer, intent(in) :: unit
            type(debug), intent(out) :: err
        end subroutine write_steps
    end interface

contains

    pure subroutine clear(self)
        class(analysis_data), intent(inout) :: self
        call self%err%reset()
        self%dimensions = 0
        self%nodes = 0
        self%cells = 0
        self%coefficients = 0
        self%elements = 0
        if (allocated(self%controls)) deallocate(self%controls)
        if (allocated(self%spans)) deallocate(self%spans)
        if (allocated(self%numbering)) deallocate(self%numbering)
        if (allocated(self%sets)) deallocate(self%sets)
        if (allocated(self%fields)) deallocate(self%fields)
        if (allocated(self%series)) deallocate(self%series)
        if (allocated(self%window)) deallocate(self%window)
    end subroutine clear

    !> A view that already owns its numbering can initialize counts directly.
    !! For a mesh or spline use owner%analysis(data) to derive them.
    pure subroutine initialize(self, rank, nodes, cells, coefficients, elements)
        class(analysis_data), intent(inout) :: self
        integer, intent(in) :: rank
        integer, optional, intent(in) :: nodes, cells, coefficients, elements
        integer :: n(4)

        n = 0
        if (present(nodes)) n(1) = nodes
        if (present(cells)) n(2) = cells
        if (present(coefficients)) n(3) = coefficients
        if (present(elements)) n(4) = elements
        call self%err%reset()
        if (rank < 1 .or. rank > 3 .or. any(n < 0) .or. all(n == 0)) then
            call self%err%set(code = 1801, category = "analysis", location = "initialize", severity = debug_error, &
                message = "Invalid analysis rank or entity count.", &
                suggestion = "Provide a rank of 1, 2 or 3 and nonnegative counts with at least one entity.")
            return
        end if
        call self%clear()
        self%dimensions = rank
        self%nodes = n(1)
        self%cells = n(2)
        self%coefficients = n(3)
        self%elements = n(4)
    end subroutine initialize

    pure subroutine move_to(self, destination)
        class(analysis_data), intent(inout) :: self
        type(analysis_data), intent(out) :: destination

        destination%dimensions = self%dimensions
        destination%nodes = self%nodes
        destination%cells = self%cells
        destination%coefficients = self%coefficients
        destination%elements = self%elements
        call move_alloc(self%controls, destination%controls)
        call move_alloc(self%spans, destination%spans)
        call move_alloc(self%numbering, destination%numbering)
        call move_alloc(self%sets, destination%sets)
        call move_alloc(self%fields, destination%fields)
        call move_alloc(self%series, destination%series)
        call move_alloc(self%window, destination%window)
        call self%clear()
    end subroutine move_to

    pure integer function data_rank(self)
        class(analysis_data), intent(in) :: self
        data_rank = self%dimensions
    end function data_rank

    pure integer function entity_count(self, location) result(n)
        class(analysis_data), intent(in) :: self
        character(*), intent(in) :: location

        select case (location)
        case ("node")
            n = self%nodes
        case ("cell", "side")
            n = self%cells
        case ("coefficient")
            n = self%coefficients
        case ("element")
            n = self%elements
        case default
            n = 0
        end select
    end function entity_count

    pure integer function set_count(self)
        class(analysis_data), intent(in) :: self
        set_count = 0
        if (allocated(self%sets)) set_count = size(self%sets)
    end function set_count

    pure integer function field_count(self)
        class(analysis_data), intent(in) :: self
        field_count = 0
        if (allocated(self%fields)) field_count = size(self%fields)
    end function field_count

    pure integer function lookup(items, name) result(id)
        type(entry), allocatable, intent(in) :: items(:)
        character(*), intent(in) :: name
        integer :: i

        id = 0
        if (.not. allocated(items)) return
        do i = 1, size(items)
            if (items(i)%name /= name) cycle
            id = i
            return
        end do
    end function lookup

    pure integer function set_id(self, name)
        class(analysis_data), intent(in) :: self
        character(*), intent(in) :: name
        set_id = lookup(self%sets, name)
    end function set_id

    pure integer function field_id(self, name)
        class(analysis_data), intent(in) :: self
        character(*), intent(in) :: name
        field_id = lookup(self%fields, name)
    end function field_id

    pure function set_name(self, id) result(name)
        class(analysis_data), intent(in) :: self
        integer, intent(in) :: id
        character(:), allocatable :: name
        name = ""
        if (id > 0 .and. id <= self%set_count()) name = self%sets(id)%name
    end function set_name

    pure function field_name(self, id) result(name)
        class(analysis_data), intent(in) :: self
        integer, intent(in) :: id
        character(:), allocatable :: name
        name = ""
        if (id > 0 .and. id <= self%field_count()) name = self%fields(id)%name
    end function field_name

    pure function field_unit(self, id) result(unit)
        class(analysis_data), intent(in) :: self
        integer, intent(in) :: id
        character(:), allocatable :: unit
        unit = ""
        if (id > 0 .and. id <= self%field_count()) unit = self%fields(id)%unit
    end function field_unit

    pure function set_location(self, id) result(location)
        class(analysis_data), intent(in) :: self
        integer, intent(in) :: id
        character(11) :: location
        location = ""
        if (id > 0 .and. id <= self%set_count()) location = self%sets(id)%location
    end function set_location

    pure function field_location(self, id) result(location)
        class(analysis_data), intent(in) :: self
        integer, intent(in) :: id
        character(11) :: location
        location = ""
        if (id > 0 .and. id <= self%field_count()) location = self%fields(id)%location
    end function field_location

    pure integer function set_size(self, id)
        class(analysis_data), intent(in) :: self
        integer, intent(in) :: id
        set_size = 0
        if (id > 0 .and. id <= self%set_count()) set_size = size(self%sets(id)%ids)
    end function set_size

    pure integer function set_member(self, id, row)
        class(analysis_data), intent(in) :: self
        integer, intent(in) :: id, row
        set_member = 0
        if (row > 0 .and. row <= self%set_size(id)) set_member = self%sets(id)%ids(row)
    end function set_member

    !> For a side set, omitting side tests membership of any side of the cell.
    pure logical function in_set(self, id, entity, side)
        class(analysis_data), intent(in) :: self
        integer, intent(in) :: id, entity
        integer, optional, intent(in) :: side
        integer :: row

        in_set = .false.
        if (id < 1 .or. id > self%set_count()) return
        associate (item => self%sets(id))
            if (present(side) .and. .not. allocated(item%sides)) return
            do row = 1, size(item%ids)
                if (item%ids(row) /= entity) cycle
                if (present(side)) then
                    if (item%sides(row) /= side) cycle
                end if
                in_set = .true.
                return
            end do
        end associate
    end function in_set

    pure integer function set_side(self, id, row)
        class(analysis_data), intent(in) :: self
        integer, intent(in) :: id, row
        set_side = 0
        if (row < 1 .or. row > self%set_size(id)) return
        if (allocated(self%sets(id)%sides)) set_side = self%sets(id)%sides(row)
    end function set_side

    pure integer function components(self, id)
        class(analysis_data), intent(in) :: self
        integer, intent(in) :: id
        components = 0
        if (id > 0 .and. id <= self%field_count()) components = size(self%fields(id)%values, 2)
    end function components

    !> Component zero is the Euclidean magnitude. No per-query allocations.
    pure real(rk) function value(self, id, row, component)
        class(analysis_data), intent(in) :: self
        integer, intent(in) :: id, row, component

        value = 0.0_rk
        if (id < 1 .or. id > self%field_count()) return
        associate (v => self%fields(id)%values)
            if (row < 1 .or. row > size(v, 1)) return
            if (component == 0) then
                value = norm2(v(row, :))
            else if (component > 0 .and. component <= size(v, 2)) then
                value = v(row, component)
            end if
        end associate
    end function value

    pure subroutine field_range(self, id, component, lower, upper)
        class(analysis_data), intent(in) :: self
        integer, intent(in) :: id, component
        real(rk), intent(out) :: lower, upper
        integer :: i
        real(rk) :: x

        lower = 0.0_rk
        upper = 0.0_rk
        if (id < 1 .or. id > self%field_count()) return
        if (component < 0 .or. component > self%components(id)) return
        lower = huge(lower)
        upper = -huge(upper)
        associate (v => self%fields(id)%values)
            do i = 1, size(v, 1)
                if (component == 0) then
                    x = norm2(v(i, :))
                else
                    x = v(i, component)
                end if
                lower = min(lower, x)
                upper = max(upper, x)
            end do
        end associate
    end subroutine field_range

    pure logical function printable(text)
        character(*), intent(in) :: text
        integer :: i

        printable = .false.
        do i = 1, len_trim(text)
            if (iachar(text(i:i)) < 32 .or. iachar(text(i:i)) == 127) return
        end do
        printable = .true.
    end function printable

    pure subroutine check_name(items, name, err)
        type(entry), allocatable, intent(in) :: items(:)
        character(*), intent(in) :: name
        type(debug), intent(out) :: err

        if (len_trim(name) == 0 .or. name /= adjustl(name) .or. .not. printable(name)) then
            call err%set(code = 1802, category = "analysis", location = "name", severity = debug_error, &
                message = "Invalid analysis name.", suggestion = "Provide a nonempty name without leading blanks or controls.")
        else if (lookup(items, name) /= 0) then
            call err%set(code = 1803, category = "analysis", location = "name", severity = debug_error, &
                message = "This name is in use.", suggestion = "Choose a unique name or update the existing entry.")
        end if
    end subroutine check_name

    pure subroutine require_id(id, err)
        integer, intent(in) :: id
        type(debug), intent(out) :: err

        if (id == 0) call err%set(code = 1804, category = "analysis", location = "lookup", severity = debug_error, &
            message = "Unknown set or field.", suggestion = "Use an existing case-sensitive name.")
    end subroutine require_id

    pure subroutine move_entry(item, destination)
        type(entry), intent(inout) :: item
        type(entry), intent(out) :: destination

        destination%location = item%location
        destination%offset = item%offset
        call move_alloc(item%name, destination%name)
        call move_alloc(item%unit, destination%unit)
        call move_alloc(item%ids, destination%ids)
        call move_alloc(item%sides, destination%sides)
        call move_alloc(item%values, destination%values)
    end subroutine move_entry

    !> Resizing the catalog moves descriptors only, including during Undo.
    pure subroutine append(items, item)
        type(entry), allocatable, intent(inout) :: items(:)
        type(entry), intent(inout) :: item
        type(entry), allocatable :: next(:)
        integer :: i, n

        n = 0
        if (allocated(items)) n = size(items)
        allocate(next(n + 1))
        do i = 1, n
            call move_entry(items(i), next(i))
        end do
        call move_entry(item, next(n + 1))
        call move_alloc(next, items)
    end subroutine append

    pure subroutine erase(items, id)
        type(entry), allocatable, intent(inout) :: items(:)
        integer, intent(in) :: id
        type(entry), allocatable :: next(:)
        integer :: i

        allocate(next(size(items) - 1))
        do i = 1, size(items)
            if (i == id) cycle
            call move_entry(items(i), next(merge(i, i - 1, i < id)))
        end do
        call move_alloc(next, items)
    end subroutine erase

    pure subroutine rename_entry(items, name, new_name, err)
        type(entry), allocatable, intent(inout) :: items(:)
        character(*), intent(in) :: name, new_name
        type(debug), intent(out) :: err
        integer :: id

        id = lookup(items, name)
        call require_id(id, err)
        if (.not. err%ok .or. name == new_name) return
        call check_name(items, new_name, err)
        if (err%ok) items(id)%name = trim(new_name)
    end subroutine rename_entry

    pure subroutine rename_set(self, name, new_name)
        class(analysis_data), intent(inout) :: self
        character(*), intent(in) :: name, new_name

        call rename_entry(self%sets, name, new_name, self%err)
    end subroutine rename_set

    pure subroutine rename_field(self, name, new_name)
        class(analysis_data), intent(inout) :: self
        character(*), intent(in) :: name, new_name

        call rename_entry(self%fields, name, new_name, self%err)
    end subroutine rename_field

    pure subroutine remove_set(self, name)
        class(analysis_data), intent(inout) :: self
        character(*), intent(in) :: name
        integer :: id

        id = self%set_id(name)
        call require_id(id, self%err)
        if (self%err%ok) call erase(self%sets, id)
    end subroutine remove_set

    pure subroutine remove_field(self, name)
        class(analysis_data), intent(inout) :: self
        character(*), intent(in) :: name
        integer :: id

        id = self%field_id(name)
        call require_id(id, self%err)
        call check_removal(self, id)
        if (self%err%ok) call erase(self%fields, id)
    end subroutine remove_field

    pure subroutine check_destination(self, destination)
        class(analysis_data), intent(inout) :: self
        type(analysis_data), intent(in) :: destination

        if (.not. same_counts(self, destination)) then
            call self%err%set(code = 1805, category = "analysis", location = "move", severity = debug_error, &
                message = "Incompatible analysis data.", suggestion = "Initialize both collections for the same owner.")
        end if
    end subroutine check_destination

    pure subroutine move_set(self, name, destination)
        class(analysis_data), intent(inout) :: self
        character(*), intent(in) :: name
        type(analysis_data), intent(inout) :: destination
        integer :: id

        id = self%set_id(name)
        call require_id(id, self%err)
        if (self%err%ok) call check_name(destination%sets, name, self%err)
        if (self%err%ok) call check_destination(self, destination)
        if (.not. self%err%ok) return
        call append(destination%sets, self%sets(id))
        call erase(self%sets, id)
    end subroutine move_set

    pure subroutine move_field(self, name, destination)
        class(analysis_data), intent(inout) :: self
        character(*), intent(in) :: name
        type(analysis_data), intent(inout) :: destination
        integer :: id

        id = self%field_id(name)
        call require_id(id, self%err)
        call check_removal(self, id)
        if (self%err%ok) call check_name(destination%fields, name, self%err)
        if (self%err%ok) call check_destination(self, destination)
        if (.not. self%err%ok) return
        call append(destination%fields, self%fields(id))
        call erase(self%fields, id)
    end subroutine move_field

    pure subroutine get_set(self, name, ids, sides)
        class(analysis_data), intent(inout) :: self
        character(*), intent(in) :: name
        integer, allocatable, intent(out) :: ids(:)
        integer, allocatable, optional, intent(out) :: sides(:)
        integer :: id

        id = self%set_id(name)
        call require_id(id, self%err)
        if (.not. self%err%ok) return
        ids = self%sets(id)%ids
        if (present(sides) .and. allocated(self%sets(id)%sides)) sides = self%sets(id)%sides
    end subroutine get_set

    !> Synchronous borrows. No pointer or allocatable descriptor escapes the owner.
    subroutine visit_set(self, name, reader, err)
        class(analysis_data), intent(in) :: self
        character(*), intent(in) :: name
        procedure(set_reader) :: reader
        type(debug), optional, intent(out) :: err
        integer :: id

        id = self%set_id(name)
        if (present(err)) call require_id(id, err)
        if (id > 0) call reader(self%sets(id)%ids, self%sets(id)%sides)
    end subroutine visit_set

    subroutine visit_field(self, name, reader, err)
        class(analysis_data), intent(in) :: self
        character(*), intent(in) :: name
        procedure(field_reader) :: reader
        type(debug), optional, intent(out) :: err
        integer :: id

        id = self%field_id(name)
        if (present(err)) call require_id(id, err)
        if (id > 0) call reader(self%fields(id)%values)
    end subroutine visit_field

    ! Undo records hold counts only, without the potentially large owner maps.
    pure logical function same_counts(self, other)
        type(analysis_data), intent(in) :: self, other
        same_counts = self%dimensions == other%dimensions .and. self%nodes == other%nodes .and. &
            self%cells == other%cells .and. self%coefficients == other%coefficients .and. self%elements == other%elements
    end function same_counts

    pure logical function compatible(self, other)
        class(analysis_data), intent(in) :: self
        type(analysis_data), intent(in) :: other

        compatible = same_counts(self, other)
        if (.not. compatible) return
        compatible = equal(self%controls, other%controls) .and. equal(self%spans, other%spans) .and. &
            equal(self%numbering, other%numbering)
    contains
        pure logical function equal(a, b)
            integer, allocatable, intent(in) :: a(:), b(:)
            equal = allocated(a) .eqv. allocated(b)
            if (.not. equal .or. .not. allocated(a)) return
            equal = size(a) == size(b)
            if (equal) equal = all(a == b)
        end function equal
    end function compatible

    pure subroutine check_removal(self, id)
        class(analysis_data), intent(inout) :: self
        integer, intent(in) :: id

        if (self%is_transient(id)) call self%err%set(code = 1810, category = "analysis", location = "field", &
            severity = debug_error, message = "A recorded field belongs to its time series.", &
            suggestion = "Clear the steps before removing or moving a recorded field.")
    end subroutine check_removal

    pure subroutine clear_steps(self)
        class(analysis_data), intent(inout) :: self
        call self%err%reset()
        if (allocated(self%fields)) self%fields%offset = 0
        if (allocated(self%series)) deallocate(self%series)
        if (allocated(self%window)) deallocate(self%window)
    end subroutine clear_steps

    pure logical function is_transient(self, id)
        class(analysis_data), intent(in) :: self
        integer, intent(in) :: id
        is_transient = .false.
        if (id > 0 .and. id <= self%field_count()) is_transient = self%fields(id)%offset > 0
    end function is_transient

    pure logical function is_indexed(self)
        class(analysis_data), intent(in) :: self
        is_indexed = .false.
        if (allocated(self%series)) is_indexed = allocated(self%series%path)
    end function is_indexed

    pure integer function step_count(self)
        class(analysis_data), intent(in) :: self
        step_count = 0
        if (allocated(self%series)) step_count = self%series%count
    end function step_count

    pure integer function slot(series, step)
        type(timeline), intent(in) :: series
        integer, intent(in) :: step
        slot = step
        if (series%first /= 1) slot = int(1 + modulo(int(step, int64) + series%first - 2, int(series%count, int64)))
    end function slot

    pure real(rk) function step_time(self, step)
        class(analysis_data), intent(in) :: self
        integer, intent(in) :: step

        step_time = 0.0_rk
        if (step < 1 .or. step > self%step_count()) return
        step_time = self%series%steps(slot(self%series, step))%time
    end function step_time

    !> Return the retained step at or immediately before time. Never extrapolate.
    pure integer function step_index(self, time) result(index)
        class(analysis_data), intent(in) :: self
        real(rk), intent(in) :: time
        integer :: high, mid

        index = 0
        high = self%step_count()
        if (high == 0 .or. .not. ieee_is_finite(time)) return
        if (time < self%step_time(1) .or. time > self%step_time(high)) return
        index = 1
        do while (index < high)
            mid = high - (high - index) / 2
            if (self%step_time(mid) > time) then
                high = mid - 1
            else
                index = mid
            end if
        end do
    end function step_index

    !> Detect repeated (entity,local side) pairs without sorting the caller's
    !! numbering or allocating a table the size of the whole model.
    pure logical function repeated(ids, sides)
        integer, intent(in) :: ids(:)
        integer, optional, intent(in) :: sides(:)
        integer, allocatable :: first(:), link(:)
        integer :: i, j, bucket

        repeated = .false.
        if (size(ids) < 2) return
        if (all(ids(2:) > ids(:size(ids) - 1))) return
        allocate(first(size(ids)), link(size(ids)))
        first = 0
        do i = 1, size(ids)
            bucket = mod(ids(i), size(ids)) + 1
            j = first(bucket)
            do while (j > 0)
                if (ids(i) == ids(j)) then
                    repeated = .true.
                    if (present(sides)) repeated = sides(i) == sides(j)
                    if (repeated) return
                end if
                j = link(j)
            end do
            link(i) = first(bucket)
            first(bucket) = i
        end do
    end function repeated

    pure subroutine check_members(rank, n, location, ids, sides, err)
        integer, intent(in) :: rank, n, ids(:)
        character(*), intent(in) :: location
        integer, optional, intent(in) :: sides(:)
        type(debug), intent(out) :: err
        logical :: valid

        valid = size(ids) > 0 .and. all(ids >= 1 .and. ids <= n)
        valid = valid .and. ((location == "side") .eqv. present(sides))
        if (present(sides)) valid = valid .and. size(ids) == size(sides) .and. all(sides >= 1 .and. sides <= 2 * rank)
        if (valid) valid = .not. repeated(ids, sides)
        if (.not. valid) call err%set(code = 1806, category = "analysis", location = "set", severity = debug_error, &
            message = "Invalid set members or location.", &
            suggestion = "Use unique one-based IDs. Side sets need one local side per cell ID.")
    end subroutine check_members

    pure subroutine add_set(self, name, location, ids, sides)
        class(analysis_data), intent(inout) :: self
        character(*), intent(in) :: name, location
        integer, intent(in) :: ids(:)
        integer, optional, intent(in) :: sides(:)
        type(entry) :: item
        integer :: n

        call check_name(self%sets, name, self%err)
        if (.not. self%err%ok) return
        n = self%entity_count(location)
        call check_members(self%dimensions, n, location, ids, sides, self%err)
        if (.not. self%err%ok) return
        item%name = trim(name)
        item%location = location
        item%ids = ids
        if (present(sides)) item%sides = sides
        call append(self%sets, item)
    end subroutine add_set

    pure subroutine update_set(self, name, ids, sides)
        class(analysis_data), intent(inout) :: self
        character(*), intent(in) :: name
        integer, intent(in) :: ids(:)
        integer, optional, intent(in) :: sides(:)
        integer :: id, n

        id = self%set_id(name)
        call require_id(id, self%err)
        if (.not. self%err%ok) return
        associate (item => self%sets(id))
            n = self%entity_count(item%location)
            call check_members(self%dimensions, n, item%location, ids, sides, self%err)
            if (.not. self%err%ok) return
            item%ids = ids
            if (present(sides)) item%sides = sides
        end associate
    end subroutine update_set

    !> Both scalar and component arrays are copied directly into their final
    !! storage only after validation. Updates retain the original shape and unit.
    pure subroutine store_field(self, name, vector, matrix, location, unit)
        class(analysis_data), intent(inout) :: self
        character(*), intent(in) :: name
        real(rk), optional, intent(in) :: vector(:), matrix(:, :)
        character(*), optional, intent(in) :: location, unit
        type(entry) :: item
        integer :: n, rows, columns, id
        logical :: valid

        if (present(vector)) then
            rows = size(vector)
            columns = 1
        else
            rows = size(matrix, 1)
            columns = size(matrix, 2)
        end if
        id = 0
        if (present(location)) then
            call check_name(self%fields, name, self%err)
            if (.not. self%err%ok) return
            n = self%entity_count(location)
            valid = location /= "side" .and. n > 0 .and. rows == n .and. columns > 0
            item%name = trim(name)
            item%unit = ""
            if (present(unit)) item%unit = trim(unit)
            if (.not. printable(item%unit)) then
                call self%err%set(code = 1809, category = "analysis", location = "field", severity = debug_error, &
                    message = "Invalid result unit.", suggestion = "Use a single line of text without controls.")
                return
            end if
            item%location = location
        else
            id = self%field_id(name)
            call require_id(id, self%err)
            if (.not. self%err%ok) return
            valid = all(shape(self%fields(id)%values) == [rows, columns])
        end if
        if (.not. valid) then
            call self%err%set(code = 1807, category = "analysis", location = "field", severity = debug_error, &
                message = "Field dimensions do not match the location.", &
                suggestion = "Supply one row per entity and one column per component.")
            return
        end if
        if (present(vector)) then
            valid = all(ieee_is_finite(vector))
        else
            valid = all(ieee_is_finite(matrix))
        end if
        if (.not. valid) then
            call self%err%set(code = 1808, category = "analysis", location = "field", severity = debug_error, &
                message = "Nonfinite result.", suggestion = "Check the solver output before attaching it.")
            return
        end if
        if (id == 0) then
            allocate(item%values(rows, columns))
            call append(self%fields, item)
            id = self%field_count()
        end if
        if (present(vector)) then
            self%fields(id)%values(:, 1) = vector
        else
            self%fields(id)%values(:, :) = matrix
        end if
    end subroutine store_field

    pure subroutine add_components(self, name, location, values, unit)
        class(analysis_data), intent(inout) :: self
        character(*), intent(in) :: name, location
        real(rk), intent(in) :: values(:, :)
        character(*), optional, intent(in) :: unit

        call store_field(self, name, matrix = values, location = location, unit = unit)
    end subroutine add_components

    pure subroutine add_scalar(self, name, location, values, unit)
        class(analysis_data), intent(inout) :: self
        character(*), intent(in) :: name, location
        real(rk), intent(in) :: values(:)
        character(*), optional, intent(in) :: unit

        call store_field(self, name, vector = values, location = location, unit = unit)
    end subroutine add_scalar

    pure subroutine update_components(self, name, values)
        class(analysis_data), intent(inout) :: self
        character(*), intent(in) :: name
        real(rk), intent(in) :: values(:, :)

        call store_field(self, name, matrix = values)
    end subroutine update_components

    pure subroutine update_scalar(self, name, values)
        class(analysis_data), intent(inout) :: self
        character(*), intent(in) :: name
        real(rk), intent(in) :: values(:)

        call store_field(self, name, vector = values)
    end subroutine update_scalar

    !> Reuse the same patch offsets and optional compact control map as %elements.
    pure subroutine spline_analysis(data, rank, controls, spans, numbering)
        type(analysis_data), intent(inout) :: data
        integer, intent(in) :: rank, controls(:), spans(:)
        integer, allocatable, intent(inout) :: numbering(:)
        integer :: n

        n = controls(size(controls))
        if (allocated(numbering)) n = maxval(numbering)
        call data%initialize(rank, coefficients = n, elements = spans(size(spans)))
        if (.not. data%err%ok) return
        data%controls = controls
        data%spans = spans
        call move_alloc(numbering, data%numbering)
    end subroutine spline_analysis

    !> Translate a patch-local stored control or active span to the selected
    !! solver numbering. Inactive controls in an active-only map return zero.
    pure integer function global_id(self, location, patch, local_id) result(id)
        class(analysis_data), intent(in) :: self
        character(*), intent(in) :: location
        integer, intent(in) :: patch, local_id

        id = 0
        if (patch < 1 .or. local_id < 1) return
        if (.not. allocated(self%controls)) then
            if (patch == 1 .and. local_id <= self%entity_count(location)) id = local_id
            return
        end if
        if (patch >= size(self%controls)) return
        select case (location)
        case ("coefficient")
            if (local_id > self%controls(patch + 1) - self%controls(patch)) return
            id = self%controls(patch) + local_id
            if (allocated(self%numbering)) id = self%numbering(id)
        case ("element")
            if (local_id > self%spans(patch + 1) - self%spans(patch)) return
            id = self%spans(patch) + local_id
        case default
            return
        end select
    end function global_id

    !> Interpolate in [0,1]^rank using the original tensor-order connectivity.
    pure subroutine mesh_field(data, id, cells, cell, parameters, values, ok)
        type(analysis_data), intent(in) :: data
        integer, intent(in) :: id, cells(:, :), cell
        real(rk), intent(in) :: parameters(:)
        real(rk), intent(out) :: values(:)
        logical, intent(out) :: ok
        real(rk) :: weight
        integer :: i, d, node

        ok = .false.
        values = 0.0_rk
        if (id < 1 .or. id > data%field_count()) return
        if (cell < 1 .or. cell > data%cells .or. size(cells, 1) /= data%cells) return
        if (size(cells, 2) /= 2**data%dimensions .or. size(parameters) /= data%dimensions) return
        if (size(values) /= data%components(id) .or. .not. all(ieee_is_finite(parameters))) return
        if (any(parameters < 0.0_rk .or. parameters > 1.0_rk)) return
        associate (field => data%fields(id))
            select case (field%location)
            case ("cell")
                values = field%values(cell, :)
            case ("node")
                do i = 1, size(cells, 2)
                    node = cells(cell, i)
                    if (node < 1 .or. node > data%nodes) return
                    weight = 1.0_rk
                    do d = 1, data%dimensions
                        weight = weight * merge(parameters(d), 1.0_rk - parameters(d), btest(i - 1, d - 1))
                    end do
                    values = values + weight * field%values(node, :)
                end do
            case default
                return
            end select
        end associate
        ok = .true.
    end subroutine mesh_field

    pure logical function valid_field(data, id, columns, nc, part)
        type(analysis_data), intent(in) :: data
        integer, intent(in) :: id, columns, nc(:), part

        valid_field = .false.
        if (id < 1 .or. id > data%field_count()) return
        if (columns /= data%components(id) .or. size(nc) /= data%dimensions) return
        if (allocated(data%controls)) then
            if (part < 1 .or. part >= size(data%controls)) return
            if (product(nc) /= data%controls(part + 1) - data%controls(part)) return
        else
            if (part /= 1 .or. product(nc) /= data%coefficients) return
        end if
        valid_field = .true.
    end function valid_field

    !> The same local contraction is used for individual probes and sampled fields.
    pure subroutine gather_coefficients(data, id, part, n, width, start, basis, values, ok)
        type(analysis_data), intent(in) :: data
        integer, intent(in) :: id, part, n(3), width(3), start(3)
        real(rk), intent(in) :: basis(:)
        real(rk), intent(out) :: values(:)
        logical, intent(out) :: ok
        integer :: i, j, k, row, local, offset

        ok = .false.
        values = 0.0_rk
        offset = 0
        if (allocated(data%controls)) offset = data%controls(part)
        local = 0
        do k = start(3), start(3) + width(3) - 1
            do j = start(2), start(2) + width(2) - 1
                do i = start(1), start(1) + width(1) - 1
                    local = local + 1
                    if (basis(local) == 0.0_rk) cycle
                    row = offset + i + n(1) * (j - 1 + n(2) * (k - 1))
                    if (allocated(data%numbering)) row = data%numbering(row)
                    if (row < 1 .or. row > data%coefficients) return
                    values = values + basis(local) * data%fields(id)%values(row, :)
                end do
            end do
        end do
        ok = .true.
    end subroutine gather_coefficients

    !> Evaluate the native rational basis on local support only. No dense
    !! coefficient array, control net, or sampled geometry is constructed.
    pure subroutine spline_field(data, id, parameters, values, ok, patch, nc, degree, wrap, weights, rational, &
        knot1, knot2, knot3)
        type(analysis_data), intent(in) :: data
        integer, intent(in) :: id, nc(:), degree(:)
        real(rk), intent(in) :: parameters(:)
        real(rk), intent(out) :: values(:)
        logical, intent(out) :: ok
        integer, optional, intent(in) :: patch
        logical, intent(in) :: wrap(:), rational
        real(rk), contiguous, intent(in) :: knot1(:)
        real(rk), contiguous, optional, intent(in) :: weights(:)
        real(rk), contiguous, optional, intent(in) :: knot2(:), knot3(:)
        integer :: first(size(nc)), row, part, width(3), start(3), n(3), e(3), ne(3), local
        real(rk) :: basis(product(degree + 1))

        ok = .false.
        values = 0.0_rk
        if (size(parameters) /= size(nc) .or. .not. all(ieee_is_finite(parameters))) return
        part = 1
        if (present(patch)) part = patch
        if (.not. valid_field(data, id, size(values), nc, part)) return

        call tensor_basis_derivative_at(parameters, nc, degree, knot1, 0 * degree, wrap, basis, first, &
            wc = weights, knot2 = knot2, knot3 = knot3, rational = rational)
        if (.not. any(basis > 0.0_rk)) return
        associate (field => data%fields(id))
            select case (field%location)
            case ("coefficient")
                n = 1
                width = 1
                start = 1
                n(:size(nc)) = nc
                width(:size(nc)) = degree + 1
                start(:size(nc)) = first
                call gather_coefficients(data, id, part, n, width, start, basis, values, ok)
                return
            case ("element")
                e = 1
                ne = 1
                e(1) = active_span_count(knot1, first(1) + degree(1), degree(1))
                if (present(knot2)) then
                    ne(1) = active_span_count(knot1, nc(1), degree(1))
                    e(2) = active_span_count(knot2, first(2) + degree(2), degree(2))
                end if
                if (present(knot3)) then
                    ne(2) = active_span_count(knot2, nc(2), degree(2))
                    e(3) = active_span_count(knot3, first(3) + degree(3), degree(3))
                end if
                local = e(1) + ne(1) * (e(2) - 1 + ne(2) * (e(3) - 1))
                row = data%global_id("element", part, local)
                if (row == 0) return
                values = field%values(row, :)
            case default
                return
            end select
        end associate
        ok = .true.
    end subroutine spline_field

    !> Match the native %sample(counts) parameter grid without updating it.
    !! For cell results use centers to evaluate at the midpoint of each parameter interval.
    pure subroutine sample_spline_field(data, id, samples, values, ok, patch, nc, degree, wrap, weights, rational, &
        knot1, knot2, knot3, centers)
        type(analysis_data), intent(in) :: data
        integer, intent(in) :: id, samples(:), nc(:), degree(:)
        real(rk), intent(out) :: values(:, :)
        logical, intent(out) :: ok
        logical, optional, intent(in) :: centers
        integer, optional, intent(in) :: patch
        logical, intent(in) :: wrap(:), rational
        real(rk), contiguous, intent(in) :: knot1(:)
        real(rk), contiguous, optional, intent(in) :: weights(:)
        real(rk), contiguous, optional, intent(in) :: knot2(:), knot3(:)
        type :: axis_table
            integer, allocatable :: first(:)
            real(rk), allocatable :: basis(:, :, :)
            integer :: spans
        end type axis_table
        type(axis_table) :: axis(3)
        integer :: i, j, k, row, count, n(3), d, offset, part, width(3), start(3), controls(3), element, local
        real(rk) :: basis(product(degree + 1))
        logical :: constant

        ok = .false.
        part = 1
        if (present(patch)) part = patch
        if (size(samples) < size(nc)) return
        if (.not. valid_field(data, id, size(values, 2), nc, part)) return
        constant = data%fields(id)%location == "element"
        if (.not. constant .and. data%fields(id)%location /= "coefficient") return
        n = 1
        n(:size(nc)) = samples(:size(nc))
        if (any(n < 1)) return
        offset = 0
        if (present(centers)) then
            if (centers) then
                offset = 1
                n(:size(nc)) = n(:size(nc)) - 1
                if (any(n < 1)) return
            end if
        end if
        count = 1
        do d = 1, 3
            if (n(d) > size(values, 1) / count) return
            count = count * n(d)
        end do
        if (count /= size(values, 1)) return
        ! Cache only one dimensional local supports. The storage scales with
        ! the sum of axis lengths, independent of the number of global DOFs.
        controls = 1
        controls(:size(nc)) = nc
        width = 1
        width(:size(nc)) = degree + 1
        call build_axis(axis(1), 1, knot1, ok)
        if (.not. ok) return
        call build_axis(axis(2), 2, knot2, ok)
        if (.not. ok) return
        call build_axis(axis(3), 3, knot3, ok)
        if (.not. ok) return
        row = 0
        do k = 1, n(3)
            start(3) = axis(3)%first(k)
            do j = 1, n(2)
                start(2) = axis(2)%first(j)
                do i = 1, n(1)
                    row = row + 1
                    start(1) = axis(1)%first(i)
                    if (constant) then
                        local = start(1) + axis(1)%spans * (start(2) - 1 + axis(2)%spans * (start(3) - 1))
                        element = data%global_id("element", part, local)
                        ok = element /= 0
                        if (.not. ok) return
                        values(row, :) = data%fields(id)%values(element, :)
                    else
                        if (rational) then
                            call local_basis(basis, weights)
                        else
                            call local_basis(basis)
                        end if
                        ok = any(basis > 0.0_rk)
                        if (.not. ok) return
                        call gather_coefficients(data, id, part, controls, width, start, basis, values(row, :), ok)
                        if (.not. ok) return
                    end if
                end do
            end do
        end do

    contains
        pure subroutine local_basis(local_values, wc)
            real(rk), contiguous, intent(out) :: local_values(:)
            real(rk), contiguous, optional, intent(in) :: wc(:)

            call tensor_basis_derivative_local(start(1), controls(1), axis(1)%basis(:, :, i), &
                start(2), controls(2), axis(2)%basis(:, :, j), start(3), controls(3), axis(3)%basis(:, :, k), &
                local_values, wc)
        end subroutine local_basis

        pure subroutine build_axis(table, axis_id, knot, success)
            type(axis_table), intent(out) :: table
            integer, intent(in) :: axis_id
            real(rk), contiguous, optional, intent(in) :: knot(:)
            logical, intent(out) :: success
            real(rk), allocatable :: parameters(:)
            integer :: index, p, m

            success = .true.
            table%spans = 1
            allocate(table%first(n(axis_id)), table%basis(1, width(axis_id), n(axis_id)))
            if (.not. present(knot)) then
                table%first = 1
                table%basis = 1.0_rk
                return
            end if
            p = degree(axis_id)
            m = nc(axis_id)
            allocate(parameters(n(axis_id) + offset))
            call fill_uniform(knot_start(knot, m, p), knot_end(knot, m, p), parameters)
            if (constant) table%spans = active_span_count(knot, m, p)
            do index = 1, n(axis_id)
                if (offset > 0) parameters(index) = 0.5_rk * parameters(index) + 0.5_rk * parameters(index + 1)
                call basis_bspline_der_all_active(parameters(index), knot, m, p, 0, table%first(index), &
                    table%basis(:, :, index), wrap = wrap(axis_id))
                success = any(table%basis(:, :, index) > 0.0_rk)
                if (.not. success) return
                if (constant) table%first(index) = active_span_count(knot, table%first(index) + p, p)
            end do
        end subroutine build_axis
    end subroutine sample_spline_field
end module forcad_core_analysis

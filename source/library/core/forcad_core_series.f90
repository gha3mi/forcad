!> Synchronized field samples on fixed mesh or spline numbering. Each sample
!! stores only recorded columns, ordered as in the catalog and then by component.
submodule (forcad_core_analysis) forcad_core_series

    use, intrinsic :: iso_fortran_env, only: file_storage_size

    implicit none(type, external)

    type :: cursor
        integer :: left = 0, right = 0
        real(rk) :: alpha = 0.0_rk
    end type cursor

contains

    pure subroutine select_fields(self, fields, selected, valid)
        class(analysis_data), intent(in) :: self
        character(*), optional, intent(in) :: fields(:)
        logical, intent(out) :: selected(:), valid
        integer :: i, id

        valid = .false.
        if (present(fields)) then
            selected = .false.
            do i = 1, size(fields)
                id = self%field_id(fields(i))
                if (id == 0) return
                if (selected(id)) return
                selected(id) = .true.
            end do
        else
            selected = .true.
        end if
        valid = .true.
    end subroutine select_fields

    !> A selected snapshot keeps the original numbering and catalog order.
    ! Sets are opt-in for a field selection. History always stays on the source.
    module procedure snapshot
        logical :: selected(self%field_count()), valid, sets
        integer :: i, j

        call select_fields(self, fields, selected, valid)
        if (.not. valid) then
            call schema_error(destination%err)
            return
        end if
        sets = .not. present(fields)
        if (present(include_sets)) sets = include_sets
        call copy_numbering(self, destination)
        if (sets .and. allocated(self%sets)) destination%sets = self%sets
        if (.not. any(selected)) return
        allocate(destination%fields(count(selected)))
        j = 0
        do i = 1, size(selected)
            if (.not. selected(i)) cycle
            j = j + 1
            destination%fields(j) = self%fields(i)
            destination%fields(j)%offset = 0
        end do
    end procedure snapshot

    pure subroutine copy_numbering(self, destination)
        class(analysis_data), intent(in) :: self
        type(analysis_data), intent(inout) :: destination

        destination%dimensions = self%dimensions
        destination%nodes = self%nodes
        destination%cells = self%cells
        destination%coefficients = self%coefficients
        destination%elements = self%elements
        if (allocated(self%controls)) destination%controls = self%controls
        if (allocated(self%spans)) destination%spans = self%spans
        if (allocated(self%numbering)) destination%numbering = self%numbering
    end subroutine copy_numbering

    pure subroutine schema_error(err)
        type(debug), intent(out) :: err

        call err%set(code = 1811, category = "analysis", location = "series", severity = debug_error, &
            message = "Incompatible field selection, layout or numbering.", &
            suggestion = "Use unique field names with the same locations, units, components and owner numbering.")
    end subroutine schema_error

    pure subroutine time_error(err)
        type(debug), intent(out) :: err

        call err%set(code = 1812, category = "analysis", location = "series", severity = debug_error, &
            message = "Invalid sample time, step or retention limit.", &
            suggestion = "Record increasing finite times with a fixed positive capacity or query a retained sample.")
    end subroutine time_error

    pure subroutine storage_error(err)
        type(debug), intent(out) :: err

        call err%set(code = 1813, category = "analysis", location = "series", severity = debug_error, &
            message = "Insufficient space to store the requested field samples.", &
            suggestion = "Record fewer fields or use bounded retention.")
    end subroutine storage_error

    pure subroutine stream_error(err)
        type(debug), intent(out) :: err

        call err%set(code = 1814, category = "analysis", location = "series", severity = debug_error, &
            message = "Cannot access the original result stream or the sample contains nonfinite values.", &
            suggestion = "Check file access and reopen an unmodified project with valid result values.")
    end subroutine stream_error

    !> Match by name. Recorded and live inputs may have different catalog order.
    pure logical function matches(source, destination, recorded, subset)
        type(analysis_data), intent(in) :: source, destination
        logical, intent(in) :: recorded
        logical, optional, intent(in) :: subset
        integer :: i, j
        logical :: exact

        matches = .false.
        if (.not. source%compatible(destination)) return
        exact = .not. recorded
        if (present(subset)) exact = exact .and. .not. subset
        if (exact .and. source%field_count() /= destination%field_count()) return
        do i = 1, source%field_count()
            if (recorded .and. .not. source%is_transient(i)) cycle
            j = matching_id(source, destination, i)
            if (j == 0) return
            if (source%fields(i)%location /= destination%fields(j)%location) return
            if (source%fields(i)%unit /= destination%fields(j)%unit) return
            if (source%components(i) /= destination%components(j)) return
        end do
        matches = .true.
    end function matches

    pure integer function matching_id(source, destination, i) result(id)
        type(analysis_data), intent(in) :: source, destination
        integer, intent(in) :: i

        id = i
        if (i <= destination%field_count()) then
            if (source%fields(i)%name == destination%fields(i)%name) return
        end if
        id = destination%field_id(source%fields(i)%name)
    end function matching_id

    module procedure copy_fields
        integer :: i, j

        call self%err%reset()
        if (.not. matches(source, self, .false.)) then
            call schema_error(self%err)
            return
        end if
        do i = 1, source%field_count()
            j = matching_id(source, self, i)
            self%fields(j)%values(:, :) = source%fields(i)%values
        end do
    end procedure copy_fields

    !> Only value descriptors change hands. Each side keeps its own history,
    !! field order, numbering, sets and reusable file window.
    module procedure exchange_fields
        real(rk), allocatable :: previous(:, :)
        integer :: i, j

        call self%err%reset()
        if (.not. matches(self, other, .false., subset)) then
            call schema_error(self%err)
            return
        end if
        do i = 1, self%field_count()
            j = matching_id(self, other, i)
            call move_alloc(self%fields(i)%values, previous)
            call move_alloc(other%fields(j)%values, self%fields(i)%values)
            call move_alloc(previous, other%fields(j)%values)
        end do
    end procedure exchange_fields

    !> Lay out complete fields in Fortran column order. Zero offsets denote static data.
    pure subroutine layout(items, selected, offsets, width, err)
        type(entry), intent(in) :: items(:)
        logical, intent(in) :: selected(:)
        integer, intent(out) :: offsets(:), width
        type(debug), intent(out) :: err
        integer :: i

        if (.not. any(selected)) then
            call schema_error(err)
            return
        end if
        offsets = 0
        width = 0
        do i = 1, size(items)
            if (.not. selected(i)) cycle
            if (size(items(i)%values, kind = int64) > huge(width) - width) then
                call storage_error(err)
                return
            end if
            offsets(i) = width + 1
            width = width + size(items(i)%values)
        end do
    end subroutine layout

    pure subroutine configure(self, fields, capacity)
        class(analysis_data), intent(inout) :: self
        character(*), optional, intent(in) :: fields(:)
        integer, optional, intent(in) :: capacity
        integer :: n, width, offsets(self%field_count())
        logical :: selected(self%field_count()), valid

        n = self%field_count()
        if (n == 0) then
            call schema_error(self%err)
            return
        end if
        call select_fields(self, fields, selected, valid)
        if (.not. valid) then
            call schema_error(self%err)
            return
        end if
        call layout(self%fields, selected, offsets, width, self%err)
        if (.not. self%err%ok) return
        if (allocated(self%series)) then
            if (any(offsets /= self%fields%offset)) call schema_error(self%err)
            return
        end if
        allocate(self%series)
        if (present(capacity)) self%series%capacity = capacity
        self%series%width = width
        self%fields%offset = offsets
    end subroutine configure

    !> Only the descriptors grow geometrically. Values are allocated once per
    !! recorded frame, or reused in place once the rolling buffer fills.
    pure subroutine reserve(series, index, err)
        type(timeline), intent(inout) :: series
        integer, intent(out) :: index
        type(debug), intent(out) :: err
        type(sample), allocatable :: grown(:)
        integer :: i, slots, status

        if (series%count == series%capacity .and. series%capacity > 0) then
            index = series%first
            return
        end if
        if (series%count == huge(index)) then
            call storage_error(err)
            return
        end if
        index = series%count + 1
        slots = 0
        if (allocated(series%steps)) slots = size(series%steps)
        if (index > slots) then
            slots = slots + min(max(1, slots), huge(slots) - slots)
            if (series%capacity > 0) slots = min(slots, series%capacity)
            allocate(grown(slots), stat = status)
            if (status /= 0) then
                call storage_error(err)
                return
            end if
            do i = 1, series%count
                grown(i)%time = series%steps(i)%time
                call move_alloc(series%steps(i)%values, grown(i)%values)
            end do
            call move_alloc(grown, series%steps)
        end if
        allocate(series%steps(index)%values(series%width), stat = status)
        if (status /= 0) call storage_error(err)
    end subroutine reserve

    !> Capture one synchronized sample of the already validated current values.
    !! Specify fields and capacity once, on the first append. Omit capacity to
    !! retain all samples. A failed append leaves all retained samples intact.
    module procedure append_step
        integer :: index, i, j, begin, n

        call self%err%reset()
        if (.not. ieee_is_finite(time)) then
            call time_error(self%err)
            return
        end if
        if (present(capacity)) then
            if (capacity < 1) then
                call time_error(self%err)
                return
            end if
        end if
        if (allocated(self%series)) then
            if (self%is_indexed()) then
                call self%err%set(code = 1815, category = "analysis", location = "append_step", severity = debug_error, &
                    message = "Indexed samples are read-only.", suggestion = "Materialize or clear the series before appending.")
                return
            end if
            if (time <= self%step_time(self%step_count())) then
                call time_error(self%err)
                return
            end if
            if (present(capacity)) then
                if (self%series%capacity /= capacity) then
                    call time_error(self%err)
                    return
                end if
            end if
        end if
        if (.not. allocated(self%series) .or. present(fields)) call configure(self, fields, capacity)
        if (.not. self%err%ok) return
        call reserve(self%series, index, self%err)
        if (.not. self%err%ok) then
            if (self%series%count == 0) then
                deallocate(self%series)
                self%fields%offset = 0
            end if
            return
        end if
        associate (frame => self%series%steps(index))
            frame%time = time
            do i = 1, self%field_count()
                begin = self%fields(i)%offset
                if (begin == 0) cycle
                n = size(self%fields(i)%values, 1)
                do j = 1, self%components(i)
                    frame%values(begin:begin + n - 1) = self%fields(i)%values(:, j)
                    begin = begin + n
                end do
            end do
        end associate
        if (index <= self%series%count) then
            self%series%first = mod(index, self%series%count) + 1
        else
            self%series%count = index
        end if
    end procedure append_step

    ! The owner of a result stream stores names, units, numbering and times.
    ! Core handles its column payload. File positions use Fortran storage units.
    subroutine check_stream(path, position, width, n, stride, err)
        character(*), intent(in) :: path
        integer(int64), intent(in) :: position
        integer, intent(in) :: width, n
        integer(int64), intent(out) :: stride
        type(debug), intent(out) :: err
        integer(int64) :: length
        integer :: status, unit
        logical :: connected

        stride = int(width, int64) * (storage_size(0.0_rk) / file_storage_size)
        ! A path inquiry may report an unknown size. Reuse an open project
        ! stream without changing its position or closing the caller's unit.
        inquire(file = path, opened = connected, number = unit, iostat = status)
        if (status == 0) then
            if (.not. connected) open(newunit = unit, file = path, status = "old", access = "stream", &
                form = "unformatted", action = "read", iostat = status)
        end if
        if (status /= 0) then
            call stream_error(err)
            return
        end if
        inquire(unit = unit, size = length, iostat = status)
        if (.not. connected) close(unit)
        if (status /= 0 .or. position <= 0) then
            call stream_error(err)
            return
        end if
        if (length < position) then
            call stream_error(err)
            return
        end if
        if ((length - position + 1) / stride < n) call stream_error(err)
    end subroutine check_stream

    !> Register a read-only stream of complete, sequential unformatted samples.
    !! The optional version token immediately precedes the first payload.
    module procedure index_series
        type(timeline), allocatable :: next
        integer :: i, width, offsets(self%field_count()), status
        logical :: selected(self%field_count())

        if (size(times) < 1 .or. .not. all(ieee_is_finite(times))) then
            call time_error(self%err)
            return
        end if
        if (any(times(2:) <= times(:size(times) - 1))) then
            call time_error(self%err)
            return
        end if
        if (size(ids) == 0 .or. any(ids < 1) .or. any(ids > self%field_count())) then
            call schema_error(self%err)
            return
        end if
        if (any(ids(2:) <= ids(:size(ids) - 1))) then
            call schema_error(self%err)
            return
        end if
        selected = .false.
        selected(ids) = .true.
        call layout(self%fields, selected, offsets, width, self%err)
        if (.not. self%err%ok) return
        allocate(next)
        call check_stream(path, first_pos, width, size(times), next%stride, self%err)
        if (.not. self%err%ok) return
        next%path = trim(path)
        next%position = first_pos
        next%count = size(times)
        next%width = width
        if (present(guard)) next%guard = guard
        allocate(next%steps(next%count), stat = status)
        if (status /= 0) then
            call storage_error(self%err)
            return
        end if
        do i = 1, next%count
            next%steps(i)%time = times(i)
        end do
        self%fields%offset = offsets
        call move_alloc(next, self%series)
    end procedure index_series

    !> After a successful save, point an indexed series at its new payload.
    module procedure relink
        integer(int64) :: stride

        call self%err%reset()
        if (.not. self%is_indexed()) return
        call check_stream(path, first_pos, self%series%width, self%series%count, stride, self%err)
        if (.not. self%err%ok) return
        self%series%path = trim(path)
        self%series%position = first_pos
        self%series%stride = stride
        self%series%guard = guard
    end procedure relink

    subroutine open_stream(series, unit, err)
        type(timeline), intent(in) :: series
        integer, intent(out) :: unit
        type(debug), intent(out) :: err
        integer :: status
        integer(int64) :: guard, position

        open(newunit = unit, file = series%path, status = "old", access = "stream", form = "unformatted", &
            action = "read", iostat = status)
        if (status /= 0) then
            call stream_error(err)
            return
        end if
        if (.not. allocated(series%guard)) return
        position = series%position - storage_size(guard) / file_storage_size
        if (position > 0) then
            read(unit, pos = position, iostat = status) guard
            if (status == 0) then
                if (guard == series%guard) return
            end if
        end if
        close(unit)
        call stream_error(err)
    end subroutine open_stream

    subroutine read_record(series, unit, index, begin, values, err)
        type(timeline), intent(in) :: series
        integer, intent(in) :: unit, index, begin
        real(rk), intent(out) :: values(:)
        type(debug), intent(out) :: err
        integer(int64) :: position
        integer :: status

        position = series%position + (index - 1) * series%stride + (begin - 1) * (series%stride / series%width)
        read(unit, pos = position, iostat = status) values
        if (status /= 0) then
            call stream_error(err)
        else if (.not. all(ieee_is_finite(values))) then
            call stream_error(err)
        end if
    end subroutine read_record

    !> Detach a series for editing. On failure it remains completely indexed.
    module procedure materialize
        integer :: unit, i, status

        call err%reset()
        if (.not. self%is_indexed()) return
        call open_stream(self%series, unit, err)
        if (.not. err%ok) return
        associate (series => self%series)
            do i = 1, series%count
                allocate(series%steps(i)%values(series%width), stat = status)
                if (status /= 0) then
                    call storage_error(err)
                    exit
                end if
                call read_record(series, unit, i, 1, series%steps(i)%values, err)
                if (.not. err%ok) exit
            end do
            close(unit)
            if (err%ok) then
                deallocate(series%path)
                if (allocated(series%guard)) deallocate(series%guard)
                if (allocated(self%window)) deallocate(self%window)
            else
                do i = 1, series%count
                    if (allocated(series%steps(i)%values)) deallocate(series%steps(i)%values)
                end do
            end if
        end associate
    end procedure materialize

    !> Stream in chronological order, bounded to one frame of temporary storage.
    module procedure write_steps
        integer :: input, status, i
        real(rk), allocatable :: buffer(:)

        call err%reset()
        if (.not. allocated(self%series)) return
        associate (series => self%series)
            if (allocated(series%path)) then
                allocate(buffer(series%width), stat = status)
                if (status /= 0) then
                    call storage_error(err)
                    return
                end if
                call open_stream(series, input, err)
                if (.not. err%ok) return
            end if
            do i = 1, series%count
                if (allocated(series%path)) then
                    call read_record(series, input, i, 1, buffer, err)
                    if (.not. err%ok) exit
                    write(unit, iostat = status) buffer
                else
                    write(unit, iostat = status) series%steps(slot(series, i))%values
                end if
                if (status /= 0) then
                    call stream_error(err)
                    exit
                end if
            end do
            if (allocated(series%path)) close(input)
        end associate
    end procedure write_steps

    !> Exact hits are always copies. In between, hold the preceding sample
    !! unless the caller explicitly requests interpolation. No extrapolation.
    pure subroutine locate(self, step, time, interpolate, position, err)
        type(analysis_data), intent(in) :: self
        integer, optional, intent(in) :: step
        real(rk), optional, intent(in) :: time
        logical, optional, intent(in) :: interpolate
        type(cursor), intent(out) :: position
        type(debug), intent(out) :: err
        integer :: i
        real(rk) :: a, b

        if (present(step) .eqv. present(time)) then
            call time_error(err)
            return
        end if
        if (present(step)) then
            i = step
        else
            i = self%step_index(time)
        end if
        if (i < 1 .or. i > self%step_count()) then
            call time_error(err)
            return
        end if
        position%left = slot(self%series, i)
        position%right = position%left
        if (.not. present(time) .or. .not. present(interpolate)) return
        if (.not. interpolate .or. i == self%step_count()) return
        a = self%step_time(i)
        if (time == a) return
        b = self%step_time(i + 1)
        position%right = slot(self%series, i + 1)
        if (a < 0.0_rk .and. b > 0.0_rk .and. max(abs(a), abs(b)) > huge(a) / 2) then
            position%alpha = (time / 2 - a / 2) / (b / 2 - a / 2)
        else
            position%alpha = (time - a) / (b - a)
        end if
    end subroutine locate

    ! Validate both payloads before exposing any changed values. No additional
    ! memory is needed for resident series. Indexed reads reuse one or two slots.
    subroutine prepare(series, position, window, err)
        type(timeline), intent(in) :: series
        type(cursor), intent(in) :: position
        real(rk), allocatable, intent(inout) :: window(:, :)
        type(debug), intent(out) :: err
        integer :: unit, n, status

        if (.not. allocated(series%path)) return
        n = merge(1, 2, position%left == position%right)
        if (allocated(window)) then
            if (size(window, 1) /= series%width .or. size(window, 2) < n) deallocate(window)
        end if
        if (.not. allocated(window)) then
            allocate(window(series%width, n), stat = status)
            if (status /= 0) then
                call storage_error(err)
                return
            end if
        end if
        call open_stream(series, unit, err)
        if (.not. err%ok) return
        call read_record(series, unit, position%left, 1, window(:, 1), err)
        if (err%ok .and. n == 2) call read_record(series, unit, position%right, 1, window(:, 2), err)
        close(unit)
    end subroutine prepare

    subroutine sample_values(series, position, window, offset, values)
        type(timeline), intent(in) :: series
        type(cursor), intent(in) :: position
        real(rk), allocatable, intent(in) :: window(:, :)
        integer, intent(in) :: offset
        real(rk), intent(out) :: values(:, :)

        if (allocated(series%path)) then
            call unpack_columns(window(:, 1), window(:, merge(1, 2, position%left == position%right)))
        else
            call unpack_columns(series%steps(position%left)%values, series%steps(position%right)%values)
        end if

    contains
        subroutine unpack_columns(a, b)
            real(rk), intent(in) :: a(:), b(:)
            integer :: begin, last, j

            begin = offset
            do j = 1, size(values, 2)
                last = begin + size(values, 1) - 1
                if (position%left == position%right) then
                    values(:, j) = a(begin:last)
                else
                    values(:, j) = (1.0_rk - position%alpha) * a(begin:last) + position%alpha * b(begin:last)
                end if
                begin = last + 1
            end do
        end subroutine unpack_columns
    end subroutine sample_values

    subroutine read_row(series, index, unit, begin, stride, vector, err)
        type(timeline), intent(in) :: series
        integer, intent(in) :: index, unit, begin, stride
        real(rk), intent(out) :: vector(:)
        type(debug), intent(out) :: err
        integer :: col

        if (allocated(series%path)) then
            do col = 1, size(vector)
                call read_record(series, unit, index, begin + (col - 1) * stride, vector(col:col), err)
                if (.not. err%ok) return
            end do
        else
            vector = series%steps(index)%values(begin:begin + (size(vector) - 1) * stride:stride)
        end if
    end subroutine read_row

    module procedure get_field
        integer :: id, rows, begin, unit
        type(cursor) :: position
        type(debug) :: issue
        real(rk), allocatable :: right(:)

        id = self%field_id(name)
        call require_id(id, self%err)
        if (.not. self%err%ok) return
        rows = size(self%fields(id)%values, 1)
        if (present(row)) then
            if (row < 1 .or. row > rows) then
                call schema_error(self%err)
                return
            end if
        end if
        if (present(step) .or. present(time)) then
            call locate(self, step, time, interpolate, position, issue)
            if (.not. issue%ok) then
                self%err = issue
                return
            end if
            if (self%is_transient(id) .and. present(row)) then
                unit = 0
                if (self%is_indexed()) call open_stream(self%series, unit, self%err)
                if (.not. self%err%ok) return
                allocate(values(1, self%components(id)))
                begin = self%fields(id)%offset + row - 1
                call read_row(self%series, position%left, unit, begin, rows, values(1, :), self%err)
                if (self%err%ok .and. position%left /= position%right) then
                    allocate(right(self%components(id)))
                    call read_row(self%series, position%right, unit, begin, rows, right, self%err)
                    if (self%err%ok) values(1, :) = (1.0_rk - position%alpha) * values(1, :) + position%alpha * right
                end if
                if (self%is_indexed()) close(unit)
                if (.not. self%err%ok) deallocate(values)
                return
            else if (self%is_transient(id)) then
                call prepare(self%series, position, self%window, self%err)
                if (.not. self%err%ok) return
                allocate(values(size(self%fields(id)%values, 1), self%components(id)))
                call sample_values(self%series, position, self%window, self%fields(id)%offset, values)
                return
            end if
        end if
        if (present(row)) then
            values = self%fields(id)%values(row:row, :)
        else
            values = self%fields(id)%values
        end if
    end procedure get_field

    !> Fill existing field storage. No catalog, geometry or mesh is rebuilt.
    module procedure read_step
        type(cursor) :: position
        integer :: i, j

        call locate(self, step, time, interpolate, position, destination%err)
        if (.not. destination%err%ok) return
        if (destination%rank() /= 0) then
            if (.not. matches(self, destination, .true.)) then
                call schema_error(destination%err)
                return
            end if
        end if
        call prepare(self%series, position, destination%window, destination%err)
        if (.not. destination%err%ok) return
        ! Populate a new display frame only after validating the requested step.
        ! Static values are copied once. Recorded arrays are filled directly.
        if (destination%rank() == 0) then
            call copy_numbering(self, destination)
            allocate(destination%fields(self%field_count()))
            do i = 1, self%field_count()
                associate (item => self%fields(i), target => destination%fields(i))
                    if (item%offset == 0) then
                        target = item
                    else
                        target%name = item%name
                        target%unit = item%unit
                        target%location = item%location
                        allocate(target%values, mold = item%values)
                    end if
                end associate
            end do
        end if
        do i = 1, self%field_count()
            if (.not. self%is_transient(i)) cycle
            j = matching_id(self, destination, i)
            call sample_values(self%series, position, destination%window, self%fields(i)%offset, destination%fields(j)%values)
        end do
    end procedure read_step

    module procedure select_step
        call load_current(self, step = step)
    end procedure select_step

    module procedure set_time
        call load_current(self, time = time, interpolate = interpolate)
    end procedure set_time

    subroutine load_current(self, step, time, interpolate)
        class(analysis_data), intent(inout) :: self
        integer, optional, intent(in) :: step
        real(rk), optional, intent(in) :: time
        logical, optional, intent(in) :: interpolate
        type(cursor) :: position
        type(debug) :: issue
        integer :: i

        call locate(self, step, time, interpolate, position, issue)
        if (.not. issue%ok) then
            self%err = issue
            return
        end if
        call prepare(self%series, position, self%window, self%err)
        if (.not. self%err%ok) return
        do i = 1, self%field_count()
            if (.not. self%is_transient(i)) cycle
            call sample_values(self%series, position, self%window, self%fields(i)%offset, self%fields(i)%values)
        end do
    end subroutine load_current

    !> Query a single entity without loading any complete indexed frame.
    !! Component zero selects the norm. first and last are inclusive, one-based.
    module procedure history
        type(debug) :: issue
        integer :: id, k, n, c, j, begin, lo, hi, unit, index, width
        real(rk), allocatable :: vector(:)
        logical :: indexed

        id = self%field_id(name)
        c = merge(1, 0, self%components(id) == 1)
        if (present(component)) c = component
        lo = 1
        hi = self%step_count()
        if (present(first)) lo = first
        if (present(last)) hi = last
        if (.not. self%is_transient(id) .or. c < 0 .or. c > self%components(id)) then
            call schema_error(issue)
        else if (row < 1 .or. row > size(self%fields(id)%values, 1)) then
            call schema_error(issue)
        else if (lo < 1 .or. hi < lo .or. hi > self%step_count()) then
            call time_error(issue)
        end if
        unit = 0
        indexed = self%is_indexed()
        if (issue%ok .and. indexed) call open_stream(self%series, unit, issue)
        if (issue%ok) then
            n = size(self%fields(id)%values, 1)
            begin = self%fields(id)%offset + row - 1 + max(0, c - 1) * n
            width = merge(self%components(id), 1, c == 0)
            allocate(times(hi - lo + 1), values(hi - lo + 1))
            allocate(vector(width))
            do k = lo, hi
                index = slot(self%series, k)
                j = k - lo + 1
                times(j) = self%series%steps(index)%time
                call read_row(self%series, index, unit, begin, n, vector, issue)
                if (.not. issue%ok) exit
                if (c == 0) then
                    values(j) = norm2(vector)
                else
                    values(j) = vector(1)
                end if
            end do
            if (indexed) close(unit)
        end if
        if (.not. issue%ok) then
            if (allocated(values)) deallocate(times, values)
            allocate(times(0), values(0))
            if (present(err)) err = issue
        end if
    end procedure history

    !> Extrema over recorded samples. Read only the requested field/component.
    module procedure series_range
        type(debug) :: issue
        integer :: i, index, unit, n, begin, width, status
        real(rk), allocatable :: buffer(:)
        logical :: indexed

        lower = 0.0_rk
        upper = 0.0_rk
        if (.not. self%is_transient(id) .or. component < 0 .or. component > self%components(id)) then
            if (present(err)) call schema_error(err)
            return
        end if
        n = size(self%fields(id)%values, 1)
        begin = self%fields(id)%offset + max(0, component - 1) * n
        width = merge(size(self%fields(id)%values), n, component == 0)
        indexed = self%is_indexed()
        if (indexed) then
            allocate(buffer(width), stat = status)
            if (status /= 0) then
                if (present(err)) call storage_error(err)
                return
            end if
            call open_stream(self%series, unit, issue)
            if (.not. issue%ok) then
                if (present(err)) err = issue
                return
            end if
        end if
        lower = huge(lower)
        upper = -huge(upper)
        do i = 1, self%step_count()
            index = slot(self%series, i)
            if (indexed) then
                call read_record(self%series, unit, index, begin, buffer, issue)
                if (.not. issue%ok) then
                    lower = 0.0_rk
                    upper = 0.0_rk
                    if (present(err)) err = issue
                    exit
                end if
                call extend(buffer)
            else
                call extend(self%series%steps(index)%values(begin:begin + width - 1))
            end if
        end do
        if (indexed) close(unit)

    contains
        subroutine extend(column)
            real(rk), intent(in) :: column(:)
            integer :: row
            real(rk) :: x

            do row = 1, n
                if (component == 0) then
                    x = norm2(column(row::n))
                else
                    x = column(row)
                end if
                lower = min(lower, x)
                upper = max(upper, x)
            end do
        end subroutine extend
    end procedure series_range
end submodule forcad_core_series

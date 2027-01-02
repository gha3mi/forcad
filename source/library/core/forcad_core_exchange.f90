!> Access IGES directory entries without loading Studio or Qt.
!! forIGES owns process-wide delimiters. Serialize reads and keep untrusted
!! input in an isolated worker, as the Studio file importer does.
module forcad_core_exchange

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int64

    use fordebug, only: debug, debug_error
    use foriges, only: iges_t, entity124_t, entity126_t, entity128_t, millimeters, centimeters, meters, inches, feet, &
        param15, miles, kilometers, mils, microns, microinches, field_separator, record_terminator, foriges_version

    use forcad_core_curve, only: nurbs_curve
    use forcad_core_kinds, only: rk
    use forcad_core_surface, only: nurbs_surface

    implicit none(type, external)
    private

    public :: iges_reader

    character(*), parameter :: foriges_native_id = "forIGES " // foriges_version

    type :: iges_reader
        private
        type(iges_t), allocatable :: model
        real(rk), public :: unit_metres = 0, scale = 1
    contains

        procedure :: open => open_iges
        procedure :: count => entry_count
        procedure :: entity_type
        procedure, private :: read_curve, read_surface
        generic :: import => read_curve, read_surface
    end type iges_reader

contains

    subroutine open_iges(self, path, diagnostic)
        class(iges_reader), intent(inout) :: self
        character(*), intent(in) :: path
        type(debug), intent(out) :: diagnostic
        type(iges_t), allocatable :: candidate
        integer :: unit, io
        character :: saved_separator, saved_terminator
        character(80) :: record

        open(newunit = unit, file = path, status = "old", action = "read", iostat = io)
        if (io == 0) then
            read(unit, "(a)", iostat = io) record
            close(unit)
            if (io == 0) then
                if (record(73:73) /= "S") io = 1
            end if
        end if
        if (io /= 0) then
            call diagnostic%set(code = 2484, category = "exchange", location = "open_iges", severity = debug_error, &
                message = "Could not read the initial IGES record.", suggestion = "Supply a readable text IGES file.")
            return
        end if
        allocate(candidate)
        candidate%filename = path
        call candidate%makefileimage()
        call candidate%splitfileimage()
        saved_separator = field_separator
        saved_terminator = record_terminator
        call read_iges_geometry_units(candidate, self%unit_metres, self%scale)
        call candidate%getd()
        call candidate%getp()
        call candidate%setptmatform()
        field_separator = saved_separator
        record_terminator = saved_terminator
        call move_alloc(candidate, self%model)
    end subroutine open_iges

    integer function entry_count(self) result(n)
        class(iges_reader), intent(in) :: self
        n = 0
        if (allocated(self%model)) n = self%model%nentities
    end function entry_count

    !> Zero means an absent or suppressed entry. Type 124 carries a transform.
    integer function entity_type(self, index) result(kind)
        class(iges_reader), intent(in) :: self
        integer, intent(in) :: index
        kind = 0
        if (index < 1 .or. index > self%count()) return
        associate (entry => self%model%d%de(index))
            if (entry%entity_type /= 124 .and. any(entry%status_numbers(:3) /= 0)) return
            kind = entry%entity_type
        end associate
    end function entity_type

    subroutine read_iges_geometry_units(model, metres, scale)
        type(iges_t), intent(in) :: model
        real(rk), intent(out) :: metres, scale
        character(:), allocatable :: globals, value, unit_name
        character :: separator, terminator
        integer :: cursor, record, field, io, unit_flag
        logical :: good

        metres = 0.0_rk
        scale = 1.0_rk
        separator = ","
        terminator = ";"
        if (.not. allocated(model%grecords)) return
        if (size(model%grecords, kind = int64) * 72_int64 > huge(record)) return
        allocate(character(72 * size(model%grecords)) :: globals)
        do record = 1, size(model%grecords)
            globals(72 * (record - 1) + 1:72 * record) = model%grecords(record)(:72)
        end do
        cursor = 1
        call read_global_field(globals, cursor, separator, terminator, value, good, declares_separator = .true.)
        if (.not. good) return
        field_separator = separator
        call read_global_field(globals, cursor, separator, terminator, value, good)
        if (.not. good .or. len(value) > 1) return
        if (len(value) == 1) terminator = value(1:1)
        if (separator == terminator) return
        record_terminator = terminator
        do field = 3, 13
            call read_global_field(globals, cursor, separator, terminator, value, good)
            if (.not. good) return
        end do
        if (len(value) > 0) then
            scale = 0.0_rk
            if (verify(value, "0123456789+-.eEdD") == 0) then
                read(value, *, iostat = io) scale
                if (io /= 0 .or. .not. ieee_is_finite(scale)) scale = 0.0_rk
            end if
        end if
        call read_global_field(globals, cursor, separator, terminator, value, good)
        if (.not. good .or. len(value) == 0) return
        if (verify(value, "0123456789") /= 0) return
        read(value, *, iostat = io) unit_flag
        if (io /= 0) return
        unit_name = ""
        if (unit_flag == param15) then
            call read_global_field(globals, cursor, separator, terminator, value, good)
            if (good) unit_name = value
        end if
        metres = iges_metres_per_unit(unit_flag, unit_name)
    end subroutine read_iges_geometry_units

    subroutine read_global_field(text, cursor, separator, terminator, value, valid, declares_separator)
        character(*), intent(in) :: text
        integer, intent(inout) :: cursor
        character, intent(inout) :: separator
        character, intent(in) :: terminator
        character(:), allocatable, intent(out) :: value
        logical, intent(out) :: valid
        logical, intent(in), optional :: declares_separator
        integer :: first, last, digit, count, io

        valid = .false.
        value = ""
        if (cursor < 1 .or. cursor > len(text)) return
        first = verify(text(cursor:), " " // achar(9))
        if (first == 0) return
        cursor = cursor + first - 1
        first = cursor
        digit = verify(text(first:), "0123456789")
        if (digit > 1) then
            last = first + digit - 1
            if (index("Hh", text(last:last)) > 0) then
                read(text(first:last - 1), *, iostat = io) count
                if (io /= 0) return
                if (count < 0 .or. count > len(text) - last) return
                value = text(last + 1:last + count)
                cursor = last + count + 1
                if (present(declares_separator)) then
                    if (declares_separator .and. len(value) == 1) separator = value(1:1)
                end if
                if (cursor > len(text)) return
                first = verify(text(cursor:), " " // achar(9))
                if (first == 0) return
                cursor = cursor + first - 1
                if (text(cursor:cursor) /= separator .and. text(cursor:cursor) /= terminator) then
                    if (value /= trim(foriges_native_id) // separator) return
                    value = trim(foriges_native_id)
                    cursor = last + count
                end if
                valid = .true.
            end if
        end if
        if (.not. valid) then
            last = scan(text(cursor:), separator // terminator)
            if (last == 0) return
            value = trim(text(cursor:cursor + last - 2))
            cursor = cursor + last - 1
        end if
        valid = .true.
        if (text(cursor:cursor) == separator) then
            cursor = cursor + 1
        else
            cursor = 0
        end if
    end subroutine read_global_field

    real(rk) function iges_metres_per_unit(flag, name) result(metres)
        integer, intent(in) :: flag
        character(*), intent(in) :: name
        character(len(name)) :: upper
        integer :: unit, i, letter

        unit = flag
        if (unit == param15) then
            upper = adjustl(name)
            do i = 1, len_trim(upper)
                letter = iachar(upper(i:i))
                if (letter >= iachar("a") .and. letter <= iachar("z")) upper(i:i) = achar(letter - 32)
            end do
            select case (trim(upper))
            case ("IN", "INCH", "INCHES")
                unit = inches
            case ("MM")
                unit = millimeters
            case ("FT", "FOOT", "FEET")
                unit = feet
            case ("MI")
                unit = miles
            case ("M")
                unit = meters
            case ("KM")
                unit = kilometers
            case ("MIL")
                unit = mils
            case ("UM")
                unit = microns
            case ("CM")
                unit = centimeters
            case ("UIN")
                unit = microinches
            case default
                continue
            end select
        end if

        metres = 0.0_rk
        select case (unit)
        case (inches)
            metres = 0.0254_rk
        case (millimeters)
            metres = 0.001_rk
        case (feet)
            metres = 0.3048_rk
        case (miles)
            metres = 1609.344_rk
        case (meters)
            metres = 1.0_rk
        case (kilometers)
            metres = 1000.0_rk
        case (mils)
            metres = 0.0000254_rk
        case (microns)
            metres = 0.000001_rk
        case (centimeters)
            metres = 0.01_rk
        case (microinches)
            metres = 0.0000000254_rk
        case default
            continue
        end select
    end function iges_metres_per_unit

    subroutine read_curve(self, index, value, ok, diagnostic)
        class(iges_reader), intent(in) :: self
        integer, intent(in) :: index
        type(nurbs_curve), intent(inout) :: value
        logical, intent(out) :: ok
        type(debug), intent(out) :: diagnostic
        type(nurbs_curve) :: candidate

        ok = .false.
        if (self%entity_type(index) == 126) then
            select type(entry => self%model%p%pe(index)%entity)
                type is(entity126_t)
                call decode_curve(self%model, entry, candidate, ok, diagnostic)
            end select
        end if
        if (ok) then
            value = candidate
        else if (diagnostic%ok) then
            call diagnostic%set(code = 2485, category = "exchange", location = "import_iges", severity = debug_error, &
                message = "Cannot decode this IGES curve.", suggestion = "Select a supported type 126 entry.")
        end if
    end subroutine read_curve

    subroutine decode_curve(model, entity, curve, written, issue)
        type(debug), intent(out) :: issue
        type(iges_t), intent(in) :: model
        type(entity126_t), intent(in) :: entity
        logical, intent(out) :: written
        type(nurbs_curve), intent(out) :: curve
        real(rk), allocatable :: controls(:, :)
        real(rk) :: limits(2)
        integer :: n

        written = .false.
        if (entity%form < 0 .or. entity%form > 5) return
        n = size(entity%x)
        allocate(controls(n, 3))
        controls(:, 1) = real(entity%x, rk)
        controls(:, 2) = real(entity%y, rk)
        controls(:, 3) = real(entity%z, rk)
        call curve%define(knots_u = real(entity%t, rk), points = controls, weights = real(entity%w, rk), &
            degree = entity%m, wrap_parameters = entity%prop4 == 1)
        if (.not. curve%err%ok) then
            issue = curve%err
            return
        end if
        limits = real(entity%v, rk)
        if (.not. match_interval(real(entity%t, rk), entity%m, n, limits)) then
            curve = curve%restrict(limits(1), limits(2))
            if (.not. curve%err%ok) then
                issue = curve%err
                return
            end if
        end if
        if (.not. apply_iges_transform(model, entity%tmat, curve)) then
            issue = curve%err
            return
        end if
        written = .true.
    end subroutine decode_curve

    subroutine read_surface(self, index, value, ok, diagnostic)
        class(iges_reader), intent(in) :: self
        integer, intent(in) :: index
        type(nurbs_surface), intent(inout) :: value
        logical, intent(out) :: ok
        type(debug), intent(out) :: diagnostic
        type(nurbs_surface) :: candidate

        ok = .false.
        if (self%entity_type(index) == 128) then
            select type(entry => self%model%p%pe(index)%entity)
                type is(entity128_t)
                call decode_surface(self%model, entry, candidate, ok, diagnostic)
            end select
        end if
        if (ok) then
            value = candidate
        else if (diagnostic%ok) then
            call diagnostic%set(code = 2485, category = "exchange", location = "import_iges", severity = debug_error, &
                message = "Cannot decode this IGES surface.", suggestion = "Select a supported type 128 entry.")
        end if
    end subroutine read_surface

    subroutine decode_surface(model, entity, surface, written, issue)
        type(debug), intent(out) :: issue
        type(iges_t), intent(in) :: model
        type(entity128_t), intent(in) :: entity
        logical, intent(out) :: written
        type(nurbs_surface), intent(out) :: surface
        real(rk), allocatable :: controls(:, :)
        real(rk) :: limits(2)
        integer :: n, nc(2)

        written = .false.
        ! Analytic form labels still carry the same explicit NURBS data.
        if (entity%form < 0 .or. entity%form > 9) return
        n = size(entity%x)
        nc = shape(entity%x)
        allocate(controls(n, 3))
        controls(:, 1) = real(reshape(entity%x, [n]), rk)
        controls(:, 2) = real(reshape(entity%y, [n]), rk)
        controls(:, 3) = real(reshape(entity%z, [n]), rk)
        call surface%define(knots_u = real(entity%s, rk), knots_v = real(entity%t, rk), points = controls, &
            weights = real(reshape(entity%w, [n]), rk), degree = [entity%m1, entity%m2], wrap_parameters = &
            [entity%prop4 == 1, entity%prop5 == 1])
        if (.not. surface%err%ok) then
            issue = surface%err
            return
        end if
        limits = real(entity%u, rk)
        if (.not. match_interval(real(entity%s, rk), entity%m1, nc(1), limits)) surface = surface%restrict(1, &
            limits(1), limits(2))
        if (.not. surface%err%ok) then
            issue = surface%err
            return
        end if
        limits = real(entity%v, rk)
        if (.not. match_interval(real(entity%t, rk), entity%m2, nc(2), limits)) surface = surface%restrict(2, &
            limits(1), limits(2))
        if (.not. surface%err%ok) then
            issue = surface%err
            return
        end if
        if (.not. apply_iges_transform(model, entity%tmat, surface)) then
            issue = surface%err
            return
        end if
        written = .true.
    end subroutine decode_surface

    logical function match_interval(knots, degree, count, limits) result(matches)
        real(rk), intent(in) :: knots(:)
        integer, intent(in) :: degree, count
        real(rk), intent(inout) :: limits(2)
        real(rk) :: lower, upper

        lower = knots(degree + 1)
        upper = knots(count + 1)
        ! Clamp file rounding at native parameter endpoints before restricting.
        if (abs(limits(1) - lower) <= 32.0_rk * epsilon(lower) * max(1.0_rk, abs(lower))) limits(1) = lower
        if (abs(limits(2) - upper) <= 32.0_rk * epsilon(upper) * max(1.0_rk, abs(upper))) limits(2) = upper
        matches = limits(1) == lower .and. limits(2) == upper
    end function match_interval

    logical function apply_iges_transform(model, first, geometry) result(applied)
        type(iges_t), intent(in) :: model
        integer, intent(in) :: first
        class(*), intent(inout) :: geometry
        integer :: i, index

        index = first
        applied = .false.
        do i = 1, model%nentities + 1
            if (index == 0) then
                applied = .true.
                return
            end if
            if (index < 1 .or. index > model%nentities) return
            select type(matrix => model%p%pe(index)%entity)
                type is(entity124_t)
                if (.not. all(ieee_is_finite(matrix%r)) .or. .not. all(ieee_is_finite(matrix%t))) return
                select type(geometry)
                    type is(nurbs_curve)
                    call geometry%transform(linear = real(matrix%r, rk), offset = real(matrix%t, rk))
                    if (.not. geometry%err%ok) return
                    type is(nurbs_surface)
                    call geometry%transform(linear = real(matrix%r, rk), offset = real(matrix%t, rk))
                    if (.not. geometry%err%ok) return
                end select
                index = matrix%tmat
                class default
                return
            end select
        end do
    end function apply_iges_transform
end module forcad_core_exchange

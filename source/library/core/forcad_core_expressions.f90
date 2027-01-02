!> Arithmetic for design dimensions. Resolve references when the definition
!! changes so a drag only evaluates the compiled instructions.
module forcad_core_expressions

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int64

    use fordebug, only: debug, debug_error

    use forcad_core_kinds, only: rk, pi

    implicit none(type, external)
    private

    public :: expression, quantity, field_input, scalar_field
    public :: name_index, compiled_expression, valid_parameter_name, length_scale

    integer, parameter :: literal = 1, reference = 2, negate = 3, plus = 4, minus = 5, product = 6, quotient = 7
    integer, parameter :: sine = 8, cosine = 9, tangent = 10, absolute = 11, root = 12, minimum = 13, maximum = 14
    character(4), parameter :: functions(sine:maximum) = [character(4) :: "sin", "cos", "tan", "abs", "sqrt", "min", &
        "max"]
    integer, parameter :: fraction_part = 15, interpolate = 16, value_noise = 17
    character(5), parameter :: field_functions(sine:value_noise) = [character(5) :: functions, "frac", "mix", "noise"]
    character(*), parameter :: letters = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ_"
    character(*), parameter :: digits = "0123456789"

    type :: symbol
        character(:), allocatable :: name
        integer :: next = 0
    end type symbol

    ! Append-only identities. Rollback removes only uncommitted additions.
    type :: name_index
        private
        type(symbol), allocatable :: entries(:)
        integer, allocatable :: head(:)
        integer :: count = 0
    contains

        procedure :: find
        procedure :: insert
        procedure :: truncate
        procedure :: label, active
        procedure :: rename => rename_definition
    end type name_index

    type :: quantity
        real(rk) :: value = 0.0_rk
        integer :: powers(2) = 0 !! Exponents of model length and radians.
    end type quantity

    !> One named, unitless scalar shared by all samples in a tile.
    type :: field_input
        character(:), allocatable :: name
        real(rk) :: value = 0.0_rk
    end type field_input

    type :: instruction
        integer :: op = 0, id = 0
        type(quantity) :: number
        integer :: first = 0, last = 0
    end type instruction

    type :: compiled_expression
        character(:), allocatable :: text
        type(instruction), allocatable :: code(:)
        logical :: editable = .false.
    contains

        procedure, non_overridable, pass(formula) :: compile => compile_expression
        procedure, non_overridable :: evaluate => evaluate_expression
        procedure, non_overridable :: replace_literal
        procedure, non_overridable :: remap => remap_expression
    end type compiled_expression

    !> Standalone expressions own their bindings. Bind once per batch,
    !! then compile each formula against the same stable identifiers.
    !! Model and field programs share a separate index to avoid copies.
    type :: expression
        private
        type(name_index) :: names
        type(compiled_expression) :: program
        integer :: required = 0
    contains

        procedure :: bind => bind_symbol
        procedure :: compile => compile_bound
        procedure :: evaluate => evaluate_bound
        procedure :: text => expression_text
        procedure, private :: remap_bound, remap_symbol
        generic :: remap => remap_bound, remap_symbol
        procedure, nopass :: is_valid_name => valid_parameter_name
        procedure, nopass :: length_scale
        procedure, nopass :: functions => expression_functions
    end type expression

    !> Compile once per field. Reuse the evaluation stack across points.
    !! Each concurrent caller needs a separate evaluator.
    type :: scalar_field
        private
        type(compiled_expression) :: formula
        type(quantity), allocatable :: stack(:), coords(:)
        integer :: axis(3) = 0
    contains

        procedure :: prepare => prepare_field
        procedure :: evaluate => evaluate_field
        procedure :: evaluate_line => evaluate_field_line
        procedure, nopass :: is_valid_name => valid_field_name
        procedure, nopass :: references => field_references
        procedure, nopass :: rewrite => rewrite_field
        procedure, nopass :: error => expression_error
    end type scalar_field

contains

    pure function expression_functions() result(names)
        character(len(functions)) :: names(size(functions))

        names = functions
    end function expression_functions

    !> Return a stable one-based value slot. Invalid names return zero.
    subroutine bind_symbol(self, name, id)
        class(expression), intent(inout) :: self
        character(*), intent(in) :: name
        integer, intent(out) :: id
        id = 0
        if (.not. valid_parameter_name(name)) return
        id = self%names%find(name)
        if (id == 0) call self%names%insert(name, id)
    end subroutine bind_symbol

    subroutine compile_bound(self, text, scale, references, error, diagnostic)
        class(expression), intent(inout) :: self
        character(*), intent(in) :: text
        real(rk), intent(in) :: scale
        integer, allocatable, intent(out) :: references(:)
        character(:), allocatable, intent(out) :: error
        type(debug), optional, intent(out) :: diagnostic
        self%required = 0
        call self%program%compile(text, self%names, scale, references, error, diagnostic)
        if (len(error) /= 0) return
        if (size(references) > 0) self%required = maxval(references)
    end subroutine compile_bound

    subroutine evaluate_bound(self, values, result, error, diagnostic)
        class(expression), intent(in) :: self
        type(quantity), intent(in) :: values(:)
        type(quantity), intent(out) :: result
        character(:), allocatable, intent(out) :: error
        type(debug), optional, intent(out) :: diagnostic
        if (.not. allocated(self%program%code) .or. size(values) < self%required) then
            call expression_error(error, diagnostic, 1619, "evaluate_expression", "Missing expression or values.", &
                "Compile a formula and supply all referenced values.")
            return
        end if
        call self%program%evaluate(values, result, error, diagnostic)
    end subroutine evaluate_bound

    pure function expression_text(self) result(text)
        class(expression), intent(in) :: self
        character(:), allocatable :: text
        if (allocated(self%program%text)) then
            text = self%program%text
        else
            text = ""
        end if
    end function expression_text

    !> Rewrite the compiled text by ID while retaining the original bindings
    !! for subsequent formulas in the same batch.
    subroutine remap_bound(self, target, ok)
        class(expression), intent(inout) :: self
        type(expression), intent(in) :: target
        logical, intent(out) :: ok
        ok = allocated(self%program%code) .and. self%required <= target%names%count
        if (ok) call self%program%remap(target%names, 0)
    end subroutine remap_bound

    subroutine remap_symbol(self, id, name, ok)
        class(expression), intent(inout) :: self
        integer, intent(in) :: id
        character(*), intent(in) :: name
        logical, intent(out) :: ok
        character(:), allocatable :: original

        ok = allocated(self%program%code) .and. id > 0 .and. id <= self%names%count .and. valid_parameter_name(name)
        if (.not. ok) return
        original = self%names%label(id)
        call self%names%rename(id, name)
        call self%program%remap(self%names, 0, id)
        call self%names%rename(id, original)
    end subroutine remap_symbol

    pure function lower(text) result(key)
        character(*), intent(in) :: text
        character(len(text)) :: key
        integer :: i

        key = text
        do i = 1, len(text)
            if (text(i:i) >= "A" .and. text(i:i) <= "Z") key(i:i) = achar(iachar(text(i:i)) + 32)
        end do
    end function lower

    pure logical function valid_parameter_name(name)
        character(*), intent(in) :: name
        valid_parameter_name = .false.
        if (len_trim(name) == 0) return
        if (index(letters, name(1:1)) == 0) return
        valid_parameter_name = verify(trim(name), letters // digits) == 0 .and. lower(name) /= "pi"
    end function valid_parameter_name

    !> Tile coordinates take precedence over equally named design parameters.
    pure logical function valid_field_name(name, volume)
        character(*), intent(in) :: name
        logical, optional, intent(in) :: volume

        valid_field_name = valid_parameter_name(name) .and. lower(name) /= "u" .and. lower(name) /= "v"
        if (present(volume)) then
            if (volume .and. lower(name) == "w") valid_field_name = .false.
        end if
    end function valid_field_name

    pure integer function bucket(name, n)
        character(*), intent(in) :: name
        integer, intent(in) :: n
        integer(int64) :: hash
        integer :: i

        hash = 0
        do i = 1, len_trim(name)
            hash = modulo(31 * hash + iachar(name(i:i)), int(n, int64))
        end do
        bucket = int(hash) + 1
    end function bucket

    pure integer function find(self, name) result(id)
        class(name_index), intent(in) :: self
        character(*), intent(in) :: name
        character(len_trim(name)) :: key

        id = 0
        if (self%count == 0 .or. len_trim(name) == 0) return
        key = lower(trim(name))
        id = self%head(bucket(key, size(self%head)))
        do while (id > 0)
            if (lower(self%entries(id)%name) == key) return
            id = self%entries(id)%next
        end do
    end function find

    pure logical function active(self, id)
        class(name_index), intent(in) :: self
        integer, intent(in) :: id
        active = len(self%entries(id)%name) > 0
    end function active

    function label(self, id) result(name)
        class(name_index), intent(in) :: self
        integer, intent(in) :: id
        character(:), allocatable :: name

        name = self%entries(id)%name
    end function label

    subroutine insert(self, name, id)
        class(name_index), intent(inout) :: self
        character(*), intent(in) :: name
        integer, intent(out) :: id
        type(symbol), allocatable :: grown(:)
        integer :: i, b

        if (.not. allocated(self%entries)) then
            allocate(self%entries(16), self%head(32))
            self%head = 0
        end if
        if (self%count == size(self%entries)) then
            allocate(grown(2 * self%count))
            deallocate(self%head)
            allocate(self%head(2 * size(grown)), source = 0)
            do i = 1, self%count
                grown(i)%name = self%entries(i)%name
                deallocate(self%entries(i)%name)
                if (len(grown(i)%name) == 0) cycle
                b = bucket(lower(grown(i)%name), size(self%head))
                grown(i)%next = self%head(b)
                self%head(b) = i
            end do
            call move_alloc(grown, self%entries)
        end if
        id = self%count + 1
        self%count = id
        b = bucket(lower(name), size(self%head))
        self%entries(id)%name = trim(name)
        self%entries(id)%next = self%head(b)
        self%head(b) = id
    end subroutine insert

    ! The model checks uniqueness before changing a label. Only two hash
    ! chains change, even for designs containing many unrelated features.
    subroutine rename_definition(self, id, name)
        class(name_index), intent(inout) :: self
        integer, intent(in) :: id
        character(*), intent(in) :: name
        integer :: b

        call unlink_name(self, id)
        self%entries(id)%name = trim(name)
        if (.not. self%active(id)) return
        b = bucket(lower(name), size(self%head))
        self%entries(id)%next = self%head(b)
        self%head(b) = id
    end subroutine rename_definition

    ! Renaming or restoring a retained name can change the order in a bucket.
    subroutine unlink_name(self, id)
        class(name_index), intent(inout) :: self
        integer, intent(in) :: id
        integer :: b, i

        if (.not. self%active(id)) return
        b = bucket(lower(self%entries(id)%name), size(self%head))
        i = self%head(b)
        if (i == id) then
            self%head(b) = self%entries(id)%next
        else
            do while (self%entries(i)%next /= id)
                i = self%entries(i)%next
            end do
            self%entries(i)%next = self%entries(id)%next
        end if
        self%entries(id)%next = 0
    end subroutine unlink_name

    ! Operand tokens remain in lexical order in the postfix program. Update
    ! only bound identifiers, preserving spaces, function names and units.
    subroutine remap_expression(formula, names, offset, renamed)
        class(compiled_expression), intent(inout) :: formula
        type(name_index), intent(in) :: names
        integer, intent(in) :: offset
        integer, optional, intent(in) :: renamed
        integer :: i, n, shift, src, dst
        logical :: changed
        character(:), allocatable :: text

        if (.not. allocated(formula%text)) return
        n = len(formula%text)
        changed = .false.
        do i = 1, size(formula%code)
            associate (token => formula%code(i))
                if (token%op /= reference) cycle
                if (present(renamed)) then
                    if (token%id /= renamed) cycle
                end if
                changed = .true.
                token%id = token%id + offset
                n = n + len(names%entries(token%id)%name) - (token%last - token%first + 1)
            end associate
        end do
        if (.not. changed) return
        allocate(character(n) :: text)

        src = 1
        shift = 0
        do i = 1, size(formula%code)
            associate (token => formula%code(i))
                if (token%op /= reference) cycle
                if (present(renamed)) then
                    if (token%id /= renamed) then
                        token%first = token%first + shift
                        token%last = token%last + shift
                        cycle
                    end if
                end if
                dst = src + shift
                text(dst:token%first + shift - 1) = formula%text(src:token%first - 1)
                src = token%last + 1
                token%first = token%first + shift
                token%last = token%first + len(names%entries(token%id)%name) - 1
                text(token%first:token%last) = names%entries(token%id)%name
                shift = token%last + 1 - src
            end associate
        end do
        text(src + shift:) = formula%text(src:)
        call move_alloc(text, formula%text)
    end subroutine remap_expression

    subroutine truncate(self, count)
        class(name_index), intent(inout) :: self
        integer, intent(in) :: count
        integer :: i
        do i = self%count, count + 1, -1
            call unlink_name(self, i)
            deallocate(self%entries(i)%name)
        end do
        self%count = count
    end subroutine truncate

    !> Metres per model unit. Zero denotes unitless geometry.
    pure real(rk) function length_scale(unit)
        character(*), intent(in) :: unit
        select case (lower(unit))
        case ("", "unitless")
            length_scale = 0.0_rk
        case ("mm")
            length_scale = 0.001_rk
        case ("cm")
            length_scale = 0.01_rk
        case ("m")
            length_scale = 1.0_rk
        case ("in")
            length_scale = 0.0254_rk
        case ("ft")
            length_scale = 0.3048_rk
        case default
            length_scale = -1.0_rk
        end select
    end function length_scale

    ! Formatted input can trap before returning IOSTAT. Check the decimal
    ! order first, leaving the caller's floating-point environment untouched.
    ! The scanner has already validated the syntax and stripped the sign.
    subroutine read_literal(text, value, status, overflow)
        character(*), intent(in) :: text
        real(rk), intent(out) :: value
        integer, intent(out) :: status
        logical, intent(out) :: overflow
        integer, parameter :: max_order = int(log10(huge(1.0_rk)))
        integer :: i, point, marker, first
        integer(int64) :: order, power
        logical :: negative

        status = 0
        value = 0
        overflow = .false.
        marker = scan(text, "eE")
        if (marker > 0 .or. len(text) > max_order) then
            if (marker == 0) marker = len(text) + 1
            first = verify(text(:marker - 1), "0.")
            if (first == 0) return
            point = index(text(:marker - 1), ".")
            if (point == 0) point = marker
            order = point - first
            if (first < point) order = order - 1
            if (marker <= len(text)) then
                i = marker + 1
                negative = text(i:i) == "-"
                if (negative .or. text(i:i) == "+") i = i + 1
                power = 0
                do while (i <= len(text))
                    if (power > len(text, kind = int64) + max_order) exit
                    power = 10 * power + iachar(text(i:i)) - iachar("0")
                    i = i + 1
                end do
                order = order + merge(-power, power, negative)
            end if
            overflow = order > max_order
            if (overflow) return
            if (order == max_order) then
                call read_at_limit(text(first:marker - 1), max_order, value, status, overflow)
                return
            end if
        end if
        read(text, *, iostat = status) value
        if (status /= 0) value = 0
    end subroutine read_literal

    ! At the largest decimal order, divide the normalized decimal by 16
    ! exactly before conversion. Four extra places suffice. Restoring the
    ! binary exponent preserves rounding even for a round trip through HUGE.
    subroutine read_at_limit(mantissa, order, value, status, overflow)
        character(*), intent(in) :: mantissa
        integer, intent(in) :: order
        real(rk), intent(out) :: value
        integer, intent(out) :: status
        logical, intent(out) :: overflow
        character(len(mantissa) + 18) :: scaled
        integer :: i, n, carry

        scaled(1:2) = "0."
        n = 3
        carry = 10 * (iachar(mantissa(1:1)) - iachar("0"))
        do i = 2, len(mantissa) + 4
            if (i <= len(mantissa)) then
                if (mantissa(i:i) == ".") cycle
                carry = carry + iachar(mantissa(i:i)) - iachar("0")
            end if
            scaled(n:n) = achar(iachar("0") + carry / 16)
            n = n + 1
            carry = 10 * mod(carry, 16)
        end do
        write(scaled(n:), "(a,i0)") "e", order
        read(scaled, *, iostat = status) value
        overflow = .false.
        if (status /= 0) return
        overflow = value > huge(value) / 16
        if (.not. overflow) value = value * 16
    end subroutine read_at_limit

    !> Compile the arithmetic grammar into postfix instructions. The depth
    !! guard bounds parser stack use for malformed interactive input.
    subroutine compile_expression(text, names, scale, formula, references, error, diagnostic, field)
        logical, optional, intent(in) :: field
        type(debug), optional, intent(out) :: diagnostic
        character(*), intent(in) :: text
        type(name_index), intent(in) :: names
        real(rk), intent(in) :: scale
        class(compiled_expression), intent(out) :: formula
        integer, allocatable, intent(out) :: references(:)
        character(:), allocatable, intent(out) :: error
        type(instruction), allocatable :: buffer(:)
        integer :: pos, last, used, i, n
        logical :: field_mode

        field_mode = .false.
        if (present(field)) field_mode = field
        error = ""
        pos = 1
        last = len_trim(text)
        used = 0
        allocate(buffer(last))
        call parse(1, 1)
        if (len(error) > 0) return
        if (pos <= last) then
            call expression_error(error, diagnostic, 1601, "compile_expression", "Unexpected input.", &
                "Remove the extra input or insert a missing operator.", text(pos:last))
            return
        end if
        formula%text = text(:last)
        formula%code = buffer(:used)
        ! A direct numerical edit may replace only a literal, never a link.
        formula%editable = formula%editable .and. (used == 1 .or. (used == 2 .and. buffer(used)%op == negate))
        allocate(references(count(formula%code%op == reference)))
        n = 0
        do i = 1, used
            if (buffer(i)%op /= reference) cycle
            n = n + 1
            references(n) = buffer(i)%id
        end do

    contains

        subroutine skip_spaces()
            do while (pos <= last)
                if (text(pos:pos) /= " " .and. text(pos:pos) /= achar(9)) exit
                pos = pos + 1
            end do
        end subroutine skip_spaces

        logical function take(ch)
            character, intent(in) :: ch
            call skip_spaces()
            take = pos <= last
            if (take) take = text(pos:pos) == ch
            if (take) pos = pos + 1
        end function take

        subroutine emit(op, id, number)
            integer, intent(in) :: op
            integer, intent(in), optional :: id
            type(quantity), intent(in), optional :: number
            used = used + 1
            buffer(used)%op = op
            if (present(id)) buffer(used)%id = id
            if (present(number)) buffer(used)%number = number
        end subroutine emit

        recursive subroutine parse(priority, depth)
            integer, intent(in) :: priority, depth
            integer :: op, level
            if (depth > 128) then
                call expression_error(error, diagnostic, 1602, "compile_expression", &
                    "Expression nesting is too deep.", "Split the expression into named parameters.")
                return
            end if
            if (take("-")) then
                call parse(3, depth + 1)
                if (len(error) == 0) call emit(negate)
            else if (take("+")) then
                call parse(3, depth + 1)
            else if (take("(")) then
                call parse(1, depth + 1)
                if (len(error) > 0) return
                if (.not. take(")")) call expression_error(error, diagnostic, 1603, "compile_expression", &
                    "Missing closing parenthesis.", "Close every parenthesis in the expression.")
            else if (pos > last) then
                call expression_error(error, diagnostic, 1604, "compile_expression", &
                    "Expected a number or parameter.", "Enter a literal or an existing parameter name.")
            else if (index(digits // ".", text(pos:pos)) > 0) then
                call read_number()
            else
                call read_name(depth)
            end if
            do while (len(error) == 0)
                call skip_spaces()
                if (pos > last) return
                select case (text(pos:pos))
                case ("+")
                    level = 1
                    op = plus
                case ("-")
                    level = 1
                    op = minus
                case ("*")
                    level = 2
                    op = product
                case ("/")
                    level = 2
                    op = quotient
                case default
                    return
                end select
                if (level < priority) return
                pos = pos + 1
                call parse(level + 1, depth + 1)
                if (len(error) == 0) call emit(op)
            end do
        end subroutine parse

        recursive subroutine read_name(depth)
            integer, intent(in) :: depth
            character(:), allocatable :: name
            integer :: start, op, id, arg, arity

            start = pos
            do while (pos <= last)
                if (index(letters // digits, text(pos:pos)) == 0) exit
                pos = pos + 1
            end do
            if (pos == start) then
                call expression_error(error, diagnostic, 1604, "compile_expression", &
                    "Expected a number or parameter.", "Enter a literal or an existing parameter name.", text(pos:last))
                return
            end if
            name = lower(text(start:pos - 1))
            if (take("(")) then
                if (field_mode) then
                    op = findloc(field_functions, name, dim = 1) + sine - 1
                else
                    op = findloc(functions, name, dim = 1) + sine - 1
                end if
                if (op < sine) then
                    call expression_error(error, diagnostic, 1605, "compile_expression", "Unknown function.", &
                        "Use a supported function such as sqrt, sin or min.", name)
                    return
                end if
                call parse(1, depth + 1)
                if (len(error) > 0) return
                arity = 1
                if (op == minimum .or. op == maximum .or. op == value_noise) arity = 2
                if (op == interpolate) arity = 3
                do arg = 2, arity
                    if (.not. take(",")) then
                        if (arity == 3) then
                            call expression_error(error, diagnostic, 1606, "compile_expression", &
                                "Expected three arguments.", "Supply two values and a blend fraction.", name)
                        else
                            call expression_error(error, diagnostic, 1606, "compile_expression", &
                                "Expected two arguments.", "Separate the two arguments with a comma.", name)
                        end if
                        return
                    end if
                    call parse(1, depth + 1)
                    if (len(error) > 0) return
                end do
                if (.not. take(")")) then
                    call expression_error(error, diagnostic, 1607, "compile_expression", &
                        "Invalid function arguments.", "Check the argument count and closing parenthesis.", name)
                    return
                end if
                call emit(op)
            else if (name == "pi") then
                call emit(literal, number = quantity(pi, [0, 0]))
            else
                id = names%find(name)
                if (id == 0) then
                    if (field_mode) then
                        call expression_error(error, diagnostic, 1608, "compile_expression", "Unknown field input.", &
                            "Use a supplied number or one of the tile coordinates u and v.", name)
                    else
                        call expression_error(error, diagnostic, 1608, "compile_expression", "Unknown parameter.", &
                            "Define the parameter first or correct the reference.", name)
                    end if
                    return
                end if
                call emit(reference, id = id)
                buffer(used)%first = start
                buffer(used)%last = start + len(name) - 1
            end if
        end subroutine read_name

        subroutine read_number()
            type(quantity) :: q
            character(:), allocatable :: unit
            integer :: start, status
            real(rk) :: factor
            logical :: has_digits, fraction, overflow

            start = pos
            call scan_digits(has_digits)
            if (pos <= last) then
                if (text(pos:pos) == ".") then
                    pos = pos + 1
                    call scan_digits(fraction)
                    has_digits = has_digits .or. fraction
                end if
            end if
            if (.not. has_digits) then
                call expression_error(error, diagnostic, 1609, "compile_expression", "Expected digits.", &
                    "Enter a number on either side of the decimal point.")
                return
            end if
            if (pos <= last) then
                if (index("eE", text(pos:pos)) > 0) then
                    pos = pos + 1
                    if (pos <= last) then
                        if (index("+-", text(pos:pos)) > 0) pos = pos + 1
                    end if
                    call scan_digits(has_digits)
                    if (.not. has_digits) then
                        call expression_error(error, diagnostic, 1610, "compile_expression", &
                            "Expected exponent digits.", &
                            "Include a signed or unsigned integer after the exponent marker.")
                        return
                    end if
                end if
            end if
            call read_literal(text(start:pos - 1), q%value, status, overflow)
            if (overflow) then
                call expression_error(error, diagnostic, 1613, "compile_expression", &
                    "Number is outside the supported range.", "Reduce the magnitude or change the unit.")
                return
            end if
            if (status /= 0) then
                call expression_error(error, diagnostic, 1611, "compile_expression", "Invalid number.", &
                    "Enter a finite decimal value.")
                return
            end if
            call skip_spaces()
            start = pos
            do while (pos <= last)
                if (index(letters, text(pos:pos)) == 0) exit
                pos = pos + 1
            end do
            unit = lower(text(start:pos - 1))
            select case (unit)
            case ("")
            case ("rad", "deg")
                if (unit == "deg") q%value = q%value * (pi / 180.0_rk)
                q%powers(2) = 1
            case default
                factor = length_scale(unit)
                if (factor <= 0 .or. scale <= 0) then
                    call expression_error(error, diagnostic, 1612, "compile_expression", &
                        "Invalid length unit for this model.", &
                        "Use a supported length unit or omit the unit for a unitless model.", unit)
                    return
                end if
                factor = factor / scale
                if (factor > 1) then
                    if (q%value > huge(factor) / factor) then
                        call expression_error(error, diagnostic, 1613, "compile_expression", &
                            "Number is outside the supported range.", "Reduce the magnitude or change the unit.")
                        return
                    end if
                end if
                q%value = q%value * factor
                q%powers(1) = 1
            end select
            if (.not. ieee_is_finite(q%value)) then
                call expression_error(error, diagnostic, 1613, "compile_expression", &
                    "Number is outside the supported range.", "Reduce the magnitude or change the unit.")
                return
            end if
            formula%editable = .true.
            call emit(literal, number = q)
        end subroutine read_number

        subroutine scan_digits(found)
            logical, intent(out) :: found
            integer :: start

            start = pos
            do while (pos <= last)
                if (index(digits, text(pos:pos)) == 0) exit
                pos = pos + 1
            end do
            found = pos > start
        end subroutine scan_digits
    end subroutine compile_expression

    ! Keep source text in the local detail. Do not copy expressions into a shared diagnostic.
    subroutine expression_error(error, diagnostic, code, location, message, suggestion, context)
        character(:), allocatable, intent(out) :: error
        type(debug), optional, intent(out) :: diagnostic
        integer, intent(in) :: code
        character(*), intent(in) :: location, message, suggestion
        character(*), optional, intent(in) :: context

        error = message
        if (present(context)) error = message // " " // context
        if (present(diagnostic)) call diagnostic%set(code = code, category = "design", location = location, &
            message = message, suggestion = suggestion, severity = debug_error)
    end subroutine expression_error

    !> Store the typed number directly. Its expression is formatted on demand
    !! so a stream of drag events requires no decimal conversion or parsing.
    subroutine replace_literal(formula, number)
        class(compiled_expression), intent(out) :: formula
        type(quantity), intent(in) :: number
        formula%editable = .true.
        allocate(formula%code(1))
        formula%code(1) = instruction(literal, 0, number)
    end subroutine replace_literal

    !> Evaluate only a previously compiled expression. Angles are in radians.
    !! Addition preserves dimensions, products and ratios combine exponents.
    subroutine evaluate_expression(formula, values, result, error, diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        class(compiled_expression), intent(in) :: formula
        type(quantity), intent(in) :: values(:)
        type(quantity), intent(out) :: result
        character(:), allocatable, intent(out) :: error
        type(quantity), allocatable :: stack(:)

        error = ""
        if (size(formula%code) == 1) then
            if (formula%code(1)%op == literal) then
                result = formula%code(1)%number
            else
                result = values(formula%code(1)%id)
            end if
            return
        end if
        allocate(stack(size(formula%code)))
        call execute_expression(formula, values, stack, result, error, diagnostic)
    end subroutine evaluate_expression

    ! Reuse the same arithmetic and diagnostics for design values and fields.
    ! The caller owns scratch storage and initializes the error once per batch.
    subroutine execute_expression(formula, values, stack, result, error, diagnostic)
        type(compiled_expression), intent(in) :: formula
        type(quantity), intent(in) :: values(:)
        type(quantity), intent(inout) :: stack(:)
        type(quantity), intent(out) :: result
        character(:), allocatable, intent(inout) :: error
        type(debug), optional, intent(inout) :: diagnostic
        type(quantity) :: b
        real(rk) :: t
        integer :: i, n, op

        t = 0.0_rk

        n = 0
        do i = 1, size(formula%code)
            op = formula%code(i)%op
            select case (op)
            case (literal)
                n = n + 1
                stack(n) = formula%code(i)%number
                cycle
            case (reference)
                n = n + 1
                stack(n) = values(formula%code(i)%id)
                cycle
            case (plus, minus, minimum, maximum, product, quotient, interpolate, value_noise)
                if (op == interpolate) then
                    t = stack(n)%value
                    if (any(stack(n)%powers /= 0) .or. t < 0 .or. t > 1) then
                        call expression_error(error, diagnostic, 1619, "evaluate_expression", &
                            "Invalid blend fraction.", "Use a dimensionless fraction from 0 to 1 in mix.")
                        return
                    end if
                    n = n - 1
                end if
                b = stack(n)
                n = n - 1
                if (op /= product .and. op /= quotient) then
                    if (any(stack(n)%powers /= b%powers)) then
                        call expression_error(error, diagnostic, 1614, "evaluate_expression", &
                            "Incompatible dimensions.", "Use operands with matching units.")
                        return
                    end if
                end if
            case default
                ! Unary operations use only the top operand.
            end select

            associate (a => stack(n))
                select case (op)
                case (negate)
                    a%value = -a%value
                case (absolute)
                    a%value = abs(a%value)
                case (plus)
                    a%value = a%value + b%value
                case (minus)
                    a%value = a%value - b%value
                case (minimum)
                    a%value = min(a%value, b%value)
                case (maximum)
                    a%value = max(a%value, b%value)
                case (interpolate)
                    a%value = (1 - t) * a%value + t * b%value
                case (fraction_part, value_noise)
                    if (any(a%powers /= 0)) then
                        call expression_error(error, diagnostic, 1614, "evaluate_expression", &
                            "Expected dimensionless coordinates.", &
                            "Divide lengths by the tile size before using frac or noise.")
                        return
                    end if
                    if (op == fraction_part) then
                        a%value = modulo(a%value, 1.0_rk)
                    else
                        a%value = noise_2d(a%value, b%value)
                    end if
                case (product)
                    a%value = a%value * b%value
                    a%powers = a%powers + b%powers
                case (quotient)
                    if (b%value == 0.0_rk) then
                        call expression_error(error, diagnostic, 1615, "evaluate_expression", "Division by zero.", &
                            "Choose a nonzero denominator.")
                        return
                    end if
                    a%value = a%value / b%value
                    a%powers = a%powers - b%powers
                case (root)
                    if (a%value < 0 .or. any(mod(a%powers, 2) /= 0)) then
                        call expression_error(error, diagnostic, 1616, "evaluate_expression", &
                            "Square root needs a nonnegative value and even unit powers.", &
                            "Check the sign and units of the argument.")
                        return
                    end if
                    a%value = sqrt(a%value)
                    a%powers = a%powers / 2
                case (sine, cosine, tangent)
                    if (a%powers(1) /= 0 .or. a%powers(2) < 0 .or. a%powers(2) > 1) then
                        call expression_error(error, diagnostic, 1617, "evaluate_expression", &
                            "Expected an angle or a scalar in radians.", &
                            "Use an angle in degrees or radians, or a dimensionless number.")
                        return
                    end if
                    a%powers = 0
                    select case (op)
                    case (sine)
                        a%value = sin(a%value)
                    case (cosine)
                        a%value = cos(a%value)
                    case default
                        a%value = tan(a%value)
                    end select
                case default
                    call expression_error(error, diagnostic, 1618, "evaluate_expression", &
                        "Invalid arithmetic operation.", "Rebuild the expression with supported operators.")
                    return
                end select
                if (.not. ieee_is_finite(a%value) .or. any(abs(a%powers) > ishft(huge(1), -1))) then
                    call expression_error(error, diagnostic, 1619, "evaluate_expression", &
                        "Result is outside the supported range.", "Scale the expression or simplify the unit powers.")
                    return
                end if
            end associate
        end do
        result = stack(1)
    end subroutine execute_expression

    ! Smooth value noise. Reduce the input before converting it to an index.
    ! Each 32-bit lattice operation fits in int64, including the products.
    pure real(rk) function noise_2d(x, y) result(value)
        real(rk), intent(in) :: x, y
        integer, parameter :: period = 65536
        real(rk) :: t(2), low, high
        integer :: i(2), j(2)

        t = modulo([x, y], real(period, rk))
        i = min(int(t), period - 1)
        j = mod(i + 1, period)
        t = t - i
        t = t * t * (3 - 2 * t)
        low = (1 - t(1)) * lattice(i(1), i(2)) + t(1) * lattice(j(1), i(2))
        high = (1 - t(1)) * lattice(i(1), j(2)) + t(1) * lattice(j(1), j(2))
        value = (1 - t(2)) * low + t(2) * high

    contains

        pure real(rk) function lattice(column, row) result(level)
            integer, intent(in) :: column, row
            integer(int64), parameter :: mask = int(z"FFFFFFFF", int64)
            integer(int64) :: bits
            integer :: k

            bits = column + int(period, int64) * row
            do k = 1, 2
                bits = iand(ieor(bits, shiftr(bits, 16)) * 73856093_int64 + 19349663_int64, mask)
            end do
            level = real(shiftr(bits, 8), rk) / 16777215.0_rk
        end function lattice
    end function noise_2d

    ! Reserve the first slots for the caller's inputs so bound reference IDs
    ! are indices into inputs. Append normalized U, V and optionally W last.
    subroutine compile_field(text, inputs, formula, references, axis, error, diagnostic, volume)
        character(*), intent(in) :: text
        type(field_input), optional, intent(in) :: inputs(:)
        type(compiled_expression), intent(out) :: formula
        integer, allocatable, intent(out) :: references(:)
        integer, intent(out) :: axis(3)
        character(:), allocatable, intent(out) :: error
        type(debug), optional, intent(out) :: diagnostic
        logical, optional, intent(in) :: volume
        type(name_index) :: names
        integer :: i, id
        logical :: valid

        if (len_trim(text) > 256) then
            call expression_error(error, diagnostic, 1602, "compile_field", "The field expression is too long.", &
                "Use at most 256 characters.")
            return
        end if
        if (present(inputs)) then
            do i = 1, size(inputs)
                valid = allocated(inputs(i)%name)
                if (valid) valid = valid_field_name(inputs(i)%name, volume) .and. names%find(inputs(i)%name) == 0
                if (.not. valid) then
                    call expression_error(error, diagnostic, 1620, "compile_field", "Invalid or repeated field name.", &
                        "Use distinct names other than pi and the field coordinates.")
                    return
                end if
                if (.not. ieee_is_finite(inputs(i)%value)) then
                    call expression_error(error, diagnostic, 1619, "compile_field", "Nonfinite field input.", &
                        "Supply finite scalar values.")
                    return
                end if
                call names%insert(inputs(i)%name, id)
            end do
        end if
        call names%insert("u", axis(1))
        call names%insert("v", axis(2))
        axis(3) = 0
        if (present(volume)) then
            if (volume) call names%insert("w", axis(3))
        end if
        call formula%compile(text, names, 1.0_rk, references, error, diagnostic, field = .true.)
    end subroutine compile_field

    ! Collect unique input indices in the compiler's lexical reference order.
    subroutine used_inputs(references, u, used)
        integer, intent(inout) :: references(:)
        integer, intent(in) :: u
        integer, allocatable, intent(out) :: used(:)
        integer :: i, n

        n = 0
        do i = 1, size(references)
            if (references(i) >= u .or. any(references(:n) == references(i))) cycle
            n = n + 1
            references(n) = references(i)
        end do
        used = references(:n)
    end subroutine used_inputs

    !> Check a field's names and grammar without executing it or generating pixels.
    subroutine field_references(text, inputs, used, error, diagnostic, volume)
        character(*), intent(in) :: text
        type(field_input), intent(in) :: inputs(:)
        integer, allocatable, intent(out) :: used(:)
        character(:), allocatable, intent(out) :: error
        type(debug), optional, intent(out) :: diagnostic
        logical, optional, intent(in) :: volume
        type(compiled_expression) :: formula
        integer, allocatable :: refs(:)
        integer :: axis(3)

        call compile_field(text, inputs, formula, refs, axis, error, diagnostic, volume)
        if (len(error) == 0) call used_inputs(refs, axis(1), used)
    end subroutine field_references

    ! Reuse the arithmetic compiler to accept a signed decimal, excluding
    ! expressions, references and unit suffixes from a frozen field input.
    logical function field_literal(text) result(valid)
        character(*), intent(in) :: text
        type(name_index) :: empty
        type(compiled_expression) :: formula
        character(:), allocatable :: error
        integer, allocatable :: refs(:)
        integer :: n

        n = len_trim(text)
        valid = .false.
        if (n < 3 .or. n > 256) return
        if (text(:1) /= "(" .or. text(n:n) /= ")") return
        call formula%compile(text(:n), empty, 1.0_rk, refs, error)
        if (len(error) > 0) return
        valid = formula%editable .and. all(formula%code(1)%number%powers == 0)
    end function field_literal

    !> Rename input references or freeze them as parenthesized numeric literals.
    !! Match by input index. A function, unit or coordinate with the same spelling
    !! as part of a name stays intact. No texels are generated here.
    subroutine rewrite_field(text, inputs, replacements, rewritten, error, diagnostic, volume)
        character(*), intent(in) :: text, replacements(:)
        type(field_input), intent(in) :: inputs(:)
        character(:), allocatable, intent(out) :: rewritten, error
        type(debug), optional, intent(out) :: diagnostic
        logical, optional, intent(in) :: volume
        type(name_index) :: names
        type(compiled_expression) :: formula
        integer, allocatable :: refs(:)
        integer :: axis(3), i, id
        logical :: valid

        rewritten = ""
        if (size(inputs) /= size(replacements)) then
            call expression_error(error, diagnostic, 1636, "rewrite_field", "Field input count mismatch.", &
                "Provide one replacement for each input.")
            return
        end if
        call compile_field(text, inputs, formula, refs, axis, error, diagnostic, volume)
        if (len(error) > 0) return
        do i = 1, size(inputs)
            valid = valid_field_name(replacements(i), volume)
            if (valid) then
                valid = names%find(replacements(i)) == 0
            else
                valid = field_literal(replacements(i))
            end if
            if (.not. valid) then
                call expression_error(error, diagnostic, 1620, "rewrite_field", "Invalid field replacement.", &
                    "Use distinct field names or parenthesized numbers.")
                return
            end if
            call names%insert(replacements(i), id)
            if (replacements(i) /= inputs(i)%name) call formula%remap(names, 0, renamed = id)
        end do
        if (len(formula%text) > 256) then
            call expression_error(error, diagnostic, 1602, "rewrite_field", &
                "The updated field expression is too long.", "Use at most 256 characters.")
            return
        end if
        call move_alloc(formula%text, rewritten)
    end subroutine rewrite_field

    !> Bind external scalars once. Report coordinate dependence before sampling.
    subroutine prepare_field(self, text, error, diagnostic, inputs, used, volume, varies)
        class(scalar_field), intent(out) :: self
        character(*), intent(in) :: text
        character(:), allocatable, intent(out) :: error
        type(debug), optional, intent(out) :: diagnostic
        type(field_input), optional, intent(in) :: inputs(:)
        integer, allocatable, optional, intent(out) :: used(:)
        logical, optional, intent(in) :: volume
        logical, optional, intent(out) :: varies(3)
        integer, allocatable :: references(:)
        integer :: i

        if (present(varies)) varies = .false.
        call compile_field(text, inputs, self%formula, references, self%axis, error, diagnostic, volume)
        if (len(error) > 0) return
        allocate(self%stack(size(self%formula%code)), self%coords(maxval(self%axis)))
        if (present(inputs)) self%coords(:self%axis(1) - 1)%value = inputs%value
        if (present(varies)) varies = [(any(references == self%axis(i)), i = 1, 3)]
        if (present(used)) call used_inputs(references, self%axis(1), used)
    end subroutine prepare_field

    !> Evaluate a quantity at U,V,W. A two-dimensional field ignores W.
    !! Reuse the error returned by prepare. A failed batch stops at its first error.
    subroutine evaluate_field(self, uvw, value, error, diagnostic)
        class(scalar_field), intent(inout) :: self
        real(rk), intent(in) :: uvw(3)
        type(quantity), intent(out) :: value
        character(:), allocatable, intent(inout) :: error
        type(debug), optional, intent(inout) :: diagnostic
        integer :: i

        if (.not. allocated(error)) error = ""
        if (len(error) > 0) return
        if (.not. allocated(self%coords)) then
            call expression_error(error, diagnostic, 1619, "evaluate_field", "The scalar field is not ready.", &
                "Prepare a valid field before evaluating coordinates.")
            return
        end if
        do i = 1, merge(3, 2, self%axis(3) > 0)
            if (.not. ieee_is_finite(uvw(i))) then
                call expression_error(error, diagnostic, 1619, "evaluate_field", "Nonfinite field coordinate.", &
                    "Supply finite scalar coordinates.")
                return
            end if
            self%coords(self%axis(i))%value = uvw(i)
        end do
        call execute_expression(self%formula, self%coords, self%stack, value, error, diagnostic)
    end subroutine evaluate_field

    !> Evaluate an ordered line of points at fixed transverse coordinates.
    !! Only values(:completed) are defined on failure, in input order.
    subroutine evaluate_field_line(self, uvw, axis, points, values, completed, error, diagnostic)
        class(scalar_field), intent(inout) :: self
        real(rk), intent(in) :: uvw(3), points(:)
        integer, intent(in) :: axis
        type(quantity), intent(out) :: values(size(points))
        integer, intent(out) :: completed
        character(:), allocatable, intent(inout) :: error
        type(debug), optional, intent(inout) :: diagnostic
        real(rk) :: first(3)
        integer :: i, id

        completed = 0
        if (allocated(error)) then
            if (len(error) > 0) return
        end if
        if (axis < 1 .or. axis > merge(3, 2, self%axis(3) > 0)) then
            call expression_error(error, diagnostic, 1619, "evaluate_field_line", "Invalid field axis.", &
                "Choose an active field coordinate.")
            return
        end if
        if (.not. allocated(error)) error = ""
        if (size(points) == 0) return
        first = uvw
        first(axis) = points(1)
        call self%evaluate(first, values(1), error, diagnostic)
        if (len(error) > 0) return
        completed = 1
        id = self%axis(axis)
        do i = 2, size(points)
            if (.not. ieee_is_finite(points(i))) then
                call expression_error(error, diagnostic, 1619, "evaluate_field_line", "Nonfinite field coordinate.", &
                    "Supply finite scalar coordinates.")
                return
            end if
            self%coords(id)%value = points(i)
            call execute_expression(self%formula, self%coords, self%stack, values(i), error, diagnostic)
            if (len(error) > 0) return
            completed = i
        end do
    end subroutine evaluate_field_line
end module forcad_core_expressions

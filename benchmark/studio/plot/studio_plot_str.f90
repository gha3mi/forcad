!> String formatting, text wrapping, and numeric parsing helpers.
module studio_plot_str
    use, intrinsic :: iso_fortran_env, only: dp => real64, i64 => int64
    use studio_plot_cli, only: fail
    implicit none
    private

    integer, parameter, public :: MAX_LINES = 16

    type, public :: wrapped_lines_t
        integer :: n = 0
        character(len=256) :: lines(MAX_LINES) = ""
    end type wrapped_lines_t

    public :: to_lower, int_to_str, format_int_commas, format_real_commas_1
    public :: format_fps_label, wrap_text, parse_int, parse_i64, parse_real

contains

    pure function to_lower(s) result(res)
        character(len=*), intent(in) :: s
        character(len=len(s)) :: res
        integer :: i, ic
        res = s
        do i = 1, len(s)
            ic = iachar(s(i:i))
            if (ic >= iachar("A") .and. ic <= iachar("Z")) then
                res(i:i) = achar(ic + 32)
            end if
        end do
    end function to_lower

    pure function int_to_str(val) result(s)
        integer, intent(in) :: val
        character(len=32) :: s
        write(s, "(i0)") val
    end function int_to_str

    pure function format_int_commas(val) result(s)
        integer(i64), intent(in) :: val
        character(len=64) :: s
        character(len=32) :: raw
        integer :: n, i, pos, rem
        logical :: neg

        neg = val < 0_i64
        write(raw, "(i0)") abs(val)
        raw = adjustl(raw)
        n = len_trim(raw)
        s = ""
        pos = 1
        if (neg) then
            s(1:1) = "-"
            pos = 2
        end if
        do i = 1, n
            s(pos:pos) = raw(i:i)
            pos = pos + 1
            rem = n - i
            if (rem > 0 .and. mod(rem, 3) == 0) then
                s(pos:pos) = ","
                pos = pos + 1
            end if
        end do
    end function format_int_commas

    pure function format_real_commas_1(val) result(s)
        real(dp), intent(in) :: val
        character(len=64) :: s
        character(len=32) :: raw
        integer :: dot
        integer(i64) :: whole
        write(raw, "(f24.1)") val
        raw = adjustl(raw)
        dot = index(raw, ".")
        read(raw(1:dot-1), *) whole
        s = trim(format_int_commas(whole))//raw(dot:len_trim(raw))
    end function format_real_commas_1

    pure function format_fps_label(v) result(s)
        real(dp), intent(in) :: v
        character(len=32) :: s
        if (v >= 1.0_dp) then
            write(s, "(f16.1)") v
        else
            write(s, "(g12.2)") v
        end if
        s = adjustl(s)
    end function format_fps_label

    subroutine wrap_text(text, max_width, res)
        character(len=*), intent(in) :: text
        integer, intent(in) :: max_width
        type(wrapped_lines_t), intent(out) :: res
        integer :: i, j, n
        character(len=256) :: word, cur

        res%n = 0
        cur = ""
        n = len_trim(text)
        i = 1
        do while (i <= n)
            do while (i <= n .and. text(i:i) <= " ")
                i = i + 1
            end do
            if (i > n) exit
            j = i
            do while (j <= n .and. text(j:j) > " ")
                j = j + 1
            end do
            word = text(i:j-1)
            i = j

            if (len_trim(cur) == 0) then
                cur = trim(word)
            else if (len_trim(cur) + 1 + len_trim(word) <= max_width) then
                cur = trim(cur)//" "//trim(word)
            else
                res%n = res%n + 1
                if (res%n <= MAX_LINES) res%lines(res%n) = trim(cur)
                cur = trim(word)
            end if
        end do
        if (len_trim(cur) > 0) then
            res%n = res%n + 1
            if (res%n <= MAX_LINES) res%lines(res%n) = trim(cur)
        end if
        if (res%n == 0) then
            res%n = 1
            res%lines(1) = ""
        end if
    end subroutine wrap_text

    subroutine parse_int(s, val, path)
        character(len=*), intent(in) :: s, path
        integer, intent(out) :: val
        integer :: ios
        read(s, *, iostat=ios) val
        if (ios /= 0) call fail(path//": invalid integer value '"//trim(s)//"'")
    end subroutine parse_int

    subroutine parse_i64(s, val, path)
        character(len=*), intent(in) :: s, path
        integer(i64), intent(out) :: val
        integer :: ios
        read(s, *, iostat=ios) val
        if (ios /= 0) call fail(path//": invalid integer value '"//trim(s)//"'")
    end subroutine parse_i64

    subroutine parse_real(s, val, path)
        character(len=*), intent(in) :: s, path
        real(dp), intent(out) :: val
        integer :: ios
        read(s, *, iostat=ios) val
        if (ios /= 0) call fail(path//": invalid numeric value '"//trim(s)//"'")
    end subroutine parse_real

end module studio_plot_str

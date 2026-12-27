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

    public :: to_lower, int_to_str, format_int_commas, setting_text
    public :: wrap_text, parse_int, parse_i64, parse_real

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

    pure function setting_text(value) result(label)
        real(dp), intent(in) :: value
        character(:), allocatable :: label
        character(32) :: buf
        write(buf, '(g0.8)') value
        label = trim(buf)
        if (index(label, ".") == 0 .or. scan(label, "eE") > 0) return
        label = label(:verify(label, "0", back=.true.))
        if (label(len(label):) == ".") label = label(:len(label)-1)
    end function setting_text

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
            do while (i <= n)
                if (text(i:i) > " ") exit
                i = i + 1
            end do
            if (i > n) exit
            j = i
            do while (j <= n)
                if (text(j:j) <= " " .or. j-i >= min(max_width,len(word))) exit
                j = j + 1
            end do
            word = text(i:j-1)
            i = j

            if (len_trim(cur) == 0) then
                cur = trim(word)
            else if (len_trim(cur) + 1 + len_trim(word) <= min(max_width,len(cur))) then
                cur = trim(cur)//" "//trim(word)
            else
                res%n = res%n + 1
                if (res%n > MAX_LINES) call fail('Text too long for the figure')
                res%lines(res%n) = trim(cur)
                cur = trim(word)
            end if
        end do
        if (len_trim(cur) > 0) then
            res%n = res%n + 1
            if (res%n > MAX_LINES) call fail('Text too long for the figure')
            res%lines(res%n) = trim(cur)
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
        if (len_trim(s)==0 .or. scan(s, ',/')/=0) call fail(path//": missing or invalid number")
        read(s, *, iostat=ios) val
        if (ios /= 0) call fail(path//": invalid integer value '"//trim(s)//"'")
    end subroutine parse_int

    subroutine parse_i64(s, val, path)
        character(len=*), intent(in) :: s, path
        integer(i64), intent(out) :: val
        integer :: ios
        if (len_trim(s)==0 .or. scan(s, ',/')/=0) call fail(path//": missing or invalid number")
        read(s, *, iostat=ios) val
        if (ios /= 0) call fail(path//": invalid integer value '"//trim(s)//"'")
    end subroutine parse_i64

    subroutine parse_real(s, val, path)
        character(len=*), intent(in) :: s, path
        real(dp), intent(out) :: val
        integer :: ios
        if (len_trim(s)==0 .or. scan(s, ',/')/=0) call fail(path//": missing or invalid number")
        read(s, *, iostat=ios) val
        if (ios /= 0) call fail(path//": invalid numeric value '"//trim(s)//"'")
    end subroutine parse_real

end module studio_plot_str

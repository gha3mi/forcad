!> Headless RGB8 or RGBA8 output. Stored DEFLATE blocks keep the writer portable and
!! bounded to one pixel row. Studio continues to use Qt for compressed files.
module forcad_render_png

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int32, int64, real32

    use forcad_render_diagnostics, only: debug, render_error
    use forcad_render_raster, only: display_rgb_row
    use forcad_render_shading, only: render_settings

    implicit none(type, external)
    private

    public :: write_png

contains

    pure function be32(value) result(bytes)
        integer(int32), intent(in) :: value
        character(4) :: bytes
        integer :: i
        do i = 1, 4
            bytes(i:i) = char(ibits(value, 32 - 8 * i, 8))
        end do
    end function be32

    subroutine write_png(path, rgb, output, ok, diagnostic, alpha)
        character(*), intent(in) :: path
        real(real32), intent(in) :: rgb(:, :, :)
        type(render_settings), intent(in) :: output
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        real(real32), optional, intent(in) :: alpha(:, :)
        integer(int32), allocatable :: pixels(:)
        real(real32), allocatable :: straight(:, :)
        character(:), allocatable :: row
        integer(int32) :: crc(0:255), c
        integer :: unit, io, w, h, x, y, i, j, start, n, a, b, channels
        logical :: valid
        character(5) :: header

        ok = .false.
        w = size(rgb, 2)
        h = size(rgb, 3)
        channels = merge(4, 3, present(alpha))
        if (size(rgb, 1) /= 3 .or. min(w, h) < 1 .or. int(w, int64) * channels + 1 > huge(n) .or. &
            .not. output%is_valid()) then
            call render_error(diagnostic, 2487, "save", "Invalid image or display transform.", &
                "Provide three finite color channels and valid output settings.")
            return
        end if
        if (present(alpha)) then
            if (any(shape(alpha) /= [w, h])) then
                call render_error(diagnostic, 2487, "save", "Invalid alpha dimensions.", "Match the image dimensions.")
                return
            end if
        end if
        allocate(pixels(w), stat = io)
        if (io == 0 .and. present(alpha)) allocate(straight(3, w), stat = io)
        if (io == 0) allocate(character(1 + channels * w) :: row, stat = io)
        if (io /= 0) then
            call render_error(diagnostic, 2488, "save", "Cannot allocate a PNG row.", "Reduce the output width.")
            return
        end if
        do i = 0, 255
            c = i
            do j = 1, 8
                c = ieor(shiftr(c, 1), merge(int(z"EDB88320", int32), 0_int32, btest(c, 0)))
            end do
            crc(i) = c
        end do
        open(newunit = unit, file = path, status = "new", access = "stream", form = "unformatted", action = "write", &
            iostat = io)
        if (io /= 0) goto 100
        write(unit, iostat = io) char(137) // "PNG" // char(13) // char(10) // char(26) // char(10)
        call chunk("IHDR", be32(w) // be32(h) // char(8) // char(merge(6, 2, present(alpha))) // repeat(char(0), 3))
        call chunk("IDAT", char(120) // char(1))
        a = 1
        b = 0
        row(1:1) = char(0)
        do y = 1, h
            if (io /= 0) exit
            valid = all(ieee_is_finite(rgb(:, :, y)))
            if (present(alpha)) then
                valid = valid .and. all(ieee_is_finite(alpha(:, y)))
                if (valid) valid = all(alpha(:, y) >= 0 .and. alpha(:, y) <= 1)
            end if
            if (.not. valid) then
                close(unit, status = "delete", iostat = io)
                call render_error(diagnostic, 2461, "save", "Invalid image data.", &
                    "Supply finite radiance and coverage between zero and one.")
                return
            end if
            if (present(alpha)) then
                ! PNG stores straight color. Undo coverage in linear space before the display transform.
                do x = 1, w
                    straight(:, x) = 0
                    if (alpha(x, y) > 0) straight(:, x) = rgb(:, x, y) / alpha(x, y)
                    row(1 + 4*x:1 + 4*x) = char(nint(255 * alpha(x, y)))
                end do
                call display_rgb_row(straight, output, pixels)
            else
                call display_rgb_row(rgb(:, :, y), output, pixels)
            end if
            do x = 1, w
                do j = 1, 3
                    i = 1 + channels * (x - 1) + j
                    row(i:i) = char(ibits(pixels(x), 24 - 8 * j, 8))
                end do
            end do
            do i = 1, len(row)
                a = a + ichar(row(i:i))
                if (a >= 65521) a = a - 65521
                b = b + a
                if (b >= 65521) b = b - 65521
            end do
            start = 1
            do
                n = min(len(row) - start + 1, 65535)
                header(1:1) = char(merge(1, 0, y == h .and. n == len(row) - start + 1))
                header(2:3) = char(iand(n, 255)) // char(shiftr(n, 8))
                header(4:5) = char(255 - iand(n, 255)) // char(255 - shiftr(n, 8))
                call chunk("IDAT", header // row(start:start + n - 1))
                if (n == len(row) - start + 1 .or. io /= 0) exit
                start = start + n
            end do
        end do
        call chunk("IDAT", be32(ior(shiftl(b, 16), a)))
        call chunk("IEND", "")
        if (io /= 0) then
            close(unit, status = "delete", iostat = io)
        else
            close(unit, iostat = io)
            ok = io == 0
        end if
        100 if (.not. ok) call render_error(diagnostic, 2489, "save", "Cannot write PNG file.", &
            "Choose an unused path in a writable directory with enough free space.")

    contains

        subroutine chunk(name, data)
            character(4), intent(in) :: name
            character(*), intent(in) :: data
            integer(int32) :: sum
            integer :: k, status

            if (io /= 0) return
            sum = not(0_int32)
            do k = 1, 4
                sum = ieor(shiftr(sum, 8), crc(ieor(iand(sum, 255), ichar(name(k:k)))))
            end do
            do k = 1, len(data)
                sum = ieor(shiftr(sum, 8), crc(ieor(iand(sum, 255), ichar(data(k:k)))))
            end do
            write(unit, iostat = status) be32(len(data)), name, data, be32(not(sum))
            if (status /= 0) io = status
        end subroutine chunk
    end subroutine write_png
end module forcad_render_png

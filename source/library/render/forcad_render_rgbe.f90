!> Read and write scene-linear Radiance RGBE images without an 8-bit display conversion.
module forcad_render_rgbe

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int8, int64, real32, real64

    use forcad_render_diagnostics, only: debug, render_error

    implicit none(type, external)
    private

    public :: read_rgbe, write_rgbe, valid_radiance, fits_hdr
    ! RGBE stores scanline width in 15 bits. Keep RGB offsets representable
    ! with the default integer kind, including when reading project data.
    integer, parameter :: max_rgbe_axis = 32767, max_rgbe_pixels = (huge(0) - mod(huge(0), 3)) / 3
    integer, parameter, public :: radiance_pixel_bytes = 3 * (storage_size(0.0_real32) / 8)
    integer, parameter :: max_header = 65536

contains

    ! Validate dimensions before scaling. The optional budget covers linear RGB storage in bytes.
    pure logical function fits_hdr(width, height, scale, budget) result(fits)
        integer, intent(in) :: width, height
        integer, optional, intent(in) :: scale
        integer(int64), optional, intent(in) :: budget
        integer(int64) :: pixels
        integer :: factor

        factor = 1
        if (present(scale)) factor = scale
        fits = .false.
        if (min(width, height, factor) < 1) return
        if (max(width, height) > max_rgbe_axis / factor) return
        pixels = int(width, int64) * height * factor * factor
        if (pixels > max_rgbe_pixels) return
        if (present(budget)) then
            if (pixels * radiance_pixel_bytes > budget) return
        end if
        fits = .true.
    end function fits_hdr

    pure logical function valid_radiance(pixels) result(valid)
        real(real32), intent(in) :: pixels(:, :, :)
        integer :: i, j

        valid = .false.
        if (size(pixels, 1) /= 3 .or. .not. fits_hdr(size(pixels, 2), size(pixels, 3))) return
        do j = 1, size(pixels, 3)
            do i = 1, size(pixels, 2)
                if (.not. all(ieee_is_finite(pixels(:, i, j)))) return
                if (any(pixels(:, i, j) < 0.0_real32)) return
            end do
        end do
        valid = .true.
    end function valid_radiance

    subroutine write_rgbe(path, pixels, saved, diagnostic)
        !! A flat RGBE scanline needs only four bytes per pixel. The largest
        !! mantissa is at least 128, so it cannot mimic an RLE line marker.
        character(*), intent(in) :: path
        type(debug), optional, intent(out) :: diagnostic
        real(real32), intent(in) :: pixels(:, :, :)
        logical, intent(out) :: saved
        character, parameter :: lf = achar(10)
        character(48) :: extent
        integer(int8), allocatable :: row(:, :)
        integer :: i, j, unit, stat, cleanup, e, channels(4)
        real(real32) :: peak

        saved = .false.
        if (.not. valid_radiance(pixels)) then
            call render_error(diagnostic, 2461, "write_rgbe", "Invalid radiance.", &
                "Supply a nonempty finite RGB image without negative values.")
            return
        end if
        allocate(row(4, size(pixels, 2)), stat = stat)
        if (stat /= 0) then
            call render_error(diagnostic, 2409, "write_rgbe", "Could not allocate render storage.", &
                "Reduce the image or scene size.")
            return
        end if
        open(newunit = unit, file = path, status = "new", action = "write", access = "stream", form = "unformatted", &
            iostat = stat)
        if (stat /= 0) then
            call render_error(diagnostic, 2460, "write_rgbe", "Cannot write the HDR image.", &
                "Use a new writable file and RGBE-compatible radiance.")
            return
        end if
        write(extent, "(""-Y "",i0,"" +X "",i0)") size(pixels, 3), size(pixels, 2)
        write(unit, iostat = stat) "#?RADIANCE" // lf // "FORMAT=32-bit_rle_rgbe" // lf // lf // trim(extent) // lf
        scanlines: do j = 1, size(pixels, 3)
            if (stat /= 0) exit scanlines
            do i = 1, size(pixels, 2)
                peak = maxval(pixels(:, i, j))
                e = exponent(peak)
                if (peak == 0 .or. e < -127) then
                    row(:, i) = 0
                else if (e > 127) then
                    stat = 1
                    exit scanlines
                else
                    channels = [int(scale(pixels(:, i, j), 8 - e)), e + 128]
                    row(:, i) = int(merge(channels - 256, channels, channels > 127), int8)
                end if
            end do
            write(unit, iostat = stat) row
        end do scanlines
        close(unit, status = merge("keep  ", "delete", stat == 0), iostat = cleanup)
        saved = stat == 0 .and. cleanup == 0
        if (.not. saved) then
            call render_error(diagnostic, 2460, "write_rgbe", "Cannot write the HDR image.", &
                "Use a new writable file and RGBE-compatible radiance.")
        end if
    end subroutine write_rgbe

    subroutine read_rgbe(path, pixels, error, max_work_bytes, required_bytes, diagnostic)
        !! Decode from a bounded window. The optional budget includes the
        !! decoded pixels, the input window and one unpacked scanline.
        character(*), intent(in) :: path
        type(debug), optional, intent(out) :: diagnostic
        real(real32), allocatable, intent(out) :: pixels(:, :, :)
        character(:), allocatable, intent(out) :: error
        integer(int64), optional, intent(in) :: max_work_bytes
        integer(int64), optional, intent(out) :: required_bytes
        integer(int64) :: needed
        integer :: unit, stat

        if (present(required_bytes)) required_bytes = 0
        error = "Cannot read the selected HDR file."
        open(newunit = unit, file = path, access = "stream", form = "unformatted", status = "old", action = "read", &
            iostat = stat)
        if (stat /= 0) then
            call render_error(diagnostic, 2462, "read_rgbe", "Cannot open the HDR image.", &
                "Check the input file and permissions.")
            return
        end if
        call decode_rgbe(unit, pixels, error, max_work_bytes, needed)
        close(unit)
        if (present(required_bytes)) required_bytes = needed
        if (len(error) > 0) call render_error(diagnostic, 2463, "read_rgbe", error, &
            "Check RGBE data, dimensions and the decode memory budget.")
    end subroutine read_rgbe

    subroutine decode_rgbe(unit, pixels, error, max_work_bytes, needed)
        integer, intent(in) :: unit
        real(real32), allocatable, intent(out) :: pixels(:, :, :)
        character(:), allocatable, intent(inout) :: error
        integer(int64), optional, intent(in) :: max_work_bytes
        integer(int64), intent(out) :: needed
        integer(int8), allocatable :: data(:)
        integer, allocatable :: row(:, :)
        integer(int64) :: bytes, start, remaining
        integer :: stat, pos, w, h, i, j, x, y, n, max_row, min_row
        character(:), allocatable :: line
        logical :: header, flip_x, flip_y

        needed = 0
        inquire(unit = unit, size = bytes, iostat = stat)
        if (stat /= 0) return
        if (bytes < 1) return
        ! The longest legal scanline has a marker and four channels of
        ! one-byte packets with a one-byte count each. Buffer at least two.
        n = int(min(bytes, 2_int64 * (4 + 8 * max_rgbe_axis)))
        needed = n
        if (present(max_work_bytes)) then
            if (n > max_work_bytes) then
                error = "Insufficient memory budget for the HDR input buffer."
                return
            end if
        end if
        allocate(data(n), stat = stat)
        if (stat /= 0) then
            error = "Could not allocate the HDR input buffer."
            return
        end if
        read(unit, iostat = stat) data
        if (stat /= 0) return
        error = "Expected a Radiance HDR file with FORMAT=32-bit_rle_rgbe."
        pos = 1
        call next_line(data, pos, line)
        if (.not. allocated(line)) return
        if (line /= "#?RADIANCE" .and. line /= "#?RGBE") return
        header = .false.
        do
            call next_line(data, pos, line)
            if (.not. allocated(line)) return
            if (len_trim(line) == 0) exit
            if (index(line, "FORMAT=") /= 1) cycle
            if (line /= "FORMAT=32-bit_rle_rgbe") return
            header = .true.
        end do
        if (.not. header) return
        error = "Expected valid Y then X resolution, up to 32767 pixels per axis."
        call next_line(data, pos, line)
        if (.not. allocated(line)) return
        call resolution(line, w, h, flip_x, flip_y)
        if (.not. fits_hdr(w, h)) return
        ! Reject impossible dimensions or truncated payloads before allocating.
        min_row = 4 * w
        max_row = 4 * w
        if (w >= 8) then
            min_row = min(min_row, 4 + 8 * ((w + 126) / 127))
            max_row = 4 + 8 * w
        end if
        remaining = bytes - pos + 1
        error = "Invalid or incomplete RGBE scanline data."
        if (remaining < int(h, int64) * min_row .or. remaining > int(h, int64) * max_row + 2) return
        needed = int(w, int64) * h * radiance_pixel_bytes + n + 4 * w * (storage_size(0) / 8)
        if (present(max_work_bytes)) then
            if (needed > max_work_bytes) then
                error = "The HDR image exceeds the memory budget."
                return
            end if
        end if
        error = "Insufficient memory for the HDR image."
        allocate(row(4, w), stat = stat)
        if (stat /= 0) return
        allocate(pixels(3, w, h), stat = stat)
        if (stat /= 0) return
        start = 1
        do j = 1, h
            if (n - pos + 1 < max_row .and. start + n <= bytes) then
                start = start + pos - 1
                n = int(min(size(data, kind = int64), bytes - start + 1))
                read(unit, pos = start, iostat = stat) data(:n)
                if (stat /= 0) then
                    error = "Cannot read HDR scanline data."
                    deallocate(pixels)
                    return
                end if
                pos = 1
            end if
            if (.not. scanline(data(:n), pos, row)) then
                error = "Invalid or incomplete RGBE scanline."
                deallocate(pixels)
                return
            end if
            y = merge(h + 1 - j, j, flip_y)
            do i = 1, w
                x = merge(w + 1 - i, i, flip_x)
                if (row(4, i) == 0) then
                    pixels(:, x, y) = 0.0_real32
                else
                    pixels(:, x, y) = real(scale(real(row(:3, i), real64) + 0.5_real64, row(4, i) - 136), real32)
                end if
            end do
        end do
        error = ""
    end subroutine decode_rgbe

    subroutine next_line(data, pos, line)
        integer(int8), intent(in) :: data(:)
        integer, intent(inout) :: pos
        character(:), allocatable, intent(out) :: line
        integer :: start, last, k

        start = pos
        do while (pos <= min(size(data), max_header))
            if (data(pos) == 10) then
                last = pos - 1
                if (last >= start) then
                    if (data(last) == 13) last = last - 1
                end if
                allocate(character(last - start + 1) :: line)
                do k = start, last
                    line(k - start + 1:k - start + 1) = achar(int(data(k)))
                end do
                pos = pos + 1
                return
            end if
            if (data(pos) < 0 .or. data(pos) == 0) return
            pos = pos + 1
        end do
    end subroutine next_line

    subroutine resolution(line, w, h, flip_x, flip_y)
        character(*), intent(in) :: line
        integer, intent(out) :: w, h
        logical, intent(out) :: flip_x, flip_y
        integer :: i, j, k, stat, dims(2)
        character(*), parameter :: space = " " // achar(9), axes = "YX"

        w = 0
        h = 0
        i = 1
        do k = 1, 2
            j = verify(line(i:), space)
            if (j == 0) return
            i = i + j - 1
            if (i + 2 > len(line)) return
            if (index("+-", line(i:i)) == 0 .or. line(i + 1:i + 1) /= axes(k:k)) return
            if (k == 1) then
                flip_y = line(i:i) == "+"
            else
                flip_x = line(i:i) == "-"
            end if
            i = i + 2
            j = verify(line(i:), space)
            if (j < 2) return
            i = i + j - 1
            j = verify(line(i:), "0123456789")
            if (j == 0) j = len(line) - i + 2
            if (j < 2 .or. j > 6) return
            read(line(i:i + j - 2), *, iostat = stat) dims(k)
            if (stat /= 0) return
            if (dims(k) < 1 .or. dims(k) > max_rgbe_axis) return
            i = i + j - 1
            if (i <= len(line)) then
                if (index(space, line(i:i)) == 0) return
            end if
        end do
        if (verify(line(i:), space) /= 0) return
        h = dims(1)
        w = dims(2)
    end subroutine resolution

    logical function scanline(data, pos, row) result(ok)
        integer(int8), intent(in) :: data(:)
        integer, intent(inout) :: pos
        integer, intent(out) :: row(:, :)
        integer :: w, i, k, n, marker(4)

        ok = .false.
        w = size(row, 2)
        if (pos + 3 > size(data)) return
        marker = iand(int(data(pos:pos + 3)), 255)
        if (w < 8 .or. any(marker(:2) /= 2) .or. marker(3) >= 128) then
            ! Flat RGBE pixels. Reject obsolete repeat markers instead of displaying them as colors.
            if (pos + 4 * w - 1 > size(data)) return
            do i = 1, w
                row(:, i) = iand(int(data(pos:pos + 3)), 255)
                if (all(row(:3, i) == 1)) return
                pos = pos + 4
            end do
        else
            if (marker(3) * 256 + marker(4) /= w) return
            pos = pos + 4
            do k = 1, 4
                i = 1
                do while (i <= w)
                    if (pos >= size(data)) return
                    n = iand(int(data(pos)), 255)
                    pos = pos + 1
                    if (n > 128) then
                        n = n - 128
                        if (i + n - 1 > w) return
                        row(k, i:i + n - 1) = iand(int(data(pos)), 255)
                        pos = pos + 1
                    else
                        if (n == 0 .or. i + n - 1 > w .or. pos + n - 1 > size(data)) return
                        row(k, i:i + n - 1) = iand(int(data(pos:pos + n - 1)), 255)
                        pos = pos + n
                    end if
                    i = i + n
                end do
            end do
        end if
        ok = .true.
    end function scanline
end module forcad_render_rgbe

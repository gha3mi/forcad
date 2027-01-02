!> Packed RGB texels, mipmaps, bilinear filtering and scalar field baking.
!! Color channels interpolate in linear light. Numeric maps preserve their
!! original scale. Projection and material bindings belong to appearance.
module forcad_render_texture

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int32, int64

    use forcad_core, only: rk, scalar_field, quantity, field_input
    use forcad_render_diagnostics, only: debug, render_error
    use forcad_render_kinds, only: dp

    implicit none(type, external)
    private

    public :: raster_texture, valid_uvw_extent
    public :: grayscale, srgb_to_linear, linear_to_srgb, linear_lut, srgb_lut, srgb_steps
    public :: sample_rgb, sample_data, channel_value

    integer, parameter :: max_field_side = 1024

    ! Filter colors in linear light. The inverse lookup has enough precision to
    ! round-trip all 256 sRGB values without a power operation per sample.
    integer :: channel
    real(dp), parameter :: linear_lut(0:255) = [(merge(channel / (255 * 12.92_dp), ((channel / 255.0_dp + 0.055_dp) / &
        1.055_dp)**2.4_dp, channel <= 10), channel = 0, 255)]
    integer, parameter :: srgb_steps = 4096
    integer, parameter :: srgb_lut(0:srgb_steps) = [(nint(255 * merge(12.92_dp * channel / srgb_steps, &
        1.055_dp * (real(channel, dp) / srgb_steps)**(1 / 2.4_dp) - 0.055_dp, channel <= 12)), channel = 0, srgb_steps)]

    type :: mip_level
        integer(int32), allocatable :: pixels(:, :), data(:, :)
    end type mip_level

    !> Original image and optional filtered levels owned by this texture.
    type :: raster_texture
        integer(int32), allocatable :: pixels(:, :) !! RGB packed as 0x00RRGGBB, indexed (column,row), top row first.
        type(mip_level), allocatable :: mips(:)
    contains

        procedure :: prepare => prepare_texture
        procedure :: bytes => texture_bytes
        procedure :: has_data => texture_has_data
        procedure :: release_data
        procedure :: clear => clear_texture
        procedure, nopass :: sample_field
        procedure :: prepare_data
        procedure, non_overridable, pass(from) :: move_to => move_texture
    end type raster_texture

contains

    pure integer(int64) function texture_bytes(self) result(bytes)
        class(raster_texture), intent(in) :: self
        integer :: i

        bytes = 0
        if (allocated(self%pixels)) bytes = size(self%pixels, kind = int64)
        if (allocated(self%mips)) then
            do i = 1, size(self%mips)
                associate (m => self%mips(i))
                    if (allocated(m%pixels)) bytes = bytes + size(m%pixels, kind = int64)
                    if (allocated(m%data)) bytes = bytes + size(m%data, kind = int64)
                end associate
            end do
        end if
        bytes = bytes * (storage_size(0_int32) / 8)
    end function texture_bytes

    pure logical function texture_has_data(self)
        class(raster_texture), intent(in) :: self
        texture_has_data = allocated(self%mips)
        if (texture_has_data) texture_has_data = size(self%mips) > 0
        if (texture_has_data) texture_has_data = allocated(self%mips(1)%data)
    end function texture_has_data

    pure subroutine release_data(self)
        class(raster_texture), intent(inout) :: self
        integer :: i

        if (.not. allocated(self%mips)) return
        do i = 1, size(self%mips)
            if (allocated(self%mips(i)%data)) deallocate(self%mips(i)%data)
        end do
    end subroutine release_data

    pure subroutine clear_texture(self)
        class(raster_texture), intent(inout) :: self
        if (allocated(self%pixels)) deallocate(self%pixels)
        if (allocated(self%mips)) deallocate(self%mips)
    end subroutine clear_texture

    subroutine move_texture(from, to)
        class(raster_texture), intent(inout) :: from
        type(raster_texture), intent(out) :: to

        call move_alloc(from%pixels, to%pixels)
        call move_alloc(from%mips, to%mips)
    end subroutine move_texture

    subroutine prepare_texture(self, status, diagnostic)
        class(raster_texture), intent(inout) :: self
        type(debug), optional, intent(out) :: diagnostic
        integer, intent(out), optional :: status
        integer :: extent(2), n, i, stat

        if (present(status)) status = 1
        if (allocated(self%mips)) deallocate(self%mips)
        extent = 0
        if (allocated(self%pixels)) extent = shape(self%pixels)
        if (any(extent < 1)) then
            call render_error(diagnostic, 2440, "prepare_texture", "Missing or empty texture.", &
                "Supply at least one source texel.")
            return
        end if
        n = 0
        do while (any(extent > 1))
            extent = 1 + (extent - 1) / 2
            n = n + 1
        end do
        allocate(self%mips(n), stat = stat)
        if (stat /= 0) then
            call render_error(diagnostic, 2409, "prepare_texture", "Could not allocate render storage.", &
                "Reduce the image or scene size.")
            return
        end if
        extent = shape(self%pixels)
        do i = 1, n
            extent = 1 + (extent - 1) / 2
            allocate(self%mips(i)%pixels(extent(1), extent(2)), stat = stat)
            if (stat /= 0) then
                deallocate(self%mips)
                call render_error(diagnostic, 2409, "prepare_texture", "Could not allocate render storage.", &
                    "Reduce the image or scene size.")
                return
            end if
            if (i == 1) then
                call downsample(self%pixels, self%mips(i)%pixels, .false.)
            else
                call downsample(self%mips(i - 1)%pixels, self%mips(i)%pixels, .false.)
            end if
        end do
        if (present(status)) status = 0
    end subroutine prepare_texture

    !> Build arithmetic channel averages for an image already prepared for color.
    !! Only packed data maps require this extra cache. Baked scalar fields reuse
    !! the linear-light color levels. On failure keep the original image intact.
    subroutine prepare_data(self, status, diagnostic)
        class(raster_texture), intent(inout) :: self
        type(debug), optional, intent(out) :: diagnostic
        integer, intent(out), optional :: status
        integer :: i, stat

        if (present(status)) status = 1
        if (.not. allocated(self%mips) .or. .not. allocated(self%pixels)) then
            call render_error(diagnostic, 2441, "prepare_data", "Unprepared texture.", &
                "Prepare the color levels before the data maps.")
            return
        end if
        do i = 1, size(self%mips)
            associate (level => self%mips(i))
                if (allocated(level%data)) cycle
                allocate(level%data(size(level%pixels, 1), size(level%pixels, 2)), stat = stat)
                if (stat /= 0) then
                    call self%release_data()
                    call render_error(diagnostic, 2409, "prepare_data", "Could not allocate render storage.", &
                        "Reduce the image or scene size.")
                    return
                end if
                if (i == 1) then
                    call downsample(self%pixels, level%data, .true.)
                else
                    call downsample(self%mips(i - 1)%data, level%data, .true.)
                end if
            end associate
        end do
        if (present(status)) status = 0
    end subroutine prepare_data

    pure function raw_rgb(pixel) result(rgb)
        integer(int32), intent(in) :: pixel
        integer :: rgb(3)

        rgb = [ibits(pixel, 16, 8), ibits(pixel, 8, 8), ibits(pixel, 0, 8)]
    end function raw_rgb

    pure function linear_rgb(pixel) result(rgb)
        integer(int32), intent(in) :: pixel
        real(dp) :: rgb(3)

        rgb = [linear_lut(ibits(pixel, 16, 8)), linear_lut(ibits(pixel, 8, 8)), linear_lut(ibits(pixel, 0, 8))]
    end function linear_rgb

    pure subroutine downsample(source, target, numeric)
        logical, intent(in) :: numeric
        integer(int32), intent(in) :: source(:, :)
        integer(int32), intent(out) :: target(:, :)
        integer :: x, y, i, j, rgb(3)
        real(dp) :: average(3), step(2), lo(2), hi(2), weight

        ! An exact 2:1 reduction has four unit weights. Keep the same
        ! summation order in linear light and skip all footprint clipping.
        if (all(shape(source) == 2 * shape(target))) then
            do y = 1, size(target, 2)
                j = 2 * y - 1
                do x = 1, size(target, 1)
                    i = 2 * x - 1
                    if (numeric) then
                        rgb = (raw_rgb(source(i, j)) + raw_rgb(source(i + 1, j)) + raw_rgb(source(i, &
                            j + 1)) + raw_rgb(source(i + 1, j + 1)) + 2) / 4
                    else
                        average = linear_rgb(source(i, j)) + linear_rgb(source(i + 1, j))
                        average = average + linear_rgb(source(i, j + 1))
                        average = average + linear_rgb(source(i + 1, j + 1))
                        rgb = srgb_lut(nint(average * (srgb_steps / 4.0_dp)))
                    end if
                    target(x, y) = ior(shiftl(rgb(1), 16), ior(shiftl(rgb(2), 8), rgb(3)))
                end do
            end do
            return
        end if

        ! Integrate the exact source footprint so odd dimensions do not bias the last texel.
        step = real(shape(source), dp) / shape(target)
        do y = 1, size(target, 2)
            do x = 1, size(target, 1)
                lo = step * [x - 1, y - 1]
                hi = min(real(shape(source), dp), step * [x, y])
                average = 0
                do j = 1 + int(lo(2)), ceiling(hi(2))
                    do i = 1 + int(lo(1)), ceiling(hi(1))
                        weight = product(min(hi, real([i, j], dp)) - max(lo, real([i - 1, j - 1], dp)))
                        if (numeric) then
                            average = average + raw_rgb(source(i, j)) * weight
                        else
                            average = average + linear_rgb(source(i, j)) * weight
                        end if
                    end do
                end do
                if (numeric) then
                    rgb = nint(average / product(step))
                else
                    rgb = srgb_lut(nint(average * (srgb_steps / product(step))))
                end if
                target(x, y) = ior(shiftl(rgb(1), 16), ior(shiftl(rgb(2), 8), rgb(3)))
            end do
        end do
    end subroutine downsample

    pure elemental real(dp) function srgb_to_linear(channel) result(value)
        !! Decode a continuous sRGB channel (0 to 255) to linear intensity.
        real(dp), intent(in) :: channel
        integer :: index

        value = 0
        if (.not. ieee_is_finite(channel)) return
        value = max(0.0_dp, min(255.0_dp, channel))
        index = int(value)
        if (value == index) then
            value = linear_lut(index)
        else if (value <= 255 * 0.04045_dp) then
            value = value / (255 * 12.92_dp)
        else
            value = ((value / 255 + 0.055_dp) / 1.055_dp)**2.4_dp
        end if
    end function srgb_to_linear

    pure elemental real(dp) function linear_to_srgb(value) result(channel)
        !! Encode display intensity as an unrounded sRGB channel (0 to 255).
        real(dp), intent(in) :: value

        channel = 0
        if (.not. ieee_is_finite(value)) return
        if (value >= 1) then
            channel = 255
        else if (value <= 0.0031308_dp) then
            channel = 255 * 12.92_dp * max(0.0_dp, value)
        else
            channel = 255 * (1.055_dp * value**(1.0_dp / 2.4_dp) - 0.055_dp)
        end if
    end function linear_to_srgb

    ! A scalar field is sampled as normalized linear intensity. Reuse the
    ! display conversion from the texture filter for all three channels.
    pure integer(int32) function grayscale(linear_intensity) result(pixel)
        real(dp), intent(in) :: linear_intensity

        pixel = srgb_lut(nint(srgb_steps * max(0.0_dp, min(1.0_dp, linear_intensity)))) * int(z"010101", int32)
    end function grayscale

    pure subroutine filter_range(coords, wrap, extent, lo, hi, f)
        real(dp), intent(in) :: coords(2)
        logical, intent(in) :: wrap
        integer, intent(in) :: extent(2)
        integer, intent(out) :: lo(2), hi(2)
        real(dp), intent(out) :: f(2)
        real(dp) :: st(2)

        ! Positive V points up, while decoded image rows run down from the top.

        st = [coords(1), 1 - coords(2)]
        if (wrap) then
            st = st - aint(st)
            where (st < 0) st = st + 1
            st = st * extent - 0.5_dp
            lo = floor(st)
            f = st - lo
            hi = lo + 1
            where (lo < 0) lo = extent - 1
            where (hi >= extent) hi = 0
        else
            st = max(0.0_dp, min(1.0_dp, st)) * extent - 0.5_dp
            lo = floor(st)
            f = st - lo
            hi = min(lo + 1, extent - 1)
            lo = max(0, lo)
        end if
        lo = lo + 1
        hi = hi + 1
    end subroutine filter_range

    pure function sample_rgb(pixels, coords, wrap) result(color)
        integer(int32), contiguous, intent(in) :: pixels(:, :)
        real(dp), intent(in) :: coords(2)
        logical, intent(in) :: wrap
        real(dp) :: color(3), f(2), a(3), b(3)
        integer :: lo(2), hi(2)

        call filter_range(coords, wrap, shape(pixels), lo, hi, f)
        a = (1 - f(1)) * linear_rgb(pixels(lo(1), lo(2))) + f(1) * linear_rgb(pixels(hi(1), lo(2)))
        b = (1 - f(1)) * linear_rgb(pixels(lo(1), hi(2))) + f(1) * linear_rgb(pixels(hi(1), hi(2)))
        color = (1 - f(2)) * a + f(2) * b
    end function sample_rgb

    pure real(dp) function channel_value(rgb, index) result(value)
        real(dp), intent(in) :: rgb(3)
        integer, intent(in) :: index

        if (index == 4) then
            value = dot_product(rgb, [0.2126_dp, 0.7152_dp, 0.0722_dp])
        else
            value = rgb(index)
        end if
    end function channel_value

    ! The height gradient is the exact derivative of the same bilinear filter,
    ! in tiles rather than texels. Positive V runs opposite to image rows.
    pure subroutine sample_data(pixels, coords, wrap, field, face, height, rgb, gradient)
        integer(int32), contiguous, intent(in) :: pixels(:, :)
        real(dp), intent(in) :: coords(2)
        logical, intent(in) :: wrap, field
        integer, intent(in) :: face, height
        real(dp), intent(out) :: rgb(3), gradient(2)
        real(dp) :: f(2), a(3), b(3), c(3), d(3), top(3), bottom(3)
        integer :: lo(2), hi(2), extent(2), side, first(2), last(2)

        extent = shape(pixels)
        call filter_range(coords, wrap, extent, lo, hi, f)
        if (face > 0) then
            ! Use one-sided derivatives at UVW endpoints. A zero-weight
            ! neighbor across the atlas boundary would corrupt the slope.
            side = extent(2)
            first = [1 + (face - 1) * side, 1]
            last = first + (side - 1)
            if (side == 1) then
                lo = first
                hi = first
            else
                where (hi <= first)
                    lo = first
                    hi = first + 1
                    f = 0
                else where (lo >= last)
                    lo = last - 1
                    hi = last
                    f = 1
                end where
            end if
            extent = side - 1
        end if
        if (field) then
            a = linear_rgb(pixels(lo(1), lo(2)))
            b = linear_rgb(pixels(hi(1), lo(2)))
            c = linear_rgb(pixels(lo(1), hi(2)))
            d = linear_rgb(pixels(hi(1), hi(2)))
        else
            a = raw_rgb(pixels(lo(1), lo(2))) / 255.0_dp
            b = raw_rgb(pixels(hi(1), lo(2))) / 255.0_dp
            c = raw_rgb(pixels(lo(1), hi(2))) / 255.0_dp
            d = raw_rgb(pixels(hi(1), hi(2))) / 255.0_dp
        end if
        top = a + f(1) * (b - a)
        bottom = c + f(1) * (d - c)
        rgb = top + f(2) * (bottom - top)
        gradient = 0
        if (height == 0) return
        gradient(1) = extent(1) * channel_value((1 - f(2)) * (b - a) + f(2) * (d - c), height)
        gradient(2) = extent(2) * channel_value(top - bottom, height)
    end subroutine sample_data

    !> Six square faces in one row. Each 2:1 reduction must preserve all six boundaries.
    pure logical function valid_uvw_extent(dims) result(valid)
        integer, intent(in) :: dims(2)

        valid = .false.
        if (dims(2) < 2 .or. dims(2) > max_field_side) return
        valid = dims(1) == 6 * dims(2) .and. popcnt(dims(2)) == 1
    end function valid_uvw_extent

    !> Bake a scalar expression into opaque sRGB texels (0x00RRGGBB). U and V
    !! span the unit tile, with (0,0) at bottom left and row one at the top.
    !! By default sample at texel centers. For volume=.true. use pixels(6*n,n)
    !! with n a power of two from 2 to 1024. The six boundary tiles are U min/max
    !! (V,W), V min/max (W,U) and W min/max (U,V). Sample both endpoints so
    !! adjacent faces agree along the edges of the normalized parameter cube.
    !! Intensities are linear and dimensionless. Discard output on error.
    !! On success used lists the unique input indices in first reference order.
    subroutine sample_field(text, pixels, error, diagnostic, inputs, used, volume)
        character(*), intent(in) :: text
        integer(int32), intent(out) :: pixels(:, :)
        character(:), allocatable, intent(out) :: error
        type(debug), optional, intent(out) :: diagnostic
        type(field_input), optional, intent(in) :: inputs(:)
        integer, allocatable, optional, intent(out) :: used(:)
        logical, optional, intent(in) :: volume
        type(scalar_field) :: field
        real(rk) :: coords(3)
        integer, allocatable :: references(:)
        integer :: face, normal, first, width, height
        logical :: uvw, varies(3)

        uvw = .false.
        if (present(volume)) uvw = volume
        width = size(pixels, 1)
        height = size(pixels, 2)
        if (uvw) then
            if (.not. valid_uvw_extent(shape(pixels))) then
                call field%error(error, diagnostic, 1619, "sample_field", "Invalid UVW field resolution.", &
                    "Use six square tiles, each a power of two from 2 to 1024.")
                return
            end if
            width = height
        else if (min(width, height) < 1 .or. max(width, height) > max_field_side) then
            call field%error(error, diagnostic, 1619, "sample_field", "Invalid field resolution.", &
                "Choose 1 to 1024 texels on each axis.")
            return
        end if
        call field%prepare(text, error, diagnostic, inputs, references, uvw, varies)
        if (len(error) > 0) return
        coords = 0
        if (uvw) then
            do face = 1, 6
                normal = (face + 1) / 2
                first = 1 + (face - 1) * width
                if (mod(face, 2) == 0 .and. .not. varies(normal)) then
                    ! Opposite faces coincide when the field ignores the fixed axis.
                    pixels(first:first + width - 1, :) = pixels(first - width:first - 1, :)
                    cycle
                end if
                coords(normal) = mod(face - 1, 2)
                call sample_tile(first, mod(normal, 3) + 1, mod(normal + 1, 3) + 1)
                if (len(error) > 0) return
                if (.not. any(varies)) then
                    pixels(width + 1:, :) = pixels(1, 1)
                    exit
                end if
            end do
        else
            call sample_tile(1, 1, 2)
            if (len(error) > 0) return
        end if
        if (present(used)) call move_alloc(references, used)

    contains

        subroutine sample_tile(start, x, y)
            integer, intent(in) :: start, x, y
            type(quantity) :: row(width)
            integer :: i, j, nx, ny, last, completed
            real(rk) :: inset, dx, dy, points(width)

            ! Only sample a row or column when the other coordinate is unused.

            nx = merge(width, 1, varies(x))
            ny = merge(height, 1, varies(y))
            last = start + width - 1
            inset = merge(0.0_rk, 0.5_rk, uvw)
            dx = merge(width - 1, width, uvw)
            dy = merge(height - 1, height, uvw)
            points(:nx) = [((i - 1 + inset) / dx, i = 1, nx)]
            do j = 1, ny
                coords(y) = (height - j + inset) / dy
                call field%evaluate_line(coords, x, points(:nx), row(:nx), completed, error, diagnostic)
                ! Report the first bad texel even if a later evaluation failed.
                do i = 1, completed
                    if (any(row(i)%powers /= 0)) then
                        call field%error(error, diagnostic, 1614, "sample_field", "The field result has units.", &
                            "Return a dimensionless intensity, for example a ratio of two lengths.")
                        return
                    end if
                    if (row(i)%value < 0 .or. row(i)%value > 1) then
                        call field%error(error, diagnostic, 1619, "sample_field", &
                            "Field intensity is outside 0 to 1.", "Scale the expression or bound it with min and max.")
                        return
                    end if
                    pixels(start + i - 1, j) = grayscale(real(row(i)%value, dp))
                end do
                if (len(error) > 0) return
                if (nx < width) pixels(start + 1:last, j) = pixels(start, j)
            end do
            do j = ny + 1, height
                pixels(start:last, j) = pixels(start:last, 1)
            end do
        end subroutine sample_tile
    end subroutine sample_field
end module forcad_render_texture

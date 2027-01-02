!> Linear radiance from a parametric sky or a latitude-longitude panorama.
!! All queries use unit vectors pointing out into the world. The material
!! integrator decides which contributions to use and applies exposure later.
module forcad_render_environment

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: real32, int64

    use forcad_render_diagnostics, only: debug, render_error
    use forcad_render_kinds, only: dp, pi
    use forcad_render_rgbe, only: valid_radiance, radiance_pixel_bytes

    implicit none(type, external)
    private

    integer, parameter :: filter_width = 64, filter_height = 32

    type, public :: environment_settings
        logical :: enabled = .false., background = .false., diffuse = .false., specular = .false.
        real(dp) :: horizon(3) = 0, zenith(3) = 0, ground(3) = 0, direction(3) = [0, 0, 1]
        logical :: sun = .false., external_sun = .false.
        real(dp) :: solar_diameter = 0, sun_intensity = 0, intensity = 1, azimuth = 0 !! Angles in radians.
    contains

        procedure :: is_valid
        procedure :: issue
        procedure, non_overridable :: matches
    end type environment_settings

    type :: radiance_map
        real(real32), allocatable :: pixels(:, :, :)
        real(dp) :: poles(3, 2) = 0
    end type radiance_map

    type, public :: environment_cache
        type(environment_settings) :: settings
        integer(int64) :: generation = 0
        integer(int64), private :: revision = 0
        integer, private :: width = 0, height = 0
        logical, private :: keyed = .false.
        real(dp), private :: cosine = 1, sine = 0, sun_axis(3) = 0, disc_cosine = 1, disc_area = 0
        type(radiance_map), allocatable, private :: levels(:)
    contains

        procedure :: bytes
        procedure :: is_current
        procedure :: clear
        procedure :: sky
        procedure :: irradiance
        procedure :: reflection
        procedure, non_overridable :: prepare
    end type environment_cache

contains

    pure function issue(self) result(message)
        class(environment_settings), intent(in) :: self
        character(96) :: message
        real(dp) :: values(11)

        values = [self%horizon, self%zenith, self%ground, self%sun_intensity, self%intensity]
        message = ""
        if (.not. all(ieee_is_finite([values, self%direction, self%solar_diameter, self%azimuth]))) then
            message = "Use finite environment values."
        else if (any(values < 0) .or. any(values > 1.0e20_dp)) then
            message = "Use nonnegative sky colors and intensities up to 1e20."
        else if (self%solar_diameter < 0 .or. self%solar_diameter > pi) then
            message = "Set the solar diameter between 0 and pi radians."
        else if (self%sun .and. maxval(abs(self%direction)) <= tiny(1.0_dp)) then
            message = "Choose a nonzero direction toward the sun."
        end if
    end function issue

    pure logical function is_valid(self)
        class(environment_settings), intent(in) :: self
        is_valid = self%issue() == ""
    end function is_valid

    pure logical function matches(self, b)
        class(environment_settings), intent(in) :: self
        type(environment_settings), intent(in) :: b
        matches = (self%enabled .eqv. b%enabled) .and. (self%background .eqv. b%background) .and. (self%diffuse .eqv. &
            b%diffuse) .and. (self%specular .eqv. b%specular) .and. (self%sun .eqv. b%sun) .and. &
            (self%external_sun .eqv. b%external_sun) .and. all(abs([self%horizon - b%horizon, self%zenith - b%zenith, &
            self%ground - b%ground, self%direction - b%direction, self%solar_diameter - b%solar_diameter, &
            self%sun_intensity - b%sun_intensity, self%intensity - b%intensity, self%azimuth - b%azimuth]) <= 0)
    end function matches

    pure integer(int64) function bytes(self)
        class(environment_cache), intent(in) :: self
        integer :: i

        bytes = 0
        if (.not. allocated(self%levels)) return
        do i = 1, size(self%levels)
            bytes = bytes + size(self%levels(i)%pixels, kind = int64) * (storage_size(0.0_real32) / 8)
        end do
    end function bytes

    subroutine clear(self)
        class(environment_cache), intent(inout) :: self
        if (allocated(self%levels)) deallocate(self%levels)
        self%settings = environment_settings()
        self%keyed = .false.
        self%width = 0
        self%height = 0
    end subroutine clear

    pure logical function is_current(self, pixels, revision) result(current)
        class(environment_cache), intent(in) :: self
        real(real32), intent(in) :: pixels(:, :, :)
        integer(int64), intent(in) :: revision
        current = self%keyed .and. revision == self%revision .and. size(pixels, 1) == 3 .and. size(pixels, &
            2) == self%width .and. size(pixels, 3) == self%height
    end function is_current

    subroutine prepare(self, settings, ok, pixels, revision, max_work_bytes, diagnostic)
        !! A revision must uniquely identify the supplied pixels. Without it
        !! rebuild on each call rather than reusing a possibly stale image.
        !! max_work_bytes limits new filter allocations, never cached lookups.
        class(environment_cache), intent(inout) :: self
        type(environment_settings), intent(in) :: settings
        type(debug), optional, intent(out) :: diagnostic
        logical, intent(out) :: ok
        real(real32), intent(in), optional :: pixels(:, :, :)
        integer(int64), intent(in), optional :: revision, max_work_bytes
        type(radiance_map), allocatable :: levels(:)
        real(dp) :: angle
        logical :: reuse

        ok = settings%is_valid()
        if (.not. ok) then
            call render_error(diagnostic, 2430, "prepare_environment", "Invalid environment settings.", &
                "Check exposure, rotation and sky direction.")
            return
        end if
        if (.not. settings%enabled) then
            call self%clear()
            self%settings = settings
            return
        end if
        if (present(pixels)) then
            reuse = .false.
            if (present(revision)) reuse = self%is_current(pixels, revision)
            if (.not. reuse) then
                ok = valid_radiance(pixels)
                if (.not. ok) then
                    call render_error(diagnostic, 2431, "prepare_environment", "Invalid panorama.", &
                        "Use finite nonnegative RGB pixels.")
                    return
                end if
                call build_filters(pixels, levels, ok, max_work_bytes)
                if (.not. ok) then
                    call render_error(diagnostic, 2432, "prepare_environment", "Insufficient panorama workspace.", &
                        "Increase the budget or use a smaller panorama.")
                    return
                end if
                call move_alloc(levels, self%levels)
                self%keyed = present(revision)
                if (present(revision)) self%revision = revision
                self%width = size(pixels, 2)
                self%height = size(pixels, 3)
                self%generation = self%generation + 1
            end if
        else
            call self%clear()
        end if
        self%settings = settings
        angle = modulo(settings%azimuth, 2 * pi)
        self%cosine = cos(angle)
        self%sine = sin(angle)
        if (settings%sun) then
            self%sun_axis = settings%direction / maxval(abs(settings%direction))
            self%sun_axis = self%sun_axis / norm2(self%sun_axis)
            angle = 0.5_dp * settings%solar_diameter
            self%disc_cosine = cos(angle)
            self%disc_area = sin(angle)**2
        end if
    end subroutine prepare

    pure function local_axis(self, d) result(axis)
        class(environment_cache), intent(in) :: self
        real(dp), intent(in) :: d(3)
        real(dp) :: axis(3)

        axis = [self%cosine * d(1) + self%sine * d(2), self%cosine * d(2) - self%sine * d(1), max(-1.0_dp, min(1.0_dp, &
            d(3)))]
    end function local_axis

    pure function sky_gradient(settings, z, diffuse) result(light)
        type(environment_settings), intent(in) :: settings
        real(dp), intent(in) :: z
        logical, intent(in) :: diffuse
        real(dp) :: light(3), upper, lower
        if (diffuse) then
            ! Exact cosine-weighted hemisphere integral of max(0, L.z) / pi.
            upper = (2 / (3 * pi)) * (sqrt(1 - z * z) + (pi - acos(z)) * z)
            lower = upper - 2 * z / 3
        else
            upper = max(0.0_dp, z)
            lower = max(0.0_dp, -z)
        end if
        light = (1 - upper - lower) * settings%horizon + upper * settings%zenith + lower * settings%ground
    end function sky_gradient

    pure function projected_disc(area, cosine, mu) result(projected)
        !! Projected area of the solar cap clipped by the horizon, divided by pi.
        real(dp), intent(in) :: area, cosine, mu
        real(dp) :: projected, x, k, s
        if (mu * mu >= area .or. abs(mu) >= 1) then
            projected = area * max(0.0_dp, mu)
        else
            ! The visible projection comprises one segment of the unit circle
            ! and one signed segment of the ellipse at the edge of the disc.
            s = sqrt(1 - mu * mu)
            x = min(1.0_dp, cosine / s)
            k = max(-1.0_dp, min(1.0_dp, x * mu / sqrt(area)))
            projected = (acos(x) - x * sqrt(1 - x * x) + area * mu * (acos(-k) + k * sqrt(1 - k * k))) / pi
            projected = max(0.0_dp, min(area, projected))
        end if
    end function projected_disc

    pure function solar_disc(self, axis, roughness) result(light)
        class(environment_cache), intent(in) :: self
        real(dp), intent(in) :: axis(3), roughness
        real(dp) :: light, mu, spread, width, projected
        ! Integrate even a subpixel sun. Approximate rough reflections by
        ! broadening its angular profile toward the exact Lambert response.

        light = 0
        if (self%disc_area <= 0) return
        mu = min(1.0_dp, dot_product(self%sun_axis, axis))
        spread = roughness**4
        if (spread <= tiny(1.0_dp)) then
            if (mu >= self%disc_cosine) light = self%settings%sun_intensity
        else
            projected = projected_disc(self%disc_area, self%disc_cosine, mu)
            width = self%disc_area + (1 - self%disc_area) * spread
            light = self%settings%sun_intensity * ((1 - spread) * self%disc_area + spread * projected) / width * &
                (spread / (spread + (1 - spread) * max(0.0_dp, self%disc_cosine - mu)))**2
        end if
    end function solar_disc

    pure function sky(self, direction) result(light)
        class(environment_cache), intent(in) :: self
        real(dp), intent(in) :: direction(3)
        real(dp) :: light(3), axis(3)

        axis = local_axis(self, direction)
        if (allocated(self%levels)) then
            light = sample_map(self%levels(1), coordinates(axis))
        else
            light = sky_gradient(self%settings, axis(3), .false.)
            if (self%settings%sun) light = light + solar_disc(self, axis, 0.0_dp)
        end if
        light = self%settings%intensity * light
    end function sky

    pure function irradiance(self, normal) result(light)
        !! Irradiance divided by pi so a constant environment reproduces itself.
        class(environment_cache), intent(in) :: self
        real(dp), intent(in) :: normal(3)
        real(dp) :: light(3), axis(3)

        axis = local_axis(self, normal)
        if (allocated(self%levels)) then
            light = sample_map(self%levels(size(self%levels)), coordinates(axis))
        else
            light = sky_gradient(self%settings, axis(3), .true.)
            if (self%settings%sun .and. .not. self%settings%external_sun) light = light + solar_disc(self, axis, 1.0_dp)
        end if
        light = self%settings%intensity * light
    end function irradiance

    pure function reflection(self, direction, roughness) result(light)
        class(environment_cache), intent(in) :: self
        real(dp), intent(in) :: direction(3), roughness
        real(dp) :: light(3), axis(3), uv(2), r, lod, t
        integer :: n, i

        axis = local_axis(self, direction)
        r = max(0.0_dp, min(1.0_dp, roughness))
        if (allocated(self%levels)) then
            uv = coordinates(axis)
            n = size(self%levels) - 2
            ! The lobe width scales with squared perceptual roughness.
            if (r < 0.25_dp) then
                lod = 1 + log(1 + (2**(n - 1) - 1) * (r * 4)**2) / log(2.0_dp)
            else if (r < 0.5_dp) then
                lod = n + (4 * r - 1)
            else
                lod = n + 2 * r
            end if
            i = min(n + 1, int(lod))
            t = lod - i
            light = (1 - t) * sample_map(self%levels(i), uv) + t * sample_map(self%levels(i + 1), uv)
        else
            light = (1 - r * r) * sky_gradient(self%settings, axis(3), .false.) + r * r * sky_gradient(self%settings, &
                axis(3), .true.)
            if (self%settings%sun .and. .not. self%settings%external_sun) light = light + solar_disc(self, axis, r)
        end if
        light = self%settings%intensity * light
    end function reflection

    pure function coordinates(axis) result(uv)
        real(dp), intent(in) :: axis(3)
        real(dp) :: uv(2)

        uv(1) = 0.5_dp
        if (abs(axis(1)) + abs(axis(2)) > 0) uv(1) = uv(1) + atan2(axis(2), axis(1)) / (2 * pi)
        uv(2) = acos(axis(3)) / pi
    end function coordinates

    pure function sample_map(level, uv) result(light)
        type(radiance_map), intent(in) :: level
        real(dp), intent(in) :: uv(2)
        real(dp) :: light(3), x, y, u, v
        integer :: w, h, i, j, k, l

        w = size(level%pixels, 2)
        h = size(level%pixels, 3)
        x = w * uv(1) - 0.5_dp
        y = h * uv(2) + 0.5_dp
        u = x - floor(x)
        i = 1 + modulo(floor(x), w)
        j = merge(i + 1, 1, i < w)
        k = max(1, int(y))
        l = min(h, k + 1)
        v = max(0.0_dp, y - k)
        light = (1 - v) * ((1 - u) * level%pixels(:, i, k) + u * level%pixels(:, j, &
            k)) + v * ((1 - u) * level%pixels(:, i, l) + u * level%pixels(:, j, l))
        ! All longitudes meet at each pole. Blend the half-texel cap
        ! to the common mean instead of pinching a single meridian.
        if (y < 1) then
            light = light + 2 * (1 - y) * (level%poles(:, 1) - light)
        else if (y > h) then
            light = light + 2 * (y - h) * (level%poles(:, 2) - light)
        end if
    end function sample_map

    subroutine prepare_poles(level)
        type(radiance_map), intent(inout) :: level
        integer :: w, h

        w = size(level%pixels, 2)
        h = size(level%pixels, 3)
        level%poles(:, 1) = sum(real(level%pixels(:, :, 1), dp), dim = 2) / w
        level%poles(:, 2) = sum(real(level%pixels(:, :, h), dp), dim = 2) / w
    end subroutine prepare_poles

    subroutine reduce_map(source, output)
        !! Each latitude strip subtends a solid angle proportional to
        !! sin(colatitude). Include the last strip even for odd dimensions.
        real(real32), intent(in) :: source(:, :, :)
        real(real32), intent(out) :: output(:, :, :)
        real(dp) :: color(3), total, weights(size(source, 3))
        integer :: i, j, k, l, w, h, width, height

        w = size(output, 2)
        h = size(output, 3)
        width = size(source, 2)
        height = size(source, 3)
        do l = 1, height
            weights(l) = sin(pi * (l - 0.5_dp) / height)
        end do
        do j = 1, h
            do i = 1, w
                color = 0
                total = 0
                do l = 1 + (j - 1) * height / h, j * height / h
                    do k = 1 + (i - 1) * width / w, i * width / w
                        color = color + weights(l) * source(:, k, l)
                        total = total + weights(l)
                    end do
                end do
                output(:, i, j) = real(color / total, real32)
            end do
        end do
    end subroutine reduce_map

    subroutine build_filters(pixels, levels, ok, max_work_bytes)
        real(real32), intent(in) :: pixels(:, :, :)
        type(radiance_map), allocatable, intent(out) :: levels(:)
        logical, intent(out) :: ok
        integer(int64), optional, intent(in) :: max_work_bytes
        integer(int64) :: required_bytes
        integer :: width, height, level_count, i, status

        ok = .false.
        ! Reserve the two broad lobes and the larger of the convolution
        ! workspace and the latitude weights. Keep the original in the model.
        width = size(pixels, 2)
        height = size(pixels, 3)
        required_bytes = 2 * filter_width * filter_height * radiance_pixel_bytes + max(7 * filter_width * &
            filter_height, height) * (storage_size(0.0_dp) / 8)
        level_count = 1
        required_bytes = required_bytes + int(width, int64) * height * radiance_pixel_bytes
        do while (width > filter_width .or. height > filter_height)
            width = max(1, width / 2)
            height = max(1, height / 2)
            required_bytes = required_bytes + int(width, int64) * height * radiance_pixel_bytes
            level_count = level_count + 1
        end do
        width = size(pixels, 2)
        height = size(pixels, 3)
        if (present(max_work_bytes)) then
            ! Skip only fine levels that do not fit. Reduce straight from
            ! the source so discarded levels never occupy temporary storage.
            do while (required_bytes > max_work_bytes)
                if (level_count <= 1) return
                required_bytes = required_bytes - int(width, int64) * height * radiance_pixel_bytes
                width = max(1, width / 2)
                height = max(1, height / 2)
                level_count = level_count - 1
            end do
        end if
        allocate(levels(level_count + 2), stat = status)
        if (status /= 0) return
        do i = 1, level_count
            allocate(levels(i)%pixels(3, width, height), stat = status)
            if (status /= 0) return
            if (i > 1) then
                call reduce_map(levels(i - 1)%pixels, levels(i)%pixels)
            else if (width < size(pixels, 2) .or. height < size(pixels, 3)) then
                call reduce_map(pixels, levels(i)%pixels)
            else
                levels(i)%pixels = pixels
            end if
            call prepare_poles(levels(i))
            width = max(1, width / 2)
            height = max(1, height / 2)
        end do
        allocate(levels(level_count + 1)%pixels(3, filter_width, filter_height), stat = status)
        if (status /= 0) return
        allocate(levels(level_count + 2)%pixels(3, filter_width, filter_height), stat = status)
        if (status /= 0) return
        call convolve_map(levels(level_count), levels(level_count + 1)%pixels, levels(level_count + 2)%pixels, status)
        if (status /= 0) return
        call prepare_poles(levels(level_count + 1))
        call prepare_poles(levels(level_count + 2))
        ok = .true.
    end subroutine build_filters

    subroutine convolve_map(source, glossy, diffuse, status)
        !! Bounded quadrature for both broad lobes. Normalize each kernel so
        !! that constant radiance is preserved independently of discretization.
        type(radiance_map), intent(in) :: source
        real(real32), intent(out) :: glossy(3, filter_width, filter_height), diffuse(3, filter_width, filter_height)
        integer, intent(out) :: status
        real(dp), allocatable :: axes(:, :), weighted(:, :)
        real(dp) :: uv(2), longitude, colatitude, mu, specular_sum(4), diffuse_sum(4), weight
        real(dp), parameter :: alpha2 = 0.5_dp**4
        integer :: i, j, k, l

        allocate(axes(3, filter_width * filter_height), stat = status)
        if (status /= 0) return
        allocate(weighted(4, filter_width * filter_height), stat = status)
        if (status /= 0) return
        do j = 1, filter_height
            do i = 1, filter_width
                k = (j - 1) * filter_width + i
                uv = [(i - 0.5_dp) / filter_width, (j - 0.5_dp) / filter_height]
                longitude = 2 * pi * (uv(1) - 0.5_dp)
                colatitude = pi * uv(2)
                axes(:, k) = [cos(longitude) * sin(colatitude), sin(longitude) * sin(colatitude), cos(colatitude)]
                weighted(:, k) = sin(colatitude) * [sample_map(source, uv), 1.0_dp]
            end do
        end do
        do j = 1, filter_height
            do i = 1, filter_width
                k = (j - 1) * filter_width + i
                specular_sum = 0
                diffuse_sum = 0
                do l = 1, filter_width * filter_height
                    mu = dot_product(axes(:, k), axes(:, l))
                    if (mu <= 0) cycle
                    ! GGX with view aligned to normal, (N.H)^2=(1+mu)/2.
                    weight = mu / ((1 - mu) + alpha2 * (1 + mu))**2
                    specular_sum = specular_sum + weight * weighted(:, l)
                    diffuse_sum = diffuse_sum + mu * weighted(:, l)
                end do
                glossy(:, i, j) = real(specular_sum(:3) / specular_sum(4), real32)
                diffuse(:, i, j) = real(diffuse_sum(:3) / diffuse_sum(4), real32)
            end do
        end do
    end subroutine convolve_map
end module forcad_render_environment

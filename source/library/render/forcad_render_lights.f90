!> Direct emitters in scene units. Camera space is right, down, toward the eye.
module forcad_render_lights

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: real32

    use forcad_render_camera, only: viewport_camera, default_camera
    use forcad_render_diagnostics, only: debug, render_error
    use forcad_render_kinds, only: dp, pi

    implicit none(type, external)
    private

    integer, parameter, public :: max_area_samples = 256
    integer, parameter, public :: light_directional = 1, light_point = 2, light_spot = 3, light_rectangle = 4, &
        light_disk = 5
    real(dp), parameter :: max_signal = real(huge(1.0_real32), dp) !! Scene-linear frame storage.
    real(dp), parameter :: min_length = sqrt(tiny(1.0_dp)), max_length = sqrt(huge(1.0_dp)) / 8

    type, public :: light_source
        ! Require keywords without adding storage. Positional degrees could otherwise become radians.
        character(0), private :: keyword_only = ""
        !! Directions follow emitted rays. Positions and sizes use model units.
        integer :: kind = light_directional
        logical :: visible = .true., camera = .false. !! Camera coordinates are relative to the target.
        real(dp) :: position(3) = 0, direction(3) = [0, 0, -1], up(3) = [0, 1, 0]
        real(dp) :: color(3) = 1, temperature = 0 !! Linear RGB or a positive temperature in Kelvin.
        real(dp) :: intensity = 1 !! Directional illuminance (lx), point/spot intensity (cd) or area luminance (cd/m²).
        logical :: shadows = .false.
        real(dp) :: inner_angle = pi / 12, outer_angle = pi / 6 !! Spot half angles in radians.
        real(dp) :: width = 1, height = 1 !! Full dimensions. Width is the disk diameter.
        real(dp) :: cutoff = 0 !! Optional support radius. Zero keeps inverse-square falloff unbounded.
        integer :: samples = 4 !! Finite source budget. Point, spot and directional use a single ray.
        integer :: casters = 7, receivers = 7 !! Bit masks for surfaces (1), volumes (2) and mesh faces (4).
        real(dp) :: tolerance = 0 !! Minimum ray distance in model units. Zero selects automatic bias.
    contains

        procedure :: is_valid
        procedure :: issue
        procedure, non_overridable :: matches
    end type light_source

    type :: emitter
        integer :: kind, samples, casters, receivers
        real(dp) :: axis(3), rgb(3), tolerance, cutoff, inner, outer, min_distance2
        real(dp), allocatable :: position(:, :)
    end type emitter

    type, public :: prepared_lights
        !! Read-only during shading. Rebuild on source, model scale or camera pose changes.
        type(emitter), allocatable :: items(:)
        integer :: receivers = 0
        logical :: bounded = .false.
    contains

        procedure :: move_to
        procedure :: count => source_count
        procedure :: candidates
        procedure, non_overridable :: prepare
    end type prepared_lights

contains

    subroutine move_to(self, destination)
        class(prepared_lights), intent(inout) :: self
        type(prepared_lights), intent(out) :: destination
        call move_alloc(self%items, destination%items)
        destination%receivers = self%receivers
        destination%bounded = self%bounded
        self%receivers = 0
        self%bounded = .false.
    end subroutine move_to

    pure elemental logical function matches(self, b) result(equal)
        class(light_source), intent(in) :: self
        type(light_source), intent(in) :: b
        equal = self%kind == b%kind .and. (self%visible .eqv. b%visible) .and. (self%camera .eqv. b%camera) .and. &
            all(self%position == b%position) .and. all(self%direction == b%direction) .and. all(self%up == b%up) .and. &
            all(self%color == b%color) .and. self%temperature == b%temperature .and. &
            self%intensity == b%intensity .and. self%inner_angle == b%inner_angle .and. &
            self%outer_angle == b%outer_angle .and. self%width == b%width .and. self%height == b%height .and. &
            self%cutoff == b%cutoff .and. (self%shadows .eqv. b%shadows) .and. self%samples == b%samples .and. &
            self%tolerance == b%tolerance .and. self%casters == b%casters .and. self%receivers == b%receivers
    end function matches

    pure logical function valid_unit_scale(metres_per_unit) result(valid)
        real(dp), intent(in) :: metres_per_unit

        valid = ieee_is_finite(metres_per_unit)
        if (valid) valid = metres_per_unit >= min_length .and. metres_per_unit <= max_length
    end function valid_unit_scale

    pure logical function is_valid(self, metres_per_unit) result(ok)
        class(light_source), intent(in) :: self
        real(dp), optional, intent(in) :: metres_per_unit
        ok = self%issue(metres_per_unit) == ""
    end function is_valid

    pure function issue(self, metres_per_unit) result(message)
        class(light_source), intent(in) :: self
        real(dp), optional, intent(in) :: metres_per_unit
        character(96) :: message
        real(dp) :: basis(3, 3), values(20), peak, power
        logical :: ok

        message = "Choose a directional, point, spot, rectangular or disk light."
        if (self%kind < light_directional .or. self%kind > light_disk) return
        message = "Use finite light properties."
        values = [self%position, self%direction, self%up, self%color, self%temperature, self%intensity, &
            self%inner_angle, self%outer_angle, self%width, self%height, self%cutoff, self%tolerance]
        if (.not. all(ieee_is_finite(values))) return
        message = "Use zero or a representable normal value for each light property."
        if (any(values /= 0 .and. abs(values) < tiny(1.0_dp))) return
        message = "Choose 1 to 256 samples for a finite light."
        if (self%samples < 1 .or. self%samples > max_area_samples) return
        message = "Select surfaces, volumes or meshes for shadow casters and receivers."
        if (min(self%casters, self%receivers) < 0 .or. max(self%casters, self%receivers) > 7) return
        message = "Use a nonnegative shadow tolerance in model units."
        if (self%tolerance < 0 .or. self%tolerance > max_length) return
        message = "Use a nonzero light direction."
        if (self%kind /= light_point .and. maxval(abs(self%direction)) < tiny(1.0_dp)) return
        if (self%kind == light_rectangle) then
            message = "Use a nonzero up vector that is not parallel to the light direction."
            call emitter_axes(self, basis, ok)
            if (.not. ok) return
        end if
        message = "Use nonnegative linear RGB components."
        if (any(self%color < 0)) return
        message = "Use 0 for RGB or a temperature between 1000 and 40000 K."
        if (self%temperature /= 0 .and. (self%temperature < 1000 .or. self%temperature > 40000)) return
        message = "Use a nonnegative light intensity."
        if (self%intensity < 0) return
        message = "Use half angles with 0 <= inner <= outer < pi/2 radians and a positive outer angle."
        if (self%inner_angle < 0 .or. self%inner_angle > self%outer_angle .or. self%outer_angle <= 0 .or. &
            self%outer_angle >= pi / 2) return
        message = "Use positive light dimensions."
        if (min(self%width, self%height) <= 0) return
        message = "Use a nonnegative cutoff distance."
        if (self%cutoff < 0) return
        ! Allow for rotations, offsets, areas and squared distances in model coordinates.
        message = "Light position, orientation or size exceeds the numerical range."
        if (maxval(abs([self%position, self%direction, self%up, self%width, self%height, &
            self%cutoff])) > max_length) return
        if (min(self%width, self%height) < min_length .or. (self%cutoff > 0 .and. self%cutoff < min_length)) return
        if (present(metres_per_unit)) then
            message = "Use a finite positive model unit scale."
            if (.not. valid_unit_scale(metres_per_unit)) return
        end if

        ! Check multiplicative gains in log space before they can overflow.
        ! Point/spot readings from a stream are validated again once units are known.
        peak = merge(1.0_dp, maxval(self%color), self%temperature > 0)
        if (peak > 0 .and. self%intensity > 0) then
            message = "Light color, intensity and size exceed the numerical range."
            power = log(peak) + log(self%intensity) - log(pi)
            if (power >= log(huge(1.0_dp)) .or. power <= log(tiny(1.0_dp))) return
            if (self%kind == light_point .or. self%kind == light_spot) then
                if (.not. present(metres_per_unit)) then
                    message = ""
                    return
                end if
                power = power - 2 * log(metres_per_unit)
            else if (self%kind == light_rectangle) then
                power = power + log(self%width) + log(self%height) - log(real(merge(self%samples, 4, self%shadows), dp))
            else if (self%kind == light_disk) then
                power = power + 2 * log(self%width) + log(pi / (4 * merge(self%samples, 4, self%shadows)))
            end if
            if (power > log(max_signal) .or. power < log(tiny(1.0_dp))) return
        end if
        message = ""
    end function issue

    pure subroutine emitter_axes(source, basis, ok)
        type(light_source), intent(in) :: source
        real(dp), intent(out) :: basis(3, 3)
        logical, intent(out) :: ok
        real(dp) :: axis(3), up(3), length

        axis = source%direction / maxval(abs(source%direction))
        up = source%up
        if (source%kind == light_disk) then
            up = 0
            up(minloc(abs(axis), dim = 1)) = 1
        end if
        call default_camera%pose(axis, [0.0_dp, 0.0_dp, 0.0_dp], up, basis, length, ok)
    end subroutine emitter_axes

    pure integer function source_count(self) result(n)
        class(prepared_lights), intent(in) :: self
        n = 0
        if (allocated(self%items)) n = size(self%items)
    end function source_count

    pure function emission_color(source) result(rgb)
        type(light_source), intent(in) :: source
        real(dp) :: rgb(3)
        ! Three-band Planck approximation, normalized against 6500 K.
        ! The wavelength term cancels in the ratio. No external color tables.
        real(dp), parameter :: wavelength_nm(3) = [610, 550, 460], c2 = 1.4387768775e7_dp
        real(dp), parameter :: white(3) = exp(c2 / (wavelength_nm * 6500)) - 1

        rgb = source%color
        if (source%temperature > 0) then
            rgb = white / (exp(c2 / (wavelength_nm * source%temperature)) - 1)
            rgb = rgb / maxval(rgb)
        end if
    end function emission_color

    subroutine prepare(self, input, camera, metres_per_unit, ok, diagnostic)
        !! Resolve camera-space geometry and radiometry once for all materials and bands.
        class(prepared_lights), intent(out) :: self
        type(light_source), intent(in) :: input(:)
        type(debug), optional, intent(out) :: diagnostic
        type(viewport_camera), intent(in) :: camera
        real(dp), intent(in) :: metres_per_unit
        logical, intent(out) :: ok
        type(emitter), allocatable :: items(:)
        real(dp) :: center(3), basis(3, 3), axis(3), u(3), v(3), area
        integer :: i, active_count, status
        logical :: valid

        ok = .false.
        if (.not. valid_unit_scale(metres_per_unit)) then
            call render_error(diagnostic, 2420, "prepare_lights", "Invalid scene length scale.", &
                "Use finite positive metres per unit.")
            return
        end if
        active_count = 0
        do i = 1, size(input)
            if (.not. input(i)%is_valid(metres_per_unit)) then
                call render_error(diagnostic, 2421, "prepare_lights", "Invalid light source.", &
                    "Check emitter size, direction, position and energy.")
                return
            end if
            if (enabled(input(i))) active_count = active_count + 1
        end do
        if (active_count == 0) then
            ok = .true.
            return
        end if
        allocate(items(active_count), stat = status)
        if (status /= 0) then
            call render_error(diagnostic, 2409, "prepare_lights", "Could not allocate render storage.", &
                "Reduce the image or scene size.")
            return
        end if
        active_count = 0
        do i = 1, size(input)
            if (.not. enabled(input(i))) cycle
            active_count = active_count + 1
            associate (source => input(i), light => items(active_count))
                light%kind = source%kind
                light%casters = merge(source%casters, 0, source%shadows)
                light%receivers = merge(source%receivers, 0, light%casters /= 0)
                light%tolerance = source%tolerance
                self%receivers = ior(self%receivers, light%receivers)
                light%rgb = emission_color(source) * (source%intensity / pi)
                light%cutoff = 0
                light%samples = 1
                if (source%kind == light_rectangle .or. source%kind == light_disk) light%samples = &
                    merge(source%samples, 4, source%shadows)
                allocate(light%position(3, light%samples), stat = status)
                if (status /= 0) then
                    call render_error(diagnostic, 2409, "prepare_lights", "Could not allocate render storage.", &
                        "Reduce the image or scene size.")
                    return
                end if
                light%axis = 0
                light%position = 0
                light%inner = 0
                light%outer = 0
                if (source%kind /= light_point) then
                    axis = source%direction / maxval(abs(source%direction))
                    light%axis = axis / norm2(axis)
                    if (.not. source%camera) light%axis = matmul(camera%basis, light%axis)
                end if
                if (source%kind /= light_directional) then
                    center = source%position
                    if (.not. source%camera) center = matmul(camera%basis, source%position - camera%center)
                    light%position(:, 1) = center
                    light%cutoff = source%cutoff
                end if
                if (source%kind == light_point .or. source%kind == light_spot) then
                    ! Point/spot intensity is measured at one metre. Convert squared
                    ! distances once so per-sample rays can stay in model coordinates.
                    light%rgb = light%rgb / metres_per_unit / metres_per_unit
                    if (source%kind == light_spot) then
                        light%inner = cos(source%inner_angle)
                        light%outer = cos(source%outer_angle)
                    end if
                else if (source%kind == light_rectangle .or. source%kind == light_disk) then
                    call emitter_axes(source, basis, valid)
                    if (.not. valid) then
                        call render_error(diagnostic, 2421, "prepare_lights", "Invalid light source.", &
                            "Check emitter size, direction, position and energy.")
                        return
                    end if
                    ! The two-point Gauss rule on each axis integrates second moments.
                    ! A four-point ring at R/sqrt(2) does the same on the disk.
                    if (source%kind == light_disk) then
                        area = pi * (source%width / 2)**2
                        u = basis(1, :) * (source%width / 4)
                        v = basis(2, :) * (source%width / 4)
                    else
                        area = source%width * source%height
                        u = basis(1, :) * (source%width / sqrt(12.0_dp))
                        v = basis(2, :) * (source%height / sqrt(12.0_dp))
                    end if
                    if (.not. source%camera) then
                        u = matmul(camera%basis, u)
                        v = matmul(camera%basis, v)
                    end if
                    call area_positions(light, center, u, v)
                    ! Area and distance squared scale together, independent of model units.
                    light%rgb = light%rgb * (area / light%samples)
                end if
                ! Bound irradiance at scales below the frame's representable range.
                light%min_distance2 = maxval(light%rgb) / max_signal
                if (.not. all(ieee_is_finite([light%rgb, light%axis])) .or. &
                    .not. all(ieee_is_finite(light%position))) then
                    call render_error(diagnostic, 2421, "prepare_lights", "Invalid light source.", &
                        "Check emitter size, direction, position and energy.")
                    return
                end if
            end associate
        end do
        self%bounded = any(items%cutoff > 0)
        call move_alloc(items, self%items)
        ok = .true.

    contains

        pure logical function enabled(source)
            type(light_source), intent(in) :: source
            enabled = source%visible .and. source%intensity > 0 .and. (source%temperature > 0 .or. &
                any(source%color > 0))
        end function enabled
    end subroutine prepare

    pure subroutine area_positions(light, center, u, v)
        type(emitter), intent(inout) :: light
        real(dp), intent(in) :: center(3), u(3), v(3)
        real(dp) :: t, theta, r
        integer :: j

        ! Preserve four-point quadrature for the ordinary lighting path. Other
        ! budgets distribute equal areas deterministically in the emitter plane.
        select case (light%samples)
        case (1)
            light%position(:, 1) = center
        case (4)
            light%position(:, 1) = center - u - v
            light%position(:, 2) = center + u - v
            light%position(:, 3) = center - u + v
            light%position(:, 4) = center + u + v
        case default
            do j = 1, light%samples
                t = (j - 0.5_dp) / light%samples
                theta = (j - 1) * (3 - sqrt(5.0_dp))
                if (light%kind == light_disk) then
                    r = 2 * sqrt(t)
                    light%position(:, j) = center + r * (cos(pi * theta) * u + sin(pi * theta) * v)
                else
                    light%position(:, j) = center + sqrt(3.0_dp) * ((2 * t - 1) * u + (modulo(theta + 1, &
                        2.0_dp) - 1) * v)
                end if
            end do
        end select
    end subroutine area_positions

    pure subroutine candidates(self, points, camera, indices)
        !! Produce a compact index only for bounded lighting. The camera inverse is
        !! monotone in depth, so the four products of the intervals enclose every point.
        class(prepared_lights), intent(in) :: self
        real(dp), intent(in) :: points(:, :)
        type(viewport_camera), intent(in) :: camera
        integer, allocatable, intent(out) :: indices(:)
        real(dp) :: lo(3), hi(3), weights(2), corner(4), pad(3)
        integer :: i, j, n, status

        if (.not. self%bounded .or. size(points, 2) == 0) return
        lo = minval(points, dim = 2)
        hi = maxval(points, dim = 2)
        weights = [camera%projection_weight(lo(3)), camera%projection_weight(hi(3))]
        do i = 1, 2
            corner = [(lo(i) - camera%screen(i)) * weights, (hi(i) - camera%screen(i)) * weights] / camera%scale
            lo(i) = minval(corner)
            hi(i) = maxval(corner)
        end do
        ! Uncertain bounds must retain every emitter. Keep enough headroom
        ! for the round-off margin even at extreme projection scales.
        if (.not. all(ieee_is_finite([lo, hi]))) return
        if (maxval(abs([lo, hi])) > huge(1.0_dp) / 2) return
        pad = 32 * epsilon(1.0_dp) * max(1.0_dp, abs(lo), abs(hi))
        lo = lo - pad
        hi = hi + pad
        n = 0
        do i = 1, size(self%items)
            associate (light => self%items(i))
                if (light%cutoff > 0) then
                    do j = 1, light%samples
                        if (all(light%position(:, j) >= lo - light%cutoff .and. light%position(:, &
                            j) <= hi + light%cutoff)) exit
                    end do
                    if (j > light%samples) then
                        ! Keep the implicit identity list until the first exclusion.
                        ! If scratch space is unavailable the full list is still valid.
                        if (.not. allocated(indices)) then
                            allocate(indices(size(self%items) - 1), stat = status)
                            if (status /= 0) return
                            do j = 1, n
                                indices(j) = j
                            end do
                        end if
                        cycle
                    end if
                end if
            end associate
            n = n + 1
            if (allocated(indices)) indices(n) = i
        end do
        if (allocated(indices)) then
            if (n < size(indices)) indices = indices(:n)
        end if
    end subroutine candidates
end module forcad_render_lights

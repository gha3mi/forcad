!> Surface lighting shared by CPU rasterization and ray tracing.
!! Draw contexts borrow scene, light and environment data for the duration of a draw.
module forcad_render_shading

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int32, int64, real32

    use forcad_core, only: surface_workspace
    use forcad_render_appearance, only: max_ray_depth, texture_quad, surface_detail, detail_frame
    use forcad_render_camera, only: viewport_camera, default_camera, view_position, unproject_vertex
    use forcad_render_environment, only: environment_cache
    use forcad_render_kinds, only: dp
    use forcad_render_lights, only: max_area_samples, prepared_lights, light_directional, light_spot, light_rectangle, &
        light_disk
    use forcad_render_scene, only: visibility_stats, min_shadow_bundle, visibility_index, visibility_hit
    use forcad_render_texture, only: raster_texture, srgb_to_linear, linear_to_srgb

    implicit none(type, external)
    private

    public :: surface_response, prepare_surface, shade_grid_colors, lit_vertex, shade_fragment
    public :: quad_shading, interpolate_shading, projected_face_light, mesh_shadow_color
    public :: display_key, display_transform, display_parameters, apply_gain, encode_display
    public :: display_input, display_color, primary_background, follow_ray

    real(dp), parameter :: main_light(3) = [-0.38_dp, -0.45_dp, 0.808_dp], fill_light(3) = [0.78_dp, 0.32_dp, 0.54_dp]
    real(dp), parameter :: view(3) = [0.0_dp, 0.0_dp, 1.0_dp]
    real(dp), parameter :: key_dir(3) = main_light / sqrt(sum(main_light**2)), fill_dir(3) = fill_light / &
        sqrt(sum(fill_light**2))
    real(dp), parameter :: key_half(3) = (key_dir + view) / sqrt(sum((key_dir + view)**2))
    real(dp), parameter :: fill_half(3) = (fill_dir + view) / sqrt(sum((fill_dir + view)**2))
    real(dp), parameter, public :: max_raster_exposure = 8.0_dp, max_raster_intensity = 8.0_dp

    integer, parameter, public :: transfer_srgb = 1, transfer_linear = 2

    type :: display_key
        real(dp) :: exposure = 0.0_dp !! Stops applied to total linear light.
        real(dp) :: direction(3) = key_dir !! Unit vector to the key in camera coordinates (right, down, toward viewer).
        real(dp) :: intensity = 1.0_dp !! Multiplier for the key alone.
        logical :: point = .false. !! Use a point source in place of the directional key.
        real(dp) :: position(3) = 0.0_dp !! Same coordinates as the grid (screen X/Y, model depth).
        real(dp) :: range = 1.0_dp !! Model distance where the point key falls to half intensity.
        logical :: hdr = .false. !! Resolve shaded samples in scene-linear light.
        real(dp) :: white_balance(3) = 1.0_dp !! Linear RGB gains.
        real(dp) :: compression = 0.0_dp !! Highlight shoulder, from zero to one.
        integer :: transfer = transfer_srgb
    contains

        procedure :: is_valid => light_valid
    end type display_key

    ! Optional outputs of a camera sample. No storage is attached to scene faces.
    type, public :: trace_guide
        real(dp) :: point(3) = 0
        real(real32) :: normal(3) = 0, albedo(3) = 0
        integer :: kind = 0, object = 0, part = 0, face = 0, material = 0
    end type trace_guide

    type, public :: trace_counts
        type(visibility_stats) :: rays = visibility_stats()
        integer(int64) :: primary = 0, diffuse = 0, reflected = 0, transmitted = 0, exits = 0, materials = 0, &
            light_samples = 0
        ! The same worker follows the entire path, including every shadow
        ! segment and recursive bounce. Only CAD scenes allocate scratch.
        type(surface_workspace) :: work = surface_workspace()
    end type trace_counts

    type, public :: diffuse_path
        integer(int64) :: state = 1
        integer :: remaining = 0
        real(dp) :: occlusion = 0
        logical :: primary = .true.
        integer :: area_budget = 0, strata = 0, sample = 0
        integer(int64) :: key = 0
        integer :: dimension = 0
    contains

        procedure, non_overridable :: initialize => initialize_path
        procedure :: uniform
    end type diffuse_path

    ! Value-only settings can be persisted or copied to background jobs.
    type, extends(display_key), public :: render_settings
        integer :: samples = 16, bounces = 1, scale = 1, seed = 0
        real(dp) :: seconds = 0, tolerance = 0, aperture = 0, focus = 0, occlusion = 0
        ! Zero preserves full quadrature and the existing global stopping rule.
        integer :: area_budget = 0, pilot = 0
        logical :: stratified = .false., guides = .false.
        logical :: transparent_background = .false. !! Accumulate coverage for RGBA output. Keep sky lighting.
    contains

        procedure :: is_valid => valid
        procedure :: bytes_per_pixel
        procedure :: set_display
        procedure, non_overridable :: sample_pair
    end type render_settings

    ! A draw borrows its scene and material data only until all workers join.
    type, extends(render_settings), public :: render_context
        real(dp) :: pixels_per_unit = 1, base(3) = 0, tint(3) = 0, amount = 0
        ! Unit fractions. Two unset channels retain the original CAD lighting.
        real(dp) :: metallic = -1.0_dp, roughness = -1.0_dp
        type(viewport_camera) :: camera = default_camera
        type(prepared_lights), pointer :: sources => null() !! Shared, immutable for the duration of a frame.
        type(visibility_index), pointer :: visibility => null()
        integer :: receiver = 2 !! Same kind as a visibility_quad.
        type(environment_cache), pointer :: environment => null()
        type(surface_detail), pointer :: detail => null() !! Optional shared finish, immutable during rasterization.
        type(visibility_index), pointer :: scene => null()
        integer :: object = 0
    contains

        procedure, non_overridable :: trace
    end type render_context

    ! Quantities shared by every vertex of a constant material.
    type :: surface_terms
        logical :: active, point, shadows, sky_light, detailed
        real(dp) :: base(3), metallic, anisotropy, coat, tangent(3)
        real(dp) :: roughness
        real(dp) :: direction(3), halfway(3), ambient(3), key_diffuse(3), fill_diffuse(3)
        real(dp) :: key_reflection(3), fill_reflection(3), alpha2, k, gain
        real(dp) :: source_diffuse(3), source_reflection(3)
        integer :: count
    end type surface_terms

    ! The light list belongs to the grid. A texel changes only the stack-resident terms.
    type, extends(surface_terms) :: surface_response
        integer, allocatable :: indices(:)
    end type surface_response

    ! Per-row conversion parameters. Exposure never changes cached radiance.
    type :: display_transform
        real(dp) :: gain(3) = 1.0_dp, compression = 0.0_dp
        integer :: transfer = transfer_srgb
    end type display_transform

    type :: quad_shading
        real(dp) :: base(3), u(3), v(3), uv(3)
    end type quad_shading

    interface
        pure recursive module subroutine trace_boundary(light, detail, origin, incident, normal, kind, object, depth, &
            images, rgb, unsupported, stats, source)
            implicit none(type, external)
            type(trace_counts), optional, intent(inout) :: stats
            type(visibility_hit), optional, intent(in) :: source
            type(render_context), intent(in) :: light
            type(surface_detail), intent(in) :: detail
            type(raster_texture), optional, intent(in) :: images(:)
            real(dp), intent(in) :: origin(3), incident(3), normal(3)
            integer, intent(in) :: kind, object, depth
            real(dp), intent(inout) :: rgb(3)
            logical, intent(inout) :: unsupported
        end subroutine trace_boundary

        pure recursive module subroutine follow_ray(light, origin, ray, depth, images, rgb, unsupported, path, stats, &
            guide, source, alpha)
            implicit none(type, external)
            real(dp), optional, intent(out) :: alpha
            type(trace_guide), optional, intent(out) :: guide
            type(visibility_hit), optional, intent(in) :: source
            type(trace_counts), optional, intent(inout) :: stats
            class(render_context), intent(in) :: light
            real(dp), intent(in) :: origin(3), ray(3)
            integer, intent(in) :: depth
            type(raster_texture), optional, intent(in) :: images(:)
            real(dp), intent(out) :: rgb(3)
            logical, intent(inout) :: unsupported
            type(diffuse_path), optional, intent(in) :: path
        end subroutine follow_ray
    end interface

contains

    pure subroutine set_display(self, display)
        class(render_settings), intent(inout) :: self
        type(render_settings), intent(in) :: display
        self%display_key = display%display_key
    end subroutine set_display

    pure logical function valid(self)
        class(render_settings), intent(in) :: self
        real(dp) :: limits(5)

        limits = [self%seconds, self%tolerance, self%aperture, self%focus, self%occlusion]
        valid = light_valid(self) .and. all(ieee_is_finite(limits)) .and. all(limits >= 0) .and. &
            self%tolerance <= 1 .and. self%samples >= 1 .and. self%samples <= 1000000 .and. self%seed >= 0 .and. &
            self%bounces >= 0 .and. self%bounces <= max_ray_depth .and. self%scale >= 1 .and. self%scale <= 8 .and. &
            (self%occlusion == 0 .or. self%bounces == 0) .and. self%area_budget >= 0 .and. &
            self%area_budget <= max_area_samples .and. (self%pilot == 0 .or. (self%pilot >= 4 .and. &
            self%pilot <= self%samples .and. self%tolerance > 0 .and. self%seconds == 0))
    end function valid

    pure integer function bytes_per_pixel(self) result(bytes)
        class(render_settings), intent(in) :: self
        bytes = 16
        if (self%transparent_background) bytes = bytes + storage_size(0.0_real32) / 8
        if (self%tolerance > 0 .or. self%guides) bytes = bytes + 4
        if (self%guides) bytes = bytes + storage_size(trace_guide()) / 8
        if (self%pilot > 0) bytes = bytes + storage_size(0) / 8
    end function bytes_per_pixel

    pure logical function light_valid(self) result(ok)
        class(display_key), intent(in) :: self
        real(dp), parameter :: tol = 128 * epsilon(1.0_dp)

        ok = all(ieee_is_finite([self%exposure, self%direction, self%intensity, self%position, self%range, &
            self%white_balance, self%compression]))
        if (.not. ok) return
        ok = abs(self%exposure) <= max_raster_exposure .and. self%intensity >= 0 .and. &
            self%intensity <= max_raster_intensity .and. maxval(abs(self%direction)) <= 1 + tol
        if (.not. ok) return
        ok = abs(sum(self%direction**2) - 1) <= tol .and. self%range >= tiny(self%range) .and. &
            all(self%white_balance >= 0 .and. self%white_balance <= 8) .and. self%compression >= 0 .and. &
            self%compression <= 1 .and. (self%transfer == transfer_srgb .or. self%transfer == transfer_linear)
    end function light_valid

    pure function display_parameters(light) result(output)
        class(display_key), intent(in) :: light
        type(display_transform) :: output

        output = display_transform()
        if (.not. light%is_valid()) return
        output%gain = light%white_balance * 2.0_dp**light%exposure
        output%compression = light%compression
        output%transfer = light%transfer
    end function display_parameters

    pure function display_input(rgb, light) result(input)
        !! Exposed, white-balanced linear RGB before tone mapping.
        real(dp), intent(in) :: rgb(3)
        class(display_key), intent(in) :: light
        real(dp) :: input(3)
        type(display_transform) :: output

        output = display_parameters(light)
        input = apply_gain(rgb, output)
    end function display_input

    pure function apply_gain(rgb, output) result(input)
        real(dp), intent(in) :: rgb(3)
        type(display_transform), intent(in) :: output
        real(dp) :: input(3)

        input = 0
        where (ieee_is_finite(rgb)) input = rgb
        input = output%gain * max(0.0_dp, min(real(huge(1.0_real32), dp), input))
    end function apply_gain

    pure function encode_display(input, compression, transfer) result(rgb)
        real(dp), intent(in) :: input(3), compression
        integer, intent(in) :: transfer
        real(dp) :: rgb(3)

        rgb = input / (1 + compression * input)
        if (transfer == transfer_linear) then
            rgb = 255 * min(1.0_dp, rgb)
        else
            rgb = linear_to_srgb(rgb)
        end if
    end function encode_display

    pure function display_color(rgb, light) result(channels)
        !! Unrounded display codes in [0,255] for a scene-linear color.
        real(dp), intent(in) :: rgb(3)
        class(display_key), intent(in) :: light
        real(dp) :: channels(3)
        type(display_transform) :: output

        output = display_parameters(light)
        channels = encode_display(apply_gain(rgb, output), output%compression, output%transfer)
    end function display_color

    subroutine shade_grid_colors(points, counts, lighting, rgb)
        real(dp), contiguous, intent(in) :: points(:, :)
        integer, intent(in) :: counts(2)
        type(render_context), intent(in) :: lighting
        real(dp), allocatable, intent(out) :: rgb(:, :)
        integer :: vertex, start, column
        type(surface_response) :: surface

        if (any(counts < 1) .or. size(points, 1) /= 3 .or. size(points, 2) /= product(counts) .or. &
            lighting%pixels_per_unit <= 0) then
            allocate(rgb(3, 0))
            return
        end if
        call prepare_surface(lighting, surface, points)
        allocate(rgb(3, product(counts)))
        do start = 1, size(points, 2), counts(1)
            do column = 0, counts(1) - 1
                vertex = start + column
                rgb(:, vertex) = lit_vertex(points, vertex, column, counts(1), lighting, surface, surface%detailed)
            end do
        end do
    end subroutine shade_grid_colors

    pure function half_vector(direction) result(h)
        real(dp), intent(in) :: direction(3)
        real(dp) :: h(3), length

        h = direction + view
        h(3) = max(0.0_dp, h(3))
        ! At opposite incidence the key cannot illuminate a visible normal.
        length = norm2(h)
        if (length > tiny(length)) h = h / length
    end function half_vector

    pure subroutine prepare_surface(lighting, surface, points)
        real(dp), intent(in) :: points(:, :)
        type(render_context), intent(in) :: lighting
        type(surface_response), intent(out) :: surface
        type(display_key) :: light
        real(dp) :: metallic, roughness, base(3)

        surface%active = lighting%metallic >= 0.0_dp .or. lighting%roughness >= 0.0_dp .or. lighting%hdr
        surface%detailed = .false.
        if (associated(lighting%detail)) surface%detailed = lighting%detail%is_active() .and. lighting%detail%is_valid()
        if (surface%detailed) surface%active = .true.
        surface%sky_light = .false.
        if (associated(lighting%environment)) then
            associate (sky => lighting%environment%settings)
                surface%sky_light = sky%enabled .and. (sky%diffuse .or. sky%specular)
            end associate
            if (surface%sky_light) surface%active = .true.
        end if
        surface%count = 0
        surface%shadows = .false.
        if (associated(lighting%sources)) then
            surface%count = lighting%sources%count()
            if (surface%count > 0) then
                surface%active = .true.
                call lighting%sources%candidates(points, lighting%camera, surface%indices)
                if (allocated(surface%indices)) surface%count = size(surface%indices)
                if (associated(lighting%visibility) .and. surface%count > 0 .and. lighting%receiver >= 2 .and. &
                    lighting%receiver <= 4) then
                    surface%shadows = btest(lighting%sources%receivers, lighting%receiver - 2)
                end if
            end if
        end if
        if (.not. surface%active) return
        light = lighting%display_key
        ! Preserve visibility for direct Core callers with malformed light settings.
        if (.not. light%is_valid()) light = display_key()
        surface%gain = 2.0_dp**light%exposure
        surface%point = light%point .and. light%intensity > 0
        metallic = max(0.0_dp, min(1.0_dp, lighting%metallic))
        roughness = merge(min(1.0_dp, lighting%roughness), 0.5_dp, lighting%roughness >= 0.0_dp)
        base = srgb_to_linear(lighting%base)

        surface%base = base
        surface%metallic = metallic
        surface%roughness = roughness
        surface%anisotropy = 0
        surface%coat = 0
        surface%direction = light%direction
        if (surface%detailed) then
            surface%anisotropy = lighting%detail%anisotropy
            surface%coat = lighting%detail%clearcoat
            return
        end if
        call set_reflectance(surface%surface_terms, light, lighting%camera%distance > 0, 1.0_dp)
    end subroutine prepare_surface

    pure subroutine set_reflectance(surface, light, perspective, specular)
        type(surface_terms), intent(inout) :: surface
        class(display_key), intent(in) :: light
        logical, intent(in) :: perspective
        real(dp), intent(in) :: specular
        real(dp) :: f0(3), diffuse(3), metallic, roughness, base(3)

        metallic = surface%metallic
        roughness = surface%roughness
        base = surface%base
        f0 = 0.04_dp * specular * (1 - metallic) + metallic * base
        diffuse = (1 - metallic) * base
        ! Diffuse transport needs material reflectance independent of key intensity.
        surface%source_diffuse = (1 - f0) * diffuse
        surface%source_reflection = f0
        surface%ambient = 0.22_dp * (surface%source_diffuse + f0)
        if (surface%point .or. perspective) then
            ! Keep the normal-incidence terms. The Schlick factor varies by vertex.
            surface%key_reflection = f0
        else
            surface%halfway = key_half
            if (any(light%direction /= key_dir)) surface%halfway = half_vector(light%direction)
            surface%key_reflection = f0 + (1 - f0) * (1 - surface%halfway(3))**5
        end if
        surface%key_diffuse = light%intensity * ((1 - surface%key_reflection) * diffuse)
        surface%key_reflection = light%intensity * surface%key_reflection
        surface%fill_reflection = f0
        if (.not. perspective) surface%fill_reflection = f0 + (1 - f0) * (1 - fill_half(3))**5
        surface%fill_diffuse = (1 - surface%fill_reflection) * diffuse
        ! Keep the GGX lobe finite even at zero roughness and normal incidence.
        surface%alpha2 = max(roughness**4, 1.0e-6_dp)
        surface%k = (roughness + 1)**2 / 8
    end subroutine set_reflectance

    pure function direct_light(surface, normal, direction, halfway, diffuse, reflection, nv) result(rgb)
        real(dp), intent(in) :: nv
        type(surface_terms), intent(in) :: surface
        real(dp), intent(in) :: normal(3), direction(3), halfway(3), diffuse(3), reflection(3)
        real(dp) :: rgb(3), nl, nh, visibility, distribution

        nl = max(0.0_dp, dot_product(normal, direction))
        nh = max(0.0_dp, min(1.0_dp, dot_product(normal, halfway)))
        ! GGX distribution with Schlick-Smith visibility. Light strengths absorb 1/pi.
        distribution = surface%alpha2 / (nh * nh * (surface%alpha2 - 1) + 1)**2
        visibility = 0.25_dp / ((nl * (1 - surface%k) + surface%k) * (nv * (1 - surface%k) + surface%k))
        rgb = nl * (diffuse + distribution * visibility * reflection)
    end function direct_light

    pure function view_half(direction, toward_eye) result(h)
        real(dp), intent(in) :: direction(3), toward_eye(3)
        real(dp) :: h(3), length

        h = direction + toward_eye
        length = norm2(h)
        if (length > tiny(length)) h = h / length
    end function view_half

    pure function varying_light(surface, normal, direction, toward_eye, diffuse, reflection, power) result(rgb)
        type(surface_terms), intent(in) :: surface
        real(dp), intent(in) :: normal(3), direction(3), toward_eye(3), diffuse(3), reflection(3), power
        real(dp) :: rgb(3), h(3), fresnel

        h = view_half(direction, toward_eye)
        fresnel = (1 - max(0.0_dp, min(1.0_dp, dot_product(toward_eye, h))))**5
        if (surface%detailed) then
            rgb = layered_light(surface, normal, direction, h, toward_eye, fresnel, diffuse, reflection, power)
            return
        end if
        rgb = direct_light(surface, normal, direction, h, (1 - fresnel) * diffuse, reflection + (power - reflection) * &
            fresnel, max(0.0_dp, dot_product(toward_eye, normal)))
    end function varying_light

    ! Anisotropic GGX with separable Smith masking. The two widths preserve
    ! the projected area of the isotropic distribution before clamping.
    pure function layered_light(surface, n, l, h, v, fresnel, diffuse, reflection, power) result(rgb)
        type(surface_terms), intent(in) :: surface
        real(dp), intent(in) :: n(3), l(3), h(3), v(3), fresnel, diffuse(3), reflection(3), power
        real(dp) :: rgb(3), f(3), nv, nl, nh, aspect, ax, ay, gloss, coat, attenuation, energy
        real(dp), parameter :: coat_width = 0.04_dp

        nv = min(1.0_dp, dot_product(n, v))
        nl = min(1.0_dp, dot_product(n, l))
        rgb = 0
        if (min(nv, nl) <= 0) return
        nh = max(0.0_dp, min(1.0_dp, dot_product(n, h)))
        aspect = sqrt(1 - 0.9_dp * surface%anisotropy)
        ax = min(1.0_dp, sqrt(surface%alpha2) / aspect)
        ay = sqrt(surface%alpha2) * aspect
        gloss = specular_lobe(ax, ay)
        f = reflection + (power - reflection) * fresnel
        ! Reserve grazing reflection from the diffuse lobe on both paths.
        energy = (1 - (1 - nv)**5) * (1 - (1 - nl)**5)
        rgb = nl * (energy * diffuse + gloss * f)
        if (surface%coat <= 0) return
        ! A dielectric film transmits only the fraction it does not reflect.
        coat = surface%coat * (0.04_dp + 0.96_dp * fresnel)
        attenuation = (1 - surface%coat * (0.04_dp + 0.96_dp * (1 - nv)**5)) * (1 - surface%coat * (0.04_dp + &
            0.96_dp * (1 - nl)**5))
        rgb = attenuation * rgb + nl * power * coat * specular_lobe(coat_width, coat_width)

    contains

        pure real(dp) function specular_lobe(x, y) result(value)
            real(dp), intent(in) :: x, y
            real(dp) :: slope, mask_l, mask_v, delta, ht, lt, vt

            delta = x * x - y * y
            ht = dot_product(h, surface%tangent)
            lt = dot_product(l, surface%tangent)
            vt = dot_product(v, surface%tangent)
            slope = nh**2 + ht**2 / x**2 + max(0.0_dp, 1 - nh**2 - ht**2) / y**2
            mask_l = nl + sqrt(nl**2 + (1 - nl**2) * y**2 + delta * lt**2)
            mask_v = nv + sqrt(nv**2 + (1 - nv**2) * y**2 + delta * vt**2)
            value = 1 / (x * y * slope**2 * mask_l * mask_v)
        end function specular_lobe
    end function layered_light

    pure function point_key(surface, normal, vertex, lighting, toward_eye) result(rgb)
        real(dp), intent(in) :: toward_eye(3)
        type(surface_terms), intent(in) :: surface
        real(dp), intent(in) :: normal(3), vertex(3)
        type(render_context), intent(in) :: lighting
        real(dp) :: rgb(3), ray(3), distance, ratio, attenuation

        rgb = 0
        associate (light => lighting%display_key)
            if (lighting%camera%distance > 0) then
                ray = view_position(lighting%camera, light%position) - vertex
            else
                ray = light%position - vertex
                ray(:2) = ray(:2) / lighting%pixels_per_unit
            end if
            distance = norm2(ray)
            ! Coincident points have no incident direction. A distant source contributes no light.
            if (.not. (distance > tiny(distance) .and. distance <= huge(distance))) return
            if (dot_product(normal, ray) <= 0) return
            ray = ray / distance
            ! Evaluate 1 / (1 + (distance / range)**2) without squaring a large ratio.
            ratio = (min(distance, light%range) / max(distance, light%range))**2
            attenuation = merge(1.0_dp, ratio, distance <= light%range) / (1 + ratio)
            rgb = attenuation * varying_light(surface, normal, ray, toward_eye, surface%key_diffuse, &
                surface%key_reflection, light%intensity)
        end associate
    end function point_key

    pure subroutine project_light(surface, normal, position, lighting, toward_eye, indices, receiver, sum_rgb, &
        blocker, path, stats, source)
        type(diffuse_path), optional, intent(in) :: path
        type(visibility_hit), optional, intent(in) :: source
        type(trace_counts), optional, intent(inout) :: stats
        real(dp), intent(out) :: sum_rgb(3)
        integer, optional, intent(inout) :: blocker(:)
        integer, intent(in) :: receiver
        integer, optional, intent(in) :: indices(:)
            !! Irradiance-weighted GGX contribution, before exposure and tone mapping.
        type(surface_terms), intent(in) :: surface
        type(render_context), intent(in) :: lighting
        real(dp), intent(in) :: normal(3), position(3), toward_eye(3)
        real(dp) :: p(3), ray(3), distance2, cosine, attenuation, t, world(3), limit, total
        logical :: mesh, blocked, cast, hidden(max_area_samples)
        integer :: i, j, k, n, draw, draws, rotation, leaf
        integer(int64) :: key
        real(dp) :: weight
        real(dp) :: direction(3, max_area_samples), distance(max_area_samples), strength(max_area_samples), rays(3, &
            max_area_samples)

        p = position
        if (lighting%camera%distance == 0) p = view_position(lighting%camera, position)
        if (surface%shadows) world = lighting%camera%center + matmul(transpose(lighting%camera%basis), p)
        mesh = receiver == 4
        total = 0
        sum_rgb = 0
        do i = 1, surface%count
            j = i
            if (present(indices)) j = indices(i)
            associate (light => lighting%sources%items(j))
                cast = surface%shadows
                if (cast) cast = btest(light%receivers, receiver - 2)
                n = 0
                draws = light%samples
                rotation = 0
                weight = 1
                if (present(path)) then
                    if (path%area_budget > 0 .and. path%area_budget < draws .and. .not. mesh) then
                        ! A uniformly shifted set of D distinct strata includes each
                        ! quadrature node with probability D/Q. Its stored power
                        ! already contains 1/Q, so compensate with Q/D exactly once.
                        draws = path%area_budget
                        weight = real(light%samples, dp) / draws
                        key = modulo(path%key + 104729_int64 * j + 7919_int64 * path%remaining, 2147483647_int64)
                        key = modulo(key * key, 2147483647_int64)
                        rotation = int(modulo(key + int(path%sample, int64), int(light%samples, int64)))
                    end if
                end if
                if (present(stats)) stats%light_samples = stats%light_samples + draws
                do draw = 1, draws
                    k = draw
                    if (draws /= light%samples) k = 1 + mod(rotation + (draw - 1) * light%samples / draws, &
                        light%samples)
                    if (light%kind == light_directional) then
                        ray = -light%axis
                        if (.not. mesh .and. dot_product(normal, ray) <= 0) cycle
                        attenuation = 1
                        limit = huge(1.0_dp)
                    else
                        ray = light%position(:, k) - p
                        if (.not. mesh .and. dot_product(normal, ray) <= 0) cycle
                        distance2 = dot_product(ray, ray)
                        if (.not. (distance2 > tiny(distance2) .and. distance2 <= huge(distance2))) cycle
                        attenuation = 1 / max(distance2, light%min_distance2)
                        if (light%cutoff > 0) then
                            ! The artistic support window fades smoothly to zero. It never
                            ! replaces the physical inverse-square term with a range curve.
                            if (distance2 >= light%cutoff**2) cycle
                            t = distance2 / (light%cutoff**2)
                            attenuation = attenuation * (1 - t * t)**2
                        end if
                        limit = sqrt(distance2)
                        ray = ray / limit
                        if (light%kind == light_spot) then
                            cosine = -dot_product(ray, light%axis)
                            if (cosine < light%outer) cycle
                            if (cosine < light%inner) then
                                t = (cosine - light%outer) / (light%inner - light%outer)
                                attenuation = attenuation * t * t * (3 - 2 * t)
                            end if
                        else if (light%kind == light_rectangle .or. light%kind == light_disk) then
                            cosine = -dot_product(ray, light%axis)
                            if (cosine <= 0) cycle
                            attenuation = attenuation * cosine
                        end if
                    end if
                    if (draws /= light%samples) attenuation = attenuation * weight
                    blocked = .false.
                    if (cast) then
                        if (draws >= min_shadow_bundle) then
                            ! Keep accepted samples in quadrature order, including for
                            ! back-facing, cropped or partially shadowed emitters.
                            n = n + 1
                            direction(:, n) = ray
                            distance(n) = limit
                            strength(n) = attenuation
                            rays(:, n) = matmul(transpose(lighting%camera%basis), ray)
                            cycle
                        end if
                        if (present(stats)) then
                            leaf = 0
                            call lighting%visibility%trace_shadow(world, matmul(transpose(lighting%camera%basis), &
                                ray), limit, light%casters, light%tolerance, blocked, leaf, stats%rays, stats%work, &
                                source)
                        else if (present(blocker)) then
                            call lighting%visibility%trace_shadow(world, matmul(transpose(lighting%camera%basis), &
                                ray), limit, light%casters, light%tolerance, blocked, blocker(1 + mod(j - 1, &
                                size(blocker))))
                        else
                            blocked = lighting%visibility%is_blocked(world, matmul(transpose(lighting%camera%basis), &
                                ray), limit, light%casters, light%tolerance)
                        end if
                    end if
                    call contribute(ray, attenuation, light%rgb, blocked, sum_rgb, total)
                end do
                if (n > 0) then
                    if (present(stats)) then
                        call lighting%visibility%trace_shadows(world, rays(:, :n), distance(:n), light%casters, &
                            light%tolerance, hidden(:n), stats%rays, stats%work, source)
                    else
                        call lighting%visibility%trace_shadows(world, rays(:, :n), distance(:n), light%casters, &
                            light%tolerance, hidden(:n))
                    end if
                    do k = 1, n
                        call contribute(direction(:, k), strength(k), light%rgb, hidden(k), sum_rgb, total)
                    end do
                end if
            end associate
        end do
        if (mesh) sum_rgb = 1 - sum_rgb / (3 + total)

    contains

        pure subroutine contribute(dir, factor, color, occluded, sum_rgb, total)
            real(dp), intent(in) :: dir(3), factor, color(3)
            logical, intent(in) :: occluded
            real(dp), intent(inout) :: sum_rgb(3), total
            real(dp) :: weight

            if (mesh) then
                ! Mesh fills are display ink. Preserve their hue and the ambient
                ! contribution instead of applying the material response to them.
                weight = factor * sum(color)
                total = total + weight
                if (occluded) sum_rgb = sum_rgb + weight
                return
            end if
            if (occluded) return
            sum_rgb = sum_rgb + factor * color * varying_light(surface, normal, dir, toward_eye, &
                surface%source_diffuse, surface%source_reflection, 1.0_dp)
        end subroutine contribute
    end subroutine project_light

    pure function mesh_shadow_color(points, rgb, lighting) result(color)
        !! Modulate the existing flat display color at a cell or section centroid.
        real(dp), intent(in) :: points(:, :), rgb(3)
        type(render_context), intent(in) :: lighting
        type(surface_response) :: surface
        real(dp) :: center(3), color(3)
        integer :: i

        color = rgb
        if (lighting%receiver /= 4 .or. size(points, 2) == 0) return
        call prepare_surface(lighting, surface, points)
        if (.not. surface%shadows) return
        center = 0
        do i = 1, size(points, 2)
            if (lighting%camera%distance > 0) then
                center = center + view_position(lighting%camera, points(:, i))
            else
                center = center + points(:, i)
            end if
        end do
        center = center / size(points, 2)
        call project_light(surface%surface_terms, view, center, lighting, view, surface%indices, 4, color)
        color = linear_to_srgb(srgb_to_linear(rgb) * color)
    end function mesh_shadow_color

    pure function environment_light(surface, normal, lighting, toward_eye) result(rgb)
        type(surface_terms), intent(in) :: surface
        real(dp), intent(in) :: normal(3), toward_eye(3)
        type(render_context), intent(in) :: lighting
        real(dp) :: rgb(3), world(3), reflectance(3), nv, coat

        rgb = 0
        nv = max(0.0_dp, min(1.0_dp, dot_product(normal, toward_eye)))
        coat = surface%coat * (0.04_dp + 0.96_dp * (1 - nv)**5)
        associate (sky => lighting%environment, basis => lighting%camera%basis)
            if (sky%settings%diffuse) then
                world = matmul(transpose(basis), normal)
                rgb = surface%source_diffuse * sky%irradiance(world)
            end if
            if (sky%settings%specular) then
                if (surface%detailed) rgb = rgb * (1 - (1 - nv)**5)
                world = matmul(transpose(basis), 2 * nv * normal - toward_eye)
                reflectance = surface%source_reflection
                reflectance = reflectance + max(0.0_dp, 1 - surface%roughness - reflectance) * (1 - nv)**5
                rgb = rgb + reflectance * sky%reflection(world, surface%roughness)
                if (coat > 0) rgb = (1 - coat) * rgb + coat * sky%reflection(world, 0.2_dp)
            else if (coat > 0) then
                rgb = (1 - coat) * rgb
            end if
        end associate
    end function environment_light

    pure subroutine surface_color(surface, normal, vertex, lighting, toward_eye, rgb, indices, emission, ray_kind, &
        blocker, path, stats, source)
        type(diffuse_path), optional, intent(in) :: path
        type(visibility_hit), optional, intent(in) :: source
        type(trace_counts), optional, intent(inout) :: stats
        real(dp), intent(out) :: rgb(3)
        integer, optional, intent(inout) :: blocker(:)
        ! Secondary hits use their own caster mask and stay in linear radiance.
        integer, optional, intent(in) :: ray_kind
        integer :: receiver
        integer, optional, intent(in) :: indices(:)
        real(dp), optional, intent(in) :: emission(3)
        real(dp), intent(in) :: toward_eye(3)
        type(surface_terms), intent(in) :: surface
        real(dp), intent(in) :: normal(3), vertex(3)
        type(render_context), intent(in) :: lighting
        real(dp) :: key(3), fill(3), direct(3)

        if (surface%point) then
            key = point_key(surface, normal, vertex, lighting, toward_eye)
        else if (lighting%camera%distance > 0 .or. surface%detailed) then
            key = varying_light(surface, normal, surface%direction, toward_eye, surface%key_diffuse, &
                surface%key_reflection, lighting%intensity)
        else
            key = direct_light(surface, normal, surface%direction, surface%halfway, surface%key_diffuse, &
                surface%key_reflection, normal(3))
        end if
        if (lighting%camera%distance > 0 .or. surface%detailed) then
            fill = varying_light(surface, normal, fill_dir, toward_eye, surface%fill_diffuse, surface%fill_reflection, &
                1.0_dp)
        else
            fill = direct_light(surface, normal, fill_dir, fill_half, surface%fill_diffuse, surface%fill_reflection, &
                normal(3))
        end if
        rgb = surface%ambient + key + 0.325_dp * fill
        if (surface%count > 0) then
            receiver = lighting%receiver
            if (present(ray_kind)) receiver = ray_kind
            call project_light(surface, normal, vertex, lighting, toward_eye, indices, receiver, direct, blocker, &
                path, stats, source)
            rgb = rgb + direct
        end if
        if (surface%sky_light) rgb = rgb + environment_light(surface, normal, lighting, toward_eye)
        if (present(emission)) rgb = rgb + emission
        if (.not. present(ray_kind) .and. .not. lighting%hdr) rgb = encode_display(surface%gain * rgb, 1.0_dp, &
            transfer_srgb)
    end subroutine surface_color

    pure function lit_vertex(points, vertex, column, width, lighting, surface, normals) result(rgb)
        logical, intent(in) :: normals
        real(dp), contiguous, intent(in) :: points(:, :)
        integer, intent(in) :: vertex, column, width
        type(render_context), intent(in) :: lighting
        type(surface_response), intent(in) :: surface
        real(dp), parameter :: halfway(3) = [-0.204_dp, -0.241_dp, 0.948_dp]
        real(dp) :: a(3), b(3), normal(3), length, light, gloss, color(3)
        real(dp) :: rgb(3), position(3), toward_eye(3), h(3)
        integer :: fa, fb, sa, sb

        fa = merge(1, 0, column > 0)
        fb = merge(1, 0, column < width - 1)
        sa = merge(width, 0, vertex > width)
        sb = merge(width, 0, vertex <= size(points, 2) - width)
        toward_eye = view
        h = halfway
        if (lighting%camera%distance > 0) then
            associate (cam => lighting%camera)
                position = view_position(cam, points(:, vertex))
                a = view_position(cam, points(:, vertex + fb)) - view_position(cam, points(:, vertex - fa))
                b = view_position(cam, points(:, vertex + sb)) - view_position(cam, points(:, vertex - sa))
                toward_eye = [0.0_dp, 0.0_dp, cam%distance] - position
                length = norm2(toward_eye)
                if (length > tiny(length)) toward_eye = toward_eye / length
                h = view_half(key_dir, toward_eye)
            end associate
        else
            position = points(:, vertex)
            a = points(1:3, vertex + fb) - points(1:3, vertex - fa)
            b = points(1:3, vertex + sb) - points(1:3, vertex - sa)
            a(:2) = a(:2) / lighting%pixels_per_unit
            b(:2) = b(:2) / lighting%pixels_per_unit
        end if
        normal = [a(2) * b(3) - a(3) * b(2), a(3) * b(1) - a(1) * b(3), a(1) * b(2) - a(2) * b(1)]
        ! Avoid repeated rescaling of ordinary normals. Retain the scaled
        ! norm where squaring could underflow or overflow.
        length = maxval(abs(normal))
        if (length > sqrt(tiny(length)) .and. length < sqrt(huge(length) / 3)) then
            length = sqrt(dot_product(normal, normal))
        else if (length > 0) then
            length = norm2(normal)
        end if
        if (length > tiny(1.0_dp)) then
            if (lighting%camera%distance > 0) then
                normal = sign(1.0_dp, dot_product(toward_eye, normal)) * normal / length
            else
                ! Preserve the sign of a zero Z component at orthographic silhouettes.
                normal = sign(1.0_dp, normal(3)) * normal / length
            end if
        else
            normal = [0.0_dp, 0.0_dp, 1.0_dp]
        end if
        if (normals) then
            rgb = normal
            return
        end if
        if (surface%active) then
            call surface_color(surface%surface_terms, normal, position, lighting, toward_eye, color, surface%indices)
        else
            light = 0.56_dp + 0.40_dp * max(0.0_dp, dot_product(normal, main_light)) + 0.13_dp * max(0.0_dp, &
                dot_product(normal, fill_light))
            gloss = 24.0_dp * max(0.0_dp, dot_product(normal, h))**16
            color = min(255.0_dp, light * lighting%base + gloss)
        end if
        rgb = color
        if (.not. lighting%hdr) rgb = (1.0_dp - lighting%amount) * color + lighting%amount * lighting%tint
    end function lit_vertex

    pure real(dp) function ray_tolerance(camera, origin) result(tolerance)
        type(viewport_camera), intent(in) :: camera
        real(dp), intent(in) :: origin(3)

        ! The projection round trip can lose several ulps of the camera-relative
        ! coordinates even on a face lying exactly on a world coordinate plane.
        tolerance = 32 * epsilon(1.0_dp) * maxval(abs(origin - camera%center))
    end function ray_tolerance

    pure subroutine initialize_path(self, settings, pixel, pass, strata)
        class(diffuse_path), intent(inout) :: self
        class(render_settings), intent(in) :: settings
        integer, intent(in) :: pixel, pass
        integer, optional, intent(in) :: strata
        ! Scramble absolute pixel and pass identifiers, never a worker or tile ID.
        self%state = modulo(pixel * 73856093_int64 + pass * 19349663_int64 + settings%seed * 83492791_int64, &
            2147483646_int64)
        self%state = 1 + modulo(self%state * self%state, 2147483646_int64)
        if (settings%area_budget > 0 .or. settings%stratified) then
            self%key = modulo(pixel * 49979687_int64 + settings%seed * 982451653_int64 + 14107, 2147483647_int64)
            ! Pilot draws occupy a separate scrambling domain. Their offsets
            ! must not determine either the retained strata or the light shift.
            if (pass > settings%samples) self%key = modulo(self%key + 1301081_int64, 2147483647_int64)
            self%key = modulo(self%key * self%key, 2147483647_int64)
            self%area_budget = settings%area_budget
            self%sample = pass - 1
            if (pass > settings%samples) self%sample = self%sample - settings%samples
            if (settings%stratified) then
                self%strata = settings%samples
                if (present(strata)) self%strata = strata
            end if
        end if
        self%remaining = settings%bounces
        self%occlusion = settings%occlusion
    end subroutine initialize_path

    ! Reproduce a specific one-based camera sample independently of tile order.
    pure subroutine sample_pair(self, index, uv, pixel)
        class(render_settings), intent(in) :: self
        integer, intent(in) :: index
        real(dp), intent(out) :: uv(2)
        integer, optional, intent(in) :: pixel
        type(diffuse_path) :: path
        integer :: point

        point = 1
        if (present(pixel)) point = pixel
        call path%initialize(self, point, index)
        uv = 0.5_dp
        if (self%samples > 1) call path%uniform(uv)
    end subroutine sample_pair

    ! An explicit sample enables the same path transport as image sampling.
    ! Without it a visibility probe follows specular and transmission rays only.
    pure recursive subroutine trace(self, origin, ray, depth, images, rgb, unsupported, sample, stats)
        class(render_context), intent(in) :: self
        real(dp), intent(in) :: origin(3), ray(3)
        integer, intent(in) :: depth
        type(raster_texture), optional, intent(in) :: images(:)
        real(dp), intent(out) :: rgb(3)
        logical, intent(inout) :: unsupported
        integer, optional, intent(in) :: sample
        type(trace_counts), optional, intent(inout) :: stats
        type(diffuse_path) :: path
        type(trace_counts), allocatable :: local
        integer :: status
        logical :: ready
        integer(int64) :: previous

        if (self%visibility%direct_count() > 0) then
            if (.not. present(stats)) then
                ! A standalone probe needs the same scratch as a batch query.
                allocate(local, stat = status)
                if (status == 0) then
                    call self%trace(origin, ray, depth, images, rgb, unsupported, sample, local)
                else
                    unsupported = .true.
                    rgb = 0
                end if
                return
            end if
            call self%visibility%reserve(stats%work, ready)
            if (.not. ready) then
                unsupported = .true.
                rgb = 0
                return
            end if
        end if
        if (present(stats)) previous = stats%rays%unresolved
        if (present(sample)) then
            call path%initialize(self, 1, sample)
            call follow_ray(self, origin, ray, depth, images, rgb, unsupported, path, stats)
        else
            call follow_ray(self, origin, ray, depth, images, rgb, unsupported, stats = stats)
        end if
        if (present(stats)) then
            if (stats%rays%unresolved /= previous) unsupported = .true.
        end if
    end subroutine trace

    pure subroutine uniform(self, pair)
        !! Independent per-path state. Use wide products so no integer overflow
        !! or shared random stream depends on compiler, tile order or threads.
        class(diffuse_path), intent(inout) :: self
        real(dp), intent(out) :: pair(2)
        integer :: i
        integer(int64) :: permutation, step, slot, a, b, r
        integer :: side, major, minor

        side = 0
        if (self%strata > 1) side = int(sqrt(real(self%strata, dp)))
        do i = 1, 2
            self%state = modulo(48271_int64 * self%state, 2147483647_int64)
            pair(i) = real(self%state, dp) / 2147483647.0_dp
            if (self%strata > 1) then
                ! One jittered draw in each stratum per dimension. Use a
                ! separate deterministic rotation and coprime stride.
                self%dimension = self%dimension + 1
                permutation = modulo(self%key + 65537_int64 * self%dimension, 2147483647_int64)
                permutation = modulo(permutation * permutation, 2147483647_int64)
                if (side * side == self%strata) then
                    ! On a square budget, visit each 2D cell once as well as
                    ! each marginal stratum. Cyclic shifts within each row
                    ! or column preserve both bijections.
                    major = mod(self%sample, side)
                    minor = self%sample / side
                    if (i == 2) then
                        major = mod(major + minor, side)
                        minor = mod(self%sample, side)
                    end if
                    slot = mod(major + permutation, int(side, int64)) * side + mod(minor + permutation / side, &
                        int(side, int64))
                else
                    step = 1 + modulo(permutation / 97, int(self%strata - 1, int64))
                    do
                        a = self%strata
                        b = step
                        do while (b > 0)
                            r = mod(a, b)
                            a = b
                            b = r
                        end do
                        if (a == 1) exit
                        step = step + 1
                    end do
                    slot = modulo(permutation + step * self%sample, int(self%strata, int64))
                end if
                pair(i) = (real(slot, dp) + pair(i)) / self%strata
            end if
        end do
    end subroutine uniform

    pure function primary_background(light, ray) result(rgb)
        type(render_context), intent(in) :: light
        real(dp), intent(in) :: ray(3)
        real(dp) :: rgb(3)

        rgb = srgb_to_linear([12.0_dp, 20.0_dp, 30.0_dp])
        if (.not. associated(light%environment)) return
        associate (sky => light%environment)
            if (sky%settings%enabled .and. sky%settings%background) rgb = sky%sky(ray)
        end associate
    end function primary_background

    pure subroutine shade_fragment(shading, uv, projected, surface, lighting, frame, pattern, texels, data, rgb, &
        opacity, images, unsupported, blocker, stats)
        type(trace_counts), optional, intent(inout) :: stats
        integer, intent(inout) :: blocker(:)
        type(raster_texture), optional, intent(in) :: images(:)
        logical, intent(inout) :: unsupported
        real(dp) :: origin(3), ray(3), axis(3), limit
        logical :: issue
        type(detail_frame), intent(in) :: frame
        type(texture_quad), optional, intent(in) :: pattern
        integer(int32), optional, contiguous, intent(in) :: texels(:, :), data(:, :)
        real(dp), intent(out) :: rgb(3), opacity
        type(surface_terms) :: sample
        real(dp) :: albedo(3), emission(3)
        type(quad_shading), intent(in) :: shading
        real(dp), intent(in) :: uv(2), projected(3)
        type(surface_response), intent(in) :: surface
        type(render_context), intent(in) :: lighting
        real(dp) :: normal(3), position(3), toward_eye(3), length

        normal = interpolate_shading(shading, uv)
        length = norm2(normal)
        toward_eye = view
        position = projected
        if (lighting%camera%distance > 0) then
            position = view_position(lighting%camera, projected)
            toward_eye = [0.0_dp, 0.0_dp, lighting%camera%distance] - position
            toward_eye = toward_eye / norm2(toward_eye)
        end if
        if (length > tiny(length)) then
            normal = normal / length
        else
            normal = toward_eye
        end if
        opacity = 1
        if (surface%detailed) then
            sample = surface%surface_terms
            call lighting%detail%sample(frame, uv, normal, sample%tangent, sample%roughness, sample%metallic, opacity, &
                emission, albedo, pattern, texels, data)
            if (opacity <= 0) then
                rgb = 0
                return
            end if
            sample%base = sample%base * albedo
            call set_reflectance(sample, lighting%display_key, .true., lighting%detail%specular)
            if (lighting%detail%uses_rays() .and. associated(lighting%scene) .and. associated(lighting%visibility)) then
                call surface_color(sample, normal, position, lighting, toward_eye, rgb, surface%indices, &
                    ray_kind = lighting%receiver, blocker = blocker, stats = stats)
                origin = unproject_vertex(lighting%camera, projected)
                ray = -matmul(transpose(lighting%camera%basis), toward_eye)
                axis = matmul(transpose(lighting%camera%basis), normal)
                issue = .false.
                call trace_boundary(lighting, lighting%detail, origin, ray, axis, lighting%receiver, lighting%object, &
                    lighting%detail%ray_depth, images, rgb, issue, stats)
                if (issue .and. .not. unsupported) then
                    ! Bands can shade the back of a closed volume before the front
                    ! writes depth. Report only unresolved paths visible to the eye.
                    limit = huge(1.0_dp)
                    if (lighting%camera%distance > 0) limit = (lighting%camera%distance - position(3)) / toward_eye(3)
                    unsupported = .not. lighting%visibility%is_blocked(origin, -ray, limit, 7, &
                        ray_tolerance(lighting%camera, origin))
                end if
                rgb = rgb + emission
                if (.not. lighting%hdr) rgb = encode_display(sample%gain * rgb, 1.0_dp, transfer_srgb)
            else
                call surface_color(sample, normal, position, lighting, toward_eye, rgb, surface%indices, emission, &
                    blocker = blocker, stats = stats)
            end if
        else
            call surface_color(surface%surface_terms, normal, position, lighting, toward_eye, rgb, surface%indices, &
                blocker = blocker, stats = stats)
        end if
        if (.not. lighting%hdr) rgb = (1 - lighting%amount) * rgb + lighting%amount * lighting%tint
    end subroutine shade_fragment

    pure real(dp) function projected_face_light(points, vertices, scale, camera) result(light)
        type(viewport_camera), intent(in), optional :: camera
        real(dp), intent(in) :: points(:, :), scale
        integer, intent(in) :: vertices(4)
        real(dp) :: a(3), b(3), normal(3), length

        logical :: perspective

        perspective = .false.
        if (present(camera)) perspective = camera%distance > 0
        if (perspective) then
            a = view_position(camera, points(:, vertices(2))) - view_position(camera, points(:, vertices(1)))
            b = view_position(camera, points(:, vertices(4))) - view_position(camera, points(:, vertices(1)))
        else
            a = points(:, vertices(2)) - points(:, vertices(1))
            b = points(:, vertices(4)) - points(:, vertices(1))
            a(:2) = a(:2) / scale
            b(:2) = b(:2) / scale
        end if
        normal = [a(2) * b(3) - a(3) * b(2), a(3) * b(1) - a(1) * b(3), a(1) * b(2) - a(2) * b(1)]
        length = norm2(normal)
        light = 0.0_dp
        if (length > tiny(1.0_dp)) light = abs(dot_product(normal / length, [-0.35_dp, -0.45_dp, 0.82_dp]))
    end function projected_face_light

    pure function interpolate_shading(shading, uv) result(rgb)
        type(quad_shading), intent(in) :: shading
        real(dp), intent(in) :: uv(2)
        real(dp) :: rgb(3)

        rgb = shading%base + uv(1) * shading%u + uv(2) * (shading%v + uv(1) * shading%uv)
    end function interpolate_shading
end module forcad_render_shading

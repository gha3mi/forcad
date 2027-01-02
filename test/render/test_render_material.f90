module test_render_material
    use, intrinsic :: iso_fortran_env, only: dp => real64, int32
    use forcad_render, only: default_mapping, default_raster, raster_t => raster, empty_scene, surface_sample, &
        scene_t => scene, render_context, material_t => material, texture_t => texture, &
        texture_mapping_t => texture_mapping, projection_planar, projection_box, projection_triplanar, &
        projection_uvw, camera_t => camera, default_camera, transfer_linear, render_quad_t => render_quad, &
        ray_hit_t => ray_hit, environment_t => environment
    use forunittest, only: unit_tests
    use test_render_fixtures, only: check_result, unit_grid

    implicit none(type, external)
    private
    public :: run_material_tests

    integer, parameter, public :: material_checks = 42
    character(*), parameter :: group = 'render_material'

contains

    subroutine run_material_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        call check_surface_material(ut, ti)
        call check_surface_detail(ut, ti)
        call check_optics(ut, ti)
        call check_ray_optics(ut, ti)
        call check_scene_rays(ut, ti)
    end subroutine run_material_tests

    subroutine check_surface_material(ut, ti)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(dp), parameter :: zero = 0.0_dp, one = 1.0_dp, half = 0.5_dp, tol = 1.0e-9_dp
        real(dp), parameter :: base(3) = [real(dp) :: 0, 5, 200], tint(3) = [real(dp) :: 90, 60, 30]
        real(dp) :: grid(3, 4), cad(3), key(3), normal(3)
        real(dp), allocatable :: colors(:, :), metal(:, :), matte(:, :)
        logical :: ok

        grid = unit_grid
        call default_raster%shade_grid_colors(grid, [2, 2], &
            render_context(base = base, tint = tint, amount = zero), colors)
        cad = (0.56_dp+0.40_dp*0.808_dp+0.13_dp*0.54_dp)*base+24*0.948_dp**16
        call check_result(ut, ti, group, 'An unassigned surface keeps the original CAD lighting', &
            maxval(abs(colors-spread(cad, 2, 4))) < tol)

        ! Low and high sRGB channels exercise both transfer function branches.
        call default_raster%shade_grid_colors(grid, [2, 2], &
            render_context(base = base, tint = tint, amount = zero, metallic = one), metal)
        call default_raster%shade_grid_colors(grid, [2, 2], &
            render_context(base = base, tint = tint, amount = zero, roughness = half), colors)
        ok = maxval(abs(metal(:, 1)-[0.005434844115_dp, 4.514159218689_dp, 158.180127528826_dp])) < tol
        ok = ok .and. maxval(abs(colors(:, 1)-[52.416303910594_dp, 53.693751334137_dp, 172.072338729378_dp])) < tol
        call check_result(ut, ti, group, 'Metal and dielectric response use independent linear channels', ok)

        call default_raster%shade_grid_colors(grid, [2, 2], &
            render_context(base = base, tint = tint, amount = half, metallic = one, roughness = half), colors)
        call check_result(ut, ti, group, 'Selection tint follows material shading in display space', &
            maxval(abs(colors-half*(metal+spread(tint, 2, 4)))) < tol)

        ! Aim the normal at the key light half vector, where a mirror lobe peaks.
        key = [-0.38_dp, -0.45_dp, 0.808_dp]
        normal = key/norm2(key)+[zero, zero, one]
        grid(3, :) = -(grid(1, :)*normal(1)+grid(2, :)*normal(2))/normal(3)
        call default_raster%shade_grid_colors(grid, [2, 2], &
            render_context(base = base, tint = tint, amount = zero, metallic = one, roughness = zero), metal)
        call default_raster%shade_grid_colors(grid, [2, 2], &
            render_context(base = base, tint = tint, amount = zero, metallic = one, roughness = one), matte)
        ok = all(ieee_is_finite(metal)) .and. minval(metal) >= zero .and. maxval(metal) <= 255
        call check_result(ut, ti, group, 'Polished surface has a bounded, brighter mirror highlight', &
            ok .and. all(metal(3, :) > matte(3, :)))

        grid = zero
        call default_raster%shade_grid_colors(grid, [2, 2], &
            render_context(base = base, tint = tint, amount = zero, metallic = zero, roughness = zero), colors)
        ok = all(ieee_is_finite(colors)) .and. minval(colors) >= zero .and. maxval(colors) <= 255
        call check_result(ut, ti, group, 'Degenerate grid normals keep material shading finite', ok)
    end subroutine check_surface_material

    subroutine check_surface_detail(ut, ti)
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
        type(surface_sample) :: lookups(2)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(material_t) :: detail, other
        type(texture_t) :: image(1)
        type(texture_mapping_t) :: mapping
        type(camera_t) :: camera
        real(dp), parameter :: mid(2) = [0.5_dp, 0.5_dp], tol = 1.0e-12_dp
        real(dp), parameter :: face(3, 4) = reshape([0, 0, 0, 4, 0, 0, 4, 4, 0, 0, 4, 0], [3, 4])
        real(dp) :: base(3), normal(3), tangent(3), roughness, metallic, opacity, emission(3), albedo(3)
        real(dp) :: world(3, 6), points(3, 6), expected(3), saved(3)
        integer :: status, level, i
        logical :: ok, base_levels

        base_levels = .true.
        ok = detail%is_valid() .and. .not. detail%is_active() .and. detail%matches(other)
        other%strength(1) = 100
        ok = ok .and. other%is_valid() .and. .not. other%is_active() .and. .not. detail%matches(other)
        other%albedo = .false.
        ok = ok .and. other%is_active()
        other = material_t(specular = 0.0_dp, anisotropy = 1.0_dp, clearcoat = 1.0_dp)
        call check_result(ut, ti, group, 'Inactive map strengths persist and optical limits enable shading', &
            ok .and. other%is_valid() .and. other%is_active())

        other = material_t(channel = [4, 3, 2, 5, 1, 5])
        ok = other%is_valid() .and. other%is_active()
        other%channel(6) = 1
        ok = ok .and. .not. other%is_valid()
        other%channel = [5, 0, 0, 0, 0, 0]
        ok = ok .and. .not. other%is_valid()
        other%channel = [0, 0, 0, 6, 0, 0]
        ok = ok .and. .not. other%is_valid()
        other = material_t(specular = -1.0_dp)
        ok = ok .and. .not. other%is_valid()
        other = material_t(clearcoat = 1.1_dp)
        ok = ok .and. .not. other%is_valid()
        other = material_t()
        other%strength(2) = 101
        ok = ok .and. .not. other%is_valid()
        other%strength(2) = ieee_value(0.0_dp, ieee_quiet_nan)
        call check_result(ut, ti, group, 'Invalid detail channels, scales and optical values fail', &
            ok .and. .not. other%is_valid())

        base = [0, 0, 1]
        image(1)%pixels = reshape([int(z'4080C0', int32)], [1, 1])
        call image(1)%prepare()
        detail = material_t(channel = [1, 2, 3, 5, 0, 0], albedo = .false.)
        detail%strength(:4) = [2, 1, 2, 4]
        call sample_at(face, mid)
        ok = abs(roughness-128.0_dp/255) < tol .and. abs(metallic-roughness) < tol .and. opacity == 1 .and. all(albedo == 1)
        call check_result(ut, ti, group, 'RGB maps control finish, opacity and high emission', &
            ok .and. maxval(abs(emission-[256, 512, 768]/255.0_dp)) < tol)

        detail = material_t(channel = [0, 0, 0, 4, 0, 0])
        call sample_at(face, mid)
        expected = dot_product([0.2126_dp, 0.7152_dp, 0.0722_dp], [64, 128, 192]/255.0_dp)
        ok = maxval(abs(emission-expected)) < tol .and. abs(albedo(2)-default_mapping%srgb_to_linear(128.0_dp)) < tol
        call check_result(ut, ti, group, 'Luminance reads data while albedo decodes sRGB', &
            ok .and. roughness == 0.75_dp .and. metallic == 0.25_dp)

        image(1)%pixels = reshape([0, 16777215, 16777215, 0], [2, 2])
        call image(1)%prepare()
        ok = .not. allocated(image(1)%mips(1)%data)
        call image(1)%prepare_data(status)
        ok = ok .and. status == 0
        call image(1)%prepare_data(status)
        ok = ok .and. status == 0
        detail = material_t(channel = [1, 0, 0, 0, 0, 0])
        call lookups(1)%binding%bind(1, mapping, [2, 2])
        call lookups(1)%binding%map_quad(image, face, 1, 4, lookups(1)%pattern, level)
        normal = base
        call default_mapping%prepare_detail(lookups(1)%tangent, face, camera)
        associate (mip => image(1)%mips(1))
            call detail%sample(lookups(1)%tangent, mid, normal, tangent, roughness, metallic, opacity, emission, albedo, &
                lookups(1)%pattern, mip%pixels, mip%data)
        end associate
        ok = ok .and. level == 1 .and. abs(roughness-128.0_dp/255) < tol .and. &
            abs(albedo(1)-default_mapping%srgb_to_linear(188.0_dp)) < tol
        image(1)%pixels = reshape([0, 255, 0], [3, 1])
        call image(1)%prepare()
        call image(1)%prepare_data()
        call check_result(ut, ti, group, 'Numeric mips average even and odd footprints independently', &
            ok .and. all(image(1)%mips(2)%data == 85))

        image(1)%pixels = reshape([default_mapping%grayscale(0.5_dp)], [1, 1])
        call image(1)%prepare()
        call sample_at(face, mid, field = .true.)
        call check_result(ut, ti, group, 'Baked scalar fields recover linear intensities for surface maps', &
            abs(roughness-0.5_dp) < 0.005_dp .and. roughness == albedo(1))

        detail = material_t(channel = [0, 0, 0, 0, 1, 5])
        image(1)%pixels = int(z'8080FF', int32)
        call sample_at(face, mid)
        ok = all(normal == base) .and. all(tangent == [1, 0, 0])
        image(1)%pixels = int(z'FFFFFF', int32)
        detail%strength(6) = 0
        call sample_at(face, mid)
        call check_result(ut, ti, group, 'Flat normals and constant heights preserve the surface', &
            ok .and. all(normal == base))

        detail%strength(6) = 1
        call sample_at(face(:, [2, 1, 4, 3]), mid)
        ok = maxval(abs(normal-[-1, 1, 1]/sqrt(3.0_dp))) < tol .and. abs(dot_product(normal, tangent)) < tol
        call sample_at(face(:, [4, 3, 2, 1]), mid)
        call check_result(ut, ti, group, 'Mirroring either native UV axis flips only its normal component', &
            ok .and. maxval(abs(normal-[1, -1, 1]/sqrt(3.0_dp))) < tol)

        call sample_at(face(:, [1, 1, 3, 4]), 0*mid)
        ok = all(normal == base) .and. abs(norm2(tangent)-1) < tol .and. abs(dot_product(normal, tangent)) < tol
        call sample_at(face(:, [1, 1, 1, 1]), mid)
        call check_result(ut, ti, group, 'Collapsed cells preserve normals and a finite unit tangent', &
            ok .and. all(normal == base) .and. abs(norm2(tangent)-1) < tol)

        image(1)%pixels = reshape([255, 255, 0, 0], [2, 2])
        call image(1)%prepare()
        detail = material_t(channel = [0, 0, 0, 0, 3, 0])
        detail%strength(5) = 0.5_dp
        call sample_at(face, mid)
        ok = maxval(abs(normal-[0, -1, 1]/sqrt(2.0_dp))) < tol
        mapping%angle = acos(-1.0_dp)/2
        call sample_at(face, mid)
        call check_result(ut, ti, group, 'Height slopes follow upward V and rotate with the texture axes', &
            ok .and. maxval(abs(normal-[1, 0, 1]/sqrt(2.0_dp))) < tol)

        ! Adjacent faces with swapped and reversed directions meet along X=4.
        ! The rotated view gives their far corners different perspective weights.
        image(1)%pixels = reshape([int(z'FF80FF', int32)], [1, 1])
        call image(1)%prepare()
        detail = material_t(channel = [0, 0, 0, 0, 0, 5])
        world(:, :4) = face
        world(:, 5:6) = face(:, 2:3)
        world(1, 5:6) = 8
        camera%basis = reshape([3, 0, -4, 0, -5, 0, 4, 0, 3], [3, 3])/5.0_dp
        camera%screen = [320, 240]
        camera%scale = 50
        camera%distance = 10
        camera%near = 0.01_dp
        call camera%project_points(world, points)
        base = camera%basis(:, 3)
        expected = (base+camera%basis(:, 1))/sqrt(2.0_dp)
        ok = .true.
        do i = projection_planar, projection_triplanar
            if (i /= projection_planar .and. i /= projection_box .and. i /= projection_triplanar) cycle
            mapping = texture_mapping_t(projection = i)
            call sample_at(points(:, :4), [1.0_dp, 0.25_dp])
            saved = normal
            call sample_at(points(:, [3, 2, 5, 6]), [0.75_dp, 0.0_dp])
            ok = ok .and. maxval(abs(saved-normal)) < tol .and. maxval(abs(normal-expected)) < tol
        end do
        call check_result(ut, ti, group, 'Projected normals agree at swapped joins in perspective', ok)

        camera = default_camera
        base = [0, 0, 1]
        mapping = texture_mapping_t(projection = projection_uvw, repeat = .false.)
        image(1)%pixels = reshape([(255, i = 1, 24)], [12, 2])
        image(1)%pixels(9:10, :) = 0
        call image(1)%prepare()
        detail = material_t(channel = [0, 0, 0, 0, 3, 0])
        call sample_at(face, [1.0_dp, 0.5_dp], field = .true.)
        call check_result(ut, ti, group, 'UVW height gradients never cross into the adjacent atlas face', &
            all(normal == base))

        call check_result(ut, ti, group, 'All detail samples use the base level', &
            base_levels)

    contains
        subroutine sample_at(quad, uv, field)
            real(dp), intent(in) :: quad(3, 4), uv(2)
            logical, intent(in), optional :: field

            call lookups(1)%binding%bind(1, mapping, [2, 2], camera = camera, field = field)
            call lookups(1)%binding%map_quad(image, quad, 1, 1, lookups(1)%pattern, level)
            base_levels = base_levels .and. level == 0
            call default_mapping%prepare_detail(lookups(1)%tangent, quad, camera)
            normal = base
            roughness = 0.75_dp
            metallic = 0.25_dp
            call detail%sample(lookups(1)%tangent, uv, normal, tangent, roughness, metallic, opacity, emission, albedo, &
                lookups(1)%pattern, image(1)%pixels)
        end subroutine sample_at
    end subroutine check_surface_detail

    subroutine check_optics(ut, ti)
        type(surface_sample) :: lookups(2)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(material_t), target :: detail
        type(render_context) :: lighting
        type(raster_t) :: buffer
        type(texture_t) :: image(1)
        real(dp), parameter :: one = 1.0_dp, zero = 0.0_dp, white(3) = [255, 255, 255]*one
        real(dp) :: grid(3, 4), axis(3), energy(3), t, mu, r, phi, base, x, y, peak
        integer(int32) :: pixel(1)
        integer :: i, j, k
        logical :: ok
        integer, parameter :: rings = 64, sectors = 24

        grid = unit_grid
        grid(3, :) = 2
        lighting = render_context(pixels_per_unit = one, base = white, tint = white, amount = zero, metallic = zero, &
            roughness = 0.5_dp, detail = detail)
        lighting%hdr = .true.
        lighting%compression = one
        lighting%transfer = transfer_linear
        axis = [zero, zero, one]
        ! Integrate the key alone under unit white illumination. The raster
        ! absorbs 1/pi. A quadratic elevation grid resolves the clearcoat peak.
        do k = 1, 3
            detail = material_t(albedo = .false.)
            if (k == 2) detail%anisotropy = 0.9_dp
            if (k == 3) detail%clearcoat = one
            lighting%metallic = merge(one, zero, k == 2)
            base = response(axis, zero)
            energy(k) = 0
            do i = 1, rings
                t = (i-0.5_dp)/rings
                mu = 1-t*t
                r = sqrt(1-mu**2)
                do j = 1, sectors
                    phi = (j-0.5_dp)*2*acos(-one)/sectors
                    energy(k) = energy(k)+4*t*(response([r*cos(phi), r*sin(phi), mu], one)-base)/(rings*sectors)
                end do
            end do
        end do
        call check_result(ut, ti, group, 'White furnace bounds diffuse, anisotropic and coated energy', &
            all(energy > 0.6_dp .and. energy < 1.02_dp))
        peak = response(axis, one)
        detail%clearcoat = 0
        base = response(axis, one)
        detail%specular = 0
        x = response(axis, one)
        call check_result(ut, ti, group, 'Coat narrows and reduced specular dims dielectric highlights', &
            peak > base .and. base > x)
        lighting%metallic = one
        detail%anisotropy = 0.8_dp
        x = response([0.6_dp, zero, 0.8_dp], one)
        y = response([zero, 0.6_dp, 0.8_dp], one)
        call check_result(ut, ti, group, 'Anisotropy stretches the highlight along the native tangent', &
            x > y)

        allocate(image(1)%pixels(1, 1))
        call image(1)%prepare()
        call lookups(1)%binding%bind(1, texture_mapping_t(), [2, 2])
        detail = material_t(channel = [0, 0, 1, 3, 0, 0], albedo = .false.)
        lighting%base = 0
        image(1)%pixels = 255
        call buffer%initialize(1, 1, sample_count = 4, display = lighting)
        call buffer%draw_grid(grid, 2, lighting = lighting, texture = lookups(1)%binding, images = image)
        call buffer%resolve_row(1, pixel)
        ok = pixel(1) == 0 .and. buffer%depth_at(zero, zero) < zero
        image(1)%pixels = int(z'8000ff')
        call buffer%draw_grid(grid, 2, lighting = lighting, texture = lookups(1)%binding, images = image)
        call buffer%resolve_row(1, pixel)
        call check_result(ut, ti, group, 'Zero opacity preserves depth and half opacity blends emission', &
            ok .and. ibits(pixel(1), 24, 8) == 128 .and. abs(ibits(pixel(1), 0, 8)-64) <= 1)
        image(1)%pixels = int(z'ff0000')
        call buffer%draw_grid(grid, 2, lighting = lighting, texture = lookups(1)%binding, images = image)
        call buffer%resolve_row(1, pixel)
        call check_result(ut, ti, group, 'Opaque grid retains exact depth and occludes prior samples', &
            pixel(1) == int(z'ff000000', int32) .and. buffer%depth_at(zero, zero) == 2)
    contains
        real(dp) function response(direction, intensity)
            real(dp), intent(in) :: direction(3), intensity
            integer :: red

            lighting%direction = direction
            lighting%intensity = intensity
            call buffer%initialize(1, 1, sample_count = 1, display = lighting)
            call buffer%draw_grid(grid, 2, lighting = lighting)
            call buffer%resolve_row(1, pixel)
            red = ibits(pixel(1), 16, 8)
            response = real(red, dp)/max(1, 255-red)
        end function response
    end subroutine check_optics

    subroutine check_ray_optics(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(scene_t) :: scene
        type(render_quad_t), allocatable :: faces(:), next(:)
        type(ray_hit_t) :: hit
        real(dp), parameter :: zero = 0, one = 1, half = 0.5_dp, far = huge(one), tol = 1.0e-12_dp
        real(dp), parameter :: up(3) = [zero, zero, one], tint(3) = [0.25_dp, one, zero]
        real(dp) :: origin(3), ray(3), outgoing(3), fresnel, factor(3)
        logical :: ok, valid, tir
        integer :: i

        ! The common edge at x=0 spans two branches of the index.
        allocate(faces(8))
        do i = 1, size(faces)
            faces(i)%kind = 3
            faces(i)%object = merge(1, 2, i <= 4)
            faces(i)%cell = i
            faces(i)%xyz(1, :) = [0, 1, 1, 0]+i-5
            faces(i)%xyz(2, :) = [0, 0, 1, 1]
            faces(i)%xyz(3, :) = one
        end do
        faces(5)%xyz(3, :) = one+2*epsilon(one)
        faces(6)%xyz(3, :) = [1, 2, 2, 1]
        next = faces
        call scene%build(faces, valid)
        call scene%nearest([-one, half, zero], up, far, 7, zero, hit)
        ok = valid .and. hit%object == 1 .and. .not. hit%ambiguous
        call scene%nearest([zero, half, zero], up, far, 7, zero, hit)
        call check_result(ut, ti, group, 'Smooth seams are unique and coincident volume IDs ambiguous', &
            ok .and. hit%object == 1 .and. hit%ambiguous)
        call scene%nearest([one, half, zero], up, far, 7, zero, hit)
        ok = hit%object == 2 .and. hit%ambiguous
        next(5)%xyz(3, :) = one+1.0e-9_dp
        call scene%refit(next, valid)
        call scene%nearest([zero, half, zero], up, far, 7, zero, hit)
        call check_result(ut, ti, group, 'Opposite normals conflict while thin gaps keep the first face', &
            ok .and. valid .and. hit%object == 1 .and. .not. hit%ambiguous)

        allocate(faces(2))
        faces(1)%object = 1
        faces(1)%xyz(1, :) = [-half, half, half, -half]
        faces(1)%xyz(2, :) = [-half, -half, half, half]
        faces(1)%xyz(3, :) = faces(1)%xyz(1, :)
        faces(2)%object = 2
        faces(2)%xyz(1, :) = -1.0e-6_dp
        faces(2)%xyz(2, :) = faces(1)%xyz(1, :)
        faces(2)%xyz(3, :) = faces(1)%xyz(2, :)
        do i = 1, 2
            faces(i)%xyz = faces(i)%xyz+1.0e6_dp
        end do
        call scene%build(faces, valid)
        origin = 1.0e6_dp+up
        call scene%nearest(origin, -up, far, 7, zero, hit)
        ok = valid .and. hit%object == 1 .and. .not. hit%ambiguous
        origin = origin-hit%distance*up
        ray = -up+2*dot_product(up, hit%normal)*hit%normal
        call scene%nearest(origin, ray, far, 7, zero, hit)
        call check_result(ut, ti, group, 'Translated mirror reflects onto nearby target without self-hit', &
            ok .and. hit%object == 2 .and. abs(hit%distance-1.0e-6_dp) < 1.0e-10_dp)

        call empty_scene%refract_ray(-up, up, one/1.5_dp, outgoing, fresnel, tir)
        ok = .not. tir .and. norm2(outgoing+up) < tol .and. abs(fresnel-0.04_dp) < tol
        ray = [half, zero, -sqrt(3*one)*half]
        call empty_scene%refract_ray(ray, -up, one/1.5_dp, outgoing, fresnel, tir)
        ok = ok .and. .not. tir .and. norm2(outgoing-[one, zero, -sqrt(8*one)]/3) < tol
        call check_result(ut, ti, group, 'Snell and Fresnel agree for both windings and incidence angles', &
            ok .and. abs(fresnel-0.04152262597582155_dp) < tol)
        ray = [sqrt(3*one)*half, zero, -half]
        call empty_scene%refract_ray(ray, up, 1.5_dp, outgoing, fresnel, tir)
        call check_result(ut, ti, group, 'Total internal reflection preserves unit ray and full energy', &
            tir .and. fresnel == one .and. norm2(outgoing-ray-up) < tol)
        ray = [one, zero, zero]
        call empty_scene%refract_ray(ray, up, one, outgoing, fresnel, tir)
        ok = .not. tir .and. fresnel == zero .and. all(outgoing == ray)
        call empty_scene%refract_ray(ray, up, nearest(one, -one), outgoing, fresnel, tir)
        call check_result(ut, ti, group, 'Grazing refraction stays finite near matching indices', &
            ok .and. .not. tir .and. fresnel == one .and. abs(norm2(outgoing)-one) < tol)

        factor = empty_scene%absorption_factor(tint, one, 2*one)
        ok = norm2(factor-[half, one, zero]) < tol
        factor = empty_scene%absorption_factor(tint, 4*one, 2*one)
        call check_result(ut, ti, group, 'Half and double optical depth give square root and squared tint', &
            ok .and. norm2(factor-tint*tint) < tol)
        ok = all(empty_scene%absorption_factor(tint, zero, one) == one) .and. all(empty_scene%absorption_factor(tint, one, &
            zero) == one)
        factor = empty_scene%absorption_factor(tint, far, tiny(one))
        call check_result(ut, ti, group, 'Extreme or disabled absorption keeps clear and black finite', &
            ok .and. all(factor == [zero, one, zero]))
    end subroutine check_ray_optics

    subroutine check_scene_rays(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(scene_t), target :: index
        type(render_quad_t), allocatable :: walls(:)
        type(scene_t), target :: scene
        type(material_t), allocatable, target :: details(:)
        type(scene_t), target :: sky_owner
        type(environment_t) :: settings
        type(material_t), target :: detail
        type(render_context) :: light
        type(raster_t) :: buffer
        type(texture_t) :: images(1)
        real(dp) :: grid(3, 4)
        integer :: color(3), other(3), status
        logical :: ok

        grid = unit_grid
        light%pixels_per_unit = 1
        light%base = 0
        light%tint = 0
        light%amount = 0
        light%hdr = .true.
        light%transfer = transfer_linear
        light%intensity = 0
        light%detail => detail
        light%visibility => index
        light%scene => scene
        light%object = 1
        call scene%prepare_materials([2], [1], ok)
        call scene%set_material(2, 1, 1, light%base, ok, detail = 1, binding = 1)
        settings%enabled = .true.
        settings%background = .true.
        settings%horizon = 1
        settings%ground = 1
        settings%zenith = [0, 0, 1]
        call sky_owner%set_environment(settings, ok)
        light%environment => sky_owner%sky
        detail%reflection = 1
        call render(color)
        call check_result(ut, ti, group, 'Mirror misses return sky radiance with one output transform', &
            ok .and. all(color == [0, 0, 255]))

        call wall(2.0_dp, 2)
        allocate(images(1)%pixels(1, 1), source = int(z'ff0000', int32))
        call images(1)%prepare(status)
        call scene%bind_texture(2, 1, 1, 1, texture_mapping_t(), [2, 2], ok)
        allocate(details(1))
        details(1)%channel(4) = 5
        details(1)%specular = 0
        call scene%take_details(details)
        call render(color)
        call check_result(ut, ti, group, 'A nearby textured emitter replaces the reflected sky', &
            status == 0 .and. all(color == [255, 0, 0]))
        light%hdr = .false.
        call render(color)
        call check_result(ut, ti, group, 'A mirror also resolves a nearby emitter in CAD output', &
            color(1) > 150 .and. maxval(color(2:)) == 0)
        light%hdr = .true.
        allocate(details(1), source = material_t(reflection = 1.0_dp))
        call scene%take_details(details)
        call scene%set_material(2, 1, 1, light%base, ok, detail = 1)
        detail%ray_depth = 1
        call render(color)
        detail%ray_depth = 2
        call render(other)
        call check_result(ut, ti, group, 'The ray budget stops a second mirror at its local finish', &
            maxval(color) < 30 .and. all(other == 255))

        light%receiver = 3
        detail = material_t(transmission = 1.0_dp, ior = 1.0_dp, absorption_distance = 1.0_dp)
        detail%tint = [0.5_dp, 0.25_dp, 1.0_dp]
        call index%clear()
        call render(color)
        call check_result(ut, ti, group, 'Thin sheets transmit without a fictitious absorption path', &
            all(color == 255) .and. .not. buffer%unsupported_boundary)
        detail%boundary = 1
        call render(color)
        call check_result(ut, ti, group, 'Missing exit preserves the finish and flags an open boundary', &
            buffer%unsupported_boundary .and. maxval(color) < 30)
        call wall(1.0_dp, 3)
        call render(color)
        call check_result(ut, ti, group, 'Rear face drawn first does not report a missing exit', &
            .not. buffer%unsupported_boundary)
        ! Tiny reprojection error on a face at the world origin must not
        ! turn the entry itself into an apparently valid exit.
        light%camera%center(3) = 100
        grid(3, :) = -100+8*spacing(100.0_dp)
        call wall(0.0_dp, 3)
        call render(color)
        call check_result(ut, ti, group, 'A closed ray cannot exit through its own rounded entry point', &
            buffer%unsupported_boundary)
        light%camera%center(3) = 0
        grid(3, :) = 0
        call wall(-1.0_dp, 3)
        call render(color)
        call wall(-2.0_dp, 3)
        call render(other)
        call check_result(ut, ti, group, 'Twice the path length squares linear channel transmission', &
            maxval(abs(color-[128, 64, 255])) <= 1 .and. maxval(abs(other-[64, 16, 255])) <= 1 .and. &
                .not. buffer%unsupported_boundary)
        call wall(-1.0_dp, 2)
        call render(color)
        call check_result(ut, ti, group, 'Intervening objects signal unsupported nested media', &
            buffer%unsupported_boundary)
        detail = material_t(ior = 1.0_dp, ray_depth = 1)
        ok = detail%is_valid() .and. .not. detail%is_active()
        detail%ray_depth = 8
        ok = ok .and. detail%is_valid()
        detail%ray_depth = 9
        ok = ok .and. .not. detail%is_valid()
        detail = material_t(ior = 0.99_dp)
        ok = ok .and. .not. detail%is_valid()
        detail = material_t(transmission = 1.01_dp)
        call check_result(ut, ti, group, 'Ray budgets and material properties respect physical limits', &
            ok .and. .not. detail%is_valid())

    contains
        subroutine wall(z, kind)
            real(dp), intent(in) :: z
            integer, intent(in) :: kind
            logical :: ready

            allocate(walls(1))
            walls(1)%kind = kind
            walls(1)%object = 1
            walls(1)%face = 1
            walls(1)%cell = 1
            walls(1)%xyz(1, :) = [-1, 2, 2, -1]
            walls(1)%xyz(2, :) = [-2, -2, 1, 1]
            walls(1)%xyz(3, :) = z
            call index%build(walls, ready)
            if (.not. ready) error stop 'Scene ray test wall could not be indexed'
        end subroutine wall

        subroutine render(rgb)
            integer, intent(out) :: rgb(3)
            integer(int32) :: pixel(1)

            call buffer%initialize(1, 1, sample_count = 4, display = light)
            call buffer%draw_grid(grid, 2, lighting = light, images = images)
            call buffer%resolve_row(1, pixel)
            rgb = ibits(pixel(1), [16, 8, 0], 8)
        end subroutine render

    end subroutine check_scene_rays

end module test_render_material

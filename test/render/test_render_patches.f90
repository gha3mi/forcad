module test_render_patches
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use forcad_core, only: rk, surface, volume, surface_workspace, diagnostic
    use forcad_render, only: scene, ray_hit, render_patch, render_quad, material, render_statistics, render_context, &
        renderer, image, render_settings, light_t => light, texture, texture_mapping, projection_uv, projection_uvw
    use forunittest, only: unit_tests
    use test_render_fixtures, only: check_result

    implicit none(type, external)
    private
    public :: run_patch_tests

    integer, parameter, public :: patch_checks = 26
    character(*), parameter :: group = 'render_patches'
    real(dp), parameter :: tol = max(2.0e-11_dp, 256*real(epsilon(1.0_rk), dp))
    real(dp), parameter :: down(3) = [0, 0, -1], back(3) = [0, -1, 0]
    integer(int64), parameter :: budget = 4000000_int64

contains

    subroutine run_patch_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        call mixed_visibility(ut, ti)
        call boundary_hits(ut, ti)
        call shadow_status(ut, ti)
        call trace_plane(ut, ti)
    end subroutine run_patch_tests

    subroutine mixed_visibility(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        real(dp), parameter :: r = sqrt(0.5_dp), origin(3) = [r, 2.0_dp, 0.25_dp]
        type(surface) :: quarter
        type(render_patch), allocatable :: patches(:)
        type(render_quad), allocatable :: faces(:)
        type(render_quad) :: floor
        type(surface_workspace) :: work
        type(render_statistics) :: totals
        type(scene) :: model, copy
        type(ray_hit) :: hit
        real(rk) :: points(6, 3), weights(6)
        real(dp) :: rays(3, 4)
        integer(int64) :: peak, scratch
        integer :: i
        logical :: ok, blocked(4), standalone(4096)

        ! The middle of a rational quarter cylinder lies on the unit circle.
        points(:, 1) = [1, 1, 0, 1, 1, 0]
        points(:, 2) = [0, 1, 1, 0, 1, 1]
        points(:, 3) = [0, 0, 0, 1, 1, 1]
        weights = 1
        weights([2, 5]) = sqrt(0.5_rk)
        call quarter%define([3, 2], points, weights)
        allocate(patches(1), faces(9))
        call patches(1)%prepare(quarter, 23, ok, member = 4)
        if (.not. ok) return
        floor = render_quad(kind = 4, object = 3, part = 2, face = 1, cell = 12)
        floor%xyz(1, :) = [0, 1, 1, 0]
        floor%xyz(3, :) = [0, 0, 1, 1]
        do i = 1, size(faces)
            faces(i) = floor
            faces(i)%cell = floor%cell+i-1
            faces(i)%xyz(2, :) = 1-i
        end do
        peak = model%storage(size(faces, kind = int64), patches)
        scratch = model%storage(size(faces, kind = int64), patch_count = 1) + patches(1)%bytes(payload_only = .true.)
        call check_result(ut, ti, group, 'Preflight counts each prepared patch descriptor and payload once', &
            scratch == model%storage(9_int64) + patches(1)%bytes() .and. peak > scratch .and. &
            model%storage(9_int64, patches, patch_count = 1) == huge(peak))
        call model%build(faces, ok, patches = patches)
        call check_result(ut, ti, group, 'Mixed BVH owns both buffers and accounts for prepared spans', &
            ok .and. .not. allocated(faces) .and. .not. allocated(patches) .and. model%count() == 10 .and. &
            model%direct_count() == 1 .and. peak >= model%bytes() .and. model%bytes() > model%storage(9_int64))
        if (.not. ok) return
        call model%reserve(work, ok)
        scratch = work%bytes()
        call model%nearest(origin, back, 4.0_dp, 7, 0.0_dp, hit, totals%rays, work)
        call check_result(ut, ti, group, 'Rational hit wins ahead of a mesh with stable original identity', &
            ok .and. hit%direct .and. hit%front .and. hit%kind == 2 .and. hit%object == 23 .and. hit%part == 4 .and. &
            hit%face == 1 .and. abs(hit%distance-(2-r)) < tol .and. .not. hit%unresolved)
        call check_result(ut, ti, group, 'Original parameters and derivatives recover the cylinder frame', &
            maxval(abs(hit%uv-[0.5_dp, 0.25_dp])) < tol .and. maxval(abs(hit%point-[r, r, 0.25_dp])) < tol .and. &
            maxval(abs(hit%normal-[r, r, 0.0_dp])) < tol .and. abs(dot_product(hit%normal, hit%tangent(:, 1))) < tol .and. &
            maxval(abs(hit%tangent(:, 2)+down)) < tol .and. all(hit%xyz == 0))
        call model%nearest(origin, back, 4.0_dp, 4, 0.0_dp, hit, totals%rays, work)
        call check_result(ut, ti, group, 'Mesh-only query preserves native cell IDs and distances', &
            .not. hit%direct .and. hit%kind == 4 .and. hit%part == 2 .and. hit%cell == 12 .and. abs(hit%distance-2) < tol)
        ! Alternate misses and hits on the same read-only scene with no caller scratch.
        !$omp parallel do default(none) shared(model, standalone) num_threads(4)
        do i = 1, size(standalone)
            standalone(i) = model%is_blocked(origin, back, merge(1.0_dp, 1.5_dp, mod(i, 2) == 1), 1, 0.0_dp)
        end do
        !$omp end parallel do
        call check_result(ut, ti, group, 'Concurrent standalone shadow rays keep independent CAD traversal state', &
            .not. any(standalone(1::2)) .and. all(standalone(2::2)))
        rays = spread(back, 2, 4)
        call model%trace_shadows(origin, rays, [1.0_dp, 1.5_dp, 1.0_dp, 2.1_dp], 1, 0.0_dp, blocked, totals%rays, work)
        call check_result(ut, ti, group, 'Finite CAD shadow segments share scratch and respect the mask', &
            all(blocked .eqv. [.false., .true., .false., .true.]) .and. scratch == work%bytes() .and. &
            scratch == model%workspace_bytes() .and. &
            totals%rays%unresolved == 0 .and. totals%rays%hits == 4)
        call check_result(ut, ti, group, 'Outward secondary rays do not hit their own rational cylinder', &
            clear_exterior(model, work))

        call model%move_to(copy)
        call copy%take_faces(faces)
        allocate(patches(1))
        points(:, 2) = points(:, 2)-1
        call quarter%define([3, 2], points, weights)
        call patches(1)%prepare(quarter, 99, ok, member = 4)
        call copy%refit(faces, ok, patches = patches)
        call check_result(ut, ti, group, 'Incompatible refit retains both replacement buffers', &
            .not. ok .and. allocated(faces) .and. allocated(patches))
        if (ok) return
        call patches(1)%prepare(quarter, 23, ok, member = 4)
        call copy%refit(faces, ok, patches = patches)
        call copy%pick(origin, back, 4.0_dp, 0.0_dp, hit, work)
        call check_result(ut, ti, group, 'Moving the cylinder behind the floor exposes the native mesh', &
            ok .and. hit%kind == 4 .and. hit%cell == 12 .and. model%count() == 0)
        floor%xyz(2, :) = -2
        call copy%refit_range(1, [floor], ok)
        call copy%pick(origin, back, 4.0_dp, 0.0_dp, hit)
        call check_result(ut, ti, group, 'Partial mesh refit preserves CAD leaves in the mixed index', &
            ok .and. hit%direct .and. abs(hit%distance-(3-r)) < tol)
    end subroutine mixed_visibility

    logical function clear_exterior(model, work) result(clear)
        type(scene), intent(in) :: model
        type(surface_workspace), intent(inout) :: work
        type(ray_hit) :: source, second
        real(dp) :: rays(3, 4), origin(3), limits(4)
        integer :: i, j
        logical :: blocked(4)

        clear = .false.
        limits = 3
        do i = 1, 128
            origin = [i/144.0_dp, 2.0_dp, 0.25_dp]
            call model%nearest(origin, back, 3.0_dp, 1, 0.0_dp, source, work = work)
            if (.not. source%direct) return
            do j = 1, 4
                rays(:, j) = [0.1_dp*j, 1.0_dp, (j-2.5_dp)/3]
                rays(:, j) = rays(:, j)/norm2(rays(:, j))
                call model%nearest(source%point, rays(:, j), limits(j), 7, 0.0_dp, second, work = work, source = source)
                if (second%kind /= 0 .or. second%unresolved) return
            end do
            call model%trace_shadows(source%point, rays, limits, 7, 0.0_dp, blocked, work = work, source = source)
            if (any(blocked)) return
        end do
        clear = .true.
    end function clear_exterior

    subroutine boundary_hits(ut, ti)
        use forcad_render, only: camera
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume) :: solid
        type(scene), target :: model
        type(ray_hit) :: hit
        type(render_context) :: context
        type(render_statistics) :: stats
        type(camera) :: view
        real(dp), parameter :: origin(3) = [0.25_dp, 2.0_dp, 0.75_dp]
        real(dp) :: rgb(3), previous
        logical :: ok, issue

        call solid%box([1, 1, 1]*1.0_rk, [2, 2, 2])
        call model%build(solid, material(transmission = 1.0_dp, boundary = 1, ior = 1.5_dp), ok)
        call model%nearest(origin, back, 3.0_dp, 2, 0.0_dp, hit)
        call check_result(ut, ti, group, 'Volume sides preserve cyclic face UV, original UVW and outward orientation', &
            ok .and. model%count() == 6 .and. hit%kind == 3 .and. hit%face == 4 .and. hit%front .and. &
            maxval(abs(hit%uv-[0.75_dp, 0.25_dp])) < tol .and. maxval(abs(hit%uvw-[0.25_dp, 1.0_dp, 0.75_dp])) < tol &
            .and. maxval(abs(hit%normal+back)) < tol .and. maxval(abs(hit%tangent(:, 1)+down)) < tol)
        context%visibility => model
        context%scene => model
        issue = .false.
        call context%trace(origin, back, 2, rgb = rgb, unsupported = issue, stats = stats)
        call check_result(ut, ti, group, 'Closed CAD glass follows its exit and reflected and transmitted paths', &
            .not. issue .and. stats%exits == 1 .and. stats%reflected == 1 .and. stats%transmitted == 1 .and. &
            stats%rays%unresolved == 0)
        call model%nearest([0.0_dp, 2.0_dp, 0.75_dp], back, 3.0_dp, 2, 0.0_dp, hit)
        call check_result(ut, ti, group, 'A ray along a CAD wall cannot certify an ordinary crossing', &
            hit%ambiguous .or. hit%unresolved)
        call model%reserve(stats%work, ok)
        if (ok) call view%look_at(origin, [0.25_dp, 0.0_dp, 0.75_dp], -down, ok)
        call model%pick(view, view%screen, hit, work = stats%work)
        call check_result(ut, ti, group, 'Camera pick returns the front CAD face', &
            ok .and. hit%face == 4 .and. hit%front .and. .not. hit%unresolved)
        previous = hit%distance
        call model%pick(view, view%screen, hit, after = previous, work = stats%work)
        call check_result(ut, ti, group, 'Continuing a camera pick skips the previous layer', &
            hit%face == 3 .and. .not. hit%front .and. abs(hit%distance - previous - 1) < tol)
    end subroutine boundary_hits

    subroutine shadow_status(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(scene), target :: model
        type(surface) :: floor, shade
        type(render_patch), allocatable :: patches(:)
        type(render_quad), allocatable :: faces(:)
        type(render_context) :: context
        type(render_statistics) :: stats
        type(light_t) :: lamp
        type(renderer) :: engine
        type(image) :: output
        type(diagnostic) :: warning
        real(dp), parameter :: eye(3) = [0.5_dp, 0.5_dp, 2.0_dp]
        real(dp) :: dark(3), bright(3)
        real(rk) :: points(4, 3)
        logical :: ok, issue

        ! The eye sees only the floor. A diagonal light also sees the
        ! offscreen blocker at x = 2.5, y = 0.5, z = 2.
        points(:, 1) = [0, 1, 0, 1]
        points(:, 2) = [0, 0, 1, 1]
        points(:, 3) = 0
        call floor%define([2, 2], points)
        points(:, 1) = points(:, 1)+2
        points(:, 3) = 2
        call shade%define([2, 2], points)
        allocate(faces(0), patches(2))
        call patches(1)%prepare(floor, 1, ok)
        call patches(2)%prepare(shade, 2, ok)
        call model%build(faces, ok, patches = patches)
        if (.not. ok) return
        call model%prepare_materials([2, 2], [1, 2], ok)
        call model%freeze(ok)
        context%visibility => model
        context%scene => model
        context%sources => model%lights
        context%camera%center = [0.5_dp, 0.5_dp, 0.0_dp]
        context%camera%screen = 0.5_dp
        context%camera%scale = 10
        lamp = light_t(direction = [-1.0_dp, 0.0_dp, -1.0_dp], shadows = .true., intensity = 10.0_dp)
        call model%set_lights([lamp], context%camera, 1.0_dp, ok)
        issue = .false.
        call context%trace(eye, down, 1, rgb = dark, unsupported = issue, stats = stats)
        lamp%casters = 4
        call model%set_lights([lamp], context%camera, 1.0_dp, ok)
        call context%trace(eye, down, 1, rgb = bright, unsupported = issue, stats = stats)
        call check_result(ut, ti, group, 'Offscreen direct occluder casts shadows according to the light mask', &
            ok .and. .not. issue .and. all(bright > dark) .and. stats%rays%shadows == 2)

        ! Rotate the shade into the light ray. The shadow has no isolated
        ! crossing, even though the primary floor intersection is regular.
        points(:, 2) = 0.5_rk
        points(:, 3) = [1, 1, 3, 3]
        call shade%define([2, 2], points)
        allocate(faces(0), patches(2))
        call patches(1)%prepare(floor, 1, ok)
        call patches(2)%prepare(shade, 2, ok)
        call model%refit(faces, ok, patches = patches)
        if (.not. ok) return
        lamp%casters = 1
        call model%set_lights([lamp], context%camera, 1.0_dp, ok)
        call context%trace(eye, down, 1, rgb = bright, unsupported = issue, stats = stats)
        call check_result(ut, ti, group, 'Refitted coplanar shadow is counted and conservatively blocked', &
            issue .and. stats%rays%unresolved == 1 .and. maxval(abs(bright-dark)) < tol)
        call engine%begin(model, context%camera, render_settings(samples = 1, bounces = 0), 1, 1, budget, ok)
        call engine%advance(model, 1, 1, 0.0_dp, ok, warning)
        call engine%handoff(output, ok)
        call check_result(ut, ti, group, 'A direct lighting failure survives image handoff', &
            warning%has_warning() .and. ok .and. output%unsupported .and. output%unresolved == 1)
    end subroutine shadow_status

    subroutine trace_plane(ut, ti)
        use forcad_render, only: camera
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface) :: plane
        type(scene), target :: model, reference
        type(render_quad), allocatable :: faces(:)
        type(ray_hit) :: hit
        type(render_context) :: context
        type(render_settings) :: settings
        type(render_statistics) :: stats
        type(renderer) :: engine
        type(texture_mapping) :: mapping
        type(texture) :: maps(1)
        type(camera) :: lens
        type(image) :: result, expected
        type(diagnostic) :: diagnostic_state
        real(rk) :: points(4, 3)
        real(dp), parameter :: origin(3) = [0.25_dp, 0.75_dp, 2.0_dp]
        real(dp) :: a(3), b(3)
        integer :: projection
        logical :: ok, issue, matches

        points(:, 1) = [0, 1, 0, 1]
        points(:, 2) = [0, 0, 1, 1]
        points(:, 3) = 0
        call plane%define([-2, -2, 2, 2]*1.0_rk, [5, 5, 7, 7]*1.0_rk, points)
        call model%build(plane, material(), ok)
        call model%pick(origin, down, 5.0_dp, 0.0_dp, hit)
        call check_result(ut, ti, group, 'Picking preserves non-unit domains and world derivatives', &
            ok .and. hit%direct .and. maxval(abs(hit%uv-[-1.0_dp, 6.5_dp])) < tol .and. &
            abs(hit%tangent(1, 1)-0.25_dp) < tol .and. abs(hit%tangent(2, 2)-0.5_dp) < tol)
        block
            type(ray_hit) :: other
            real(dp), parameter :: gap = 16*epsilon(1.0_dp)
            real(dp), parameter :: nearby(3) = [0.25_dp, 0.75_dp, gap]
            call model%pick(nearby, down, 1.0_dp, 0.0_dp, other)
            ok = other%direct .and. abs(other%distance-gap) < epsilon(gap)
            hit%object = 2
            call model%nearest(nearby, down, 1.0_dp, 1, 0.0_dp, other, source = hit)
            call check_result(ut, ti, group, 'Source bias preserves nearby picks and distinct thin layers', &
                ok .and. other%direct .and. abs(other%distance-gap) < epsilon(gap))
        end block
        call model%nearest([-1.0_dp, 0.5_dp, 0.0_dp], [1.0_dp, 0.0_dp, 0.0_dp], 4.0_dp, 1, 0.0_dp, hit, stats%rays)
        call check_result(ut, ti, group, 'Coincident segments are reported separately from empty rays', &
            hit%unresolved .and. hit%ambiguous .and. hit%kind == 0 .and. stats%rays%unresolved == 1)

        allocate(faces(1))
        faces(1) = render_quad(object = 1, face = 1, cell = 1)
        faces(1)%xyz = real(transpose(points([1, 2, 4, 3], :)), dp)
        call reference%build(faces, ok)
        call reference%prepare_materials([2], [1], ok)
        maps(1)%pixels = reshape([16711680, 65280, 255, 16777215], [2, 2])
        call maps(1)%prepare()
        matches = .true.
        issue = .false.
        do projection = projection_uv, projection_uvw
            mapping = texture_mapping(projection = projection, repeat = .false.)
            if (projection == projection_uvw) then
                maps(1)%pixels = spread([16711680, 65280, 255, 16777215, 0, 0, 0, 0, 16711680, 65280, 0, 0], 2, 2)
                call maps(1)%prepare()
            else
                mapping%angle = 0.25_dp
                mapping%offset = [0.08_dp, -0.02_dp]
            end if
            call shade(model, a)
            call shade(reference, b)
            matches = matches .and. maxval(abs(a-b)) < tol
        end do
        call check_result(ut, ti, group, 'Direct plane agrees with quad textures across all projection modes', &
            matches .and. .not. issue .and. any(a > 0))
        lens%center = [0.5_dp, 0.5_dp, 0.0_dp]
        lens%screen = 8
        lens%scale = 14
        settings = render_settings(samples = 2, bounces = 1, guides = .true., seed = 41)
        call engine%render(model, lens, result, settings, 16, 16, budget, 2, ok, images = maps)
        if (.not. ok) return
        call engine%render(reference, lens, expected, settings, 16, 16, budget, 1, ok, images = maps)
        if (.not. ok) return
        call check_result(ut, ti, group, 'Parallel primary and diffuse rays match a planar quad reference', &
            result%finished .and. result%unresolved == 0 .and. .not. result%unsupported .and. &
            maxval(abs(result%rgb-expected%rgb)) < max(1.0e-6_dp, tol))
        call engine%begin(model, lens, settings, 16, 16, budget, ok)
        call engine%advance(model, 64, 1, 0.0_dp, ok)
        call engine%cancel()
        call engine%advance(model, 64, 1, 0.0_dp, ok)
        call check_result(ut, ti, group, 'Cancellation stops the next direct packet', &
            .not. ok .and. engine%image%samples_taken == 64)
        call engine%begin(model, lens, settings, 16, 16, 256_int64*settings%bytes_per_pixel(), ok)
        call engine%advance(model, 64, 1, 0.0_dp, ok, diagnostic_state)
        call check_result(ut, ti, group, 'Insufficient CAD scratch is rejected before pixels are committed', &
            .not. ok .and. diagnostic_state%has_error() .and. engine%image%samples_taken == 0)
    contains
        subroutine shade(target, rgb)
            type(scene), target, intent(inout) :: target
            real(dp), intent(out) :: rgb(3)

            call target%set_material(2, 1, 1, [255, 255, 255]*1.0_dp, ok, binding = 1)
            call target%bind_texture(2, 1, 1, 1, mapping, [2, 2], ok)
            call target%freeze(ok)
            context%scene => target
            context%visibility => target
            call context%trace(origin, down, 1, maps, rgb, issue)
        end subroutine shade
    end subroutine trace_plane
end module test_render_patches

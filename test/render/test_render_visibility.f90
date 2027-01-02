module test_render_visibility
    use, intrinsic :: iso_fortran_env, only: dp => real64, int32, int64
    use forcad_core, only: diagnostic
    use forcad_render, only: scene_t => scene, ray_hit_t => ray_hit, render_quad_t => render_quad, &
        render_statistics, empty_scene
    use forunittest, only: unit_tests
    use test_render_fixtures, only: check_result

    implicit none(type, external)
    private
    public :: run_visibility_tests

    integer, parameter, public :: visibility_checks = 26
    character(*), parameter :: group = 'render_visibility'

contains

    subroutine run_visibility_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        call check_masked_layers(ut, ti)
        call check_query_diagnostics(ut, ti)
        call check_native_intersections(ut, ti)
    end subroutine run_visibility_tests

    ! The intersection height is known without using the projection or traversal code.
    ! Each family has a different nearest face, and every leaf overlaps in XY.
    subroutine check_masked_layers(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        integer, parameter :: count = 39
        real(dp), parameter :: down(3) = [0, 0, -1], tol = 1.0e-11_dp
        type(scene_t) :: scene
        type(render_quad_t), allocatable :: faces(:)
        type(ray_hit_t) :: hit
        type(render_quad_t), allocatable :: reference(:)
        integer :: i, j, k, mask
        real(dp) :: x, y, z, d, normal(3), origin(3), limit
        logical :: ok, ids, geometry, shadows

        allocate(faces(count))
        do i = 1, count
            k = 1+mod(17*i, count)
            faces(i)%object = k
            faces(i)%kind = 2+mod(k, 3)
            faces(i)%part = k+2
            faces(i)%face = k+3
            faces(i)%cell = k+4
            faces(i)%xyz(1, :) = [0, 1, 1, 0]
            faces(i)%xyz(2, :) = [0, 0, 1, 1]
            faces(i)%xyz(3, :) = k
            faces(i)%xyz(3, 3) = k+0.125_dp*mod(k, 4)
        end do
        allocate(reference, source = faces)
        call scene%build(faces, ok)
        block
            type(render_quad_t) :: replacement(2)
            logical :: valid

            replacement = reference(6:7)
            replacement(1)%xyz(3, :) = count+2
            call scene%refit_range(6, replacement, valid)
            origin = [0.5_dp, 0.5_dp, count+3.0_dp]
            call scene%nearest(origin, down, 8.0_dp, 7, 0.0_dp, hit)
            call check_result(ut, ti, group, 'Partial refit updates bounds and preserves original face order', &
                valid .and. hit%object == reference(6)%object .and. abs(hit%distance-1) < tol)
            replacement(1)%xyz(3, :) = 0
            replacement(2)%face = -1
            call scene%refit_range(6, replacement, valid)
            call scene%nearest(origin, down, 8.0_dp, 7, 0.0_dp, hit)
            call check_result(ut, ti, group, 'An invalid partial refit leaves all earlier faces intact', &
                .not. valid .and. hit%object == reference(6)%object)
            call scene%refit_range(count, reference(6:7), valid)
            call check_result(ut, ti, group, 'A replacement cannot run past the last face', &
                .not. (valid))
            call scene%refit_range(6, reference(6:7), ok)
        end block
        ids = ok
        geometry = ok
        shadows = ok
        do mask = 1, 7
            do k = count, 1, -1
                if (btest(mask, mod(k, 3))) exit
            end do
            d = 0.125_dp*mod(k, 4)
            do j = 1, 9
                y = (j-0.5_dp)/9
                do i = 1, 11
                    x = (i-0.5_dp)/11
                    z = k+d*x*y
                    origin = [x, y, count+1.0_dp]
                    limit = origin(3)-z
                    normal = [-d*y, -d*x, 1.0_dp]
                    call scene%nearest(origin, down, 8.0_dp, mask, 0.0_dp, hit)
                    ids = ids .and. hit%object == k .and. hit%kind == 2+mod(k, 3) .and. hit%part == k+2 .and. &
                        hit%face == k+3 .and. hit%cell == k+4
                    geometry = geometry .and. abs(hit%distance-limit) < tol .and. maxval(abs(hit%uv-[x, y])) < tol .and. &
                        maxval(abs(hit%normal-normal/norm2(normal))) < tol
                    if (scene%is_blocked(origin, down, limit-tol, mask, 0.0_dp)) shadows = .false.
                    if (.not. scene%is_blocked(origin, down, limit+tol, mask, 0.0_dp)) shadows = .false.
                end do
            end do
        end do
        call check_result(ut, ti, group, 'All masks preserve the front native object, part, face and cell', ids)
        call check_result(ut, ti, group, 'Bilinear UV, distance and normal match analytic layers', geometry)
        shadows = shadows .and. matches_shadow_bundles(scene)
        call check_result(ut, ti, group, 'Finite shadow segments end on opposite sides of the analytic hit', shadows)
        call check_result(ut, ti, group, 'Oblique hit and shadow rays match exhaustive quad queries', &
            matches_all_faces(scene, reference))
    end subroutine check_masked_layers

    ! Divergent and tight four-ray bundles must give the same answer as
    ! independent finite segments, even when some directions are parallel.
    logical function matches_shadow_bundles(scene) result(ok)
        type(scene_t), intent(in) :: scene
        real(dp), parameter :: origin(3) = [0.5_dp, 0.5_dp, 40.0_dp]
        real(dp) :: rays(3, 4), limits(4), step
        real(dp), parameter :: tolerances(*) = [0.0_dp, 0.5_dp, 2.0_dp, 6.0_dp]
        integer :: i, j, mask, k
        logical :: blocked(4), positive, negative

        ok = .false.
        positive = .false.
        negative = .false.
        do j = -12, 1
            step = 2.0_dp**j
            do i = 1, 4
                rays(:, i) = [(i-2)*step, (3-i)*step, -1.0_dp]
            end do
            limits = [0.25_dp, 1.0_dp, 3.0_dp, 5.0_dp]
            do mask = 1, 7
                do k = 1, size(tolerances)
                    call scene%trace_shadows(origin, rays, limits, mask, tolerances(k), blocked)
                    do i = 1, 4
                        if (blocked(i) .neqv. scene%is_blocked(origin, rays(:, i), limits(i), mask, tolerances(k))) return
                    end do
                    positive = positive .or. any(blocked)
                    negative = negative .or. any(.not. blocked)
                end do
            end do
        end do
        ok = positive .and. negative
    end function matches_shadow_bundles

    subroutine check_query_diagnostics(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(scene_t) :: scene
        type(render_quad_t), allocatable :: faces(:)
        type(ray_hit_t) :: hit
        type(render_statistics) :: totals
        type(diagnostic) :: issue
        real(dp), parameter :: down(3) = [0, 0, -1], origin(3) = [0.5_dp, 0.5_dp, 1.0_dp]
        real(dp) :: rays(3, 16), limits(16)
        logical :: ok, valid, blocked, mask(16)
        integer :: i, j, leaf, status

        call scene%build(faces, ok, status, issue)
        valid = .not. ok .and. status == 0 .and. issue%get_code() == 2410
        allocate(faces(1))
        faces(1)%xyz(1, :) = [0, 1, 1, 0]
        faces(1)%xyz(2, :) = [0, 0, 1, 1]
        faces(1)%kind = 1
        call scene%build(faces, ok, status, issue)
        valid = valid .and. .not. ok .and. status == 0 .and. issue%get_code() == 2410 .and. allocated(faces)
        faces(1)%kind = 2
        call scene%build(faces, ok, status, issue)
        call check_result(ut, ti, group, 'Invalid visibility build keeps data and retry clears error', &
            valid .and. ok .and. issue%ok .and. status == 0)

        allocate(faces(1))
        faces(1)%part = 1
        call scene%refit(faces, ok, issue)
        call scene%nearest(origin, down, 2.0_dp, 7, 0.0_dp, hit, totals%rays)
        valid = .not. ok .and. issue%get_code() == 2411 .and. hit%kind == 2 .and. hit%part == 0
        call check_result(ut, ti, group, 'An incompatible refit leaves the prior visibility queryable', &
            valid .and. allocated(faces))

        leaf = 0
        call scene%trace_shadow(origin, down, 2.0_dp, 7, 0.0_dp, blocked, leaf, totals%rays)
        call scene%nearest(origin, down, 2.0_dp, 0, 0.0_dp, hit, totals%rays)
        valid = blocked .and. hit%kind == 0 .and. totals%rays%nearest == 2 .and. &
            totals%rays%shadows == 1 .and. totals%rays%hits == 2
        valid = valid .and. totals%rays%nodes == 2 .and. totals%rays%leaves == 2 .and. &
            totals%rays%faces == 2 .and. totals%rays%solves == 2
        call check_result(ut, ti, group, 'Counters distinguish closest, shadow and masked rays', &
            valid .and. totals%rays%roots == 2 .and. totals%rays%rejected == 0)

        deallocate(faces)
        allocate(faces(12))
        do i = 1, size(faces)
            j = 1+mod(5*i, size(faces))
            faces(i)%object = j
            faces(i)%xyz(1, :) = [j-1, j, j, j-1]
            faces(i)%xyz(2, :) = [0, 0, 1, 1]
        end do
        call scene%build(faces, ok, diagnostic = issue)
        do i = 1, size(limits)
            rays(:, i) = [sqrt(tiny(1.0_dp))*(i-7), 0.0_dp, -1.0_dp]
            limits(i) = merge(1.25_dp, 1.0_dp, mod(i, 3) == 0)
        end do
        call scene%trace_shadows(origin, rays, limits, 7, 0.0_dp, mask, totals%rays)
        valid = ok .and. issue%ok .and. totals%rays%shadows == 17 .and. totals%rays%hits == 7
        do i = 1, size(limits)
            if (mask(i) .neqv. scene%is_blocked(origin, rays(:, i), limits(i), 7, 0.0_dp)) valid = .false.
        end do
        call scene%take_faces(faces)
        do i = 1, size(faces)
            valid = valid .and. faces(i)%object == 1+mod(5*i, size(faces))
            faces(i)%xyz(3, :) = -1
        end do
        call scene%refit(faces, ok, issue)
        call scene%nearest(origin, down, 3.0_dp, 7, 0.0_dp, hit)
        valid = valid .and. ok .and. issue%ok .and. hit%object == 1 .and. abs(hit%distance-2) < epsilon(1.0_dp)
        call scene%take_faces(faces, overwrite = .true.)
        do i = 1, size(faces)
            faces(i) = render_quad_t(object = i)
            faces(i)%xyz(1, :) = [i-1, i, i, i-1]
            faces(i)%xyz(2, :) = [0, 0, 1, 1]
        end do
        call scene%refit(faces, ok)
        call scene%nearest(origin, down, 1.25_dp, 7, 0.0_dp, hit)
        valid = valid .and. ok .and. hit%object == 1
        call check_result(ut, ti, group, 'Bundled segments and recycled refits preserve face order', valid)
    end subroutine check_query_diagnostics

    ! Rotate every corner into a ray-aligned frame and solve each face separately.
    ! This bypasses the index, slab rejection, leaf order and dominant-axis shear.
    logical function matches_all_faces(scene, faces) result(ok)
        type(scene_t), intent(in) :: scene
        type(render_quad_t), intent(in) :: faces(:)
        real(dp), parameter :: ray(3) = [0.6_dp, 0.0_dp, -0.8_dp], right(3) = [0.8_dp, 0.0_dp, 0.6_dp]
        type(ray_hit_t) :: hit
        real(dp) :: origin(3), local(3, 4), point(3), uv(2), nearest_uv(2), depth, limit, best
        integer :: i, j, k, face, mask, positive, negative
        logical :: found

        ok = .false.
        positive = 0
        negative = 0
        do i = 1, 301
            origin = [-0.113_dp*i, (mod(i, 17)+0.25_dp)/17, real(size(faces)+1, dp)]
            limit = 1.5_dp*mod(i, 37)+0.1_dp
            mask = 1+mod(i, 7)
            face = 0
            best = limit
            nearest_uv = 0
            do j = 1, size(faces)
                if (.not. btest(mask, faces(j)%kind-2)) cycle
                do k = 1, 4
                    point = faces(j)%xyz(:, k)-origin
                    local(:, k) = [dot_product(right, point), point(2), -dot_product(ray, point)]
                end do
                call empty_scene%quad_point(empty_scene%quad_map(local), [0.0_dp, 0.0_dp], uv, depth, found, .false., 0.0_dp)
                if (.not. found) cycle
                if (-depth >= best) cycle
                best = -depth
                nearest_uv = uv
                face = j
            end do
            call scene%nearest(origin, ray, limit, mask, 0.0_dp, hit)
            if (scene%is_blocked(origin, ray, limit, mask, 0.0_dp) .neqv. (face /= 0)) return
            if (face == 0) then
                if (hit%kind /= 0) return
                negative = negative+1
            else
                if (hit%kind /= faces(face)%kind .or. hit%object /= faces(face)%object) return
                if (hit%part /= faces(face)%part .or. hit%face /= faces(face)%face .or. hit%cell /= faces(face)%cell) return
                if (abs(hit%distance-best) > 1.0e-12_dp+1.0e-11_dp*best) return
                if (maxval(abs(hit%uv-nearest_uv)) > 1.0e-11_dp) return
                positive = positive+1
            end if
        end do
        ok = positive > 0 .and. negative > 0
    end function matches_all_faces

    subroutine check_native_intersections(ut, ti)
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(scene_t) :: scene
        type(render_quad_t), allocatable :: faces(:), next(:)
        type(ray_hit_t) :: hit
        real(dp), parameter :: zero = 0, one = 1, half = 0.5_dp, thin = 1.0e-9_dp
        real(dp), parameter :: up(3) = [zero, zero, one], far = huge(one)
        real(dp) :: origin(3), ray(3)
        real(dp) :: rays(3, 56), limits(56)
        logical :: hidden(56), expected(56)
        logical :: ok, valid, blocked
        integer :: i, leaf, first_leaf

        allocate(faces(1))
        faces(1)%xyz(1, :) = [0, 4, 0, 0]
        faces(1)%xyz(2, :) = [0, 0, 0, 4]
        faces(1)%xyz(3, :) = [0, 1, 1, 0]
        call scene%build(faces, valid)
        origin = [0.75_dp, 0.75_dp, zero]
        call scene%nearest(origin, up, one, 1, zero, hit)
        ok = valid .and. hit%kind == 2 .and. abs(hit%distance-0.25_dp) < 1.0e-12_dp
        origin(3) = 0.25_dp
        call scene%nearest(origin, up, one, 1, zero, hit)
        call check_result(ut, ti, group, 'Folded quad retains the second hit after self rejection', &
            ok .and. hit%kind == 2 .and. abs(hit%distance-half) < 1.0e-12_dp)

        allocate(faces(20))
        do i = 1, size(faces)
            faces(i)%object = i
            faces(i)%xyz(1, :) = [0, 1, 1, 0]+i-1
            faces(i)%xyz(2, :) = [0, 0, 1, 1]
            faces(i)%xyz(3, :) = one
        end do
        faces(2)%kind = 3
        faces(2)%face = 5
        faces(3)%kind = 4
        faces(3)%part = 12
        faces(3)%cell = 24
        faces(3)%face = 6
        faces(3)%xyz(3, 3) = 3
        next = faces
        call scene%build(faces, valid)
        origin = [2+half, half, zero]
        call scene%nearest(origin, up, far, 7, zero, hit)
        ok = valid .and. scene%count() == 20 .and. .not. allocated(faces) .and. hit%kind == 4 .and. &
            hit%object == 3 .and. hit%face == 6 .and. &
            hit%part == 12 .and. hit%cell == 24 .and. maxval(abs(hit%uv-half)) < 1.0e-12_dp
        ok = ok .and. all(hit%xyz == next(3)%xyz) .and. norm2(hit%normal*sqrt(3*one)-[-1, -1, 1]) < 1.0e-12_dp
        call check_result(ut, ti, group, 'Warped mesh preserves bilinear geometry and native identity', &
            ok .and. abs(hit%distance-1.5_dp) < 1.0e-12_dp)
        ok = .not. scene%is_blocked(origin, up, far, 3, zero) .and. scene%is_blocked(origin, up, far, 4, zero)
        origin = [one, half, zero]
        ok = ok .and. scene%is_blocked(origin, up, far, 1, zero) .and. scene%is_blocked(origin, up, far, 2, zero)
        call check_result(ut, ti, group, 'Shared patch edges block light with either mask', &
            ok .and. .not. scene%is_blocked(origin, up, far, 4, zero))
        origin = [one+half, half, zero]
        ok = .not. scene%is_blocked(origin, up, one, 7, zero) .and. .not. scene%is_blocked(origin, up, half, 7, zero) .and. &
            scene%is_blocked(origin, up, one+thin, 7, zero)
        origin(3) = one
        call check_result(ut, ti, group, 'Open rays skip receiver and faces behind emitter', &
            ok .and. .not. scene%is_blocked(origin, up, far, 7, zero))
        origin = [one+half, half, one-thin]
        ok = scene%is_blocked(origin, up, far, 7, zero) .and. .not. scene%is_blocked(origin, up, far, 7, 2*thin)
        ray = [one, zero, 4*thin]
        call check_result(ut, ti, group, 'Thin gaps and grazing rays block within model tolerance', &
            ok .and. scene%is_blocked(origin, ray, far, 7, zero))

        leaf = 0
        origin = [half, half, zero]
        call scene%trace_shadow(origin, up, far, 1, zero, blocked, leaf)
        first_leaf = leaf
        ok = blocked .and. leaf > 0
        call scene%trace_shadow(origin, up, one, 1, zero, blocked, leaf)
        ok = ok .and. .not. blocked
        call scene%trace_shadow(origin, up, far, 2, zero, blocked, leaf)
        ok = ok .and. .not. blocked
        origin(1) = 19+half
        call scene%trace_shadow(origin, up, far, 1, zero, blocked, leaf)
        call check_result(ut, ti, group, 'Shadow hints recheck distance and masks across the tree', &
            ok .and. blocked .and. leaf /= first_leaf)

        origin = [one+half, half, one-thin]
        leaf = huge(leaf)
        call scene%trace_shadow(origin, up, far, 7, zero, blocked, leaf)
        ok = blocked .and. leaf > 0 .and. leaf < huge(leaf)
        next(2)%xyz(1, :) = next(2)%xyz(1, :)+1.0e6_dp
        call scene%refit(next, valid)
        call scene%trace_shadow(origin, up, far, 7, zero, blocked, leaf)
        call check_result(ut, ti, group, 'Invalid and pre-refit hints cannot produce stale shadows', &
            valid .and. ok .and. .not. blocked)
        ok = valid .and. .not. scene%is_blocked(origin, up, far, 7, zero)
        origin = [1.0e6_dp+1+half, half, 2*one]
        call scene%nearest(origin, -up, far, 7, zero, hit)
        call check_result(ut, ti, group, 'Refit retains identity for blockers outside prior bounds', &
            ok .and. hit%kind == 3 .and. hit%object == 2 .and. hit%face == 5 .and. hit%distance == one)
        ok = empty_scene%storage(20_int64) - scene%bytes() == 20_int64*(storage_size(0)/8)
        ok = ok .and. empty_scene%storage(0_int64) == 0
        ok = ok .and. empty_scene%storage(20000000_int64) > huge(0_int32) .and. &
            empty_scene%storage(20000000_int64) < huge(0_int64)
        call check_result(ut, ti, group, 'Peak storage adds one temporary key per quad and uses 64-bit sizing', &
            ok .and. empty_scene%storage(huge(0_int64)) == huge(0_int64))
        call scene%take_faces(next)
        ok = scene%count() == 0 .and. .not. scene%is_blocked(origin, -up, far, 7, zero)
        next%kind = 4
        next(2)%cell = 7
        call scene%refit(next, valid)
        ok = ok .and. valid .and. .not. allocated(next) .and. .not. scene%is_blocked(origin, -up, far, 2, zero)
        call scene%nearest(origin, -up, far, 4, zero, hit)
        call check_result(ut, ti, group, 'Recycled ray faces rebuild masks and identity in place', &
            ok .and. hit%kind == 4 .and. hit%object == 2 .and. hit%cell == 7)
        allocate(faces(1))
        call scene%refit(faces, valid)
        ok = .not. valid .and. scene%is_blocked(origin, -up, far, 7, zero)
        faces(1)%xyz(1, 1) = ieee_value(one, ieee_quiet_nan)
        call scene%build(faces, valid)
        call scene%clear()
        call check_result(ut, ti, group, 'Topology changes and invalid input prevent partial refits', &
            ok .and. .not. valid .and. scene%count() == 0 .and. .not. scene%is_blocked(origin, -up, far, 7, zero))

        ! Scramble a thin plane across all three radix passes. More than
        ! 1024 columns share sort keys, but each ray must hit its own face.
        deallocate(faces)
        allocate(faces(4103))
        do i = 1, size(faces)
            faces(i)%object = mod(391*i, 4103)-2051
            faces(i)%kind = 2+mod(i, 3)
            faces(i)%xyz(1, :) = [0, 1, 1, 0]+faces(i)%object
            faces(i)%xyz(2, :) = [0, 0, 1, 1]
            faces(i)%xyz(3, :) = -one
        end do
        call scene%build(faces, ok)
        do i = 1, scene%count()
            origin = [mod(391*i, 4103)-2051+half, half, zero]
            call scene%nearest(origin, -up, far, ibset(0, mod(i, 3)), zero, hit)
            if (hit%kind /= 2+mod(i, 3) .or. hit%object /= floor(origin(1)) .or. hit%distance /= one) ok = .false.
        end do
        call check_result(ut, ti, group, 'Spatial ordering preserves hits and masks for coincident keys', &
            ok .and. scene%count() == 4103)

        ! Compare to independent rays, including a parallel slab, mixed signs,
        ! multiple blocking leaves and a light exactly at the receiver distance.
        origin = [zero, half, zero]
        do i = 1, size(limits)
            ray = [real(i-28, dp)/4, zero, -one]
            rays(:, i) = ray/norm2(ray)
            limits(i) = merge(one, 2*norm2(ray), mod(i, 3) == 0)
            expected(i) = scene%is_blocked(origin, rays(:, i), limits(i), 5, zero)
        end do
        call scene%trace_shadows(origin, rays, limits, 5, zero, hidden)
        call check_result(ut, ti, group, 'Shared shadow queries respect each distance, mask and leaf', &
            any(expected) .and. .not. all(expected) .and. all(hidden .eqv. expected))

        ! A narrow beam only reaches the end of the tree. Alternate illuminated
        ! and blocked segments, then test invalid input without losing valid rays.
        origin = [2001+half, half, zero]
        do i = 1, size(limits)
            rays(:, i) = [thin*i, -thin*i, -one]
            limits(i) = merge(2*one, one, mod(i, 2) == 0)
        end do
        call scene%trace_shadows(origin, rays, limits, 7, zero, hidden)
        ok = all(hidden .eqv. (limits > one))
        rays(3, 2) = ieee_value(one, ieee_quiet_nan)
        call scene%trace_shadows(origin, rays, limits, 7, zero, hidden)
        call check_result(ut, ti, group, 'A bad shadow sample does not change neighboring rays', &
            ok .and. .not. hidden(2) .and. all(hidden(3:) .eqv. (limits(3:) > one)))

        ! All keys tie. Traverse the tree from the far end of the sorted range.
        allocate(faces(17))
        do i = 1, size(faces)
            faces(i)%object = i
            faces(i)%xyz(1, :) = [0, 1, 1, 0]
            faces(i)%xyz(2, :) = [0, 0, 1, 1]
            faces(i)%xyz(3, :) = one
        end do
        next = faces
        call scene%build(faces, valid)
        origin = [one, half, zero]
        ray = [-0.6_dp, zero, 0.8_dp]
        call scene%nearest(origin, ray, far, 1, zero, hit)
        ok = valid .and. hit%ambiguous .and. abs(hit%distance-1.25_dp) < 1.0e-12_dp .and. &
            .not. scene%is_blocked(origin, ray, one, 1, zero)
        next(17)%xyz(3, :) = half
        call scene%refit(next, valid)
        call scene%nearest(origin, ray, one, 1, zero, hit)
        call check_result(ut, ti, group, 'Refit resolves coincident leaves at nearest oblique crossing', &
            ok .and. valid .and. hit%object == 17 .and. .not. hit%ambiguous .and. &
            abs(hit%distance-0.625_dp) < 1.0e-12_dp)
    end subroutine check_native_intersections

end module test_render_visibility

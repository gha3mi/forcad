!> Analytic ray fixtures independent of surface sampling or Render.
module test_core_rays

    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_core, only: rk, surface, volume, topology, surface_query, surface_hit, surface_workspace, &
        ray_invalid, ray_miss, ray_found, ray_unresolved, ray_coincident
    use forunittest, only: unit_tests

    implicit none(type, external)
    private

    public :: run_ray_tests
    integer, parameter, public :: ray_checks = 53
    real(rk), parameter :: eps = epsilon(1.0_rk), tol = 2048 * eps
    real(rk), parameter :: down(3) = [0.0_rk, 0.0_rk, -1.0_rk], across(3) = [1.0_rk, 0.0_rk, 0.0_rk]
    real(rk), parameter :: plane(4, 3) = reshape(real([0, 1, 0, 1, 0, 0, 1, 1, 0, 0, 0, 0], rk), [4, 3])
    real(rk), parameter :: knot(4) = real([0, 0, 1, 1], rk)

contains

    subroutine check(ut, ti, label, pass)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: label
        logical, intent(in) :: pass

        call ut%test(ti)%check(group = "core_rays", name = label, res = pass, expected = .true.)
        ti = ti + 1
    end subroutine check

    subroutine run_ray_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface_query) :: q
        type(surface_workspace) :: work
        type(surface_hit) :: h
        type(surface) :: patch
        real(rk), parameter :: eye(3) = [0.25_rk, 0.75_rk, 1.0_rk]
        real(rk) :: xyz(4, 3), box(3, 2), origin(3), factor, nan
        integer(int64) :: bytes
        logical :: ok, a(6), b(6)

        a = topology%exterior_faces([.false., .true., .false.])
        b = .true.
        call check(ut, ti, "Wrapped volume excludes both V caps only", count(a) == 4 .and. .not. any(a(3:4)))
        call topology%exclude_interface(a, 2, 5, 0, b)
        call check(ut, ti, "Continuous volume join removes the paired sides", .not. a(2) .and. .not. b(5) .and. &
            count(a) == 3 .and. count(b) == 5)
        call topology%exclude_interface(a, 6, 1, -1, b)
        call topology%exclude_interface(a, 0, 3, 0, b)
        call check(ut, ti, "Discontinuous or invalid joins preserve existing exclusions", count(a) == 3 .and. count(b) == 5)
        call topology%exclude_interface(a, 5, 6, 0)
        call check(ut, ti, "A self join excludes both sides of one volume", count(a) == 1 .and. a(1))

        call q%prepare(patch, ok)
        call check(ut, ti, "empty surface refused", .not. ok .and. q%count() == 0)
        call patch%define([2, 2], plane)
        call q%prepare(patch, ok)
        box = q%bounds(1)
        call check(ut, ti, "flat hull", ok .and. q%count() == 1 .and. all(box(:, 1) <= 0) .and. &
            all(box(:, 2) >= [1, 1, 0]) .and. .not. patch%has_samples())
        call q%intersect(1, eye, down, 0.0_rk, 2.0_rk, work, h)
        call check(ut, ti, "missing workspace", h%status == ray_invalid)
        bytes = work%bytes()
        call q%reserve(work, ok)
        call check(ut, ti, "caller storage", ok .and. work%bytes() > bytes .and. q%bytes() > storage_size(q) / 8)
        bytes = work%bytes()
        call check(ut, ti, "worker size preflight", q%workspace_bytes() == bytes .and. q%workspace_bytes(4) > bytes)
        call q%reserve(work, ok)
        call q%intersect(1, eye, down, 1.0_rk, 1.0_rk, work, h)
        call check(ut, ti, "closed distance interval", ok .and. h%status == ray_found .and. &
            maxval(abs(h%uv - eye(:2))) < tol .and. abs(h%distance - 1) < tol .and. &
            maxval(abs(h%normal + down)) < tol .and. .not. h%ambiguous .and. work%bytes() == bytes)
        call q%intersect(1, eye, down, 0.0_rk, 0.9_rk, work, h, any_hit = .true.)
        call check(ut, ti, "shadow range", h%status == ray_miss)
        call q%intersect(1, eye + down, down, 0.0_rk, 1.0_rk, work, h)
        call check(ut, ti, "origin on surface", h%status == ray_found .and. h%distance == 0)
        call q%intersect(1, eye + down, down, eps, 1.0_rk, work, h)
        call check(ut, ti, "strictly positive near plane", h%status == ray_miss)
        call q%intersect(1, eye, across, 0.0_rk, 9.0_rk, work, h)
        call check(ut, ti, "parallel miss", h%status == ray_miss)
        call q%intersect(1, eye + down - across, across, 0.0_rk, 9.0_rk, work, h)
        call check(ut, ti, "coincident interval", h%status == ray_coincident)
        call q%intersect(1, eye + down - across, across, 0.9_rk, 1.1_rk, work, h)
        call check(ut, ti, "clipped coincident interval", h%status == ray_coincident)
        call q%intersect(1, eye, down * 2, 0.0_rk, 1.0_rk, work, h)
        call check(ut, ti, "unnormalized direction", h%status == ray_invalid)
        nan = ieee_value(0.0_rk, ieee_quiet_nan)
        call q%intersect(1, [nan, 0.0_rk, 0.0_rk], down, 0.0_rk, 1.0_rk, work, h)
        call check(ut, ti, "invalid origin", h%status == ray_invalid)
        call q%intersect(1, eye, down, 0.0_rk, 1.0_rk, work, h, cancelled = .true.)
        call check(ut, ti, "cancelled ray", h%status == ray_unresolved)
        call q%evaluate(1, [-eps, 0.0_rk], work, h)
        call check(ut, ti, "invalid parameter", h%status == ray_invalid)
        call patch%define([2, 2], plane(:, :2))
        call q%prepare(patch, ok)
        call q%intersect(1, eye, down, 0.0_rk, 2.0_rk, work, h)
        call check(ut, ti, "XY sheet uses Z zero without changing Core storage", ok .and. h%status == ray_found .and. &
            maxval(abs(h%xyz - eye - down)) < tol .and. maxval(abs(h%uv - eye(:2))) < tol .and. patch%coordinate_count() == 2)
        xyz = plane
        xyz(:, 3) = 0.25_rk
        call patch%define([2, 2], xyz)
        call q%prepare(patch, ok, changed = [integer ::])
        call q%intersect(1, eye, down, 0.0_rk, 2.0_rk, work, h)
        call check(ut, ti, "Coordinate layout change refreshes all span controls", ok .and. h%status == ray_found .and. &
            abs(h%distance - 0.75_rk) < tol)
        xyz = plane
        xyz(4, 3) = 1
        call patch%define([2, 2], xyz)
        call q%prepare(patch, ok)
        call q%intersect(1, eye, down, 0.0_rk, 2.0_rk, work, h)
        call check(ut, ti, "warped bilinear", ok .and. h%status == ray_found .and. &
            abs(h%distance - (1 - product(eye(:2)))) <= tol .and. h%residual <= tol)
        call q%intersect(1, [1.0_rk, 1.0_rk, 2.0_rk], down, 0.0_rk, 2.0_rk, work, h)
        call check(ut, ti, "endpoint", h%status == ray_found .and. all(h%uv == 1))
        factor = scale(1.0_rk, -maxexponent(1.0_rk) / 2)
        origin = factor * (eye + 1024)
        call patch%define([2, 2], factor * (plane + 1024))
        call q%prepare(patch, ok)
        call q%intersect(1, origin, down, 0.0_rk, huge(eps), work, h)
        call check(ut, ti, "tiny translated model", ok .and. h%status == ray_found .and. &
            abs(h%distance / factor - 1) < tol .and. maxval(abs(h%uv - eye(:2))) < tol)
        factor = 1 / factor
        origin = factor * (eye + 1024)
        call patch%define([2, 2], factor * (plane + 1024))
        call q%prepare(patch, ok)
        call q%intersect(1, origin, down, 0.0_rk, huge(eps), work, h)
        call check(ut, ti, "large translated model", ok .and. h%status == ray_found .and. &
            abs(h%distance / factor - 1) < tol .and. maxval(abs(h%uv - eye(:2))) < tol)

        call folded(ut, ti)
        call rational(ut, ti)
        call spans(ut, ti)
        call seams(ut, ti)
        call faces(ut, ti)
    end subroutine run_ray_tests

    subroutine folded(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface) :: patch
        type(surface_query) :: q
        type(surface_workspace) :: work
        type(surface_hit) :: h
        real(rk), parameter :: eye(3) = [0.25_rk, 0.25_rk, 2.0_rk]
        real(rk) :: x(6, 3)
        logical :: ok

        ! S(u,v) = ((2u-1)^2, v, u). The nearer root has larger u.
        x(:, 1) = [1, -1, 1, 1, -1, 1]
        x(:, 2) = [0, 0, 0, 1, 1, 1]
        x(:, 3) = 0.5_rk * [0, 1, 2, 0, 1, 2]
        call patch%define([3, 2], x)
        call q%prepare(patch, ok)
        call q%reserve(work, ok)
        call q%intersect(1, eye, down, 0.0_rk, 2.0_rk, work, h)
        call check(ut, ti, "nearer branch", ok .and. h%status == ray_found .and. &
            abs(h%distance - 1.25_rk) < tol .and. h%subdivisions > 0)
        call q%intersect(1, eye, down, 1.5_rk, 2.0_rk, work, h)
        call check(ut, ti, "second crossing", h%status == ray_found .and. abs(h%distance - 1.75_rk) < tol)
        call q%intersect(1, eye, down, 0.0_rk, 2.0_rk, work, h, max_subdivisions = 0)
        call check(ut, ti, "insufficient subdivision budget", h%status == ray_unresolved)
        call q%intersect(1, [0.0_rk, eye(2:)], down, 0.0_rk, 2.0_rk, work, h)
        call check(ut, ti, "isolated tangency", h%status == ray_found .and. h%ambiguous .and. &
            abs(h%distance - 1.5_rk) < 8 * sqrt(eps) .and. h%residual < tol)
        call q%intersect(1, [-sqrt(eps), eye(2:)], down, 0.0_rk, 2.0_rk, work, h)
        call check(ut, ti, "near tangent miss", h%status == ray_miss)
        ! S(u,v) = (u*(u-1/2), v, u) has both corner and non-corner roots.
        x(:, 1) = 0.25_rk * [0, -1, 2, 0, -1, 2]
        call patch%define([3, 2], x)
        call q%prepare(patch, ok)
        call q%intersect(1, [0.0_rk, 0.0_rk, 2.0_rk], down, 0.0_rk, 2.0_rk, work, h)
        call check(ut, ti, "corner cannot conceal nearer branch", ok .and. h%status == ray_found .and. &
            abs(h%distance - 1.5_rk) < tol)
    end subroutine folded

    subroutine rational(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface) :: patch
        type(surface_query) :: q
        type(surface_workspace) :: work
        type(surface_hit) :: h
        real(rk), parameter :: c = sqrt(0.5_rk), w(3) = [1.0_rk, c, 1.0_rk]
        real(rk), parameter :: x(3) = [1, 1, 0], y(3) = [0, 1, 1]
        real(rk) :: xyz(9, 3), weight(9), origin(3), dir(3), cylinder(6, 3)
        logical :: ok
        integer :: i

        cylinder(:, 1) = [x, x]
        cylinder(:, 2) = [y, y]
        cylinder(:, 3) = [0, 0, 0, 1, 1, 1]
        call patch%define([3, 2], cylinder, sqrt(huge(eps)) * [w, w])
        call q%prepare(patch, ok)
        call q%reserve(work, ok)
        origin = [2 * c, 2 * c, 0.125_rk]
        dir = [-c, -c, 0.0_rk]
        call q%intersect(1, origin, dir, 0.0_rk, 2.0_rk, work, h)
        call check(ut, ti, "cylindrical radius and normal", ok .and. h%status == ray_found .and. &
            abs(h%distance - 1) <= tol .and. abs(h%uv(1) - 0.5_rk) <= tol .and. maxval(abs(h%normal + dir)) <= tol)
        dir = [-c, c, 0.0_rk]
        origin = [c, c, 0.125_rk] - dir
        call q%intersect(1, origin, dir, 0.0_rk, 2.0_rk, work, h)
        call check(ut, ti, "rational tangent", h%status == ray_found .and. h%ambiguous .and. &
            abs(h%distance - 1) <= 16 * sqrt(eps))

        ! Each row has a double zero of the weighted X-Y/4 at U=3/8.
        ! Interpolating the two corresponding Z values at fixed Y gives
        ! independent depths even though the row weights differ.
        cylinder(:, 1) = [1.125_rk, -0.234375_rk, 1.5625_rk, 0.8125_rk, -1.625_rk, 6.5_rk]
        cylinder(:, 3) = [-0.75_rk, 0.0_rk, 0.75_rk, -0.25_rk, 0.5_rk, -0.5_rk]
        cylinder(:, 2) = [0, 0, 0, 1, 1, 1]
        call patch%define([3, 2], cylinder, [0.25_rk, 2.0_rk, 0.5_rk, 1.0_rk, 0.5_rk, 0.25_rk])
        call q%prepare(patch, ok)
        call q%intersect(1, [0.03125_rk, 0.125_rk, 2.0_rk], down, 0.0_rk, 4.0_rk, work, h)
        call check(ut, ti, "oblique rational tangent facing", ok .and. h%status == ray_found .and. h%ambiguous .and. &
            abs(h%distance - 3085205.0_rk / 1530464.0_rk) < 16 * sqrt(eps))
        call q%intersect(1, [0.09375_rk, 0.375_rk, 2.0_rk], down, 0.0_rk, 4.0_rk, work, h)
        call check(ut, ti, "oblique rational tangent convergence", h%status == ray_found .and. h%ambiguous .and. &
            abs(h%distance - 3076975.0_rk / 1530464.0_rk) < 16 * sqrt(eps))

        ! Tensor product of two quarter circles. V=1 collapses to the north pole.
        do i = 1, 3
            xyz(3 * i - 2:3 * i, 1) = x(i) * x
            xyz(3 * i - 2:3 * i, 2) = x(i) * y
            xyz(3 * i - 2:3 * i, 3) = y(i)
            weight(3 * i - 2:3 * i) = w(i) * w
        end do
        call patch%define([3, 3], xyz, weight)
        call q%prepare(patch, ok)
        call q%reserve(work, ok)
        origin = [0.0_rk, 0.0_rk, 2.0_rk]
        call q%intersect(1, origin, down, 0.0_rk, 4.0_rk, work, h)
        call check(ut, ti, "sphere pole", ok .and. h%status == ray_found .and. abs(h%distance - 1) <= tol .and. &
            h%ambiguous .and. all(h%normal == 0))
        origin = [0.25_rk, 0.5_rk, 2.0_rk]
        call q%intersect(1, origin, down, 0.0_rk, 4.0_rk, work, h, any_hit = .true.)
        call check(ut, ti, "sphere analytic depth", h%status == ray_found .and. &
            abs(h%distance - (2 - sqrt(1 - sum(origin(:2)**2)))) <= tol .and. maxval(abs(h%xyz - h%normal)) <= tol)
    end subroutine rational

    subroutine spans(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface) :: patch
        type(surface_query) :: q
        type(surface_workspace) :: work
        type(surface_hit) :: h
        real(rk), parameter :: ku(9) = real([-3, -3, -3, 0, 0, 1, 5, 5, 5], rk)
        real(rk), parameter :: kv(6) = real([8, 9, 10, 14, 17, 18], rk)
        real(rk) :: xyz(18, 3), second(4, 3), weights(18), uv(2), domain(2, 2), box(3, 2), old(3, 2), expected(3)
        real(rk), allocatable :: du(:), dv(:), ref(:)
        integer :: i, j, k, ie, side(2)
        logical :: ok, contained, agrees, bounded, hits

        do j = 1, 3
            do i = 1, 6
                k = 6 * (j - 1) + i
                xyz(k, :) = [real(i, rk), real(j, rk), 0.05_rk * i * j]
                weights(k) = 1.0_rk + 0.125_rk * mod(i + j, 4)
            end do
        end do
        call patch%define(ku, kv, xyz, weights, degree = [2, 2])
        call q%prepare(patch, ok)
        call q%reserve(work, ok)
        domain = q%domain()
        call check(ut, ti, "positive active knot spans", ok .and. q%count() == 3 .and. &
            all(domain(:, 1) == [-3, 10]) .and. all(domain(:, 2) == [5, 14]))
        contained = .true.
        agrees = .true.
        bounded = .true.
        hits = .true.
        do ie = 1, q%count()
            domain = q%domain(ie)
            box = q%bounds(ie)
            do j = 0, 4
                do i = 0, 4
                    uv = domain(:, 1) + [i, j] * (domain(:, 2) - domain(:, 1)) / 4
                    side = merge(-1, 1, [i, j] == 4)
                    ref = patch%evaluate(uv, side = side)
                    du = patch%evaluate(uv, [1, 0], side)
                    dv = patch%evaluate(uv, [0, 1], side)
                    call q%evaluate(ie, uv, work, h)
                    contained = contained .and. all(ref >= box(:, 1)) .and. all(ref <= box(:, 2))
                    agrees = agrees .and. h%status == ray_found .and. maxval(abs(h%xyz - ref)) < tol
                    bounded = bounded .and. maxval(abs(h%du - du)) < tol .and. maxval(abs(h%dv - dv)) < tol
                    call q%intersect(ie, ref - down, down, 0.0_rk, 2.0_rk, work, h)
                    hits = hits .and. h%status == ray_found .and. abs(h%distance - 1) < tol
                end do
            end do
        end do
        call check(ut, ti, "extracted control hulls", contained)
        call check(ut, ti, "nonunit point agreement", agrees)
        call check(ut, ti, "one-sided derivatives", bounded)
        call check(ut, ti, "repeated knots and boundaries", hits)
        old = q%bounds(3)
        call patch%set_control_points(-1.0_rk, 1, 3)
        call patch%set_weights(2.5_rk, 1)
        call q%prepare(patch, ok, changed = [1])
        uv = [-2.0_rk, 12.0_rk]
        expected = patch%evaluate(uv)
        call q%evaluate(1, uv, work, h)
        call check(ut, ti, "local weight and control edits", ok .and. all(old == q%bounds(3)) .and. &
            maxval(abs(expected - h%xyz)) < tol)

        call patch%set_control_points(0.7_rk, 2, 3)
        call patch%set_weights(0.75_rk, product(patch%control_count()))
        call q%prepare(patch, ok, changed = [2, product(patch%control_count()), 2])
        do ie = 1, q%count()
            uv = sum(q%domain(ie), dim = 2) / 2
            expected = patch%evaluate(uv)
            call q%evaluate(ie, uv, work, h)
            ok = ok .and. maxval(abs(expected - h%xyz)) < tol
        end do
        call check(ut, ti, "Overlapping and disjoint edits preserve every rational span", ok)

        call patch%define([2, 2], plane)
        call q%prepare(patch, ok)
        call q%intersect(1, [1.0_rk, 0.75_rk, 1.0_rk], down, 0.0_rk, 2.0_rk, work, h)
        expected = h%xyz
        second = plane
        second(:, 1) = 1 + second(:, 1)
        second(:, 2) = 1 - second(:, 2)
        call patch%define([2, 2], second)
        call q%prepare(patch, ok)
        call q%intersect(1, [1.0_rk, 0.75_rk, 1.0_rk], down, 0.0_rk, 2.0_rk, work, h)
        call check(ut, ti, "reversed join", ok .and. h%status == ray_found .and. &
            maxval(abs(h%xyz - expected)) <= tol .and. abs(h%uv(2) - 0.25_rk) < tol .and. h%normal(3) < 0)
    end subroutine spans

    subroutine seams(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(surface) :: patch
        type(surface_query) :: q
        type(surface_workspace) :: work
        type(surface_hit) :: a, b
        real(rk), parameter :: c = sqrt(0.5_rk), arc(9) = [1.0_rk, c, 1.0_rk, c, 1.0_rk, c, 1.0_rk, c, 1.0_rk]
        real(rk), parameter :: ku(12) = real([0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4], rk)
        real(rk), parameter :: tiny_span = 16 * eps
        real(rk), parameter :: origin(3) = [2.0_rk, 0.0_rk, 0.25_rk]
        real(rk) :: xyz(18, 3), points(6, 3), high(34, 3)
        integer :: i
        logical :: ok

        xyz(:9, 1) = [1, 1, 0, -1, -1, -1, 0, 1, 1]
        xyz(:9, 2) = [0, 1, 1, 1, 0, -1, -1, -1, 0]
        xyz(:9, 3) = 0
        xyz(10:, :) = xyz(:9, :)
        xyz(10:, 3) = 1
        call patch%define(ku, knot, xyz, [arc, arc], degree = [2, 1], wrap_parameters = [.true., .false.])
        call q%prepare(patch, ok)
        call q%reserve(work, ok)
        call q%intersect(1, origin, -across, 0.0_rk, 4.0_rk, work, a)
        call q%intersect(4, origin, -across, 0.0_rk, 4.0_rk, work, b)
        call check(ut, ti, "closed seam keeps literal traces", ok .and. a%status == ray_found .and. &
            b%status == ray_found .and. abs(a%uv(1)) < tol .and. abs(b%uv(1) - 4) < tol .and. &
            maxval(abs(a%xyz - b%xyz)) < tol .and. maxval(abs(a%du - b%du)) < tol)

        points(:, 1) = [0, 1, 2, 0, 1, 2]
        points(:, 2) = [0, 0, 0, 1, 1, 1]
        points(:, 3) = 0
        call patch%define([0.0_rk, 0.0_rk, tiny_span, 1.0_rk, 1.0_rk], knot, points, degree = [1, 1])
        call q%prepare(patch, ok)
        call q%intersect(1, [0.5_rk, 0.25_rk, 1.0_rk], down, 0.0_rk, 2.0_rk, work, a)
        call check(ut, ti, "positive tiny knot span", ok .and. q%count() == 2 .and. a%status == ray_found .and. &
            abs(a%uv(1) / tiny_span - 0.5_rk) < tol .and. abs(a%du(1) * tiny_span - 1) < tol)

        do i = 1, 34
            high(i, :) = [mod(i - 1, 17) / 16.0_rk, real((i - 1) / 17, rk), 0.0_rk]
        end do
        call patch%define([17, 2], high)
        call q%prepare(patch, ok)
        call q%reserve(work, ok)
        call q%intersect(1, [0.375_rk, 0.25_rk, 1.0_rk], down, 0.0_rk, 2.0_rk, work, a)
        call check(ut, ti, "degree sixteen worker growth", ok .and. a%status == ray_found .and. &
            maxval(abs(a%uv - [0.375_rk, 0.25_rk])) < tol .and. q%workspace_bytes() == work%bytes())
    end subroutine seams

    subroutine faces(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(volume) :: solid
        type(surface_query) :: q
        type(surface_workspace) :: work
        type(surface_hit) :: h
        real(rk) :: control(8, 3), center(3), uv(2), expected(3), normal(3)
        integer :: side, axis
        logical :: ok, mapped, outward, crossed

        call solid%box([1.0_rk, 2.0_rk, 3.0_rk], [2, 2, 2])
        control = solid%control_points()
        control(:, 1) = -control(:, 1) + 0.25_rk * control(:, 2)
        control(:, 3) = control(:, 3) + control(:, 1)
        call solid%set_control_points(control)
        center = solid%evaluate([0.5_rk, 0.5_rk, 0.5_rk])
        mapped = .true.
        outward = .true.
        crossed = .true.
        uv = [0.25_rk, 0.75_rk]
        do side = 1, 6
            axis = (side + 1) / 2
            call q%prepare(solid, side, ok)
            if (ok) call q%reserve(work, ok)
            call q%evaluate(1, uv, work, h)
            expected = solid%evaluate(h%uvw)
            mapped = mapped .and. ok .and. h%status == ray_found .and. &
                h%uvw(axis) == mod(side + 1, 2) .and. maxval(abs(expected - h%xyz)) < tol
            normal = h%normal
            outward = outward .and. dot_product(expected - center, normal) > 0
            call q%intersect(1, expected + normal, -normal, 0.0_rk, 2.0_rk, work, h)
            crossed = crossed .and. h%status == ray_found .and. abs(h%distance - 1) <= tol
        end do
        call check(ut, ti, "tilted volume UVW", mapped)
        call check(ut, ti, "reflected volume outward normals", outward)
        call check(ut, ti, "tilted volume crossings", crossed)
        call solid%define(knot, knot, knot, control, degree = [1, 1, 1], wrap_parameters = [.true., .false., .false.])
        call q%prepare(solid, 1, ok)
        call check(ut, ti, "wrapped cap suppressed", solid%is_valid() .and. .not. ok .and. q%count() == 0)
    end subroutine faces
end module test_core_rays

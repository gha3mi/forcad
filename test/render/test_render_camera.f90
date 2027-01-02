module test_render_camera
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use forcad_render, only: camera_t => camera, default_camera
    use forunittest, only: unit_tests
    use test_render_fixtures, only: check_result

    implicit none(type, external)
    private
    public :: run_camera_tests

    integer, parameter, public :: camera_checks = 15
    character(*), parameter :: group = 'render_camera'

contains

    subroutine run_camera_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        call check_camera_projection(ut, ti)
    end subroutine run_camera_tests

    subroutine check_camera_projection(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(camera_t) :: camera
        real(dp), parameter :: tol = 1.0e-10_dp, up(3) = [0, 0, 1], world(3, 3) = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
        real(dp) :: eye(3), target(3), point(3), p(3), q(3), a(3), b(3), o(3), ray(3), bounds(4), frac(2), dx(3)
        real(dp) :: distance, angle, quad(3, 4), clipped(3, 8), grid(3, 12), scale
        integer :: i, n
        logical :: ok, valid

        call camera%look_at([0, 0, 8]*1.0_dp, [0, 0, 0]*1.0_dp, [0, 1, 0]*1.0_dp, ok)
        call camera%fit([-1, -1, -1]*1.0_dp, [1, 1, 1]*1.0_dp, [0, 0, 640, 480]*1.0_dp, valid)
        p = camera%project([1, 1, 0]*1.0_dp)
        call check_result(ut, ti, group, 'Orthographic fit uses the limiting extent', &
            ok .and. valid .and. maxval(abs(p(:2)-[560, 0])) < tol)
        call camera%pan([1, 2]*1.0_dp, ok)
        p = camera%project([1, 1, 0]*1.0_dp)
        call camera%zoom(2.0_dp, valid, p(:2))
        q = camera%project([1, 1, 0]*1.0_dp)
        call check_result(ut, ti, group, 'Zoom preserves the selected pixel after pan', &
            ok .and. valid .and. maxval(abs(p-q)) < tol)
        call camera%orbit_about(up, acos(-1.0_dp)/2, ok)
        call camera%orthographic()
        call check_result(ut, ti, group, 'Orbit rotates the right axis around world Z', &
            ok .and. abs(camera%basis(1, 2)-1) < tol .and. camera%distance == 0)
        camera = default_camera
        target = [1, 2, -3]
        eye = target+[3, 4, 12]
        camera%center = target
        camera%screen = [320, 200]
        call default_camera%pose(eye, target, up, camera%basis, distance, valid)
        ok = valid .and. abs(distance-13) < tol .and. dot_product(-camera%basis(2, :), up) > 0
        ok = ok .and. maxval(abs(matmul(camera%basis, transpose(camera%basis))-world)) < tol
        call check_result(ut, ti, group, 'A tilted eye and oblique up define an orthonormal view', ok)

        point = target+[2, -3, 4]
        p = camera%project(point)
        call camera%ray(p(:2), o, ray)
        ok = norm2(o+p(3)*ray-point) < tol .and. norm2(camera%unproject(p)-point) < tol
        call check_result(ut, ti, group, 'Parallel rays preserve world depth', ok)

        angle = default_camera%field_of_view(36.0_dp, 50.0_dp)
        ok = abs(default_camera%focal_length(36.0_dp, angle)-50) < tol .and. default_camera%focal_length(36.0_dp, &
            acos(-1.0_dp)) == 0
        call camera%perspective(distance, 640.0_dp, 36.0_dp, 50.0_dp, valid)
        ok = ok .and. valid .and. abs(camera%scale*distance-640*50.0_dp/36) < tol
        call check_result(ut, ti, group, 'Sensor and focal length determine one horizontal angle', ok)

        ! A segment of length 2 parallel to the sensor at depth Z spans f_px * 2 / Z pixels.
        a = target + 0.5_dp*(target-eye)
        p = camera%project(a-camera%basis(1, :))
        q = camera%project(a+camera%basis(1, :))
        call check_result(ut, ti, group, 'Perspective foreshortening uses the distance to the eye', &
            abs(q(1)-p(1) - (640*50.0_dp/36)*2/(1.5_dp*distance)) < tol .and. abs(q(2)-p(2)) < tol)

        p = camera%project(point)
        call camera%ray(p(:2), o, ray)
        ok = norm2(o+p(3)*ray-point) < tol .and. norm2(camera%unproject(p)-point) < tol
        ok = ok .and. norm2(o+distance*ray-eye) < tol
        call check_result(ut, ti, group, 'A perspective ray hits the source and eye at their depths', ok)

        do i = 1, 2
            dx = [5.0_dp, merge(-2, 0, i == 2)*1.0_dp, 0.0_dp]
            q = camera%project(point+dx)
            call camera%drag_in_frame(world, point, q(:2)-p(:2), merge(1, 4, i == 1), 0.18_dp, dx, valid)
            ok = ok .and. valid .and. abs(dx(1)-5) < tol .and. abs(dx(2)-merge(-2, 0, i == 2)) < tol .and. dx(3) == 0
        end do
        call check_result(ut, ti, group, 'Axis and plane drag recover the move off the target', ok)

        camera%near = 1
        a = camera%project_view([1.0_dp, 0.0_dp, 10.0_dp])
        b = camera%project_view([3.0_dp, 0.0_dp, 14.0_dp])
        call camera%clip_segment(a, b, valid, frac)
        ok = valid .and. maxval(abs(frac-[0.0_dp, 0.5_dp])) < tol .and. camera%is_visible(b(3))
        ok = ok .and. norm2(camera%view_position(b)-[2, 0, 12]) < tol
        ok = ok .and. abs(camera%projected_fraction(a(3), b(3), 0.5_dp)-0.75_dp) < tol
        call check_result(ut, ti, group, 'Near clipping preserves original segment fractions', ok)

        quad(:, 1) = a
        quad(:, 2) = camera%project_view([3.0_dp, 0.0_dp, 14.0_dp])
        quad(:, 3) = camera%project_view([3.0_dp, 3.0_dp, 14.0_dp])
        quad(:, 4) = camera%project_view([1.0_dp, 3.0_dp, 10.0_dp])
        call camera%clip_polygon(quad, clipped, n)
        bounds = camera%projected_bounds(quad)
        ok = n == 4 .and. all(clipped(3, :n) <= 12)
        ok = ok .and. all(minval(clipped(:2, :n), dim = 2) >= bounds(:2)) .and. all(maxval(clipped(:2, :n), dim = 2) <= &
            bounds(3:))
        quad(3, :) = 14
        call camera%clip_polygon(quad, clipped, n)
        bounds = camera%projected_bounds(quad)
        ok = ok .and. n == 0 .and. all(bounds(:2) > bounds(3:))
        call check_result(ut, ti, group, 'Bounds contain clipped polygons and exclude hidden faces', ok)

        ! Reaching the near plane does not make an off-axis patch visible.
        do i = 1, 4
            quad(:, i) = camera%project_view([2.0_dp, -3.0_dp, real(8+2*i, dp)])
        end do
        grid = reshape(quad, shape(grid), pad = quad(:, 1))
        bounds = camera%projected_bounds(grid)
        ok = bounds(1) > camera%screen(1) .and. bounds(4) < camera%screen(2)
        do i = 1, 5
            p = camera%project_view([2.0_dp, -3.0_dp, 10.0_dp+0.5_dp*(i-1)])
            ok = ok .and. all(bounds(:2) <= p(:2)) .and. all(p(:2) <= bounds(3:))
        end do
        call check_result(ut, ti, group, 'Near-clipped grid stays on its side of the optical axis', ok)

        ! Clipping just the four edges misses this interior point at u=v=0.707.
        quad(:, 1) = camera%project_view([3.0_dp, 0.0_dp, 8.0_dp])
        quad(:, 2) = camera%project_view([0.0_dp, 1.0_dp, 8.0_dp])
        quad(:, 3) = camera%project_view([10.0_dp, 0.0_dp, 16.0_dp])
        quad(:, 4) = camera%project_view([0.0_dp, -1.0_dp, 8.0_dp])
        bounds = camera%projected_bounds(quad)
        p = camera%project_view([3*0.293_dp**2+10*0.707_dp**2, 0.0_dp, 8+8*0.707_dp**2])
        call camera%clip_polygon(quad, clipped, n)
        ok = p(1) > maxval(clipped(1, :n)) .and. p(1) <= bounds(3) .and. camera%is_visible(p(3))
        call check_result(ut, ti, group, 'Near-plane bounds include the interior of a warped native quad', ok)

        do i = -1, 1
            scale = 10.0_dp**(100*i)
            call camera%perspective(scale, 640.0_dp, 36.0_dp, 50.0_dp, valid)
            p = scale*[0.01_dp, -0.1_dp, 0.5_dp]
            ok = ok .and. valid .and. norm2(camera%view_position(camera%project_view(p))/scale-p/scale) < tol
            ok = ok .and. abs(camera%projection_weight(p(3))-0.5_dp) < tol
        end do
        call check_result(ut, ti, group, 'The lens preserves small and large model units', ok)

        call default_camera%pose(eye, target, eye-target, camera%basis, distance, valid)
        ok = .not. valid
        call default_camera%pose(target, target, up, camera%basis, distance, valid)
        ok = ok .and. .not. valid
        call camera%perspective(3.0_dp, 640.0_dp, 36.0_dp, 50.0_dp, valid, near = 4.0_dp)
        call check_result(ut, ti, group, 'Degenerate camera frames and invalid near planes are rejected', &
            ok .and. .not. valid)
    end subroutine check_camera_projection

end module test_render_camera

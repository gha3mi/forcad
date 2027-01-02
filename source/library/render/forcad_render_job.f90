!> Absolute frame indices and rigid motion. A segment includes both keyframes unless the endpoint is omitted for a loop.
module forcad_render_job

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: iso_c_binding, only: c_intptr_t, c_loc

    use forcad_core, only: rk, transform
    use forcad_render_camera, only: viewport_camera
    use forcad_render_diagnostics, only: debug, render_error
    use forcad_render_image, only: image
    use forcad_render_kinds, only: dp, pi
    use forcad_render_scene, only: visibility_quad, visibility_index
    use forcad_render_shading, only: render_settings, render_context
    use forcad_render_texture, only: raster_texture

    implicit none(type, external)
    private

    type, public :: frame_plan
        ! Require keywords without adding storage. Positional degrees could otherwise become radians.
        character(0), private :: keyword_only = ""
        integer :: frames = 1, numerator = 24, denominator = 1
        logical :: include_endpoint = .true. !! Set false for a loop without a duplicate last frame.
        real(dp) :: axis(3) = [0, 0, 1], pivot(3) = 0, translation(3) = 0, rotation = 0 !! Radians.
    contains

        procedure :: is_valid => valid
        procedure :: seconds
        procedure :: pose
        procedure :: camera_at
        procedure :: face_at
        procedure :: disk_bytes
    end type frame_plan

    ! The owner lends a frozen material table, images and index for one joined
    ! packet. No scene pointers outlive that packet. A stamp includes edits to
    ! illumination, mapping, topology and geometry, even across undo.
    type, public :: render_session
        type(frame_plan) :: motion
        type(viewport_camera) :: base, camera
        type(image) :: image
        integer(int64) :: revision = 0, stamp = 0
        ! Compare the owner as well as its local revision. The token is never dereferenced.
        integer(c_intptr_t), private :: owner = 0
        integer :: frame = 0
        logical :: paused = .false., cancelled = .false.
    contains

        procedure :: begin => begin_render
        procedure :: advance => advance_render
        procedure :: cancel
        procedure :: progress
        procedure :: is_finished
        procedure :: handoff
        procedure :: render => render_image
        procedure :: is_current => current
        procedure :: begin_frame
    end type render_session

contains

    pure logical function valid(self)
        class(frame_plan), intent(in) :: self
        valid = min(self%frames, self%numerator, self%denominator) > 0 .and. all(ieee_is_finite([self%rotation, &
            self%axis, self%pivot, self%translation]))
        if (valid) valid = any(self%axis /= 0) .and. maxval(abs([self%pivot, self%translation])) <= huge(1.0_dp) / 16
    end function valid

    pure real(dp) function seconds(self, frame)
        class(frame_plan), intent(in) :: self
        integer, intent(in) :: frame
        seconds = -1
        if (frame < 0 .or. frame >= self%frames .or. .not. self%is_valid()) return
        seconds = real(int(frame, int64) * self%denominator, dp) / self%numerator
    end function seconds

    ! Reserve room for an RGBE header and per-frame manifest record as well.
    pure integer(int64) function disk_bytes(self, width, height) result(bytes)
        class(frame_plan), intent(in) :: self
        integer, intent(in) :: width, height
        integer(int64) :: pixels

        bytes = -1
        if (min(width, height) < 1 .or. .not. self%is_valid()) return
        pixels = int(width, int64) * height
        if (pixels > (huge(bytes) / self%frames - 2048) / 4) return
        bytes = self%frames * (4 * pixels + 2048)
    end function disk_bytes

    pure subroutine pose(self, frame, matrix, shift, ok)
        class(frame_plan), intent(in) :: self
        integer, intent(in) :: frame
        real(dp), intent(out) :: matrix(3, 3), shift(3)
        logical, intent(out) :: ok
        real(dp) :: t
        type(transform) :: placement

        ok = self%is_valid() .and. frame >= 0 .and. frame < self%frames
        if (.not. ok) return
        t = real(frame, dp) / max(1, self%frames - merge(1, 0, self%include_endpoint))
        call placement%set_axis_rotation(real(self%axis / maxval(abs(self%axis)), rk), real(mod(t * self%rotation, &
            2 * pi), rk), ok)
        if (.not. ok) return
        matrix = real(placement%linear, dp)
        shift = (self%pivot - matmul(matrix, self%pivot)) + t * self%translation
    end subroutine pose

    pure subroutine camera_at(self, original, frame, camera, ok)
        class(frame_plan), intent(in) :: self
        type(viewport_camera), intent(in) :: original
        integer, intent(in) :: frame
        type(viewport_camera), intent(out) :: camera
        logical, intent(out) :: ok
        real(dp) :: matrix(3, 3), shift(3)

        call self%pose(frame, matrix, shift, ok)
        camera = original
        if (.not. ok .or. frame == 0) return
        camera%basis = matmul(original%basis, transpose(matrix))
        camera%center = matmul(matrix, original%center) + shift
    end subroutine camera_at

    pure subroutine face_at(self, original, frame, face, ok)
        class(frame_plan), intent(in) :: self
        type(visibility_quad), intent(in) :: original
        integer, intent(in) :: frame
        type(visibility_quad), intent(out) :: face
        logical, intent(out) :: ok
        real(dp) :: matrix(3, 3), shift(3)

        call self%pose(frame, matrix, shift, ok)
        face = original
        if (.not. ok .or. frame == 0) return
        face%xyz = matmul(matrix, original%xyz) + spread(shift, 2, 4)
    end subroutine face_at

    pure logical function current(self, revision, stamp)
        class(render_session), intent(in) :: self
        integer(int64), intent(in) :: revision, stamp
        current = .not. self%cancelled .and. self%revision == revision .and. self%stamp == stamp
    end function current

    subroutine begin_frame(self, settings, width, height, budget, revision, stamp, ok, diagnostic)
        class(render_session), intent(inout) :: self
        type(render_settings), intent(in) :: settings
        integer, intent(in) :: width, height
        integer(int64), intent(in) :: budget, revision, stamp
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        type(render_settings) :: work

        ok = self%is_current(revision, stamp) .and. .not. self%paused
        if (ok) call self%motion%camera_at(self%base, self%frame, self%camera, ok)
        if (.not. ok) then
            call render_error(diagnostic, 2480, "begin_frame", "Frame unavailable.", &
                "Resume a current session and choose a valid frame.")
            return
        end if
        work = settings
        if (self%frame /= 0) work%seed = int(modulo(int(work%seed, int64) + 104729_int64 * self%frame, int(huge(0), &
            int64) + 1))
        call self%image%initialize(work, width, height, budget, ok, diagnostic)
    end subroutine begin_frame

    ! Begin keeps only value data. Each packet borrows the scene while workers
    ! are joined, allowing the caller to reclaim it even after cancellation.
    subroutine begin_render(self, scene, camera, settings, width, height, budget, ok, diagnostic)
        class(render_session), intent(inout) :: self
        type(visibility_index), target, intent(in) :: scene
        type(viewport_camera), intent(in) :: camera
        type(render_settings), intent(in) :: settings
        integer, intent(in) :: width, height
        integer(int64), intent(in) :: budget
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        self%owner = 0
        self%cancelled = .true.
        ok = .false.
        if (scene%count() == 0) then
            call render_error(diagnostic, 2482, "begin", "The scene is empty.", "Build a scene before rendering.")
            return
        end if
        call self%image%initialize(settings, width, height, budget, ok, diagnostic)
        if (.not. ok) return
        self%camera = camera
        self%revision = scene%revision()
        self%owner = transfer(c_loc(scene), 0_c_intptr_t)
        self%cancelled = .false.
        self%paused = .false.
    end subroutine begin_render

    subroutine advance_render(self, scene, packet, threads, elapsed, ok, diagnostic, images, view)
        class(render_session), intent(inout) :: self
        type(visibility_index), target, intent(inout) :: scene
        integer, intent(in) :: packet, threads
        real(dp), intent(in) :: elapsed
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        type(raster_texture), optional, intent(in) :: images(:)
        type(render_settings), optional, intent(in) :: view
        type(render_context) :: context
        type(debug) :: status

        ok = .false.
        if (self%cancelled .or. self%paused .or. self%revision /= scene%revision() .or. threads < 1 .or. &
            self%owner /= transfer(c_loc(scene), 0_c_intptr_t)) then
            call render_error(diagnostic, 2482, "advance", "Stale or inactive job or invalid thread count.", &
                "Begin a new job after an edit and supply a positive thread count.")
            return
        end if
        context%render_settings = self%image%settings
        if (present(view)) call context%set_display(view)
        if (scene%lights%count() > 0) context%sources => scene%lights
        if (allocated(scene%sky)) context%environment => scene%sky
        context%camera = self%camera
        context%visibility => scene
        context%scene => scene
        call self%image%advance(context, images, packet, threads, elapsed, status)
        ok = status%ok
        if (present(diagnostic)) diagnostic = status
    end subroutine advance_render

    subroutine cancel(self)
        class(render_session), intent(inout) :: self
        self%cancelled = .true.
    end subroutine cancel

    pure logical function is_finished(self)
        class(render_session), intent(in) :: self
        is_finished = self%image%finished .and. .not. self%cancelled
    end function is_finished

    pure real(dp) function progress(self)
        class(render_session), intent(in) :: self
        progress = self%image%progress()
    end function progress

    subroutine handoff(self, output, ok, diagnostic)
        class(render_session), intent(inout) :: self
        type(image), intent(inout) :: output
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        ok = self%is_finished()
        if (ok) then
            call self%image%handoff(output)
            self%owner = 0
        else
            call render_error(diagnostic, 2482, "handoff", "No completed image.", &
                "Finish sampling before transferring the image.")
        end if
    end subroutine handoff

    subroutine render_image(self, scene, camera, output, settings, width, height, budget, threads, ok, diagnostic, &
        images, view)
        class(render_session), intent(inout) :: self
        type(visibility_index), target, intent(inout) :: scene
        type(viewport_camera), intent(in) :: camera
        type(image), intent(inout) :: output
        type(render_settings), intent(in) :: settings
        integer, intent(in) :: width, height, threads
        integer(int64), intent(in) :: budget
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        type(raster_texture), optional, intent(in) :: images(:)
        type(render_settings), optional, intent(in) :: view
        integer(int64) :: start, now, rate

        call self%begin(scene, camera, settings, width, height, budget, ok, diagnostic)
        if (.not. ok) return
        call system_clock(start, rate)
        do while (.not. self%is_finished())
            call system_clock(now)
            call self%advance(scene, 8192, threads, real(now - start, dp) / real(max(rate, 1_int64), dp), ok, &
                diagnostic, images, view)
            if (.not. ok) return
        end do
        call self%handoff(output, ok, diagnostic)
    end subroutine render_image
end module forcad_render_job

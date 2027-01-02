!> Native quad control and paired rational CAD visibility workloads.
module benchmark_render_scene
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_core, only: diagnostic, mesh, quad_perimeter, surface, surface_workspace, volume
    use forcad_render, only: camera, light, light_rectangle, ray_hit, render_quad, render_patch, scene
    use benchmark_geometry, only: canopy
    implicit none(type, external)
    private

    type, public :: enclosure
        type(scene) :: model
        logical :: paired = .false., direct = .false., annular = .false.
        integer :: width, height
        logical :: checked = .false.
        integer :: grid = 0, quads = 0, spans = 0, mask_errors = 0
        real(dp) :: prepare_s = 0, shadow_s = 0, depth_error = 0, normal_error = 0
        type(camera) :: lens
        type(render_quad), allocatable, private :: faces(:)
        type(ray_hit), allocatable, private :: hits(:)
        real(dp), allocatable, private :: origins(:, :), distances(:)
        integer, allocatable, private :: cells(:)
    contains
        procedure :: prepare
        procedure :: measure_index
    end type enclosure

contains

    ! A rational arch and one mesh floor. Only the arch changes representation.
    subroutine prepare_arch(self, grid, queries)
        class(enclosure), intent(inout) :: self
        integer, intent(in) :: grid, queries
        integer :: i

        self%quads = 1
        self%spans = 1
        if (.not. self%direct) then
            self%quads = 1 + grid**2
            self%spans = 0
        end if
        self%grid = grid
        do i = 1, queries
            self%origins(:, i) = [1.6_dp*((i - 0.5_dp)/queries - 0.5_dp), &
                1.5_dp*(real(mod(i*43_int64, int(queries, int64)), dp)/queries - 0.5_dp), 2.0_dp]
        end do
    end subroutine prepare_arch

    subroutine represent(self, panel, patches)
        class(enclosure), intent(inout) :: self
        type(surface), intent(in) :: panel
        type(render_patch), allocatable, intent(out) :: patches(:)
        real(dp), allocatable :: axis(:), samples(:, :)
        integer :: i, j, k, row, n
        logical :: ok

        allocate (self%faces(self%quads))
        associate (floor => self%faces(1))
            floor%kind = 4
            floor%object = 1
            floor%part = 1
            floor%face = 1
            floor%cell = 1
            floor%xyz(1, :) = [-1, 1, 1, -1]
            floor%xyz(2, :) = [-1, -1, 1, 1]
        end associate
        if (self%direct) then
            allocate (patches(1))
            call patches(1)%prepare(panel, 1, ok)
            if (.not. ok) error stop "Failed to prepare canopy"
        else
            n = self%grid
            axis = [(real(i, dp)/n, i=0,n)]
            samples = panel%evaluate(u=axis, v=axis)
            k = 1
            do j = 1, n
                do i = 1, n
                    k = k + 1
                    row = (j - 1)*(n + 1) + i
                    self%faces(k)%object = 1
                    self%faces(k)%face = 1
                    self%faces(k)%cell = k - 1
                    self%faces(k)%xyz = transpose(samples([row, row + 1, row + n + 2, row + n + 1], :))
                end do
            end do
        end if
    end subroutine represent

    ! Four physical sides only. U wraps around the axis, so its end faces are not walls.
    subroutine represent_annulus(self, solid, patches)
        class(enclosure), intent(inout) :: self
        type(volume), intent(inout) :: solid
        type(render_patch), allocatable, intent(out) :: patches(:)
        type(mesh) :: grid
        type(diagnostic) :: issue
        integer, allocatable :: nodes(:, :), owners(:)
        integer :: side, i, k
        logical :: ok

        allocate (self%faces(self%quads))
        if (self%direct) then
            allocate (patches(4))
            self%spans = 0
            do side = 3, 6
                call patches(side-2)%prepare(solid, 1, side, ok)
                if (.not. ok) error stop "Failed to prepare annular side"
                self%spans = self%spans + patches(side-2)%count()
            end do
            return
        end if

        ! One cell through each straight direction is exact. Only angular spacing changes.
        call grid%generate(solid, [self%grid + 1, 2, 2], ok, issue)
        if (.not. ok) error stop issue%get_message()
        k = 0
        do side = 3, 6
            call grid%boundary(side, nodes, owners, ok)
            if (.not. ok) error stop "No annular boundary"
            if (size(owners) /= self%grid) error stop "Unexpected annular mesh size"
            do i = 1, size(owners)
                k = k + 1
                self%faces(k) = render_quad(kind=3, object=1, face=side, cell=owners(i), &
                    xyz=transpose(grid%points(nodes(i, quad_perimeter), :)))
            end do
        end do
    end subroutine represent_annulus

    ! Validate an axial silhouette independently of the CAD or mesh evaluation.
    ! Replay once outside the timers. A pixel belongs to the closed annulus if
    ! its center lies on or between the two circles. No shading or AA is involved.
    subroutine check_annulus(self, work, height, mask)
        class(enclosure), intent(inout) :: self
        type(surface_workspace), intent(inout) :: work
        real(dp), intent(in) :: height
        logical, allocatable, intent(inout) :: mask(:, :)
        type(ray_hit) :: hit
        real(dp) :: pixel(2), delta(2), origin(3), ray(3), r2, scale2, area, chord2
        integer :: i, j, truth, covered, errors
        logical :: inside, initial

        initial = .not. allocated(mask)
        if (initial) then
            allocate (mask(self%width, self%height))
            ! This ray goes through the U seam on the top face, with two equivalent parameter endpoints.
            call self%model%nearest([1.5_dp, 0.0_dp, 5.0_dp], [0, 0, -1]*1.0_dp, 6.0_dp, 7, 0.0_dp, hit, work=work)
            if (hit%unresolved .or. hit%face /= 6 .or. abs(hit%distance - (5 - height)) > 1e-9_dp) then
                error stop "Annulus seam lost its top face"
            end if
            if (self%direct) then
                ! At the double root only the distance is ill-conditioned (O(sqrt(epsilon))).
                call self%model%nearest([3.0_dp, 2.0_dp, 1.0_dp], [-1, 0, 0]*1.0_dp, 6.0_dp, 7, 0.0_dp, hit, work=work)
                if (hit%unresolved .or. .not. hit%ambiguous .or. hit%face /= 4 .or. &
                    abs(hit%distance - 3) > 32*sqrt(epsilon(1.0_dp))) error stop "Annulus tangency check failed"
            end if
        end if
        ! The three rational 120 degree arcs have |d angle / du| <= 4 sqrt(3).
        ! A chord can approach the axis no closer than R cos(half its arc angle).
        chord2 = cos(2*sqrt(3.0_dp)/self%grid)**2
        scale2 = self%lens%scale**2
        area = 3*acos(-1.0_dp)*scale2
        covered = 0
        truth = 0
        errors = 0
        do j = 1, self%height
            do i = 1, self%width
                pixel = [i, j] - 0.5_dp
                delta = pixel - 0.5_dp*[self%width, self%height]
                r2 = dot_product(delta, delta)
                inside = r2 >= scale2 .and. r2 <= 4*scale2
                call self%lens%output_ray(pixel, 5.0_dp, [0.0_dp, 0.0_dp], 0.0_dp, origin, ray)
                call self%model%nearest(origin, ray, 6.0_dp, 7, 0.0_dp, hit, work=work)
                if (hit%unresolved) error stop "Unresolved annulus silhouette"
                if (inside) truth = truth + 1
                if (initial) then
                    mask(i, j) = hit%kind /= 0
                else if (mask(i, j) .neqv. (hit%kind /= 0)) then
                    error stop "Annulus silhouette changed on refit"
                end if
                if (inside .neqv. mask(i, j)) then
                    errors = errors + 1
                    if (inside) then
                        if (r2 < 4*scale2*chord2) error stop "Interior annulus pixel missing"
                    else
                        if (r2 < scale2*chord2 .or. r2 > scale2) error stop "Exterior annulus pixel covered"
                    end if
                end if
                if (hit%kind == 0) cycle
                if (hit%kind /= 3 .or. hit%object /= 1 .or. hit%face /= 6) error stop "Unexpected annulus owner"
                if (.not. ieee_is_finite(hit%distance) .or. abs(hit%distance - (5 - height)) > 1e-9_dp) then
                    error stop "Incorrect annulus depth"
                end if
                covered = covered + 1
            end do
        end do
        if (self%direct .and. errors /= 0) error stop "Direct annulus coverage mismatch"
        if (.not. initial) then
            self%mask_errors = errors
            self%checked = .true.
            deallocate (mask)
            print "(a,f12.3,3(a,i0))", "Area (px²) ", area, "  Center samples ", truth, "  Hits ", covered, "  Mismatches ", errors
        end if
    end subroutine check_annulus

    subroutine measure_paired(self, build_s, refit_s, query_s)
        class(enclosure), intent(inout) :: self
        real(dp), intent(out) :: build_s, refit_s, query_s
        real(dp), parameter :: radius = 1.0625_dp, base(3) = [0, 0, 0], shift(3) = [5, -4, 2]
        type(volume) :: solid
        real(dp) :: down(3), limit
        type(surface) :: panel
        type(surface_workspace) :: work
        type(render_patch), allocatable :: patches(:)
        type(diagnostic) :: issue
        real(dp) :: x, z, depth, normal(3), cosine
        integer(int64) :: start, finish, rate
        integer :: i, leaf, kind
        logical, allocatable :: mask(:, :)
        logical :: ok, blocked, replay

        replay = self%annular .and. .not. self%checked
        if (self%annular) then
            call solid%ring(base, 1.0_dp, 2.0_dp, 2.5_dp)
            if (.not. solid%err%ok) error stop solid%err%get_message()
            call system_clock(start, rate)
            call represent_annulus(self, solid, patches)
        else
            call canopy(panel, 1.0_dp)
            call system_clock(start, rate)
            call represent(self, panel, patches)
        end if
        call system_clock(finish)
        self%prepare_s = real(finish - start, dp)/rate
        call system_clock(start)
        if (self%direct) then
            call self%model%build(self%faces, ok, diagnostic=issue, patches=patches)
        else
            call self%model%build(self%faces, ok, diagnostic=issue)
        end if
        call system_clock(finish)
        if (.not. ok) error stop issue%get_message()
        if (self%model%count() /= self%quads + self%spans) error stop "Unexpected primitive count"
        build_s = real(finish - start, dp)/rate

        ! Refit an edited control net, then render the edited shape on both paths.
        if (self%annular) then
            if (replay) then
                call self%model%reserve(work, ok)
                if (.not. ok) error stop "Cannot reserve annulus workspace"
                call check_annulus(self, work, 2.5_dp, mask)
            end if
            ! Raise the top and rotate the part and camera together by 90 degrees about X.
            call solid%ring(base, 1.0_dp, 2.0_dp, 3.0_dp)
            call solid%transform(angles=[acos(0.0_dp), 0.0_dp, 0.0_dp], offset=shift)
            if (.not. solid%err%ok) error stop solid%err%get_message()
            call self%lens%look_at(shift + [0, -5, 0], shift, [0.0_dp, 0.0_dp, 1.0_dp], ok)
            if (.not. ok) error stop "Invalid annulus pose"
            call system_clock(start)
            call represent_annulus(self, solid, patches)
        else
            call canopy(panel, radius)
            call system_clock(start)
            call represent(self, panel, patches)
        end if
        if (self%direct) then
            call self%model%refit(self%faces, ok, issue, patches=patches)
        else
            call self%model%refit(self%faces, ok, issue)
        end if
        call system_clock(finish)
        if (.not. ok) error stop issue%get_message()
        refit_s = real(finish - start, dp)/rate
        call self%model%reserve(work, ok)
        if (.not. ok) error stop "Cannot reserve query workspace"
        if (replay) call check_annulus(self, work, 3.0_dp, mask)
        down = -self%lens%basis(3, :)
        limit = merge(3.0_dp, 1.95_dp, self%annular)
        call system_clock(start)
        do i = 1, size(self%hits)
            call self%model%nearest(self%origins(:, i), down, 4.0_dp, 7, 0.0_dp, self%hits(i), work=work)
        end do
        call system_clock(finish)
        query_s = real(finish - start, dp)/rate
        kind = merge(3, 2, self%annular)
        leaf = 0
        call system_clock(start)
        do i = 1, size(self%hits)
            call self%model%trace_shadow(self%origins(:, i), down, limit, 7, 0.0_dp, blocked, leaf, work=work)
            self%cells(i) = merge(kind, 4, blocked)
        end do
        call system_clock(finish)
        self%shadow_s = real(finish - start, dp)/rate
        self%depth_error = 0
        self%normal_error = 0
        if (.not. self%annular) self%mask_errors = 0
        do i = 1, size(self%hits)
            x = self%origins(1, i)
            associate (hit => self%hits(i))
                if (hit%unresolved .or. hit%object /= 1 .or. .not. ieee_is_finite(hit%distance)) then
                  error stop "Unresolved or missing CAD query"
                end if
                if (hit%kind /= self%cells(i)) error stop "Shadow and primary visibility disagree"
                if (self%annular) then
                    if (hit%face /= 6 .or. hit%kind /= 3) error stop "Unexpected annulus query owner"
                    self%depth_error = max(self%depth_error, abs(hit%distance - 2))
                    cosine = abs(dot_product(down, hit%normal))
                    if (.not. ieee_is_finite(cosine)) error stop "Nonfinite annulus normal"
                    self%normal_error = max(self%normal_error, acos(min(1.0_dp, cosine))*180/acos(-1.0_dp))
                    cycle
                end if
                if (hit%kind /= merge(2, 4, abs(x) <= radius*sqrt(0.5_dp))) then
                    self%mask_errors = self%mask_errors + 1
                    cycle
                end if
                if (hit%kind == 4) then
                    if (hit%cell /= 1 .or. abs(hit%distance - 2) > 1e-10_dp) error stop "Incorrect mesh pick"
                    cycle
                end if
                z = sqrt(radius**2 - x**2)
                depth = abs(hit%distance - (2.5_dp - z))
                normal = [x, 0.0_dp, z]/radius
                cosine = dot_product(normal, hit%normal)
                if (.not. ieee_is_finite(cosine)) error stop "Invalid face normal"
                self%depth_error = max(self%depth_error, depth)
                self%normal_error = max(self%normal_error, acos(min(1.0_dp, max(-1.0_dp, cosine)))*180/acos(-1.0_dp))
            end associate
        end do
        if (self%direct .or. self%annular) then
            if (self%depth_error > 1.0e-9_dp .or. self%normal_error > 1.0e-4_dp) error stop "Surface accuracy check failed"
        end if
        if (self%direct .and. self%mask_errors /= 0) error stop "Direct visibility check failed"
    end subroutine measure_paired

    subroutine prepare(self, width, height, grid, area_samples, queries, geometry)
        character(*), intent(in) :: geometry
        class(enclosure), intent(out) :: self
        integer, intent(in) :: width, height, grid, area_samples, queries
        integer, parameter :: di(4) = [0, 1, 1, 0], dj(4) = [0, 0, 1, 1]
        type(light) :: lamp
        type(diagnostic) :: issue
        real(dp) :: x, y, center(3)
        integer :: face, i, j, k, corner, status
        logical :: ok

        self%paired = geometry /= "native"
        self%annular = index(geometry, "annulus-") == 1
        self%direct = geometry == "nurbs" .or. geometry == "annulus-nurbs"
        status = 0
        if (.not. self%paired) allocate (self%faces(3*grid**2), stat=status)
        if (status == 0) allocate (self%hits(queries), stat=status)
        if (status == 0) allocate (self%origins(3, queries), stat=status)
        if (status == 0) allocate (self%distances(queries), stat=status)
        if (status == 0) allocate (self%cells(queries), stat=status)
        if (status /= 0) error stop "Cannot allocate benchmark geometry and queries"
        if (self%annular) then
            self%grid = grid
            self%quads = merge(0, 4*grid, self%direct)
            self%width = width
            self%height = height
            do i = 1, queries
                x = 2*acos(-1.0_dp)*(i - 0.5_dp)/queries
                self%origins(:, i) = [5 + 1.5_dp*cos(x), -9.0_dp, 2 + 1.5_dp*sin(x)]
            end do
            call self%model%prepare_materials([3], [1], ok)
            do face = 1, 6
                if (ok) call self%model%set_material(3, 1, face, [50, 180, 190]*1.0_dp, ok)
            end do
        else if (self%paired) then
            call prepare_arch(self, grid, queries)
            call self%model%prepare_materials([2], [1], ok, meshes=[.true.], mesh_color=[175, 175, 180]*1.0_dp)
            if (ok) call self%model%set_material(2, 1, 1, [210, 65, 35]*1.0_dp, ok, metallic=0.25_dp, roughness=0.3_dp)
        else
            self%quads = size(self%faces)
            k = 0
            do face = 1, 3
                do j = 1, grid
                    do i = 1, grid
                        k = k + 1
                        associate (quad => self%faces(k))
                            quad%object = face
                            quad%face = 1
                            quad%cell = i + grid*(j - 1)
                            do corner = 1, 4
                                x = 2.0_dp*(i - 1 + di(corner))/grid - 1
                                y = 2.0_dp*(j - 1 + dj(corner))/grid - 1
                                select case (face)
                                case (1)
                                    quad%xyz(:, corner) = [x, y, 0.12_dp*(1 - x*x)*(1 - y*y)*cos(8*x)*cos(8*y)]
                                case (2)
                                    quad%xyz(:, corner) = [-1.0_dp, x, y + 1]
                                case default
                                    quad%xyz(:, corner) = [1.0_dp, -x, y + 1]
                                end select
                            end do
                        end associate
                    end do
                end do
            end do

            ! Aim straight down at the bilinear midpoint of each selected cell.
            ! The timed refit doubles the height of the floor before these queries.
            do i = 1, queries
                k = 1 + int(int(i - 1, int64)*grid**2/queries)
                center = sum(self%faces(k)%xyz, dim=2)/4
                self%origins(:, i) = [center(1:2), 2.0_dp]
                self%distances(i) = 2.0_dp - 2*center(3)
                self%cells(i) = k
            end do

            call self%model%prepare_materials([2, 2, 2], [1, 2, 3], ok)
            if (ok) call self%model%set_material(2, 1, 1, [170, 175, 180]*1.0_dp, ok)
            if (ok) call self%model%set_material(2, 2, 1, [210, 65, 35]*1.0_dp, ok)
            if (ok) call self%model%set_material(2, 3, 1, [35, 110, 210]*1.0_dp, ok)
        end if
        if (.not. ok) error stop "Cannot prepare materials"
        call self%model%freeze(ok, issue)
        if (.not. ok) error stop issue%get_message()
        self%lens%scale = 0.45_dp*height
        ! An irrational squared scale keeps pixel centers off the tangent circles.
        if (self%annular) self%lens%scale = min(width, height)/(2 + sqrt(6.0_dp))
        self%lens%screen = 0.5_dp*[width, height]
        if (area_samples > 0) then
            lamp = light(kind=light_rectangle, position=[0.35_dp, 0.5_dp, 1.8_dp], samples=area_samples, shadows=.true.)
            call self%model%set_lights([lamp], self%lens, metres_per_unit=1.0_dp, ok=ok, diagnostic=issue)
            if (.not. ok) error stop issue%get_message()
        end if
    end subroutine prepare

    subroutine measure_index(self, build_s, refit_s, query_s)
        class(enclosure), intent(inout) :: self
        real(dp), intent(out) :: build_s, refit_s, query_s
        real(dp), parameter :: down(3) = [0, 0, -1]
        type(diagnostic) :: issue
        integer(int64) :: start, finish, rate
        integer :: i, floor_cells
        logical :: ok

        if (self%paired) then
            call measure_paired(self, build_s, refit_s, query_s)
            return
        end if
        ! Recycle the same buffer. Its allocation and preparation are never timed.
        if (.not. allocated(self%faces)) call self%model%take_faces(self%faces)
        floor_cells = size(self%faces)/3
        call system_clock(start, rate)
        call self%model%build(self%faces, ok, diagnostic=issue)
        call system_clock(finish)
        if (.not. ok) error stop issue%get_message()
        if (self%model%count() /= 3*floor_cells) error stop "Unexpected scene size"
        build_s = real(finish - start, dp)/rate

        call self%model%take_faces(self%faces)
        do i = 1, floor_cells
            self%faces(i)%xyz(3, :) = 2*self%faces(i)%xyz(3, :)
        end do
        call system_clock(start)
        call self%model%refit(self%faces, ok, issue)
        call system_clock(finish)
        if (.not. ok) error stop issue%get_message()
        refit_s = real(finish - start, dp)/rate

        call system_clock(start)
        do i = 1, size(self%hits)
            call self%model%pick(self%origins(:, i), down, 4.0_dp, 0.0_dp, self%hits(i))
        end do
        call system_clock(finish)
        query_s = real(finish - start, dp)/rate
        do i = 1, size(self%hits)
            associate (hit => self%hits(i))
                if (hit%kind /= 2 .or. hit%object /= 1 .or. hit%face /= 1 .or. hit%cell /= self%cells(i)) then
                  error stop "Incorrect refitted face identity"
                end if
                if (.not. all(ieee_is_finite([hit%distance, hit%uv]))) error stop "Nonfinite ray intersection"
                if (abs(hit%distance - self%distances(i)) > 1.0e-10_dp .or. maxval(abs(hit%uv - 0.5_dp)) > 1.0e-10_dp) then
                  error stop "Incorrect bilinear ray intersection"
                end if
            end associate
        end do

        ! Restore the exact input heights and the original index layout before sampling.
        call self%model%take_faces(self%faces)
        do i = 1, floor_cells
            self%faces(i)%xyz(3, :) = self%faces(i)%xyz(3, :)/2
        end do
        call self%model%refit(self%faces, ok, issue)
        if (.not. ok) error stop issue%get_message()
    end subroutine measure_index
end module benchmark_render_scene

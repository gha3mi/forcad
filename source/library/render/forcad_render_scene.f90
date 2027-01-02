!> World-space visibility over CAD spans and native bilinear quads. The projection solver is
!! shared with rasterization and picking, including both roots of a folded face.
module forcad_render_scene

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int32, int64, real32

    use forcad_core, only: mesh, quad_perimeter, coordinate_frame => frame, rk, surface, volume, surface_query, &
        surface_workspace, surface_hit, ray_found, ray_miss, topology, hex_face_perimeters
    use forcad_render_appearance, only: surface_detail, texture_binding, raster_mapping, texture_quad
    use forcad_render_camera, only: viewport_camera
    use forcad_render_diagnostics, only: debug, render_error
    use forcad_render_environment, only: environment_cache, environment_settings
    use forcad_render_kinds, only: dp
    use forcad_render_lights, only: prepared_lights, light_source
    use forcad_render_texture, only: srgb_to_linear, raster_texture

    implicit none(type, external)
    private

    public :: resolve_material, map_hit
    public :: projected_quad, quad_map, cross2, quad_point, refract_ray, absorption_factor

    type, public :: visibility_quad
        real(dp) :: xyz(3, 4) = 0 !! World coordinates in perimeter order.
        integer :: kind = 2, object = 0, part = 0, face = 0, cell = 0 !! 2 surface, 3 volume, 4 mesh
    end type visibility_quad

    !> One immutable geometry snapshot per source surface or active volume side.
    !! Each BVH leaf points into its parent's control net by element number.
    type, public :: render_patch
        private
        type(surface_query) :: geometry
        integer :: kind = 0, object = 0, member = 0, side = 0, order(2) = 0
    contains

        procedure, private :: prepare_surface, prepare_side
        generic :: prepare => prepare_surface, prepare_side
        procedure :: bytes => patch_bytes
        procedure :: count => span_count
    end type render_patch

    type, public :: visibility_hit
        integer :: kind = 0, object = 0, part = 0, face = 0, cell = 0 !! Kind zero indicates a miss.
        real(dp) :: distance = huge(1.0_dp), uv(2) = 0
        real(dp) :: xyz(3, 4) = 0, normal(3) = 0 !! World corners and unit normal in native winding.
        logical :: ambiguous = .false. !! A singular, tangent or conflicting boundary crossing.
        logical :: direct = .false., unresolved = .false., front = .false.
        ! Direct hits preserve CAD parameters (VW, WU or UV for volume sides).
        ! Quad hits use local perimeter coordinates. Only quads supply corners.
        real(dp) :: point(3) = 0, tangent(3, 2) = 0, uvw(3) = 0, domain(2, 2) = 0
    end type visibility_hit

    !> Cumulative diagnostics for one caller. Keep one instance per worker.
    !! Hits count successful rays. Roots minus rejected counts accepted face
    !! intersections (a nearer face can subsequently replace a prior hit).
    !! Node tests count the per-ray search, excluding the shared bundle cull.
    type, public :: visibility_stats
        integer(int64) :: nearest = 0, shadows = 0, nodes = 0, leaves = 0, faces = 0
        integer(int64) :: solves = 0, roots = 0, rejected = 0, hits = 0
        integer(int64) :: unresolved = 0, iterations = 0, subdivisions = 0
    end type visibility_stats

    type :: bounds_node
        real(dp) :: bounds(3, 2) = 0
        ! A leaf has a contiguous quad range or (-patch, span). Interior nodes address two children
        ! and cache the longest axis for front-to-back traversal.
        integer :: first = 0, last = 0, axis = 0, mask = 0
    end type bounds_node

    integer, parameter :: face_bytes = storage_size(visibility_quad()) / 8, node_bytes = storage_size(bounds_node()) / 8
    integer, parameter :: leaf_target = 4
    integer, parameter :: order_bytes = storage_size(0) / 8
    integer, parameter :: max_roots = 24
    integer, parameter, public :: min_shadow_bundle = 4
    ! At most 30 distinct interleaved bits, then balanced splits of tied keys.
    integer, parameter :: tree_depth = 30 + bit_size(0)

    ! A small descriptor per visible face. All quads use the same material
    ! table and original images, independent of visibility from the camera.
    type, public :: ray_finish
        real(dp) :: rgb(3) = 255, metallic = 0, roughness = 0.5_dp, opacity = 1
        integer :: material = 0, binding = 0, width = 0
    end type ray_finish

    ! The index and appearance tables share the same lifetime. Texture data
    ! stays in caller-owned image buffers and is borrowed only during drawing.
    type, public :: visibility_index
        private
        type(visibility_quad), allocatable :: quads(:)
        type(render_patch), allocatable :: patches(:)
        type(bounds_node), allocatable :: nodes(:)
        integer, allocatable :: order(:)
        integer, allocatable :: first(:, :) !! (kind-1, object) -> first face.
        type(ray_finish), allocatable :: faces(:)
        type(texture_binding), allocatable :: bindings(:)
        type(surface_detail), allocatable :: details(:)
        type(prepared_lights), public :: lights = prepared_lights()
        type(environment_cache), public, allocatable :: sky
        integer(int64) :: generation = 0
        integer :: used = 0, spans = 0, largest(2) = 0
        real(dp) :: scale = 0
        real(dp), allocatable :: linear(:, :)
    contains

        ! Construction and ownership
        procedure, non_overridable, private :: build_mesh, build_meshes, build_surface, build_volume
        procedure, non_overridable, private :: build_quads
        generic :: build => build_mesh, build_meshes, build_surface, build_volume, build_quads
        procedure :: refit
        procedure :: refit_range
        procedure :: take_faces
        procedure :: move_to
        procedure :: clear

        ! Appearance
        procedure :: prepare_materials
        procedure :: set_material
        procedure :: take_details
        procedure :: mapped_material
        procedure :: bind_texture
        procedure :: set_lights
        procedure :: set_environment
        procedure :: freeze
        procedure, non_overridable :: is_frozen

        ! Scene and ray queries
        procedure :: revision => scene_revision
        procedure :: count => face_count
        procedure :: direct_count
        procedure :: reserve
        procedure :: workspace_bytes
        procedure :: bytes => index_bytes
        procedure, nopass :: storage
        procedure :: bounds
        procedure :: front_distance
        procedure, non_overridable, private :: pick_ray, pick_cad
        generic :: pick => pick_ray, pick_cad
        procedure :: nearest => nearest_hit
        procedure :: is_blocked
        procedure :: trace_shadow
        procedure :: trace_shadows

        ! Geometry and optics
        procedure, nopass :: quad_map
        procedure, nopass :: quad_point
        procedure, nopass :: refract_ray
        procedure, nopass :: absorption_factor
    end type visibility_index

    type(visibility_index), parameter, public :: empty_scene = visibility_index()

    ! Detached textures for a worker. Yield at row boundaries and copy each image once.
    type, public :: texture_transfer
        type(raster_texture), allocatable :: images(:)
        integer(int64) :: remaining = 0
        integer, private :: binding = 0, plane = 0, row = 1
    contains

        procedure :: advance => advance_transfer
        procedure :: pending => transfer_pending
    end type texture_transfer

    type :: projected_quad
        real(dp) :: origin(3), u(3), v(3), uv(3), a, det
    end type projected_quad

contains

    pure subroutine prepare_surface(self, part, object, ok, member, changed)
        class(render_patch), intent(inout) :: self
        type(surface), intent(in) :: part
        integer, intent(in) :: object
        logical, intent(out) :: ok
        integer, optional, intent(in) :: member, changed(:)

        self%kind = 0
        self%object = object
        self%side = 1
        self%member = 0
        if (present(member)) self%member = member
        ok = min(self%member, object) >= 0
        if (ok) call self%geometry%prepare(part, ok, changed)
        if (ok) then
            self%kind = 2
            self%order = 1 + part%degree()
        end if
    end subroutine prepare_surface

    pure subroutine prepare_side(self, part, object, side, ok, member)
        class(render_patch), intent(inout) :: self
        type(volume), intent(in) :: part
        integer, intent(in) :: object, side
        logical, intent(out) :: ok
        integer, optional, intent(in) :: member
        integer :: axis

        self%kind = 0
        self%object = object
        self%side = side
        self%member = 0
        if (present(member)) self%member = member
        ok = min(self%member, object) >= 0
        if (ok) call self%geometry%prepare(part, side, ok)
        if (ok) then
            self%kind = 3
            axis = (side + 1) / 2
            self%order = 1 + [part%degree(mod(axis, 3) + 1), part%degree(mod(axis + 1, 3) + 1)]
        end if
    end subroutine prepare_side

    pure integer(int64) function patch_bytes(self, payload_only) result(bytes)
        class(render_patch), intent(in) :: self
        logical, optional, intent(in) :: payload_only
        bytes = self%geometry%bytes() - storage_size(self%geometry) / 8
        if (present(payload_only)) then
            if (payload_only) return
        end if
        bytes = bytes + storage_size(self) / 8
    end function patch_bytes

    pure integer function span_count(self) result(n)
        class(render_patch), intent(in) :: self
        n = 0
        if (self%kind /= 0) n = self%geometry%count()
    end function span_count

    !> Reserve scratch once per worker before a series of queries.
    pure subroutine reserve(self, work, ok)
        class(visibility_index), intent(in) :: self
        type(surface_workspace), intent(inout) :: work
        logical, intent(out) :: ok
        ok = .true.
        if (.not. allocated(self%patches)) return
        call self%patches(self%largest(1))%geometry%reserve(work, ok)
        if (ok .and. self%largest(1) /= self%largest(2)) call self%patches(self%largest(2))%geometry%reserve(work, ok)
    end subroutine reserve

    pure integer(int64) function workspace_bytes(self) result(bytes)
        class(visibility_index), intent(in) :: self
        integer :: axis

        bytes = 0
        if (self%spans == 0) return
        axis = maxval(self%patches(self%largest(2))%order)
        bytes = self%patches(self%largest(1))%geometry%workspace_bytes(axis)
    end function workspace_bytes

    subroutine build_surface(self, part, finish, ok, diagnostic, bindings)
        class(visibility_index), intent(inout) :: self
        type(surface), intent(in) :: part
        type(surface_detail), intent(in) :: finish
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        type(texture_binding), optional, intent(in) :: bindings(:)
        call build_patch_index(self, finish, ok, diagnostic, bindings, sheet = part)
    end subroutine build_surface

    subroutine build_volume(self, part, finish, ok, diagnostic, bindings)
        class(visibility_index), intent(inout) :: self
        type(volume), intent(in) :: part
        type(surface_detail), intent(in) :: finish
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        type(texture_binding), optional, intent(in) :: bindings(:)
        call build_patch_index(self, finish, ok, diagnostic, bindings, solid = part)
    end subroutine build_volume

    subroutine build_patch_index(self, finish, ok, diagnostic, bindings, sheet, solid)
        class(visibility_index), intent(inout) :: self
        type(surface_detail), intent(in) :: finish
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        type(texture_binding), optional, intent(in) :: bindings(:)
        type(surface), optional, intent(in) :: sheet
        type(volume), optional, intent(in) :: solid
        type(visibility_index) :: table
        type(visibility_quad), allocatable :: quads(:)
        type(render_patch), allocatable :: patches(:)
        integer :: i, side, kind, stat, n
        logical :: active(6)

        ok = .false.
        n = 0
        if (present(bindings)) n = size(bindings)
        if (.not. finish%is_valid() .or. finish%binding > n) then
            call render_error(diagnostic, 2486, "build", "Invalid material or texture reference.", &
                "Check the finish and image bindings.")
            return
        end if
        active = .false.
        kind = 2
        if (present(sheet)) then
            active(1) = .true.
        else
            kind = 3
            active = topology%exterior_faces([(solid%parameter_wrapping(i), i = 1, 3)])
        end if
        if (.not. any(active)) goto 100
        allocate(patches(count(active)), stat = stat)
        if (stat == 0) allocate(quads(0), stat = stat)
        if (stat /= 0) goto 200
        i = 0
        do side = 1, 6
            if (.not. active(side)) cycle
            i = i + 1
            if (present(sheet)) then
                call patches(i)%prepare(sheet, 1, ok)
            else
                call patches(i)%prepare(solid, 1, side, ok)
            end if
            if (.not. ok) goto 100
        end do
        call table%prepare_materials([kind], [1], ok)
        if (.not. ok) goto 200
        if (present(bindings)) allocate(table%bindings(n), source = bindings, stat = stat)
        if (stat /= 0) goto 200
        if (finish%is_active()) allocate(table%details(1), source = finish, stat = stat)
        if (stat /= 0) goto 200
        table%faces = ray_finish(finish%rgb, finish%metallic, finish%roughness, finish%opacity, &
            merge(1, 0, allocated(table%details)), finish%binding, finish%width)
        call table%freeze(ok, diagnostic)
        if (.not. ok) return
        call table%build(quads, ok, diagnostic = diagnostic, patches = patches)
        if (ok) call table%move_to(self)
        return
        100 call render_error(diagnostic, 2487, "build", "Cannot prepare the CAD boundary.", &
            "Supply a valid three-dimensional patch with an active side.")
        return
        200 ok = .false.
        call render_error(diagnostic, 2481, "build", "Insufficient memory for the scene.", &
            "Reduce the number of spans or release unused buffers.")
    end subroutine build_patch_index

    !> Both ranks borrow the meshes only during construction.
    subroutine build_mesh(self, part, finish, ok, diagnostic, bindings)
        class(visibility_index), intent(inout) :: self
        type(mesh), intent(in) :: part
        type(surface_detail), intent(in) :: finish
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        type(texture_binding), optional, intent(in) :: bindings(:)
        call build_mesh_index(self, [finish], ok, diagnostic, bindings, single = part)
    end subroutine build_mesh

    subroutine build_meshes(self, parts, finishes, ok, diagnostic, bindings)
        class(visibility_index), intent(inout) :: self
        type(mesh), intent(in) :: parts(:)
        type(surface_detail), intent(in) :: finishes(:)
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        type(texture_binding), optional, intent(in) :: bindings(:)
        call build_mesh_index(self, finishes, ok, diagnostic, bindings, parts = parts)
    end subroutine build_meshes

    !> Retain source IDs and stage both tables before replacing a live scene.
    subroutine build_mesh_index(self, finishes, ok, diagnostic, bindings, single, parts)
        class(visibility_index), intent(inout) :: self
        type(surface_detail), intent(in) :: finishes(:)
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        type(texture_binding), optional, intent(in) :: bindings(:)
        class(mesh), optional, intent(in) :: single, parts(:)
        type :: mesh_exterior
            integer, allocatable :: owners(:), sides(:)
        end type mesh_exterior
        type(mesh_exterior), allocatable :: exterior(:)
        type(visibility_quad), allocatable :: faces(:)
        type(visibility_index) :: table
        integer, allocatable :: nodes(:, :), owners(:)
        integer :: i, num_faces, stat, object_index, num_details, num_bindings
        integer(int64) :: quad_count
        logical :: valid, valid_material

        ok = .false.
        if (size(finishes) == 0 .or. size(finishes, kind = int64) * 6 > huge(num_faces)) goto 100
        if (present(parts)) then
            if (size(parts) /= size(finishes)) goto 100
        end if
        valid_material = .true.
        num_details = 0
        num_bindings = 0
        if (present(bindings)) num_bindings = size(bindings)
        allocate(table%first(3, size(finishes)), stat = stat)
        if (stat /= 0) goto 200
        table%first = 0
        quad_count = 0
        num_faces = 0
        do object_index = 1, size(finishes)
            if (present(parts)) then
                call measure_part(parts(object_index))
            else
                call measure_part(single)
            end if
            if (.not. valid_material) goto 110
            if (.not. valid) goto 100
        end do
        allocate(faces(quad_count), stat = stat)
        if (stat == 0) allocate(table%faces(num_faces), stat = stat)
        if (stat == 0 .and. num_details > 0) allocate(table%details(num_details), stat = stat)
        num_details = 0
        if (stat == 0 .and. present(bindings)) allocate(table%bindings(num_bindings), source = bindings, stat = stat)
        if (stat /= 0) goto 200
        i = 0
        do object_index = 1, size(finishes)
            if (present(parts)) then
                call emit_part(parts(object_index))
            else
                call emit_part(single)
            end if
            if (.not. valid) goto 100
        end do
        call table%freeze(ok, diagnostic)
        if (.not. ok) return
        call build_quads(table, faces, ok, diagnostic = diagnostic)
        if (.not. ok) return
        call table%move_to(self)
        return
        100 call render_error(diagnostic, 2480, "build", "Invalid surface or volume mesh.", &
            "Supply a material per mesh and valid native node IDs and sample counts.")
        return
        110 call render_error(diagnostic, 2486, "build", "Invalid material or texture reference.", &
            "Check RGB, unit fractions and the detail and binding indices.")
        return
        200 call render_error(diagnostic, 2481, "build", "Insufficient memory for the scene.", &
            "Reduce the sample counts.")

    contains

        subroutine measure_part(part)
            type(mesh), intent(in) :: part
            integer :: cell_counts(3), num_coordinates
            integer(int64) :: plane_cells

            valid = .false.
            if (.not. allocated(part%points) .or. .not. allocated(part%cells)) return
            num_coordinates = size(part%points, 2)
            if (num_coordinates < 1 .or. num_coordinates > 3 .or. size(part%cells, 1) == 0) return
            associate (f => finishes(object_index))
                valid_material = f%is_valid() .and. f%binding >= 0 .and. f%binding <= num_bindings
                if (.not. valid_material) return
                if (f%is_active()) num_details = num_details + 1
            end associate
            select case (size(part%cells, 2))
            case (4)
                table%first(1, object_index) = num_faces + 1
                num_faces = num_faces + 1
                quad_count = quad_count + size(part%cells, 1, kind = int64)
            case (8)
                table%first(2, object_index) = num_faces + 1
                num_faces = num_faces + 6
                if (all(part%samples == 1)) then
                    if (.not. allocated(exterior)) then
                        allocate(exterior(size(finishes)), stat = stat)
                        if (stat /= 0) return
                    end if
                    associate (boundary => exterior(object_index))
                        call part%exterior(boundary%owners, boundary%sides, valid)
                        if (.not. valid) return
                        quad_count = quad_count + size(boundary%owners, kind = int64)
                    end associate
                    valid = quad_count <= huge(i)
                    return
                end if
                if (any(part%samples < 2)) return
                cell_counts = part%samples - 1
                plane_cells = int(cell_counts(1), int64) * cell_counts(2)
                if (plane_cells > huge(0) / cell_counts(3)) return
                if (plane_cells * cell_counts(3) /= size(part%cells, 1)) return
                quad_count = quad_count + 2 * (plane_cells + int(cell_counts(2), int64) * cell_counts(3) + &
                    int(cell_counts(1), int64) * cell_counts(3))
            case default
                return
            end select
            if (quad_count > huge(i)) return
            valid = .true.
        end subroutine measure_part

        subroutine emit_part(part)
            type(mesh), intent(in) :: part
            integer :: j, side, patch_rank, num_coordinates, cell, d, ids(4), side_size
            logical :: on_boundary, joined
            type(ray_finish) :: finish

            valid = .false.
            patch_rank = trailz(size(part%cells, 2))
            num_coordinates = size(part%points, 2)
            associate (f => finishes(object_index))
                finish = ray_finish(f%rgb, f%metallic, f%roughness, f%opacity, 0, f%binding, f%width)
                if (f%is_active()) then
                    num_details = num_details + 1
                    table%details(num_details) = f
                    finish%material = num_details
                end if
            end associate
            joined = patch_rank == 3 .and. all(part%samples == 1)
            do side = 1, merge(1, 6, patch_rank == 2)
                table%faces(table%first(patch_rank - 1, object_index) + side - 1) = finish
            end do
            do side = 1, merge(6, 1, patch_rank == 3 .and. .not. joined)
                if (joined) then
                    side_size = size(exterior(object_index)%owners)
                else if (patch_rank == 3) then
                    call part%boundary(side, nodes, owners, on_boundary)
                    if (.not. on_boundary) return
                    side_size = size(owners)
                else
                    side_size = size(part%cells, 1)
                end if
                do j = 1, side_size
                    if (joined) then
                        cell = exterior(object_index)%owners(j)
                        ids = part%cells(cell, hex_face_perimeters(:, exterior(object_index)%sides(j)))
                    else if (patch_rank == 3) then
                        cell = owners(j)
                        ids = nodes(j, quad_perimeter)
                    else
                        cell = j
                        ids = part%cells(j, quad_perimeter)
                        if (any(ids < 1) .or. any(ids > size(part%points, 1))) return
                    end if
                    i = i + 1
                    faces(i)%kind = patch_rank
                    faces(i)%object = object_index
                    faces(i)%cell = cell
                    faces(i)%face = side
                    if (joined) faces(i)%face = exterior(object_index)%sides(j)
                    do d = 1, num_coordinates
                        faces(i)%xyz(d, :) = part%points(ids, d)
                    end do
                end do
            end do
            valid = .true.
        end subroutine emit_part
    end subroutine build_mesh_index

    pure subroutine pick_ray(self, origin, direction, limit, tolerance, hit, work)
        class(visibility_index), intent(in) :: self
        real(dp), intent(in) :: origin(3), direction(3), limit, tolerance
        type(visibility_hit), intent(out) :: hit
        type(surface_workspace), optional, intent(inout) :: work
        call nearest_hit(self, origin, direction, limit, 7, tolerance, hit, work = work)
    end subroutine pick_ray

    !> Pick a CAD face through the camera. Supply the previous hit distance
    !! to continue through a translucent layer along the same ray.
    pure subroutine pick_cad(self, camera, xy, hit, after, work)
        class(visibility_index), intent(in) :: self
        type(viewport_camera), intent(in) :: camera
        real(dp), intent(in) :: xy(2)
        type(visibility_hit), intent(out) :: hit
        real(dp), optional, intent(in) :: after
        type(surface_workspace), optional, intent(inout) :: work
        real(dp) :: front, origin(3), ray(3), start

        start = 0
        if (present(after)) then
            if (.not. ieee_is_finite(after) .or. after < 0 .or. after >= huge(start)) then
                hit%unresolved = .true.
                return
            end if
            ! Core accepts a closed lower endpoint with a rounding margin.
            ! Advance by the same tie width used to group one crossing.
            start = after + min(huge(after) - after, 32 * max(epsilon(start), real(epsilon(1.0_rk), dp)) * after)
        end if
        front = self%front_distance(camera%center, camera%basis(3, :))
        call camera%output_ray(xy, front, [0.0_dp, 0.0_dp], 0.0_dp, origin, ray)
        call nearest_hit(self, origin, ray, huge(start), 3, start, hit, work = work)
    end subroutine pick_cad

    pure logical function transfer_pending(self)
        class(texture_transfer), intent(in) :: self
        transfer_pending = self%binding > 0
    end function transfer_pending

    ! Detach only referenced images, one row at a time. Never copy a shared
    ! image twice. Callers choose a byte budget per packet, with one row as
    ! the smallest indivisible unit and 4 MiB as the normal packet size.
    subroutine advance_transfer(self, source, images, ok, packet_bytes)
        class(texture_transfer), intent(inout) :: self
        type(visibility_index), intent(in) :: source
        type(raster_texture), allocatable, intent(in) :: images(:)
        logical, intent(out) :: ok
        integer(int64), optional, intent(in) :: packet_bytes
        integer :: id, stat, n, j, levels
        integer(int64) :: allowance

        ok = .true.
        if (.not. allocated(source%bindings)) return
        if (size(source%bindings) == 0) return
        ok = .false.
        if (.not. allocated(images)) return
        if (self%binding == 0) then
            n = maxval(source%bindings%image)
            if (n < 1 .or. n > size(images)) return
            self%remaining = self%remaining - int(n, int64) * (storage_size(raster_texture()) / 8)
            if (self%remaining <= 0) return
            allocate(self%images(n), stat = stat)
            if (stat /= 0) return
            self%binding = 1
        end if
        allowance = 1048576_int64
        if (present(packet_bytes)) allowance = max(1_int64, packet_bytes / 4)
        do while (self%binding <= size(source%bindings))
            id = source%bindings(self%binding)%image
            if (id > size(self%images) .or. id > size(images)) return
            if (id > 0) then
                associate (src => images(id), dst => self%images(id))
                    if (allocated(src%pixels) .and. (.not. allocated(dst%pixels) .or. self%plane > 0 .or. self%row > 1)) then
                        levels = 0
                        if (allocated(src%mips)) levels = size(src%mips)
                        if (levels > 0 .and. .not. allocated(dst%mips)) then
                            self%remaining = self%remaining - int(levels, int64) * (storage_size(src%mips) / 8)
                            if (self%remaining < 0) return
                            allocate(dst%mips(levels), stat = stat)
                            if (stat /= 0) return
                        end if
                        do while (self%plane <= 2 * levels)
                            j = (self%plane + 1) / 2
                            if (allowance <= 0) then
                                ok = .true.
                                return
                            end if
                            if (self%plane == 0) then
                                call copy_rows(src%pixels, dst%pixels)
                            else if (mod(self%plane, 2) == 1) then
                                call copy_rows(src%mips(j)%pixels, dst%mips(j)%pixels)
                            else
                                call copy_rows(src%mips(j)%data, dst%mips(j)%data)
                            end if
                            if (stat /= 0) return
                            if (self%row > 1) then
                                ok = .true.
                                return
                            end if
                            self%plane = self%plane + 1
                        end do
                    end if
                end associate
            end if
            self%plane = 0
            self%binding = self%binding + 1
        end do
        self%binding = 0
        ok = .true.
    contains

        subroutine copy_rows(src, dst)
            integer(int32), allocatable, intent(in) :: src(:, :)
            integer(int32), allocatable, intent(inout) :: dst(:, :)
            integer :: width, height, last

            stat = 0
            if (.not. allocated(src)) return
            width = size(src, 1)
            height = size(src, 2)
            if (.not. allocated(dst)) then
                self%remaining = self%remaining - 4 * size(src, kind = int64)
                stat = 1
                if (self%remaining < 0) return
                allocate(dst(width, height), stat = stat)
                if (stat /= 0) return
            end if
            if (any(shape(dst) /= shape(src))) then
                stat = 1
                return
            end if
            last = int(min(int(height, int64), self%row - 1 + max(1_int64, allowance / max(1, width))))
            dst(:, self%row:last) = src(:, self%row:last)
            allowance = allowance - int(width, int64) * (last - self%row + 1)
            self%row = 1
            if (last < height) self%row = last + 1
        end subroutine copy_rows
    end subroutine advance_transfer

    ! Stage the appearance table separately from expensive, reusable geometry.
    ! Object zero is valid during construction. Volume sides use native order.
    subroutine prepare_materials(self, kinds, objects, ok, meshes, mesh_color)
        class(visibility_index), intent(inout) :: self
        integer, intent(in) :: kinds(:), objects(:)
        logical, intent(out) :: ok
        logical, optional, intent(in) :: meshes(:)
        real(dp), optional, intent(in) :: mesh_color(3)
        integer, allocatable :: first(:, :)
        type(ray_finish), allocatable :: faces(:)
        integer(int64) :: total
        integer :: i, width, n, stat

        ok = .false.
        if (size(kinds) /= size(objects)) return
        if (any(kinds < 2 .or. kinds > 3) .or. any(objects < 0)) return
        total = size(kinds, kind = int64) + 5 * count(kinds == 3, kind = int64)
        width = max(0, maxval(objects))
        if (present(meshes)) then
            total = total + count(meshes, kind = int64)
            width = max(width, size(meshes))
        end if
        if (total >= huge(n) .or. width == huge(width)) return
        allocate(first(3, 0:width), stat = stat)
        if (stat == 0) allocate(faces(total), stat = stat)
        if (stat /= 0) return
        first = 0
        n = 0
        do i = 1, size(objects)
            first(kinds(i) - 1, objects(i)) = n + 1
            n = n + merge(6, 1, kinds(i) == 3)
        end do
        if (present(meshes)) then
            do i = 1, size(meshes)
                if (.not. meshes(i)) cycle
                n = n + 1
                first(3, i) = n
                if (present(mesh_color)) faces(n)%rgb = mesh_color
            end do
        end if
        call thaw(self)
        if (allocated(self%bindings)) deallocate(self%bindings)
        if (allocated(self%details)) deallocate(self%details)
        call move_alloc(first, self%first)
        call move_alloc(faces, self%faces)
        ok = .true.
    end subroutine prepare_materials

    ! Preserve references held by band workers when the owner is a target.
    subroutine take_details(self, details)
        class(visibility_index), target, intent(inout) :: self
        type(surface_detail), allocatable, target, intent(inout) :: details(:)

        call thaw(self)
        call move_alloc(details, self%details)
    end subroutine take_details

    subroutine set_material(self, kind, object, side, rgb, ok, detail, binding, metallic, roughness, opacity)
        class(visibility_index), intent(inout) :: self
        integer, intent(in) :: kind, object, side
        real(dp), intent(in) :: rgb(3)
        logical, intent(out) :: ok
        integer, optional, intent(in) :: detail, binding
        real(dp), optional, intent(in) :: metallic, roughness, opacity
        integer :: i
        type(ray_finish) :: finish

        ok = .false.
        i = lookup(self, kind, object, side)
        if (i == 0) return
        finish%rgb = rgb
        if (present(detail)) finish%material = detail
        if (present(binding)) finish%binding = binding
        if (present(metallic)) finish%metallic = metallic
        if (present(roughness)) finish%roughness = roughness
        if (present(opacity)) finish%opacity = opacity
        if (min(finish%material, finish%binding) < 0 .or. finish%binding > size(self%faces)) return
        if (.not. all(ieee_is_finite([rgb, finish%metallic, finish%roughness, finish%opacity]))) return
        if (any(rgb < 0 .or. rgb > 255)) return
        if (min(finish%metallic, finish%roughness, finish%opacity) < 0 .or. &
            max(finish%metallic, finish%roughness, finish%opacity) > 1) return
        call thaw(self)
        self%faces(i) = finish
        ok = .true.
    end subroutine set_material

    pure integer function mapped_material(self, kind, object, side) result(id)
        class(visibility_index), intent(in) :: self
        integer, intent(in) :: kind, object, side
        integer :: i

        id = 0
        i = lookup(self, kind, object, side)
        if (i == 0) return
        if (self%faces(i)%binding > 0) id = self%faces(i)%material
    end function mapped_material

    ! Bind after staging the faces. Storage scales with mapped faces only.
    subroutine bind_texture(self, kind, object, side, image, mapping, counts, ok, attachment, field)
        class(visibility_index), intent(inout) :: self
        integer, intent(in) :: kind, object, side, image, counts(2)
        type(raster_mapping), intent(in) :: mapping
        logical, intent(out) :: ok
        type(coordinate_frame), optional, intent(in) :: attachment
        logical, optional, intent(in) :: field
        type(texture_binding), allocatable :: table(:)
        integer :: i, slot, stat, capacity

        ok = .false.
        i = lookup(self, kind, object, side)
        if (i == 0) return
        slot = self%faces(i)%binding
        if (slot < 1) return
        capacity = 0
        if (allocated(self%bindings)) capacity = size(self%bindings)
        if (slot > capacity) then
            allocate(table(maxval(self%faces%binding)), stat = stat)
            if (stat /= 0) return
            if (capacity > 0) table(:capacity) = self%bindings
            call move_alloc(table, self%bindings)
        end if
        call self%bindings(slot)%bind(image, mapping, counts, face = merge(side, 5, kind == 3), &
            attachment = attachment, field = field)
        self%faces(i)%width = counts(1)
        self%generation = self%generation + 1
        ok = self%bindings(slot)%image > 0
    end subroutine bind_texture

    pure subroutine thaw(self)
        class(visibility_index), intent(inout) :: self
        self%generation = self%generation + 1
        if (allocated(self%linear)) deallocate(self%linear)
    end subroutine thaw

    pure subroutine freeze(self, ok, diagnostic)
        use forcad_render_kinds, only: dp
        use forcad_render_diagnostics, only: debug, render_error
        class(visibility_index), intent(inout) :: self
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        integer :: i, stat

        call thaw(self)
        ok = .false.
        if (.not. allocated(self%faces)) then
            call render_error(diagnostic, 2452, "freeze_scene", "The face table is missing.", &
                "Prepare ray materials first.")
            return
        end if
        if (allocated(self%details)) then
            do i = 1, size(self%details)
                if (self%details(i)%is_valid()) cycle
                call render_error(diagnostic, 2453, "freeze_scene", "Invalid material.", "Check the detail settings.")
                return
            end do
        end if
        allocate(self%linear(3, size(self%faces)), stat = stat)
        if (stat /= 0) then
            call render_error(diagnostic, 2409, "freeze_scene", "Cannot allocate the color table.", &
                "Reduce the face count.")
            return
        end if
        do concurrent (i = 1:size(self%faces))
            self%linear(:, i) = srgb_to_linear(self%faces(i)%rgb)
        end do
        ok = .true.
    end subroutine freeze

    pure integer function lookup(self, kind, object, face) result(i)
        class(visibility_index), intent(in) :: self
        integer, intent(in) :: kind, object, face
        integer :: side

        i = 0
        if (.not. allocated(self%first)) return
        if (kind < 2 .or. kind > 4 .or. object < lbound(self%first, 2) .or. object > ubound(self%first, 2)) return
        side = merge(face, 1, kind == 3)
        if (side < 1 .or. side > 6) return
        i = self%first(kind - 1, object)
        if (i > 0) i = i + side - 1
    end function lookup

    pure logical function is_frozen(self)
        class(visibility_index), intent(in) :: self
        is_frozen = allocated(self%linear)
    end function is_frozen

    ! One table lookup per ray, with no public access to mutable face slots.
    pure subroutine resolve_material(self, hit, finish, detail, rgb, ok)
        type(visibility_index), intent(in) :: self
        type(visibility_hit), intent(in) :: hit
        type(ray_finish), intent(out) :: finish
        type(surface_detail), intent(out) :: detail
        real(dp), intent(out) :: rgb(3)
        logical, intent(out) :: ok
        integer :: i

        i = lookup(self, hit%kind, hit%object, hit%face)
        ok = i > 0
        if (.not. ok) return
        finish = self%faces(i)
        if (finish%material > 0 .and. allocated(self%details)) then
            if (finish%material <= size(self%details)) detail = self%details(finish%material)
        end if
        if (allocated(self%linear)) then
            rgb = self%linear(:, i)
        else
            if (finish%material > 0) ok = detail%is_valid()
            rgb = srgb_to_linear(finish%rgb)
        end if
    end subroutine resolve_material

    pure subroutine map_hit(self, finish, hit, images, pattern, id)
        type(visibility_index), intent(in) :: self
        type(ray_finish), intent(in) :: finish
        type(visibility_hit), intent(in) :: hit
        type(raster_texture), intent(in) :: images(:)
        type(texture_quad), intent(out) :: pattern
        integer, intent(out) :: id
        integer :: base, level

        id = 0
        if (.not. allocated(self%bindings)) return
        if (finish%binding < 1 .or. finish%binding > size(self%bindings)) return
        associate (binding => self%bindings(finish%binding))
            if (hit%direct) then
                call binding%map_point(images, hit%point, hit%tangent, hit%normal, hit%uv, hit%domain, pattern, id)
                return
            end if
            if (finish%width < 2 .or. hit%cell < 1) return
            base = hit%cell + (hit%cell - 1) / (finish%width - 1)
            call binding%map_quad(images, hit%xyz, base, 1, pattern, level)
            if (level >= 0) id = binding%image
        end associate
    end subroutine map_hit

    subroutine set_lights(self, sources, camera, metres_per_unit, ok, diagnostic)
        class(visibility_index), intent(inout) :: self
        type(light_source), intent(in) :: sources(:)
        type(viewport_camera), intent(in) :: camera
        real(dp), intent(in) :: metres_per_unit
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        type(prepared_lights) :: prepared

        call prepared%prepare(sources, camera, metres_per_unit, ok, diagnostic)
        if (.not. ok) return
        call prepared%move_to(self%lights)
        self%generation = self%generation + 1
    end subroutine set_lights

    subroutine set_environment(self, settings, ok, pixels, revision, max_work_bytes, diagnostic)
        class(visibility_index), intent(inout) :: self
        type(environment_settings), intent(in) :: settings
        logical, intent(out) :: ok
        real(real32), optional, intent(in) :: pixels(:, :, :)
        integer(int64), optional, intent(in) :: revision, max_work_bytes
        type(debug), optional, intent(out) :: diagnostic
        integer :: stat
        logical :: create

        create = .not. allocated(self%sky)
        if (create) then
            allocate(self%sky, stat = stat)
            if (stat /= 0) then
                ok = .false.
                call render_error(diagnostic, 2409, "set_environment", "Cannot allocate environment.", &
                    "Release unused render buffers.")
                return
            end if
        end if
        call self%sky%prepare(settings, ok, pixels, revision, max_work_bytes, diagnostic)
        if (ok) self%generation = self%generation + 1
        if (create .and. .not. ok) deallocate(self%sky)
    end subroutine set_environment

    pure integer(int64) function scene_revision(self)
        class(visibility_index), intent(in) :: self
        scene_revision = self%generation
    end function scene_revision

    subroutine move_to(self, destination)
        class(visibility_index), intent(inout) :: self
        class(visibility_index), intent(inout) :: destination
        call destination%clear()
        call move_alloc(self%sky, destination%sky)
        call self%lights%move_to(destination%lights)
        call move_alloc(self%first, destination%first)
        call move_alloc(self%faces, destination%faces)
        call move_alloc(self%linear, destination%linear)
        call move_alloc(self%details, destination%details)
        call move_alloc(self%bindings, destination%bindings)
        self%generation = self%generation + 1
        call move_alloc(self%quads, destination%quads)
        call move_alloc(self%patches, destination%patches)
        call move_alloc(self%nodes, destination%nodes)
        call move_alloc(self%order, destination%order)
        destination%used = self%used
        destination%spans = self%spans
        destination%largest = self%largest
        self%spans = 0
        self%largest = 0
        destination%scale = self%scale
        self%used = 0
        self%scale = 0
    end subroutine move_to

    ! The root encloses every native face, including after a refit.
    pure subroutine bounds(self, lower, upper, valid)
        class(visibility_index), intent(in) :: self
        real(dp), intent(out) :: lower(3), upper(3)
        logical, intent(out) :: valid
        lower = 0
        upper = 0
        valid = self%used > 0 .and. allocated(self%nodes)
        if (.not. valid) return
        lower = self%nodes(1)%bounds(:, 1)
        upper = self%nodes(1)%bounds(:, 2)
    end subroutine bounds

    pure real(dp) function front_distance(self, center, axis) result(distance)
        !! Start parallel camera rays in front of every face, even when the
        !! target is outside the scene. The root already encloses every grid.
        class(visibility_index), intent(in) :: self
        real(dp), intent(in) :: center(3), axis(:)
        distance = 0
        if (self%used == 0 .or. size(axis) /= 3) return
        associate (root => self%nodes(1))
            distance = dot_product(merge(root%bounds(:, 2), root%bounds(:, 1), axis > 0) - center, axis)
        end associate
        distance = distance + max(1.0_dp, self%scale, abs(distance)) * 1.0e-6_dp
    end function front_distance

    pure subroutine refract_ray(incident, normal, ratio, outgoing, fresnel, tir)
        !! Unit incident ray, either unit normal orientation and n_incident/n_transmitted.
        !! Return the reflected direction if the boundary admits no transmitted ray.
        real(dp), intent(in) :: incident(3), normal(3), ratio
        real(dp), intent(out) :: outgoing(3), fresnel
        logical, intent(out) :: tir
        real(dp) :: n(3), tangent(3), ci, ct, st, rs, rp

        outgoing = incident
        fresnel = 0
        tir = .false.
        if (.not. all(ieee_is_finite([ratio, normal]))) return
        if (ratio <= 0 .or. ratio == 1) return
        if (maxval(abs(normal)) < tiny(1.0_dp)) return
        ci = dot_product(incident, normal)
        n = -sign(1.0_dp, ci) * normal
        ci = min(1.0_dp, abs(ci))
        tangent = incident + ci * n
        st = min(1.0_dp, norm2(tangent))
        if (ratio > 1) then
            if (st >= 1 / ratio) then
                tir = .true.
                outgoing = incident + 2 * ci * n
                fresnel = 1
                return
            end if
        end if
        st = min(1.0_dp, ratio * st)
        ct = sqrt((1 - st) * (1 + st))
        outgoing = ratio * tangent - ct * n
        ! Exact unpolarized dielectric reflectance, including grazing incidence.
        if (ci == 0 .or. ct == 0) then
            fresnel = 1
            return
        end if
        rs = (ratio * ci - ct) / (ratio * ci + ct)
        rp = (ci - ratio * ct) / (ci + ratio * ct)
        fresnel = 0.5_dp * (rs * rs + rp * rp)
    end subroutine refract_ray

    pure function absorption_factor(tint, distance, absorption_distance) result(factor)
        !! Beer-Lambert transmission. Tint is linear RGB after one absorption distance.
        real(dp), intent(in) :: tint(3), distance, absorption_distance
        real(dp) :: factor(3), lengths

        factor = 1
        if (.not. all(ieee_is_finite([tint, distance, absorption_distance]))) return
        if (distance <= 0 .or. absorption_distance <= 0) return
        ! At this many lengths even the nearest tint below one has decayed to zero.
        lengths = distance / max(absorption_distance, distance * (epsilon(1.0_dp) / 2048))
        factor = max(0.0_dp, min(1.0_dp, tint))
        where (factor > 0 .and. factor < 1) factor = factor**lengths
    end function absorption_factor

    pure function quad_map(points) result(map)
        real(dp), intent(in) :: points(3, 4)
        type(projected_quad) :: map

        map%origin = points(:, 1)
        map%u = points(:, 2) - points(:, 1)
        map%v = points(:, 4) - points(:, 1)
        map%uv = points(:, 3) - points(:, 4) - map%u
        map%a = cross2(map%uv(:2), map%u(:2))
        map%det = cross2(map%u(:2), map%v(:2))
    end function quad_map

    pure real(dp) function cross2(a, b)
        real(dp), intent(in) :: a(2), b(2)
        cross2 = a(1) * b(2) - a(2) * b(1)
    end function cross2

    pure subroutine quad_point(map, xy, uv, depth, hit, half_open, limit)
        type(projected_quad), intent(in) :: map
        real(dp), intent(in) :: xy(2)
        real(dp), intent(out) :: uv(2), depth
        logical, intent(out) :: hit
        logical, intent(in) :: half_open
        real(dp), optional, intent(in) :: limit
        integer :: n

        call solve_quad(map, xy, uv, depth, hit, half_open, limit, n)
    end subroutine quad_point

    pure subroutine solve_quad(map, xy, uv, depth, hit, half_open, limit, n)
        integer, intent(out) :: n
        real(dp), optional, intent(in) :: limit
        type(projected_quad), intent(in) :: map
        real(dp), intent(in) :: xy(2)
        real(dp), intent(out) :: uv(2), depth
        logical, intent(out) :: hit
        logical, intent(in) :: half_open
        real(dp), parameter :: tol = 32 * epsilon(1.0_dp)
        real(dp) :: r(2), b, c, discriminant, root, roots(2), u, v, d, h(2), jac
        integer :: i

        n = 0
        hit = .false.
        depth = -huge(1.0_dp)
        uv = 0
        r = xy - map%origin(:2)
        b = cross2(r, map%uv(:2)) - map%det
        c = cross2(r, map%v(:2))
        if (abs(map%a) <= tol * abs(b)) then
            if (b == 0) return
            roots(1) = -c / b
            n = 1
        else
            discriminant = b * b - 4 * map%a * c
            if (discriminant < -tol * (b * b + abs(4 * map%a * c))) return
            discriminant = max(0.0_dp, discriminant)
            root = -0.5_dp * (b + sign(sqrt(discriminant), b))
            if (root == 0) then
                roots(1) = -b / (2 * map%a)
                n = 1
            else
                roots = [root / map%a, c / root]
                n = 2
            end if
        end if
        do i = 1, n
            u = roots(i)
            if (u < -tol .or. u > 1 + tol) cycle
            h = map%v(:2) + u * map%uv(:2)
            if (abs(h(1)) > abs(h(2))) then
                v = (r(1) - u * map%u(1)) / h(1)
            else
                if (h(2) == 0) cycle
                v = (r(2) - u * map%u(2)) / h(2)
            end if
            if (v < -tol .or. v > 1 + tol) cycle
            if (half_open .and. min(u, v, 1 - u, 1 - v) <= tol) then
                jac = cross2(map%u(:2) + v * map%uv(:2), h)
                if (u <= tol .and. .not. owns_edge(-h, jac)) cycle
                if (u >= 1 - tol .and. .not. owns_edge(h, jac)) cycle
                if (v <= tol .and. .not. owns_edge(map%u(:2), jac)) cycle
                if (v >= 1 - tol .and. .not. owns_edge(-map%u(:2) - map%uv(:2), jac)) cycle
            end if
            d = map%origin(3) + u * map%u(3) + v * (map%v(3) + u * map%uv(3))
            if (d < depth) cycle
            if (present(limit)) then
                if (d > limit) cycle
            end if
            depth = d
            uv = max(0.0_dp, min(1.0_dp, [u, v]))
            hit = .true.
        end do
    end subroutine solve_quad

    ! A rectilinear projection separates in U and V, even for warped cells.
    pure subroutine solve_rect(p, uv, depth, found, tol, n)
        integer, intent(out) :: n
        real(dp), intent(in) :: p(3, 4), tol
        real(dp), intent(out) :: uv(2), depth
        logical, intent(out) :: found
        real(dp) :: width(2), u, v, du
        real(dp), parameter :: edge = 32 * epsilon(1.0_dp)

        n = 0
        found = .false.
        depth = -huge(depth)
        width = p(:2, 3) - p(:2, 1)
        if (width(1) * width(2) == 0) return
        n = 1
        u = (-p(1, 1) * width(2)) / (width(1) * width(2))
        v = -p(2, 1) / width(2)
        if (min(u, v) < -edge .or. max(u, v) > 1 + edge) return
        du = p(3, 2) - p(3, 1)
        depth = p(3, 1) + u * du + v * (p(3, 4) - p(3, 1) + u * (p(3, 3) - p(3, 4) - du))
        uv = max(0.0_dp, min(1.0_dp, [u, v]))
        found = depth <= -tol
    end subroutine solve_rect

    pure logical function owns_edge(tangent, jac)
        real(dp), intent(in) :: tangent(2), jac
        real(dp) :: delta(2)

        delta = sign(1.0_dp, jac) * tangent
        owns_edge = delta(2) > 0 .or. (delta(2) == 0 .and. delta(1) < 0)
    end function owns_edge

    pure integer function face_count(self) result(n)
        class(visibility_index), intent(in) :: self
        n = 0
        if (allocated(self%quads)) n = size(self%quads) + self%spans
    end function face_count

    pure integer function direct_count(self) result(n)
        class(visibility_index), intent(in) :: self
        n = self%spans
    end function direct_count

    pure integer(int64) function node_capacity(n, spans) result(nodes)
        integer(int64), intent(in) :: n
        integer, intent(in) :: spans
        ! Cut windows are spaced by the target number of faces. A full
        ! binary tree needs exactly one fewer internal node than leaves.
        nodes = spans
        if (n > 0) nodes = nodes + 1 + (n - 1) / leaf_target
        nodes = max(0_int64, 2 * nodes - 1)
    end function node_capacity

    pure integer(int64) function storage(n, patches, patch_count) result(bytes)
        !! Peak build bytes including prepared geometry, permutation, bounds tree
        !! and temporary Morton keys or mixed-scene leaf sorting buffers.
        !! Before preparation pass patch_count instead, to budget for empty
        !! descriptors. Add payload bytes as patches are prepared and check
        !! storage(n, patches) before building the full mixed hierarchy.
        integer(int64), intent(in) :: n
        type(render_patch), optional, intent(in) :: patches(:)
        integer, optional, intent(in) :: patch_count
        integer(int64) :: total, nodes
        integer :: i, spans, m
        type(render_patch) :: descriptor

        bytes = huge(bytes)
        if (n < 0 .or. n >= huge(0) .or. n > int(z"7FFFFFFF", int64)) return
        if (n > 0) then
            if (huge(bytes) / n < face_bytes + order_bytes + node_bytes) return
        end if
        total = n * (face_bytes + order_bytes)
        if (present(patch_count)) then
            if (present(patches) .or. patch_count < 0 .or. n + patch_count >= huge(0)) return
            total = total + int(patch_count, int64) * (storage_size(descriptor) / 8)
        end if
        spans = 0
        if (present(patches)) then
            do i = 1, size(patches)
                m = patches(i)%count()
                if (m < 1 .or. n + spans + m >= huge(0)) return
                spans = spans + m
                total = total + patches(i)%bytes()
            end do
        end if
        nodes = node_capacity(n, spans)
        if (nodes >= huge(0)) return
        ! The radix work array is released before node allocation. Keep
        ! the keys through leaf partitioning and release them before sorting spans.
        bytes = n * order_bytes
        if (spans > 0 .and. nodes > 1) bytes = max(bytes, 3 * order_bytes * ((nodes + 1) / 2))
        bytes = total + nodes * node_bytes + bytes
    end function storage

    pure integer(int64) function index_bytes(self) result(bytes)
        !! Retained storage, including a partition awaiting a refit.
        class(visibility_index), intent(in) :: self
        integer :: i
        bytes = 0
        if (allocated(self%quads)) bytes = size(self%quads, kind = int64) * face_bytes
        if (allocated(self%order)) bytes = bytes + size(self%order, kind = int64) * order_bytes
        if (allocated(self%nodes)) bytes = bytes + size(self%nodes, kind = int64) * node_bytes
        if (allocated(self%patches)) then
            do i = 1, size(self%patches)
                bytes = bytes + self%patches(i)%bytes()
            end do
        end if
    end function index_bytes

    subroutine take_faces(self, quads, overwrite)
        !! Transfer the native buffer to the caller for in-place editing.
        !! Queries miss until refit or build installs the replacement scene.
        class(visibility_index), intent(inout) :: self
        type(visibility_quad), allocatable, intent(out) :: quads(:)
        logical, optional, intent(in) :: overwrite !! True only if replacing every face and identity.
        logical :: restore

        restore = .true.
        if (present(overwrite)) restore = .not. overwrite
        if (restore .and. self%used > 0 .and. allocated(self%quads)) call reorder(self%quads, self%order, .true.)
        self%generation = self%generation + 1
        call move_alloc(self%quads, quads)
    end subroutine take_faces

    subroutine clear(self)
        class(visibility_index), intent(inout) :: self
        if (allocated(self%sky)) deallocate(self%sky)
        self%lights = prepared_lights()
        if (allocated(self%first)) deallocate(self%first)
        if (allocated(self%faces)) deallocate(self%faces)
        if (allocated(self%details)) deallocate(self%details)
        if (allocated(self%bindings)) deallocate(self%bindings)
        call thaw(self)
        call clear_geometry(self)
    end subroutine clear

    subroutine clear_geometry(self)
        class(visibility_index), intent(inout) :: self
        self%generation = self%generation + 1
        if (allocated(self%quads)) deallocate(self%quads)
        if (allocated(self%patches)) deallocate(self%patches)
        if (allocated(self%nodes)) deallocate(self%nodes)
        if (allocated(self%order)) deallocate(self%order)
        self%used = 0
        self%spans = 0
        self%largest = 0
        self%scale = 0
    end subroutine clear_geometry

    pure logical function valid_face(q) result(valid)
        type(visibility_quad), intent(in) :: q
        valid = q%kind >= 2 .and. q%kind <= 4 .and. all(ieee_is_finite(q%xyz))
        if (valid) valid = maxval(abs(q%xyz)) < huge(1.0_dp) / 16
    end function valid_face

    subroutine build_quads(self, quads, ok, allocation_status, diagnostic, patches)
        !! Take ownership of a complete scene. The caller retains invalid input.
        class(visibility_index), intent(inout) :: self
        type(visibility_quad), allocatable, intent(inout) :: quads(:)
        logical, intent(out) :: ok
        integer, intent(out), optional :: allocation_status
        type(debug), optional, intent(out) :: diagnostic
        type(render_patch), optional, allocatable, intent(inout) :: patches(:)
        integer :: n, status, first_leaf, i, j, leaf, spans
        integer, allocatable :: keys(:)
        logical :: valid

        call clear_geometry(self)
        ok = .false.
        if (present(allocation_status)) allocation_status = 0
        valid = allocated(quads)
        if (valid) valid = lbound(quads, 1) == 1
        if (valid) then
            if (present(patches)) then
                valid = allocated(patches)
                if (valid) valid = lbound(patches, 1) == 1
                if (valid) valid = storage(size(quads, kind = int64), patches) /= huge(0_int64)
            else
                valid = storage(size(quads, kind = int64)) /= huge(0_int64)
            end if
        end if
        if (.not. valid) then
            call render_error(diagnostic, 2410, "build_index", "Invalid visibility buffer or face count.", &
                "Provide one-based quad and prepared patch buffers within the index capacity.")
            return
        end if
        n = size(quads)
        spans = 0
        if (present(patches)) then
            do i = 1, size(patches)
                spans = spans + patches(i)%count()
            end do
        end if
        if (n + spans > 0) then
            allocate(self%order(n), stat = status)
            valid = status == 0
            if (valid .and. n > 0) call spatial_order(quads, self%order, keys, valid, status)
            if (valid) allocate(self%nodes(node_capacity(int(n, int64), spans)), stat = status)
            if (.not. valid .or. status /= 0) then
                if (present(allocation_status)) allocation_status = status
                if (status /= 0) then
                    call render_error(diagnostic, 2410, "build_index", "Cannot allocate the visibility index.", &
                        "Check the number of faces and available memory.")
                else
                    call render_error(diagnostic, 2410, "build_index", "Invalid face type or corner coordinates.", &
                        "Use a surface, volume or mesh face with finite, representable coordinates.")
                end if
                call self%clear()
                return
            end if
        end if
        self%generation = self%generation + 1
        call move_alloc(quads, self%quads)
        if (spans > 0) call move_alloc(patches, self%patches)
        self%spans = spans
        if (n + spans > 0) then
            self%used = size(self%nodes)
            ! All parents precede their children, so reverse refit stays linear.
            first_leaf = 1 + self%used / 2
            if (n > 0) then
                call reorder(self%quads, self%order, .false.)
                call build_leaves(self, first_leaf, keys)
                deallocate(keys)
            end if
            if (spans > 0) then
                leaf = self%used - spans
                ! Net area and longest polynomial axis govern the two
                ! independent worker buffers. Cache their separate maxima.
                self%largest = 1
                do i = 1, size(self%patches)
                    associate (order => self%patches(i)%order)
                        if (product(order) > product(self%patches(self%largest(1))%order)) self%largest(1) = i
                        if (maxval(order) > maxval(self%patches(self%largest(2))%order)) self%largest(2) = i
                    end associate
                    do j = 1, self%patches(i)%count()
                        leaf = leaf + 1
                        call enclose_span(self%nodes(leaf), self%patches(i), i, j)
                    end do
                end do
                call sort_leaves(self%nodes(first_leaf:), status)
                if (status /= 0) then
                    if (present(allocation_status)) allocation_status = status
                    call self%take_faces(quads)
                    call move_alloc(self%patches, patches)
                    call clear_geometry(self)
                    call render_error(diagnostic, 2410, "build_index", "Cannot sort visibility leaves.", &
                        "Reduce the number of spans or release unused buffers.")
                    return
                end if
            end if
            call link_nodes(self%nodes, first_leaf, self%used, 1)
            self%scale = maxval(self%nodes(1)%bounds(:, 2) - self%nodes(1)%bounds(:, 1))
        end if
        ok = .true.
    end subroutine build_quads

    ! Keep each leaf contiguous during traversal, but return the caller's
    ! original order for editing. The cycle walk needs constant scratch space.
    ! The sign bit marks visited entries until the permutation is complete.
    pure subroutine reorder(faces, order, restore)
        type(visibility_quad), intent(inout) :: faces(:)
        integer, intent(inout) :: order(:)
        logical, intent(in) :: restore
        type(visibility_quad) :: carry, next_face
        integer :: i, j, k
        do i = 1, size(order)
            if (order(i) < 0 .or. order(i) == i) cycle
            k = i
            carry = faces(k)
            do
                j = order(k)
                order(k) = -j
                if (restore) then
                    next_face = faces(j)
                    faces(j) = carry
                    carry = next_face
                else if (j == i) then
                    faces(k) = carry
                else
                    faces(k) = faces(j)
                end if
                if (j == i) exit
                k = j
            end do
        end do
        order = abs(order)
    end subroutine reorder

    subroutine enclose(node, faces)
        type(bounds_node), intent(inout) :: node
        type(visibility_quad), intent(in) :: faces(:)
        real(dp) :: margin(3)
        integer :: i

        node%bounds(:, 1) = huge(1.0_dp)
        node%bounds(:, 2) = -huge(1.0_dp)
        node%mask = 0
        do i = node%first, node%last
            associate (q => faces(i))
                node%bounds(:, 1) = min(node%bounds(:, 1), minval(q%xyz, dim = 2))
                node%bounds(:, 2) = max(node%bounds(:, 2), maxval(q%xyz, dim = 2))
                node%mask = ibset(node%mask, q%kind - 2)
            end associate
        end do
        ! A ray on a shared edge must enter both adjacent bounds after rounding.
        margin = 16 * epsilon(1.0_dp) * max(abs(node%bounds(:, 1)), abs(node%bounds(:, 2))) + tiny(1.0_dp)
        node%bounds(:, 1) = node%bounds(:, 1) - margin
        node%bounds(:, 2) = node%bounds(:, 2) + margin
    end subroutine enclose

    pure subroutine enclose_span(node, patch, id, element)
        type(bounds_node), intent(out) :: node
        type(render_patch), intent(in) :: patch
        integer, intent(in) :: id, element

        node%first = -id
        node%last = element
        node%mask = ibset(0, patch%kind - 2)
        node%bounds = real(patch%geometry%bounds(element), dp)
        ! Core rounds outwards in its own precision. Cover conversion to Render's precision too.
        if (rk /= dp) then
            node%bounds(:, 1) = nearest(node%bounds(:, 1), -1.0_dp)
            node%bounds(:, 2) = nearest(node%bounds(:, 2), 1.0_dp)
        end if
    end subroutine enclose_span

    pure integer function spread_bits(v) result(key)
        ! Interleave ten bits per coordinate to order cell centres along a Morton curve.
        integer, intent(in) :: v
        key = iand(ior(v, shiftl(v, 16)), int(z"030000FF"))
        key = iand(ior(key, shiftl(key, 8)), int(z"0300F00F"))
        key = iand(ior(key, shiftl(key, 4)), int(z"030C30C3"))
        key = iand(ior(key, shiftl(key, 2)), int(z"09249249"))
    end function spread_bits

    pure integer function spatial_key(q, lo, span) result(code)
        type(visibility_quad), intent(in) :: q
        real(dp), intent(in) :: lo(3), span(3)
        code = morton(sum(q%xyz, dim = 2), lo, span)
    end function spatial_key

    pure integer function morton(center, lo, span) result(code)
        real(dp), intent(in) :: center(3), lo(3), span(3)
        integer :: xyz(3)

        xyz = min(1023, int(((center - lo) / span) * 1024))
        code = ior(ior(spread_bits(xyz(1)), shiftl(spread_bits(xyz(2)), 1)), shiftl(spread_bits(xyz(3)), 2))
    end function morton

    ! A mixed scene sorts compact leaves only. Neither type of geometry moves.
    subroutine sort_leaves(leaves, status)
        type(bounds_node), intent(inout) :: leaves(:)
        integer, intent(out) :: status
        type(bounds_node) :: carry
        integer, allocatable :: keys(:), order(:), work(:)
        integer :: i, j, k, n
        real(dp) :: center(3), lo(3), hi(3), span(3)

        status = 0
        n = size(leaves)
        if (n <= 1) return
        allocate(keys(n), stat = status)
        if (status == 0) allocate(order(n), stat = status)
        if (status == 0) allocate(work(n), stat = status)
        if (status /= 0) return
        lo = huge(1.0_dp)
        hi = -lo
        do i = 1, n
            center = sum(leaves(i)%bounds, dim = 2)
            lo = min(lo, center)
            hi = max(hi, center)
        end do
        span = max(hi - lo, tiny(1.0_dp))
        do i = 1, n
            keys(i) = morton(sum(leaves(i)%bounds, dim = 2), lo, span)
            leaves(i)%axis = keys(i)
            work(i) = i
        end do
        call radix_pass(keys, work, order, 0)
        call radix_pass(keys, order, work, 10)
        call radix_pass(keys, work, order, 20)
        do i = 1, n
            if (order(i) == i) cycle
            carry = leaves(i)
            k = i
            do
                j = order(k)
                order(k) = k
                if (j == i) exit
                leaves(k) = leaves(j)
                k = j
            end do
            leaves(k) = carry
        end do
    end subroutine sort_leaves

    subroutine spatial_order(faces, order, keys, ok, status)
        type(visibility_quad), intent(in) :: faces(:)
        integer, intent(out) :: order(:), status
        integer, allocatable, intent(out) :: keys(:)
        logical, intent(out) :: ok
        integer, allocatable :: work(:)
        real(dp) :: lo(3), hi(3), span(3), center(3)
        integer :: i, n

        n = size(faces)
        ok = .false.
        status = 0
        lo = huge(1.0_dp)
        hi = -lo
        do i = 1, n
            if (.not. valid_face(faces(i))) return
            center = sum(faces(i)%xyz, dim = 2)
            lo = min(lo, center)
            hi = max(hi, center)
        end do
        span = max(hi - lo, tiny(1.0_dp))
        allocate(keys(n), stat = status)
        if (status /= 0) return
        if (n <= leaf_target .or. all(hi == lo)) then
            keys = 0
            do i = 1, n
                order(i) = i
            end do
            ok = .true.
            return
        end if
        ! Sort indices stably, using the destination as one of the two
        ! permutation buffers. No face data or packed key/index pairs are copied.
        allocate(work(n), stat = status)
        if (status /= 0) return
        do i = 1, n
            keys(i) = spatial_key(faces(i), lo, span)
            work(i) = i
        end do
        call radix_pass(keys, work, order, 0)
        call radix_pass(keys, order, work, 10)
        call radix_pass(keys, work, order, 20)
        ok = .true.
    end subroutine spatial_order

    subroutine radix_pass(keys, indices, sorted, bit)
        integer, intent(in) :: keys(:), indices(:), bit
        integer, intent(out) :: sorted(:)
        integer :: i, k, offset(0:1023), next, total

        offset = 0
        do i = 1, size(keys)
            k = ibits(keys(i), bit, 10)
            offset(k) = offset(k) + 1
        end do
        total = 0
        do k = 0, 1023
            next = total + offset(k)
            offset(k) = total
            total = next
        end do
        do i = 1, size(keys)
            k = ibits(keys(indices(i)), bit, 10)
            offset(k) = offset(k) + 1
            sorted(offset(k)) = indices(i)
        end do
    end subroutine radix_pass

    pure subroutine combine_bounds(parent, left, right)
        type(bounds_node), intent(inout) :: parent
        type(bounds_node), intent(in) :: left, right

        parent%bounds(:, 1) = min(left%bounds(:, 1), right%bounds(:, 1))
        parent%bounds(:, 2) = max(left%bounds(:, 2), right%bounds(:, 2))
        parent%mask = ior(left%mask, right%mask)
        parent%axis = maxloc(parent%bounds(:, 2) - parent%bounds(:, 1), dim = 1)
    end subroutine combine_bounds

    subroutine build_leaves(self, first_leaf, keys)
        class(visibility_index), intent(inout) :: self
        integer, intent(in) :: first_leaf
        integer, intent(in) :: keys(:)
        integer :: first, last, i, leaf, code, next, change, best, stop, leaves, n

        ! Avoid spanning a large spatial gap with a single leaf. Each cut
        ! owns a disjoint window around its equal-count position. Choose the
        ! largest Morton jump there. The permutation maps sorted positions
        ! to the original keys, so there is no second pass over face coordinates.

        n = size(self%order)
        leaves = self%used - self%spans - first_leaf + 1
        first = 1
        do leaf = first_leaf, self%used - self%spans
            last = n
            if (leaf < self%used - self%spans) then
                i = leaf - first_leaf + 1
                last = int(int(i, int64) * n / leaves)
                stop = int((2_int64 * i + 1) * n / (2_int64 * leaves))
                i = int((2_int64 * i - 1) * n / (2_int64 * leaves)) + 1
                best = 0
                code = keys(self%order(i))
                do while (i <= stop)
                    next = keys(self%order(i + 1))
                    change = ieor(code, next)
                    if (change > best) then
                        best = change
                        last = i
                    end if
                    code = next
                    i = i + 1
                end do
            end if
            associate (node => self%nodes(leaf))
                node%first = first
                node%last = last
                call enclose(node, self%quads)
                node%axis = keys(self%order(first))
            end associate
            first = last + 1
        end do
    end subroutine build_leaves

    recursive subroutine link_nodes(nodes, first, last, index)
        type(bounds_node), intent(inout) :: nodes(:)
        integer, intent(in) :: first, last, index
        integer :: middle, low, high, bit, left, right

        if (first == last) then
            nodes(index)%axis = 0
            return
        end if
        ! A split at the highest differing Morton bit separates spatial cells.
        ! If all keys tie, split by count to keep the depth bounded.
        middle = first + (last - first + 1) / 2
        if (nodes(first)%axis /= nodes(last)%axis) then
            bit = bit_size(0) - 1 - leadz(ieor(nodes(first)%axis, nodes(last)%axis))
            low = first
            high = last
            do while (low + 1 < high)
                if (btest(nodes(middle)%axis, bit)) then
                    high = middle
                else
                    low = middle
                end if
                middle = low + (high - low) / 2
            end do
            middle = high
        end if
        ! A subtree with m leaves occupies m-1 consecutive interior slots.
        left = merge(first, index + 1, middle - first == 1)
        right = merge(last, index + (middle - first), middle == last)
        call link_nodes(nodes, first, middle - 1, left)
        call link_nodes(nodes, middle, last, right)
        associate (node => nodes(index))
            node%first = left
            node%last = right
            call combine_bounds(node, nodes(left), nodes(right))
        end associate
    end subroutine link_nodes

    pure logical function same_identity(a, b) result(same)
        type(visibility_quad), intent(in) :: a, b
        same = a%kind == b%kind .and. a%object == b%object .and. a%part == b%part .and. a%face == b%face .and. &
            a%cell == b%cell
    end function same_identity

    subroutine refit_range(self, first, quads, ok, diagnostic)
        !! Replace a contiguous range in original scene order. Validate the entire
        !! edit before touching any leaf. No second index or scene copy is needed.
        class(visibility_index), intent(inout) :: self
        integer, intent(in) :: first
        type(visibility_quad), intent(in) :: quads(:)
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        integer :: i, j, k, child
        logical :: changed

        ok = first > 0 .and. self%used > 0 .and. allocated(self%quads) .and. size(quads) > 0
        if (ok) ok = size(quads, kind = int64) <= size(self%quads) - first + 1
        if (ok) then
            do i = 1, size(self%order)
                k = self%order(i) - first + 1
                if (k < 1 .or. k > size(quads)) cycle
                ok = valid_face(quads(k)) .and. same_identity(self%quads(i), quads(k))
                if (.not. ok) exit
            end do
        end if
        if (.not. ok) then
            call render_error(diagnostic, 2411, "refit_range", "Invalid face range or incompatible replacement.", &
                "Use original one-based face indices, matching identities and finite corners.")
            return
        end if
        self%generation = self%generation + 1
        do i = self%used, 1, -1
            associate (node => self%nodes(i))
                child = node%first
                if (node%axis > 0) then
                    call combine_bounds(node, self%nodes(child), self%nodes(node%last))
                else if (child > 0) then
                    changed = .false.
                    do j = child, node%last
                        k = self%order(j) - first + 1
                        if (k < 1 .or. k > size(quads)) cycle
                        self%quads(j) = quads(k)
                        changed = .true.
                    end do
                    if (changed) call enclose(node, self%quads)
                end if
            end associate
        end do
        self%scale = maxval(self%nodes(1)%bounds(:, 2) - self%nodes(1)%bounds(:, 1))
    end subroutine refit_range

    pure logical function valid_refit(self, quads, recycled) result(ok)
        class(visibility_index), intent(in) :: self
        type(visibility_quad), allocatable, intent(in) :: quads(:)
        logical, intent(in) :: recycled
        integer :: i

        ok = .false.
        if (.not. allocated(quads)) return
        if (lbound(quads, 1) /= 1) return
        if (recycled) then
            if (.not. allocated(self%order)) return
            if (size(quads, kind = int64) /= size(self%order)) return
            do i = 1, size(quads)
                if (.not. valid_face(quads(i))) return
            end do
        else
            if (size(quads, kind = int64) /= size(self%quads)) return
            do i = 1, size(quads)
                associate (a => self%quads(i), b => quads(self%order(i)))
                    if (.not. valid_face(b)) return
                    if (.not. same_identity(a, b)) return
                end associate
            end do
        end if
        ok = .true.
    end function valid_refit

    pure logical function compatible_patches(self, patches) result(ok)
        class(visibility_index), intent(in) :: self
        type(render_patch), allocatable, intent(in) :: patches(:)
        integer :: i, j

        ok = .false.
        if (.not. allocated(patches)) return
        if (lbound(patches, 1) /= 1) return
        if (self%spans == 0) then
            ok = size(patches) == 0
            return
        end if
        if (size(patches) /= size(self%patches)) return
        do i = 1, size(patches)
            associate (a => self%patches(i), b => patches(i))
                if (a%kind /= b%kind .or. a%object /= b%object .or. a%side /= b%side .or. a%member /= b%member) return
                if (a%count() /= b%count() .or. any(a%order /= b%order)) return
                do j = 1, a%count()
                    if (any(a%geometry%domain(j) /= b%geometry%domain(j))) return
                end do
            end associate
        end do
        ok = .true.
    end function compatible_patches

    subroutine refit(self, quads, ok, diagnostic, patches)
        !! An independent replacement must preserve face identities. After
        !! take_faces, rebuild every leaf and mask from the recycled buffer.
        class(visibility_index), intent(inout) :: self
        type(visibility_quad), allocatable, intent(inout) :: quads(:)
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        type(render_patch), optional, allocatable, intent(inout) :: patches(:)
        integer :: i, j, child
        logical :: recycled

        recycled = .not. allocated(self%quads)
        ok = valid_refit(self, quads, recycled)
        if (ok .and. present(patches)) ok = compatible_patches(self, patches)
        if (.not. ok) then
            call render_error(diagnostic, 2411, "refit_index", &
                "Replacement faces are invalid or incompatible with the index.", &
                "Preserve face identities, span domains and finite geometry, or build a new index.")
            return
        end if
        if (self%used > 0) call reorder(quads, self%order, .false.)
        if (present(patches) .and. self%spans > 0) call move_alloc(patches, self%patches)
        do i = self%used, 1, -1
            associate (node => self%nodes(i))
                child = node%first
                if (node%axis > 0) then
                    call combine_bounds(node, self%nodes(child), self%nodes(node%last))
                else if (child < 0) then
                    if (present(patches)) then
                        j = node%last
                        call enclose_span(node, self%patches(-child), -child, j)
                    end if
                else if (recycled) then
                    call enclose(node, quads)
                else
                    do j = node%first, node%last
                        if (any(quads(j)%xyz /= self%quads(j)%xyz)) then
                            call enclose(node, quads)
                            exit
                        end if
                    end do
                end if
            end associate
        end do
        self%generation = self%generation + 1
        call move_alloc(quads, self%quads)
        if (self%used > 0) self%scale = maxval(self%nodes(1)%bounds(:, 2) - self%nodes(1)%bounds(:, 1))
    end subroutine refit

    pure logical function is_blocked(self, origin, ray, limit, mask, tolerance) result(blocked)
        !! Query an open segment along a unit direction. For repeated direct
        !! rays, trace_shadow accepts reusable worker scratch and diagnostics.
        class(visibility_index), intent(in) :: self
        real(dp), intent(in) :: origin(3), ray(3), limit, tolerance
        integer, intent(in) :: mask
        call traverse(self, origin, ray, limit, mask, tolerance, blocked)
    end function is_blocked

    pure subroutine trace_shadow(self, origin, ray, limit, mask, tolerance, blocked, leaf, stats, work, source)
        !! Recheck the last blocker for nearby shadow rays. Start with leaf zero.
        !! A miss always falls back to the entire tree.
        type(visibility_stats), optional, intent(inout) :: stats
        type(surface_workspace), optional, intent(inout) :: work
        type(visibility_hit), optional, intent(in) :: source
        class(visibility_index), intent(in) :: self
        real(dp), intent(in) :: origin(3), ray(3), limit, tolerance
        integer, intent(in) :: mask
        logical, intent(out) :: blocked
        integer, intent(inout) :: leaf
        if (present(stats)) stats%shadows = stats%shadows + 1
        call traverse(self, origin, ray, limit, mask, tolerance, blocked, leaf = leaf, stats = stats, work = work, &
            source = source)
    end subroutine trace_shadow

    pure subroutine trace_shadows(self, origin, rays, limits, mask, tolerance, blocked, stats, work, source)
        !! Test a bundle of finite shadow segments from one surface point.
        !! Only the broad phase is shared. Each ray keeps its own direction,
        !! distance limit and native bilinear intersection tests.
        type(visibility_stats), optional, intent(inout) :: stats
        type(surface_workspace), optional, intent(inout) :: work
        type(visibility_hit), optional, intent(in) :: source
        class(visibility_index), intent(in) :: self
        real(dp), intent(in) :: origin(3), limits(:), rays(3, size(limits)), tolerance
        integer, intent(in) :: mask
        logical, intent(out) :: blocked(size(limits))
        integer :: i, n, leaf, roots(max_roots)
        real(dp) :: roundoff

        if (present(stats)) stats%shadows = stats%shadows + size(limits)
        blocked = .false.
        if (size(limits) == 0 .or. self%used == 0 .or. .not. allocated(self%quads) .or. iand(mask, 7) == 0) return
        if (.not. all(ieee_is_finite(origin)) .or. .not. ieee_is_finite(tolerance)) return
        if (tolerance < 0) return
        roundoff = 8 * spacing(maxval(abs(origin)))
        n = 1
        roots(1) = 1
        ! Keep small batches on the scalar path. Invalid samples are rejected
        ! individually there, without affecting the bounds of their neighbors.
        if (size(limits) >= min_shadow_bundle .and. self%used > 1) then
            if (all(ieee_is_finite(rays)) .and. all(ieee_is_finite(limits))) then
                call shadow_roots(self, origin, rays, max(roundoff, tolerance), maxval(limits), mask, roots, n)
                if (n == 0) return
            end if
        end if
        leaf = 0
        do i = 1, size(limits)
            call traverse(self, origin, rays(:, i), limits(i), mask, tolerance, blocked(i), leaf = leaf, &
                roots = roots(:n), bundle_roundoff = roundoff, stats = stats, work = work, source = source)
        end do
    end subroutine trace_shadows

    pure subroutine shadow_roots(self, origin, rays, start, limit, mask, roots, count)
        ! Enclose every ray at distance t by [origin+t*low, origin+t*high].
        ! A box can be discarded only if no positive t overlaps all three slabs.
        class(visibility_index), intent(in) :: self
        real(dp), intent(in) :: origin(3), rays(:, :), start, limit
        integer, intent(in) :: mask
        integer, intent(out) :: roots(max_roots), count
        integer :: stack(tree_depth), i, k, n
        real(dp) :: low(3), high(3), inv_low(3), inv_high(3), enter, leave, width

        low = minval(rays, dim = 2)
        high = maxval(rays, dim = 2)
        width = maxval(high - low)
        inv_low = 0
        inv_high = 0
        do k = 1, 3
            if (abs(low(k)) >= tiny(1.0_dp)) inv_low(k) = 1 / low(k)
            if (abs(high(k)) >= tiny(1.0_dp)) inv_high(k) = 1 / high(k)
        end do
        count = 0
        stack(1) = 1
        n = 1
        do while (n > 0)
            i = stack(n)
            n = n - 1
            associate (node => self%nodes(i))
                if (iand(node%mask, mask) == 0) cycle
                enter = start
                leave = limit
                do k = 1, 3
                    if (inv_low(k) > 0) then
                        enter = max(enter, (node%bounds(k, 1) - origin(k)) * inv_high(k))
                        leave = min(leave, (node%bounds(k, 2) - origin(k)) * inv_low(k))
                    else if (inv_high(k) < 0) then
                        enter = max(enter, (node%bounds(k, 2) - origin(k)) * inv_low(k))
                        leave = min(leave, (node%bounds(k, 1) - origin(k)) * inv_high(k))
                    else
                        ! Opposite or parallel directions have no shared exit.
                        enter = max(enter, (node%bounds(k, 1) - origin(k)) * inv_high(k), (node%bounds(k, &
                            2) - origin(k)) * inv_low(k))
                    end if
                end do
                if (enter > leave) cycle
                ! Share descent while the footprint at the entry plane fits
                ! half the widest slab. This is a work split only. Every root
                ! still goes through the exact per-ray bounds and hit tests.
                if (node%axis == 0 .or. enter * width > maxval(node%bounds(:, 2) - node%bounds(:, 1)) / 2) then
                    if (count == size(roots)) then
                        ! A wide or highly overlapping bundle can always start at the root.
                        count = 1
                        roots(1) = 1
                        return
                    end if
                    count = count + 1
                    roots(count) = i
                else
                    ! Collect far branches first so the ray stack visits near ones first.
                    k = node%axis
                    stack(n + 1) = merge(node%first, node%last, low(k) + high(k) >= 0)
                    stack(n + 2) = merge(node%last, node%first, low(k) + high(k) >= 0)
                    n = n + 2
                end if
            end associate
        end do
    end subroutine shadow_roots

    pure subroutine nearest_hit(self, origin, ray, limit, mask, tolerance, hit, stats, work, source)
        !! Return the closest positive intersection, including its native UV.
        !! Mask bits 0, 1 and 2 admit surfaces, volumes and meshes respectively.
        type(visibility_stats), optional, intent(inout) :: stats
        type(surface_workspace), optional, intent(inout) :: work
        type(visibility_hit), optional, intent(in) :: source
        class(visibility_index), intent(in) :: self
        real(dp), intent(in) :: origin(3), ray(3), limit, tolerance
        integer, intent(in) :: mask
        type(visibility_hit), intent(out) :: hit
        logical :: found

        if (present(stats)) stats%nearest = stats%nearest + 1
        call traverse(self, origin, ray, limit, mask, tolerance, found, hit, stats = stats, work = work, source = source)
        if (hit%kind == 0) return
        hit%front = dot_product(hit%normal, ray) < 0
        if (hit%direct) return
        hit%point = origin + hit%distance * ray
    end subroutine nearest_hit

    pure subroutine quad_frame(xyz, uv, tangent, normal)
        !! Evaluate both bilinear derivatives at the hit. Scale each independently
        !! before crossing them to handle extreme model units and aspect ratios.
        real(dp), intent(in) :: xyz(3, 4), uv(2)
        real(dp), intent(out) :: tangent(3, 2), normal(3)
        real(dp) :: u(3), v(3), length

        u = (1 - uv(2)) * (xyz(:, 2) - xyz(:, 1)) + uv(2) * (xyz(:, 3) - xyz(:, 4))
        v = (1 - uv(1)) * (xyz(:, 4) - xyz(:, 1)) + uv(1) * (xyz(:, 3) - xyz(:, 2))
        tangent(:, 1) = u
        tangent(:, 2) = v
        u = u / max(tiny(1.0_dp), maxval(abs(u)))
        v = v / max(tiny(1.0_dp), maxval(abs(v)))
        normal = [u(2) * v(3) - u(3) * v(2), u(3) * v(1) - u(1) * v(3), u(1) * v(2) - u(2) * v(1)]
        ! Both tangents were scaled to unit maximum magnitude. Squaring
        ! cannot overflow and an underflow is already far below tolerance.
        length = sqrt(dot_product(normal, normal))
        if (length > 32 * epsilon(1.0_dp)) then
            normal = normal / length
        else
            normal = 0
        end if
    end subroutine quad_frame

    pure subroutine crossing(kind, object, member, normal, singular, distance, roundoff, limit, hit, finish)
        integer, intent(in) :: kind, object, member
        real(dp), intent(in) :: normal(3), distance, roundoff, limit
        logical, intent(in) :: singular
        type(visibility_hit), intent(inout) :: hit
        real(dp), intent(out) :: finish
        real(dp), parameter :: tol = 32 * epsilon(1.0_dp)
        real(dp) :: tie, best
        logical :: ambiguous

        ambiguous = singular
        tie = max(roundoff, tol * distance)
        if (hit%kind /= 0 .and. abs(distance - hit%distance) <= tie) then
            ! Neighboring cells can represent a single smooth crossing on their shared edge.
            ambiguous = ambiguous .or. hit%ambiguous .or. kind /= hit%kind .or. object /= hit%object .or. &
                member /= hit%part .or. dot_product(normal, hit%normal) < 1 - tol
        end if
        hit%ambiguous = ambiguous
        ! Leave room to find tied faces even in a different branch of the index.
        best = min(hit%distance, distance)
        finish = best + min(limit - best, tie)
    end subroutine crossing

    pure subroutine record_hit(q, ray, uv, distance, roundoff, limit, hit, finish)
        type(visibility_quad), intent(in) :: q
        real(dp), intent(in) :: ray(3), uv(2), distance, roundoff, limit
        type(visibility_hit), intent(inout) :: hit
        real(dp), intent(out) :: finish
        real(dp) :: normal(3), tangent(3, 2)

        call quad_frame(q%xyz, uv, tangent, normal)
        call crossing(q%kind, q%object, q%part, normal, abs(dot_product(normal, ray)) <= 32 * epsilon(1.0_dp), &
            distance, roundoff, limit, hit, finish)
        if (distance < hit%distance) then
            if (hit%direct) then
                hit%direct = .false.
                hit%uvw = 0
                hit%domain = 0
            end if
            hit%kind = q%kind
            hit%distance = distance
            hit%uv = uv
            hit%object = q%object
            hit%part = q%part
            hit%face = q%face
            hit%cell = q%cell
            hit%normal = normal
            hit%tangent = tangent
            hit%xyz = q%xyz
        end if
    end subroutine record_hit

    pure subroutine intersect_span(patch, element, origin, ray, start, finish, shadow, result, work)
        type(render_patch), intent(in) :: patch
        integer, intent(in) :: element
        real(dp), intent(in) :: origin(3), ray(3), start, finish
        logical, intent(in) :: shadow
        type(surface_hit), intent(out) :: result
        type(surface_workspace), intent(inout) :: work
        integer, parameter :: wide = selected_real_kind(max(precision(1.0_dp), precision(1.0_rk)))
        real(rk) :: direction(3), lower, upper

        ! Core accepts a closed interval. Render excludes both ends.
        if (real(start, wide) >= real(huge(1.0_rk), wide)) return
        lower = nearest(real(start, rk), 1.0_rk)
        upper = real(min(real(finish, wide), real(huge(1.0_rk), wide)), rk)
        if (upper <= lower) then
            result%status = ray_miss
            return
        end if
        direction = real(ray, rk)
        if (rk /= dp) direction = direction / norm2(direction)
        call patch%geometry%intersect(element, real(origin, rk), direction, lower, upper, work, result, shadow)
    end subroutine intersect_span

    pure subroutine record_span(patch, element, result, roundoff, limit, hit, finish)
        type(render_patch), intent(in) :: patch
        integer, intent(in) :: element
        type(surface_hit), intent(in) :: result
        real(dp), intent(in) :: roundoff, limit
        type(visibility_hit), intent(inout) :: hit
        real(dp), intent(out) :: finish
        real(dp) :: distance, normal(3)

        distance = real(result%distance, dp)
        normal = real(result%normal, dp)
        call crossing(patch%kind, patch%object, patch%member, normal, result%ambiguous, distance, roundoff, &
            limit, hit, finish)
        if (distance >= hit%distance) return
        hit%direct = .true.
        hit%kind = patch%kind
        hit%object = patch%object
        hit%part = patch%member
        hit%face = patch%side
        hit%cell = element
        hit%distance = distance
        hit%normal = normal
        hit%xyz = 0
        hit%point = real(result%xyz, dp)
        hit%uvw = real(result%uvw, dp)
        hit%domain = real(patch%geometry%domain(), dp)
        ! Core retains increasing parameter axes. Studio and UVW face
        ! atlases follow the cyclic face convention VW, WU, UV.
        if (patch%side == 3 .or. patch%side == 4) then
            hit%domain = hit%domain(2:1:-1, :)
            hit%uv = real(result%uv(2:1:-1), dp)
            hit%tangent(:, 1) = real(result%dv, dp)
            hit%tangent(:, 2) = real(result%du, dp)
        else
            hit%uv = real(result%uv, dp)
            hit%tangent(:, 1) = real(result%du, dp)
            hit%tangent(:, 2) = real(result%dv, dp)
        end if
    end subroutine record_span

    pure subroutine traverse(self, origin, ray, limit, mask, tolerance, blocked, hit, leaf, roots, bundle_roundoff, &
        stats, work, source)
        type(visibility_stats), optional, intent(inout) :: stats
        type(surface_workspace), optional, intent(inout) :: work
        type(visibility_hit), optional, intent(in) :: source
        class(visibility_index), intent(in) :: self
        real(dp), intent(in) :: origin(3), ray(3), limit, tolerance
        integer, intent(in) :: mask
        logical, intent(out) :: blocked
        type(visibility_hit), optional, intent(inout) :: hit
        integer, optional, intent(inout) :: leaf
        integer, optional, intent(in) :: roots(:)
        real(dp), optional, intent(in) :: bundle_roundoff
        integer :: stack(tree_depth + max_roots), n, i, j, k, x, y, z, nroots
        real(dp) :: inverse(3), start, finish, a, b, tol, roundoff, depth, uv(2), p(3, 4), scale, uncertain
        real(dp) :: near(3), far(3), ray_x, ray_y, origin_x, origin_y, origin_z, inv_z
        real(dp), parameter :: margin = 256 * epsilon(1.0_dp)
        logical :: found, parallel, axial
        integer :: first(3), last(3)

        type(surface_workspace), allocatable :: local
        integer :: status
        logical :: ready

        blocked = .false.
        ! Area-light rays share the origin and tolerance, even on a scalar fallback.
        if (present(bundle_roundoff)) then
            roundoff = bundle_roundoff
        else
            if (self%used == 0 .or. .not. allocated(self%quads) .or. iand(mask, 7) == 0) return
            if (.not. all(ieee_is_finite(origin)) .or. .not. ieee_is_finite(tolerance)) return
            if (tolerance < 0) return
            ! Local spacing protects translated scenes.
            roundoff = 8 * spacing(maxval(abs(origin)))
        end if
        if (.not. all(ieee_is_finite(ray)) .or. .not. ieee_is_finite(limit)) return
        if (limit <= tolerance .or. limit <= roundoff) return
        z = 1
        if (abs(ray(2)) > abs(ray(1))) z = 2
        if (abs(ray(3)) > abs(ray(z))) z = 3
        if (abs(ray(z)) < tiny(1.0_dp)) return
        x = mod(z, 3) + 1
        y = mod(x, 3) + 1
        inverse = 0
        do k = 1, 3
            if (abs(ray(k)) >= tiny(1.0_dp)) inverse(k) = 1 / ray(k)
        end do
        start = max(roundoff, tolerance)
        finish = limit
        uncertain = limit
        parallel = any(inverse == 0)
        axial = ray(x) == 0 .and. ray(y) == 0
        first = merge(2, 1, inverse < 0)
        last = 3 - first
        ! Reuse the same dominant-axis shear for every candidate face.
        ray_x = ray(x)
        ray_y = ray(y)
        inv_z = inverse(z)
        origin_z = origin(z)
        origin_x = origin(x)
        origin_y = origin(y)

        n = 1
        stack(1) = 1
        if (present(roots)) then
            n = size(roots)
            stack(:n) = roots
        end if
        ! Only an any-hit query can return early. A hint is never trusted
        ! as a result, even if it came from this ray index before a refit.
        if (present(leaf) .and. .not. present(hit)) then
            if (leaf > self%used / 2 .and. leaf <= self%used .and. self%used > 1) then
                n = n + 1
                stack(n) = leaf
            end if
        end if
        search: do while (n > 0)
            i = stack(n)
            n = n - 1
            descent: do
                associate (node => self%nodes(i))
                    if (present(stats)) stats%nodes = stats%nodes + 1
                    if (iand(node%mask, mask) == 0) exit descent
                    if (axial) then
                        ! Orthographic rays on a coordinate axis only cross one pair of slabs.
                        if (origin_x < node%bounds(x, 1) .or. origin_x > node%bounds(x, 2)) exit descent
                        if (origin_y < node%bounds(y, 1) .or. origin_y > node%bounds(y, 2)) exit descent
                        a = max(start, (node%bounds(z, first(z)) - origin_z) * inv_z)
                        b = min(finish, (node%bounds(z, last(z)) - origin_z) * inv_z)
                    else
                        ! Test all three slabs with the same signs for the entire ray.
                        do k = 1, 3
                            near(k) = (node%bounds(k, first(k)) - origin(k)) * inverse(k)
                            far(k) = (node%bounds(k, last(k)) - origin(k)) * inverse(k)
                        end do
                        if (parallel) then
                            do k = 1, 3
                                if (inverse(k) /= 0) cycle
                                if (origin(k) < node%bounds(k, 1) .or. origin(k) > node%bounds(k, 2)) exit descent
                                near(k) = start
                                far(k) = finish
                            end do
                        end if
                        a = max(start, near(1), near(2), near(3))
                        b = min(finish, far(1), far(2), far(3))
                    end if
                    if (a > b) exit descent
                    if (node%axis /= 0) then
                        ! Follow the near child directly. Only the deferred sibling needs a stack slot.
                        k = node%axis
                        if (axial) then
                            ! The projected child bounds can eliminate an entire
                            ! sibling before a stack slot or a depth test is needed.
                            associate (left => self%nodes(node%first), right => self%nodes(node%last))
                                if (origin_x < right%bounds(x, 1) .or. origin_x > right%bounds(x, 2) .or. &
                                    origin_y < right%bounds(y, 1) .or. origin_y > right%bounds(y, 2)) then
                                    i = node%first
                                    cycle descent
                                end if
                                if (origin_x < left%bounds(x, 1) .or. origin_x > left%bounds(x, 2) .or. &
                                    origin_y < left%bounds(y, 1) .or. origin_y > left%bounds(y, 2)) then
                                    i = node%last
                                    cycle descent
                                end if
                            end associate
                        end if
                        n = n + 1
                        i = merge(node%first, node%last, ray(k) >= 0)
                        stack(n) = merge(node%last, node%first, ray(k) >= 0)
                        cycle descent
                    end if
                    if (present(stats)) stats%leaves = stats%leaves + 1
                    if (node%first < 0) then
                        associate (patch => self%patches(-node%first))
                            block
                                type(surface_hit) :: result

                                ! Re-evaluating the originating CAD surface can place a
                                ! zero-distance root a few ulps ahead of the ray. Scale
                                ! its exclusion by the local span, never a scene bound.
                                ! Other layers, primary rays and picks keep their limits.
                                tol = start
                                if (present(source)) then
                                    if (source%direct .and. source%kind == patch%kind .and. &
                                        source%object == patch%object .and. source%face == patch%side .and. &
                                        source%part == patch%member) then
                                        scale = maxval(node%bounds(:, 2) - node%bounds(:, 1))
                                        tol = max(tol, 64 * epsilon(1.0_dp) * scale)
                                        if (tol >= finish) exit descent
                                    end if
                                end if
                                if (present(work)) then
                                    call intersect_span(patch, node%last, origin, ray, tol, finish, .not. present(hit), &
                                        result, work)
                                else
                                    ! A standalone ray only needs scratch if it actually reaches a CAD span.
                                    ! Keep it for subsequent candidates in this traversal.
                                    if (.not. allocated(local)) then
                                        allocate(local, stat = status)
                                        ready = .false.
                                        if (status == 0) call self%reserve(local, ready)
                                        if (.not. ready) then
                                            blocked = .true.
                                            if (present(hit)) hit = visibility_hit(ambiguous = .true., unresolved = .true.)
                                            if (present(stats)) stats%unresolved = stats%unresolved + 1
                                            return
                                        end if
                                    end if
                                    call intersect_span(patch, node%last, origin, ray, tol, finish, .not. present(hit), &
                                        result, local)
                                end if
                                if (present(stats)) then
                                    stats%faces = stats%faces + 1
                                    stats%solves = stats%solves + 1
                                    stats%iterations = stats%iterations + result%iterations
                                    stats%subdivisions = stats%subdivisions + result%subdivisions
                                end if
                                if (result%status == ray_miss) exit descent
                                if (result%status /= ray_found) then
                                    ! An unresolved region may still turn out to
                                    ! be farther than a certified nearer hit.
                                    uncertain = min(uncertain, a)
                                    exit descent
                                end if
                                if (present(stats)) stats%roots = stats%roots + 1
                                if (result%distance >= finish .or. result%distance <= tol) then
                                    if (present(stats)) stats%rejected = stats%rejected + 1
                                    exit descent
                                end if
                                if (present(stats) .and. .not. blocked) stats%hits = stats%hits + 1
                                blocked = .true.
                                if (.not. present(hit)) then
                                    if (present(leaf)) leaf = i
                                    return
                                end if
                                call record_span(patch, node%last, result, roundoff, limit, hit, finish)
                            end block
                        end associate
                        exit descent
                    end if
                    do j = node%first, node%last
                        associate (q => self%quads(j))
                            if (.not. btest(mask, q%kind - 2)) cycle
                            if (present(stats)) stats%faces = stats%faces + 1
                            ! Shear onto the plane perpendicular to the dominant axis.
                            ! Negative ray distance lets the shared solver select the
                            ! first root beyond the surface, even on a folded quad.
                            ! Axial projections require no shear. Defer the third row
                            ! until the projected bounds have admitted a candidate.
                            if (axial) then
                                p(1, :) = q%xyz(x, :) - origin_x
                                p(2, :) = q%xyz(y, :) - origin_y
                            else
                                p(3, :) = (origin_z - q%xyz(z, :)) * inv_z
                                p(1, :) = q%xyz(x, :) - origin_x + ray_x * p(3, :)
                                p(2, :) = q%xyz(y, :) - origin_y + ray_y * p(3, :)
                            end if
                            a = minval(p(1, :))
                            b = maxval(p(1, :))
                            if (a > margin * abs(b) .or. b < -margin * abs(a)) cycle
                            scale = max(abs(a), abs(b))
                            a = minval(p(2, :))
                            b = maxval(p(2, :))
                            if (a > margin * abs(b) .or. b < -margin * abs(a)) cycle
                            if (axial) p(3, :) = (origin_z - q%xyz(z, :)) * inv_z
                            scale = max(scale, abs(a), abs(b), maxval(abs(p(3, :))))
                            tol = tolerance + max(roundoff, 32 * epsilon(1.0_dp) * min(self%scale, scale))
                            if (tol >= finish) cycle
                            if (scale > 1.0e60_dp .or. scale < 1.0e-60_dp) then
                                if (scale < tiny(1.0_dp)) cycle
                                p(:2, :) = p(:2, :) / scale
                            end if
                            if (p(1, 1) == p(1, 4) .and. p(1, 2) == p(1, 3) .and. &
                                p(2, 1) == p(2, 2) .and. p(2, 3) == p(2, 4)) then
                                call solve_rect(p, uv, depth, found, tol, nroots)
                            else
                                call solve_quad(quad_map(p), [0.0_dp, 0.0_dp], uv, depth, found, .false., -tol, nroots)
                            end if
                            if (present(stats)) then
                                stats%solves = stats%solves + 1
                                stats%roots = stats%roots + nroots
                                stats%rejected = stats%rejected + nroots
                            end if
                            if (.not. found .or. -depth >= finish) cycle
                            if (present(stats)) then
                                stats%rejected = stats%rejected - 1
                                if (.not. blocked) stats%hits = stats%hits + 1
                            end if
                            blocked = .true.
                            if (.not. present(hit)) then
                                if (present(leaf)) leaf = i
                                return
                            end if
                            call record_hit(q, ray, uv, -depth, roundoff, limit, hit, finish)
                        end associate
                    end do
                end associate
                exit descent
            end do descent
        end do search
        ! Do not shade a farther hit through an uncertain surface, or let
        ! light pass through an unresolved shadow segment.
        if (uncertain < finish) then
            if (present(stats)) then
                stats%unresolved = stats%unresolved + 1
                if (blocked) stats%hits = stats%hits - 1
            end if
            if (present(hit)) hit = visibility_hit(ambiguous = .true., unresolved = .true.)
            blocked = .true.
        end if
    end subroutine traverse
end module forcad_render_scene

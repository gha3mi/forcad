! author: Seyed Ali Ghasemi
! license: BSD 3-Clause

!> Topology, continuity constraints, and assembly data for volume patches.
!!
!! Patches remain complete [[nurbs_volume]] mappings. Connections identify
!! oriented boundary surfaces and validate both tangential trace spaces after
!! the requested reversal, axis exchange, and flips.
!! [[nurbs_multipatch_volume:dof_map]] merges controls paired by recorded
!! matching \(C^0\) face topology with interpolatory normal endpoints.
!! [[nurbs_multipatch_volume:dof_constraint]] couples nested faces at order
!! zero and supplies normal-derivative equations on matching spaces through order
!! \(0\le n\le\min(p_{n,A},p_{n,B})\). A compact geometric connection uses the
!! separable map
!! \(\Phi(\boldsymbol\tau,\eta)=(T\boldsymbol\tau,\phi(\eta))\). A general
!! connection supplies tensor-product Bernstein fields for every normal
!! derivative of all three mapped coordinates and, for rational patches, every
!! derivative of a nonvanishing projective factor. The assembled \(G^n\)
!! equations therefore include tangentially varying normal jets, mixed
!! derivatives, and the complete projective product rule.
!!
!! Global elements are ordered by patch insertion and then by each volume's
!! direction-1-fastest active-span ordering. The type supplies topology and
!! assembly metadata but does not assemble or solve a physical model.
!!
!! Unmerged scalar control variables are concatenated by patch,
!! \(\mathbf q=[(\mathbf q^{(1)})^T,\ldots]^T\). An order-zero interface may be
!! represented by the compact map from
!! [[nurbs_multipatch_volume:dof_map]] only when its normal endpoints are
!! interpolatory. General unclamped traces and higher continuity are returned as
!! \(\mathbf A\mathbf q=\mathbf0\) in one-based CSR form. Face reversal,
!! tangential-axis exchange, and flips are applied before equations are formed.
!! Raw rows act on polynomial coefficients or homogeneous rational controls.
!! Rational scalar fields require weighted numerator controls \(w_iq_i\),
!! together with a compatible denominator.
module forcad_core_multipatch_volume

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int64

    use fordebug, only: debug, debug_error

    use forcad_core_analysis, only: analysis_data, spline_analysis, mesh_field
    use forcad_core_connections, only: mesh_axis_conflict, resolve_mesh_cells, multipatch_connection, &
        multipatch_growth_capacity, check_new_patch, check_assembly, check_stored_connection, &
        check_candidate_connection, constraint_rows, valid_multipatch, interface_sampling, sampling_bounds, &
        sample_count, opposite_side, check_sample_axes, sampling_limit, check_mesh_conformity, plan_member_split, &
        rebuild_split_interfaces, wrapped_split, invalid_counts, missing_data, unsupported_export, &
        check_export_extent, export_size_error, check_line_extent, resolve_patch_interface, record_connection, &
        require_patches, multipatch_dof_map, multipatch_dof_offsets, assemble_design_gradient, interface_quadrature, &
        multipatch_elements, element_layout, multipatch_element_ids, requested, erase_member, erase_interface
    use forcad_core_curve, only: nurbs_curve
    use forcad_core_diagnostics, only: invalid_frame
    use forcad_core_export, only: write_vtk
    use forcad_core_frames, only: coordinate_frame
    use forcad_core_grid, only: hex_face_perimeters, quad_perimeter
    use forcad_core_kinds, only: rk
    use forcad_core_knots, only: active_span_count
    use forcad_core_multipatch_curve, only: nurbs_multipatch_curve, read_curve_grid
    use forcad_core_multipatch_surface, only: nurbs_multipatch_surface, read_surface_grid
    use forcad_core_surface, only: nurbs_surface
    use forcad_core_topology, only: disjoint_set_map, disjoint_set_union, boundary_index, boundary_axes, &
        mesh_cell_quality
    use forcad_core_transforms, only: spatial_transform
    use forcad_core_volume, only: nurbs_volume, transform_volume_set

    implicit none(type, external)

    private

    public :: nurbs_multipatch_volume
    public :: join_structured_mesh
    public :: structured_mesh_part, check_structured_joins, mesh_connectivity_matches
    public :: radial_volume_station, radial_core_count, radial_sector_count
    integer, parameter :: radial_core_count = 4, radial_sector_count = 8

    type :: structured_mesh_part
        integer :: samples(3) = 1 !! Sample counts along each parameter axis.
        real(rk), allocatable :: points(:, :) !! Native (node, coordinate) array.
        integer, allocatable :: cells(:, :) !! One-based (cell, local node) indices.
    contains

        procedure :: analysis => mesh_analysis
        procedure :: evaluate_field => evaluate_mesh_field
        procedure :: join => join_mesh
        procedure, private :: from_curve_assembly, from_surface_assembly, from_assembly
        procedure, private :: generate_curve, generate_surface, generate_volume
        generic :: generate => generate_curve, generate_surface, generate_volume
        procedure, private :: from_samples_curve, from_samples_surface, from_samples_volume
        generic :: from_samples => from_samples_curve, from_samples_surface, from_samples_volume, &
            from_curve_assembly, from_surface_assembly, from_assembly
        procedure :: quality => cell_quality
        procedure :: section => cell_section
        procedure :: boundary => structured_boundary
        procedure :: exterior => hex_exterior
        procedure :: export => export_mesh
        procedure :: clear => clear_mesh
    end type structured_mesh_part

    type :: indexed_box
        integer :: lower(3), upper(3)
    end type indexed_box

    !> Radius at an axial Z station in the local XY frame of a radial volume.
    type :: radial_volume_station
        real(rk) :: z = 0.0_rk
        real(rk) :: radius = 0.0_rk
        ! Radius of the middle quadratic control section for the span ending here.
        ! Zero uses the linear midpoint. The first level has no preceding span.
        real(rk) :: control_radius = 0.0_rk
        ! An omitted mask builds the full disk. Sectors 1 to 8 each span 45 degrees counterclockwise from +X.
        integer, allocatable :: sectors(:)
    end type radial_volume_station

    real(rk), parameter :: quadratic(6) = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
    real(rk), parameter :: linear(4) = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
    real(rk), parameter :: half_diagonal = sqrt(0.5_rk)
    real(rk), parameter :: square_scale = half_diagonal * 0.5_rk
    real(rk), parameter :: arc_weight = sqrt(0.5_rk * (1.0_rk + half_diagonal))
    ! The 45 degree sectors start at +X and progress counterclockwise.
    real(rk), parameter :: direction(2, 8) = reshape([1.0_rk, 0.0_rk, half_diagonal, half_diagonal, 0.0_rk, 1.0_rk, &
        -half_diagonal, half_diagonal, -1.0_rk, 0.0_rk, -half_diagonal, -half_diagonal, 0.0_rk, -1.0_rk, &
        half_diagonal, -half_diagonal], [2, 8])
    real(rk), parameter :: square(2, 8) = square_scale * reshape([1.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 0.0_rk, 1.0_rk, &
        -1.0_rk, 1.0_rk, -1.0_rk, 0.0_rk, -1.0_rk, -1.0_rk, 0.0_rk, -1.0_rk, 1.0_rk, -1.0_rk], [2, 8])

    !> Ordered collection of connected trivariate NURBS patches.
    !!
    !! Valid side labels are `u_min/u_max`, `v_min/v_max`, and `w_min/w_max`,
    !! including the short aliases accepted by `connect`. The patch-B face map
    !! can reverse orientation, swap its two tangential axes, and flip either
    !! mapped axis. `continuity=-1` stores topology without constraints.
    !!
    !! Sampling is independent of the IGA knot discretization. A rank-one `counts` contains
    !! common directional counts, while rank-two `counts(d,k)` specifies direction
    !! `d` of patch `k`. `sample(target_size=h)` estimates counts in physical
    !! space. Counts synchronize connected face-tangential
    !! directions by default, including axis swaps; `synchronize=.false.`
    !! retains exact independent requests.
    !!
    !! Invalid patch state uses 205. Connection, split and sensitivity diagnostics use
    !! the multipatch category. Sampling and export preserve the originating failure.
    type :: nurbs_multipatch_volume
        type(nurbs_volume), allocatable, private :: patches(:) !! Owned patch copies with spare append capacity.
        type(multipatch_connection), allocatable, private :: connections(:) !! Validated interface metadata.
        integer, private :: num_patches = 0 !! Number of active patches.
        integer, private :: num_connections = 0 !! Number of active connections.

        type(debug) :: err !! Recoverable diagnostic state for the most recent failed operation.
    contains

        ! Assembly
        procedure, non_overridable, pass(volume) :: block
        procedure, non_overridable, pass(volume) :: radial
        procedure :: add_patch !! Append a validated patch copy and optionally return its identifier.
        procedure :: remove_patch
        procedure :: connect !! Validate metadata and trace-space shape, then record a face interface.
        procedure :: disconnect
        procedure :: extend_face, prepare_face_extension
        procedure :: split_member, split_member_copy
        procedure, private :: transform_matrix, transform_object
        generic :: transform => transform_matrix, transform_object
        procedure :: clear !! Release patches and connections and reset counts.

        ! Queries and validation
        procedure :: patch_count !! Return the active patch count.
        procedure :: connection_count !! Return the active connection count.
        procedure :: patch => patch_copy !! Return a copy of one patch.
        procedure :: connection !! Return a copy of one connection.
        procedure :: is_valid !! Validate patch states, face maps, traces, and continuity.
        procedure :: is_rational !! Report whether any patch has nonuniform rational weights.
        procedure, private :: check_stored, check_candidate
        generic :: check_connection => check_stored, check_candidate
            !! Check a stored index or a proposed connection in isolation.
        procedure :: check_interfaces !! Check all or selected connections in assembly coordinates.

        ! Sampling
        procedure :: resolve_mesh_cells => resolve_patch_cells
        procedure :: target_samples !! Directional sample requests before interface synchronization.
        procedure, private :: sample_common
        procedure, private :: sample_patches
        procedure, private :: sample_automatic
        generic :: sample => sample_common, sample_patches, sample_automatic
            !! Use common, patch-specific or physically scaled resolutions.

        ! Elements and analysis
        procedure :: analysis !! Initialize named sets and fields in the selected IGA numbering.
        procedure :: evaluate_field !! Evaluate local rational coefficients or a constant span result.
        procedure :: sample_field !! Sample result components on a uniform grid without changing the owner.
        procedure :: elements !! Concatenate patch element connectivity with optional shared numbering.
        procedure :: element_patch !! Return the owning patch identifier for every global element.
        procedure :: local_element !! Return the patch-local identifier for every global element.
        procedure :: dof_offsets !! Return prefix offsets for unmerged patch controls.
        procedure :: dof_map !! Compact directly shareable \(C^0\) controls.
        procedure :: dof_constraint !! Assemble derivative-continuity equations in CSR form.
        procedure :: interface_quadrature => integrate_interface !! Paired integration on a connected boundary.
        procedure :: assemble_sensitivities !! Assemble independent control and log-weight gradients.

        ! Exchange
        procedure :: export_controls !! Export separate or combined patch control lattices.
        procedure :: export_samples !! Export separate or combined cached patch geometry.
        procedure :: export_mapped_parameters !! Export separate or combined embedded parameter grids.
    end type nurbs_multipatch_volume

contains

    !> For joined and imported meshes the connectivity width determines rank.
    pure subroutine mesh_analysis(self, data)
        class(structured_mesh_part), intent(in) :: self
        type(analysis_data), intent(inout) :: data
        integer :: nodes, cells, width

        call data%err%reset()
        if (allocated(self%points) .and. allocated(self%cells)) then
            nodes = size(self%points, 1)
            cells = size(self%cells, 1)
            width = size(self%cells, 2)
            if (nodes > 0 .and. cells > 0 .and. any(width == [2, 4, 8])) then
                if (all(self%cells >= 1 .and. self%cells <= nodes)) then
                    call data%initialize(trailz(width), nodes, cells)
                    return
                end if
            end if
        end if
        call data%err%set(code = 1810, category = "analysis", location = "analysis", severity = debug_error, &
            message = "A native mesh with valid connectivity is required.", &
            suggestion = "Check node indices in the existing line, quad or hex mesh.")
    end subroutine mesh_analysis

    pure subroutine evaluate_mesh_field(self, data, id, cell, parameters, values, ok)
        class(structured_mesh_part), intent(in) :: self
        type(analysis_data), intent(in) :: data
        integer, intent(in) :: id, cell
        real(rk), intent(in) :: parameters(:)
        real(rk), intent(out) :: values(:)
        logical, intent(out) :: ok

        ok = .false.
        if (.not. allocated(self%cells) .or. .not. allocated(self%points)) return
        if (size(self%points, 1) /= data%entity_count("node")) return
        call mesh_field(data, id, self%cells, cell, parameters, values, ok)
    end subroutine evaluate_mesh_field

    !> The same switches as %elements select stored, shared or active-only IDs.
    pure subroutine analysis(self, data, shared, active_only)
        class(nurbs_multipatch_volume), intent(in) :: self
        type(analysis_data), intent(inout) :: data
        logical, optional, intent(in) :: shared, active_only
        integer, allocatable :: rows(:), numbering(:)

        call self%check_interfaces(data%err)
        if (.not. data%err%ok) return
        call element_layout(self%patches, self%patch_count(), rows)
        if (requested(shared) .or. requested(active_only)) numbering = self%dof_map(active_only)
        call spline_analysis(data, 3, self%dof_offsets(), rows, numbering)
    end subroutine analysis

    pure subroutine evaluate_field(self, data, id, parameters, values, ok, patch)
        class(nurbs_multipatch_volume), intent(in) :: self
        type(analysis_data), intent(in) :: data
        integer, intent(in) :: id
        real(rk), intent(in) :: parameters(:)
        real(rk), intent(out) :: values(:)
        logical, intent(out) :: ok
        integer, intent(in) :: patch

        ok = .false.
        if (.not. self%err%ok .or. patch < 1 .or. patch > self%patch_count()) return
        call self%patches(patch)%evaluate_field(data, id, parameters, values, ok, patch)
    end subroutine evaluate_field

    pure subroutine sample_field(self, data, id, samples, values, ok, patch, centers)
        class(nurbs_multipatch_volume), intent(in) :: self
        type(analysis_data), intent(in) :: data
        integer, intent(in) :: id
        integer, intent(in) :: samples(:)
        real(rk), intent(out) :: values(:, :)
        logical, intent(out) :: ok
        logical, optional, intent(in) :: centers
        integer, intent(in) :: patch

        ok = .false.
        if (.not. self%err%ok .or. patch < 1 .or. patch > self%patch_count()) return
        call self%patches(patch)%sample_field(data, id, samples, values, ok, patch, centers)
    end subroutine sample_field

    !> Drop incident joins and renumber subsequent members. Keep append capacity.
    pure subroutine remove_patch(self, index)
        class(nurbs_multipatch_volume), intent(inout) :: self
        integer, intent(in) :: index
        integer :: i

        call erase_member(self%connections, self%num_connections, self%num_patches, index, self%err)
        if (.not. self%err%ok) return
        do i = index, self%num_patches - 1
            self%patches(i) = self%patches(i + 1)
        end do
        call self%patches(self%num_patches)%clear()
        self%num_patches = self%num_patches - 1
    end subroutine remove_patch

    pure subroutine disconnect(self, index)
        class(nurbs_multipatch_volume), intent(inout) :: self
        integer, intent(in) :: index
        call erase_interface(self%connections, self%num_connections, index, self%err)
    end subroutine disconnect

    pure subroutine clear_mesh(self)
        class(structured_mesh_part), intent(inout) :: self
        if (allocated(self%points)) deallocate(self%points)
        if (allocated(self%cells)) deallocate(self%cells)
        self%samples = 1
    end subroutine clear_mesh

    pure subroutine cell_points(self, id, xyz, width, ok)
        class(structured_mesh_part), intent(in) :: self
        integer, intent(in) :: id
        real(rk), intent(out) :: xyz(3, 8)
        integer, intent(out) :: width
        logical, intent(out) :: ok
        integer :: i, node, d

        xyz = 0
        ok = .false.
        if (.not. allocated(self%points) .or. .not. allocated(self%cells)) return
        if (id < 1 .or. id > size(self%cells, 1)) return
        width = size(self%cells, 2)
        d = size(self%points, 2)
        if (.not. any(width == [2, 4, 8]) .or. d < 1 .or. d > 3) return
        do i = 1, width
            node = self%cells(id, i)
            if (node < 1 .or. node > size(self%points, 1)) return
            if (any(self%cells(id, :i - 1) == node)) return
            xyz(:d, i) = self%points(node, :)
        end do
        ok = all(ieee_is_finite(xyz(:, :width)))
    end subroutine cell_points

    pure subroutine cell_quality(self, id, jacobian, ratio, ok)
        class(structured_mesh_part), intent(in) :: self
        integer, intent(in) :: id
        real(rk), intent(out) :: jacobian, ratio
        logical, intent(out) :: ok
        real(rk) :: xyz(3, 8)
        integer :: width

        jacobian = 0
        ratio = 0
        call cell_points(self, id, xyz, width, ok)
        if (ok) call mesh_cell_quality(xyz(:, :width), trailz(width), jacobian, ratio)
    end subroutine cell_quality

    !> Ordered polygon on the plane at a signed offset along local Z.
    pure subroutine cell_section(self, id, plane, offset, polygon, count, ok)
        class(structured_mesh_part), intent(in) :: self
        integer, intent(in) :: id
        type(coordinate_frame), intent(in) :: plane
        real(rk), intent(in) :: offset
        real(rk), intent(out) :: polygon(3, 12)
        integer, intent(out) :: count
        logical, intent(out) :: ok
        real(rk) :: xyz(3, 8), distance(8), fraction(12)
        integer :: width, ends(2, 12), i

        polygon = 0
        count = 0
        call cell_points(self, id, xyz, width, ok)
        if (.not. ok) return
        ok = width == 8 .and. plane%is_valid() .and. ieee_is_finite(offset)
        if (.not. ok) return
        do i = 1, 8
            distance(i) = dot_product(plane%axes(:, 3), xyz(:, i) - plane%origin) - offset
        end do
        call plane%section(xyz, distance, ends, fraction, count)
        do i = 1, count
            polygon(:, i) = (1 - fraction(i)) * xyz(:, ends(1, i)) + fraction(i) * xyz(:, ends(2, i))
        end do
    end subroutine cell_section

    !> Recover the exterior of a hex mesh without assuming a single tensor grid.
    !! Only shared node IDs identify an interface. Results are ordered by local
    !! side and retain the original cell; use hex_face_perimeters for winding.
    pure subroutine hex_exterior(self, owners, sides, ok)
        class(structured_mesh_part), intent(in) :: self
        integer, allocatable, intent(out) :: owners(:), sides(:)
        logical, intent(out) :: ok
        integer, allocatable :: slots(:)
        integer :: n, cell, side, slot, id, first, other, stat, i, counts(6), cursor(6)
        integer :: key(4), nodes(8), adjacent(6)
        integer(int64), parameter :: factors(4) = [73856093, 19349663, 83492791, 49979687]

        ok = .false.
        if (.not. allocated(self%points) .or. .not. allocated(self%cells)) return
        if (size(self%points, 2) /= 3 .or. size(self%cells, 2) /= 8) return
        n = size(self%cells, 1)
        if (n < 1 .or. 8_int64 * n > huge(0)) return
        ! Each slot stores one packed cell and side. Negative marks paired
        ! faces so a third incident cell fails before any result is published.
        allocate(slots(8 * n - 1), source = 0, stat = stat)
        if (stat /= 0) return
        counts = 0
        do cell = 1, n
            nodes = self%cells(cell, :)
            if (any(nodes < 1) .or. any(nodes > size(self%points, 1))) return
            do i = 2, 8
                if (any(nodes(:i - 1) == nodes(i))) return
            end do
            adjacent = 0
            do side = 1, 6
                key = sorted_face(nodes(hex_face_perimeters(:, side)))
                slot = 1 + int(modulo(sum(key * factors), size(slots, kind = int64)))
                do
                    id = slots(slot)
                    if (id == 0) then
                        slots(slot) = 6 * (cell - 1) + side
                        counts(side) = counts(side) + 1
                        exit
                    end if
                    first = 1 + (abs(id) - 1) / 6
                    other = 1 + mod(abs(id) - 1, 6)
                    if (all(key == sorted_face(self%cells(first, hex_face_perimeters(:, other))))) then
                        if (id < 0 .or. any(adjacent(:side - 1) == first)) return
                        adjacent(side) = first
                        slots(slot) = -id
                        counts(other) = counts(other) - 1
                        exit
                    end if
                    slot = mod(slot, size(slots)) + 1
                end do
            end do
        end do
        allocate(owners(sum(counts)), stat = stat)
        if (stat /= 0) return
        allocate(sides(sum(counts)), stat = stat)
        if (stat /= 0) return
        cursor(1) = 0
        do side = 2, 6
            cursor(side) = cursor(side - 1) + counts(side - 1)
        end do
        do slot = 1, size(slots)
            id = slots(slot)
            if (id < 1) cycle
            side = 1 + mod(id - 1, 6)
            cursor(side) = cursor(side) + 1
            owners(cursor(side)) = 1 + (id - 1) / 6
            sides(cursor(side)) = side
        end do
        ok = .true.
    end subroutine hex_exterior

    pure function sorted_face(nodes) result(key)
        integer, intent(in) :: nodes(4)
        integer :: key(4), i, j

        key = nodes
        do i = 2, 4
            j = i
            do while (j > 1)
                if (key(j - 1) <= nodes(i)) exit
                key(j) = key(j - 1)
                j = j - 1
            end do
            key(j) = nodes(i)
        end do
    end function sorted_face

    !> One exterior side of a structured grid. Lower-dimensional faces retain
    !! tensor order and the original node and cell IDs. No coordinate copies.
    pure subroutine structured_boundary(self, side, nodes, owners, ok)
        class(structured_mesh_part), intent(in) :: self
        integer, intent(in) :: side
        integer, allocatable, intent(out) :: nodes(:, :), owners(:)
        logical, intent(out) :: ok
        integer :: rank, axis, n(3), i, j, a, b, k, index(3), cell, stat, order(4)

        ok = .false.
        if (.not. allocated(self%cells) .or. .not. allocated(self%points)) return
        if (.not. any(size(self%cells, 2) == [2, 4, 8])) return
        rank = trailz(size(self%cells, 2))
        if (side < 1 .or. side > 2 * rank .or. any(self%samples(:rank) < 2)) return
        n = max(1, self%samples - 1)
        if (any(self%samples(rank + 1:) /= 1)) return
        if (size(self%cells, 1) / n(1) / n(2) /= n(3)) return
        if (n(1) * n(2) * n(3) /= size(self%cells, 1)) return
        axis = (side + 1) / 2
        a = 1 + mod(axis, 3)
        b = 1 + mod(axis + 1, 3)
        select case (rank)
        case (1)
            order(1) = side
        case (2)
            order(1:2) = [1, 1 + 2**(2 - axis)] + mod(side - 1, 2) * 2**(axis - 1)
        case default
            order = hex_face_perimeters(quad_perimeter, side)
        end select
        allocate(nodes(n(a) * n(b), 2**(rank - 1)), stat = stat)
        if (stat == 0) allocate(owners(n(a) * n(b)), stat = stat)
        if (stat /= 0) return
        index(axis) = merge(1, n(axis), mod(side, 2) == 1)
        k = 0
        do j = 1, n(b)
            index(b) = j
            do i = 1, n(a)
                index(a) = i
                cell = index(1) + n(1) * ((index(2) - 1) + n(2) * (index(3) - 1))
                k = k + 1
                owners(k) = cell
                nodes(k, :) = self%cells(cell, order(:size(nodes, 2)))
            end do
        end do
        ok = all(nodes >= 1 .and. nodes <= size(self%points, 1))
    end subroutine structured_boundary

    subroutine export_mesh(self, path, diagnostic, encoding)
        class(structured_mesh_part), intent(in) :: self
        character(*), intent(in) :: path
        type(debug), intent(out) :: diagnostic
        character(*), optional, intent(in) :: encoding
        integer, parameter :: cell_type(3) = [3, 9, 12]

        if (allocated(self%cells) .and. allocated(self%points)) then
            if (any(size(self%cells, 2) == [2, 4, 8])) then
                call write_vtk(path, self%points, self%cells, cell_type(trailz(size(self%cells, 2))), &
                    encoding = encoding, err = diagnostic)
                return
            end if
        end if
        call diagnostic%set(code = 2483, category = "mesh", location = "export", severity = debug_error, &
            message = "A native mesh is required.", suggestion = "Generate line, quad or hex cells before export.")
    end subroutine export_mesh

    pure subroutine generate_curve(self, geometry, counts, ok, diagnostic)
        class(structured_mesh_part), intent(inout) :: self
        type(nurbs_curve), intent(inout) :: geometry
        integer, intent(in) :: counts(1)
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic

        call geometry%sample(counts(1))
        call self%from_samples(geometry, ok, diagnostic)
    end subroutine generate_curve

    pure subroutine from_samples_curve(self, geometry, ok, diagnostic)
        class(structured_mesh_part), intent(inout) :: self
        type(nurbs_curve), intent(in) :: geometry
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        real(rk), allocatable :: points(:, :)
        integer, allocatable :: cells(:, :)

        ok = .false.
        if (.not. geometry%err%ok) then
            if (present(diagnostic)) diagnostic = geometry%err
            return
        end if
        cells = geometry%sample_cells()
        if (size(cells, 1) == 0 .or. size(cells, 2) /= 2) then
            if (present(diagnostic)) call missing_samples(diagnostic)
            return
        end if
        points = geometry%samples()
        if (size(points, 1) == 0 .or. size(points, 2) == 0) then
            if (present(diagnostic)) call missing_samples(diagnostic)
            return
        end if
        call move_alloc(points, self%points)
        call move_alloc(cells, self%cells)
        self%samples = 1
        self%samples(1:1) = geometry%sample_count()
        ok = .true.
    end subroutine from_samples_curve

    pure subroutine generate_surface(self, geometry, counts, ok, diagnostic)
        class(structured_mesh_part), intent(inout) :: self
        type(nurbs_surface), intent(inout) :: geometry
        integer, intent(in) :: counts(2)
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic

        call geometry%sample(counts = counts)
        call self%from_samples(geometry, ok, diagnostic)
    end subroutine generate_surface

    pure subroutine from_samples_surface(self, geometry, ok, diagnostic)
        class(structured_mesh_part), intent(inout) :: self
        type(nurbs_surface), intent(in) :: geometry
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        real(rk), allocatable :: points(:, :)
        integer, allocatable :: cells(:, :)

        ok = .false.
        if (.not. geometry%err%ok) then
            if (present(diagnostic)) diagnostic = geometry%err
            return
        end if
        cells = geometry%sample_cells()
        if (size(cells, 1) == 0 .or. size(cells, 2) /= 4) then
            if (present(diagnostic)) call missing_samples(diagnostic)
            return
        end if
        points = geometry%samples()
        if (size(points, 1) == 0 .or. size(points, 2) == 0) then
            if (present(diagnostic)) call missing_samples(diagnostic)
            return
        end if
        call move_alloc(points, self%points)
        call move_alloc(cells, self%cells)
        self%samples = 1
        self%samples(1:2) = geometry%sample_count()
        ok = .true.
    end subroutine from_samples_surface

    pure subroutine generate_volume(self, geometry, counts, ok, diagnostic)
        class(structured_mesh_part), intent(inout) :: self
        type(nurbs_volume), intent(inout) :: geometry
        integer, intent(in) :: counts(3)
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic

        call geometry%sample(counts = counts)
        call self%from_samples(geometry, ok, diagnostic)
    end subroutine generate_volume

    pure subroutine from_samples_volume(self, geometry, ok, diagnostic)
        class(structured_mesh_part), intent(inout) :: self
        type(nurbs_volume), intent(in) :: geometry
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        real(rk), allocatable :: points(:, :)
        integer, allocatable :: cells(:, :)

        ok = .false.
        if (.not. geometry%err%ok) then
            if (present(diagnostic)) diagnostic = geometry%err
            return
        end if
        cells = geometry%sample_cells()
        if (size(cells, 1) == 0 .or. size(cells, 2) /= 8) then
            if (present(diagnostic)) call missing_samples(diagnostic)
            return
        end if
        points = geometry%samples()
        if (size(points, 1) == 0 .or. size(points, 2) == 0) then
            if (present(diagnostic)) call missing_samples(diagnostic)
            return
        end if
        call move_alloc(points, self%points)
        call move_alloc(cells, self%cells)
        self%samples = 1
        self%samples(1:3) = geometry%sample_count()
        ok = .true.
    end subroutine from_samples_volume

    pure subroutine transform_object(self, placement)
        class(nurbs_multipatch_volume), intent(inout) :: self
        type(spatial_transform), intent(in) :: placement

        call self%transform_matrix(placement%linear, placement%offset, placement%pivot, spatial = .true., &
            invertible = .true.)
    end subroutine transform_object

    !> Size a grid against the active connections without copying patch or trace data.
    pure subroutine resolve_patch_cells(self, requested, resolved, err, synchronize, conflicts, total, &
        requested_total, synchronized, conforming)
        class(nurbs_multipatch_volume), intent(in) :: self
        integer, intent(in) :: requested(:, :)
        integer, allocatable, intent(out) :: resolved(:, :)
        type(debug), intent(out) :: err
        logical, optional, intent(in) :: synchronize, conforming
        type(mesh_axis_conflict), optional, allocatable, intent(out) :: conflicts(:)
        integer, optional, intent(out) :: total, requested_total
        integer, optional, allocatable, intent(out) :: synchronized(:, :)

        if (.not. self%err%ok) then
            err = self%err
            return
        end if
        call resolve_mesh_cells(3, self%num_patches, self%connections, self%num_connections, requested, resolved, err, &
            synchronize, conflicts, total, requested_total, synchronized, conforming)
    end subroutine resolve_patch_cells

    !> Assemble nonoverlapping axis-aligned blocks, subdividing partial contacts
    !! into matching whole faces. lower and upper have shape (3, number of blocks).
    !! Bounds are measured along the optional frame axes. The default frame is World.
    !! source_ids optionally identifies the input block for each output patch.
    subroutine block(lower, upper, volume, source_ids, message, frame)
        type(coordinate_frame), optional, intent(in) :: frame
        real(rk), intent(in) :: lower(:, :), upper(:, :)
        class(nurbs_multipatch_volume), intent(out) :: volume
        integer, optional, allocatable, intent(out) :: source_ids(:)
        character(:), optional, allocatable, intent(out) :: message
        type(indexed_box), allocatable :: bounds(:), cells(:)
        type(multipatch_connection) :: connection
        real(rk), allocatable :: cuts(:, :)
        integer, allocatable :: contacts(:, :), parent(:), component(:), source_count(:), owners(:)
        logical, allocatable :: block_cuts(:, :, :)
        integer :: nblocks, i, j, axis, ncuts(3), span(3), counts(3), side_a, side_b, n, part, stat
        integer(int64) :: count_for_block
        real(rk) :: corner(3), opposite(3)

        if (present(message)) message = ""
        if (present(frame)) then
            if (.not. frame%is_valid()) then
                call invalid_frame(volume%err, "block")
                call reject_volume_build(volume, message)
                return
            end if
        end if
        nblocks = size(lower, 2)
        if (size(lower, 1) /= 3 .or. any(shape(upper) /= shape(lower)) .or. nblocks == 0) then
            call volume%err%set(code = 1450, category = "multipatch", location = "block", &
                severity = debug_error, message = "The layout requires a lower and upper 3D corner for each block.", &
                suggestion = "Supply matching 3 by N arrays with at least one block.")
            call reject_volume_build(volume, message)
            return
        end if
        if (.not. all(ieee_is_finite(lower)) .or. .not. all(ieee_is_finite(upper))) then
            call volume%err%set(code = 1451, category = "multipatch", location = "block", &
                severity = debug_error, message = "Block coordinates must be finite.", &
                suggestion = "Replace nonfinite coordinates before building the layout.")
            call reject_volume_build(volume, message)
            return
        end if
        if (any(upper <= lower)) then
            call volume%err%set(code = 1452, category = "multipatch", location = "block", &
                severity = debug_error, message = "A block has a zero or negative extent.", &
                suggestion = "Increase the upper bound above the lower bound on each axis.")
            call reject_volume_build(volume, message)
            return
        end if
        if (2_int64 * nblocks > huge(nblocks)) then
            call layout_limit(volume, "block", message)
            return
        end if
        allocate(bounds(nblocks), stat = stat)
        if (stat == 0) allocate(cuts(2 * nblocks, 3), stat = stat)
        if (stat == 0) allocate(contacts(nblocks, nblocks), stat = stat)
        if (stat == 0) allocate(parent(nblocks), stat = stat)
        if (stat == 0) allocate(source_count(nblocks), stat = stat)
        if (stat == 0) allocate(block_cuts(2 * nblocks, 3, nblocks), stat = stat)
        if (stat /= 0) then
            call layout_allocation_failed(volume, "block", message)
            return
        end if
        parent = [(i, i = 1, nblocks)]
        block_cuts = .false.
        do axis = 1, 3
            call unique_axis_cuts([lower(axis, :), upper(axis, :)], cuts(:, axis), ncuts(axis))
            do i = 1, nblocks
                bounds(i)%lower(axis) = findloc(cuts(:ncuts(axis), axis), lower(axis, i), dim = 1)
                bounds(i)%upper(axis) = findloc(cuts(:ncuts(axis), axis), upper(axis, i), dim = 1)
                block_cuts(bounds(i)%lower(axis), axis, i) = .true.
                block_cuts(bounds(i)%upper(axis), axis, i) = .true.
            end do
        end do
        contacts = 0
        do j = 2, nblocks
            do i = 1, j - 1
                span = min(bounds(i)%upper, bounds(j)%upper) - max(bounds(i)%lower, bounds(j)%lower)
                if (all(span > 0)) then
                    call volume%err%set(code = 1455, category = "multipatch", location = "block", &
                        severity = debug_error, message = "The interiors of two volume blocks overlap.", &
                        suggestion = "Move the blocks so that only their boundaries touch.")
                    call reject_volume_build(volume, message)
                    return
                end if
                contacts(i, j) = contact_axis(span)
                if (contacts(i, j) /= 0) call disjoint_set_union(parent, i, j)
            end do
        end do
        call disjoint_set_map(parent, component)
        if (any(component /= component(1))) then
            call volume%err%set(code = 1456, category = "multipatch", location = "block", &
                severity = debug_error, message = "The block layout is disconnected.", &
                suggestion = "Join the blocks through faces with shared area.")
            call reject_volume_build(volume, message)
            return
        end if
        call align_face_cuts(bounds, contacts, block_cuts)
        n = 0
        do i = 1, nblocks
            counts = count(block_cuts(:, :, i), dim = 1) - 1
            count_for_block = 1
            do axis = 1, 3
                count_for_block = count_for_block * counts(axis)
                if (count_for_block > huge(n)) then
                    call layout_limit(volume, "block", message)
                    return
                end if
            end do
            if (3_int64 * (int(n, int64) + count_for_block) > huge(n)) then
                call layout_limit(volume, "block", message)
                return
            end if
            source_count(i) = int(count_for_block)
            n = n + source_count(i)
        end do
        allocate(cells(n), stat = stat)
        if (stat == 0) allocate(volume%patches(n), stat = stat)
        if (stat == 0 .and. present(source_ids)) allocate(owners(n), stat = stat)
        if (stat /= 0) then
            call layout_allocation_failed(volume, "block", message)
            return
        end if
        volume%num_patches = n
        part = 0
        do i = 1, nblocks
            call split_block(block_cuts(:, :, i), cells(part + 1:part + source_count(i)))
            if (present(source_ids)) owners(part + 1:part + source_count(i)) = i
            part = part + source_count(i)
        end do
        do j = 1, n
            do axis = 1, 3
                corner(axis) = cuts(cells(j)%lower(axis), axis)
                opposite(axis) = cuts(cells(j)%upper(axis), axis)
            end do
            call volume%patches(j)%box(opposite - corner, [2, 2, 2])
            call volume%patches(j)%transform(offset = corner)
            if (.not. positive_volume(volume%patches(j))) then
                call reject_degenerate_patch(volume, j, "block", message)
                return
            end if
        end do
        do j = 2, n
            do i = 1, j - 1
                span = min(cells(i)%upper, cells(j)%upper) - max(cells(i)%lower, cells(j)%lower)
                axis = contact_axis(span)
                if (axis == 0) cycle
                if (any((cells(i)%lower /= cells(j)%lower .or. cells(i)%upper /= cells(j)%upper) .and. span > 0)) then
                    call volume%err%set(code = 1458, category = "multipatch", location = "block", &
                        severity = debug_error, message = "The block faces do not match after subdivision.", &
                        suggestion = "Align the contacting faces or divide the layout into smaller blocks.")
                    call reject_volume_build(volume, message)
                    return
                end if
                side_a = 2 * axis - 1
                if (cells(i)%upper(axis) == cells(j)%lower(axis)) side_a = 2 * axis
                side_b = opposite_side(side_a)
                call connection%define(i, side_a, j, side_b, 0)
                call record_connection(volume%patches, n, 3, volume%connections, volume%num_connections, connection, &
                    volume%err)
                if (.not. volume%err%ok) then
                    call reject_volume_build(volume, message)
                    return
                end if
            end do
        end do
        call finish_volume_build(volume, frame, message)
        if (.not. volume%err%ok) return
        if (present(source_ids)) call move_alloc(owners, source_ids)
    end subroutine block

    subroutine finish_volume_build(volume, frame, message)
        type(nurbs_multipatch_volume), intent(inout) :: volume
        type(coordinate_frame), optional, intent(in) :: frame
        character(:), optional, allocatable, intent(inout) :: message
        type(debug) :: issue

        if (present(frame)) call volume%transform(frame%axes, frame%origin)
        call volume%check_interfaces(issue)
        if (issue%ok) return
        volume%err = issue
        call reject_volume_build(volume, message)
    end subroutine finish_volume_build

    subroutine reject_volume_build(volume, message)
        type(nurbs_multipatch_volume), intent(inout) :: volume
        character(:), optional, allocatable, intent(out) :: message

        call volume%clear()
        if (present(message)) message = trim(volume%err%get_message())
    end subroutine reject_volume_build

    subroutine layout_limit(volume, location, message)
        type(nurbs_multipatch_volume), intent(inout) :: volume
        character(*), intent(in) :: location
        character(:), optional, allocatable, intent(out) :: message

        call volume%err%set(code = 1453, category = "multipatch", location = location, severity = debug_error, &
            message = "The patch or interface count exceeds the supported integer range.", &
            suggestion = "Use fewer subdivisions or split the layout into smaller assemblies.")
        call reject_volume_build(volume, message)
    end subroutine layout_limit

    subroutine layout_allocation_failed(volume, location, message)
        type(nurbs_multipatch_volume), intent(inout) :: volume
        character(*), intent(in) :: location
        character(:), optional, allocatable, intent(out) :: message

        call volume%err%set(code = 1454, category = "multipatch", location = location, severity = debug_error, &
            message = "There is insufficient memory to build the volume layout.", &
            suggestion = "Reduce the layout size or free memory before retrying.")
        call reject_volume_build(volume, message)
    end subroutine layout_allocation_failed

    subroutine reject_degenerate_patch(volume, id, location, message)
        type(nurbs_multipatch_volume), intent(inout) :: volume
        integer, intent(in) :: id
        character(*), intent(in) :: location
        character(:), optional, allocatable, intent(out) :: message

        volume%err = volume%patches(id)%err
        if (volume%err%ok) call volume%err%set(code = 1457, category = "multipatch", location = location, &
            severity = debug_error, message = "The layout produced a degenerate volume patch.", &
            suggestion = "Increase the separation between consecutive levels or block boundaries.")
        call reject_volume_build(volume, message)
    end subroutine reject_degenerate_patch

    subroutine unique_axis_cuts(input, cuts, count)
        real(rk), intent(in) :: input(:)
        real(rk), intent(out) :: cuts(:)
        integer, intent(out) :: count
        real(rk) :: sorted(size(input)), value
        integer :: i, j

        sorted = input
        do i = 2, size(sorted)
            value = sorted(i)
            j = i - 1
            do while (j >= 1)
                if (sorted(j) <= value) exit
                sorted(j + 1) = sorted(j)
                j = j - 1
            end do
            sorted(j + 1) = value
        end do
        count = 1
        cuts(1) = sorted(1)
        do i = 2, size(sorted)
            if (sorted(i) == cuts(count)) cycle
            count = count + 1
            cuts(count) = sorted(i)
        end do
    end subroutine unique_axis_cuts

    integer function contact_axis(span) result(axis)
        integer, intent(in) :: span(3)

        axis = 0
        if (count(span > 0) == 2 .and. count(span == 0) == 1) axis = findloc(span, 0, dim = 1)
    end function contact_axis

    subroutine align_face_cuts(bounds, contacts, block_cuts)
        type(indexed_box), intent(in) :: bounds(:)
        integer, intent(in) :: contacts(:, :)
        logical, intent(inout) :: block_cuts(:, :, :)
        logical :: unchanged, keep
        integer :: a, b, axis, lo, hi, k

        do
            unchanged = .true.
            do b = 2, size(bounds)
                do a = 1, b - 1
                    if (contacts(a, b) == 0) cycle
                    do axis = 1, 3
                        if (axis == contacts(a, b)) cycle
                        lo = max(bounds(a)%lower(axis), bounds(b)%lower(axis))
                        hi = min(bounds(a)%upper(axis), bounds(b)%upper(axis))
                        do k = lo, hi
                            keep = block_cuts(k, axis, a) .or. block_cuts(k, axis, b)
                            if (block_cuts(k, axis, a) .neqv. block_cuts(k, axis, b)) unchanged = .false.
                            block_cuts(k, axis, a) = keep
                            block_cuts(k, axis, b) = keep
                        end do
                    end do
                end do
            end do
            if (unchanged) exit
        end do
    end subroutine align_face_cuts

    subroutine split_block(block_cuts, cells)
        logical, intent(in) :: block_cuts(:, :)
        type(indexed_box), intent(out) :: cells(:)
        integer :: indices(size(block_cuts, 1), 3), sizes(3), axis, i, j, k, part

        do axis = 1, 3
            sizes(axis) = count(block_cuts(:, axis))
            indices(:sizes(axis), axis) = pack([(i, i = 1, size(block_cuts, 1))], block_cuts(:, axis))
        end do
        part = 0
        do k = 1, sizes(3) - 1
            do j = 1, sizes(2) - 1
                do i = 1, sizes(1) - 1
                    part = part + 1
                    cells(part)%lower = [indices(i, 1), indices(j, 2), indices(k, 3)]
                    cells(part)%upper = [indices(i + 1, 1), indices(j + 1, 2), indices(k + 1, 3)]
                end do
            end do
        end do
    end subroutine split_block

    !> Construct a face-connected circular solid about the optional frame's Z axis (World by default). Each span uses a
    !! quadratic axial profile and exact rational circular arcs. The optional
    !! patch_ids(section,span) maps four central blocks followed by eight sectors
    !! to assembly IDs, with a zero for each omitted block.
    subroutine radial(levels, volume, patch_ids, message, frame)
        type(coordinate_frame), optional, intent(in) :: frame
        type(radial_volume_station), intent(in) :: levels(:)
        class(nurbs_multipatch_volume), intent(out) :: volume
        integer, optional, allocatable, intent(out) :: patch_ids(:, :)
        character(:), optional, allocatable, intent(out) :: message
        integer, parameter :: section_count = radial_core_count + radial_sector_count
        integer, parameter :: core_neighbour(8) = [4, 4, 3, 3, 1, 1, 2, 2]
        integer, parameter :: core_face(8) = [2, 4, 4, 1, 1, 3, 3, 2]
        logical, parameter :: core_reversed(8) = [.false., .true., .true., .true., .true., .false., .false., .false.]
        integer, allocatable :: slot(:, :), parent(:), component(:)
        integer :: layers, level, sector, next, id, i, part, stat
        real(rk) :: z(3), radius(3)

        if (present(message)) message = ""
        if (present(frame)) then
            if (.not. frame%is_valid()) then
                call invalid_frame(volume%err, "radial")
                call reject_volume_build(volume, message)
                return
            end if
        end if
        layers = size(levels) - 1
        if (layers < 1) then
            call volume%err%set(code = 1459, category = "multipatch", location = "radial", &
                severity = debug_error, message = "The radial layout requires at least two axial levels.", &
                suggestion = "Supply the start and end levels of the first span.")
            call reject_volume_build(volume, message)
            return
        end if
        if (.not. all(ieee_is_finite(levels%z)) .or. .not. all(ieee_is_finite(levels%radius)) .or. &
            .not. all(ieee_is_finite(levels%control_radius))) then
            call volume%err%set(code = 1460, category = "multipatch", location = "radial", &
                severity = debug_error, message = "An axial coordinate or radius is nonfinite.", &
                suggestion = "Use finite axial coordinates, radii and control radii.")
            call reject_volume_build(volume, message)
            return
        end if
        if (any(levels%radius <= 0.0_rk) .or. any(levels%control_radius < 0.0_rk)) then
            call volume%err%set(code = 1461, category = "multipatch", location = "radial", &
                severity = debug_error, message = "An axial radius is nonpositive or a control radius is negative.", &
                suggestion = "Supply positive radii and nonnegative control radii.")
            call reject_volume_build(volume, message)
            return
        end if
        if (any(levels(2:)%z <= levels(:layers)%z)) then
            call volume%err%set(code = 1462, category = "multipatch", location = "radial", &
                severity = debug_error, message = "Axial levels are out of sequence or coincide.", &
                suggestion = "Order the levels by strictly increasing local Z.")
            call reject_volume_build(volume, message)
            return
        end if
        if (levels(1)%control_radius /= 0.0_rk .or. allocated(levels(1)%sectors)) then
            call volume%err%set(code = 1463, category = "multipatch", location = "radial", &
                severity = debug_error, message = "The first level has no preceding span.", &
                suggestion = "Specify control radii and sectors only from the second level onward.")
            call reject_volume_build(volume, message)
            return
        end if

        allocate(slot(section_count, layers), source = 0, stat = stat)
        if (stat /= 0) then
            call layout_allocation_failed(volume, "radial", message)
            return
        end if
        part = 0
        do level = 1, layers
            if (allocated(levels(level + 1)%sectors)) then
                associate (selection => levels(level + 1)%sectors)
                    if (size(selection) == 0 .or. any(selection < 1) .or. any(selection > radial_sector_count)) then
                        call volume%err%set(code = 1464, category = "multipatch", location = "radial", &
                            severity = debug_error, message = "A sector selection is empty or out of range.", &
                            suggestion = "Choose one or more distinct sector indices from 1 to 8.")
                        call reject_volume_build(volume, message)
                        return
                    end if
                    do i = 1, size(selection)
                        sector = radial_core_count + selection(i)
                        if (slot(sector, level) /= 0) then
                            call volume%err%set(code = 1465, category = "multipatch", &
                                location = "radial", severity = debug_error, &
                                message = "A sector is selected more than once in the same span.", &
                                suggestion = "Remove duplicate indices from the sector selection.")
                            call reject_volume_build(volume, message)
                            return
                        end if
                        slot(sector, level) = 1
                    end do
                end associate
            else
                slot(:, level) = 1
            end if
            if (3_int64 * (int(part, int64) + count(slot(:, level) > 0)) > huge(part)) then
                call layout_limit(volume, "radial", message)
                return
            end if
            do i = 1, section_count
                if (slot(i, level) == 0) cycle
                part = part + 1
                slot(i, level) = part
            end do
        end do

        allocate(volume%patches(part), stat = stat)
        if (stat == 0) allocate(parent(part), stat = stat)
        if (stat /= 0) then
            call layout_allocation_failed(volume, "radial", message)
            return
        end if
        volume%num_patches = part
        parent = [(i, i = 1, part)]
        do level = 1, layers
            z = [levels(level)%z, 0.5_rk * levels(level)%z + 0.5_rk * levels(level + 1)%z, levels(level + 1)%z]
            radius = [levels(level)%radius, levels(level + 1)%control_radius, levels(level + 1)%radius]
            if (radius(2) == 0.0_rk) radius(2) = 0.5_rk * radius(1) + 0.5_rk * radius(3)
            do i = 1, section_count
                id = slot(i, level)
                if (id == 0) cycle
                if (i <= radial_core_count) then
                    call make_radial_core(i, z, radius, volume%patches(id))
                else
                    call make_radial_sector(i - radial_core_count, z, radius, volume%patches(id))
                end if
                if (.not. positive_volume(volume%patches(id))) then
                    call reject_degenerate_patch(volume, id, "radial", message)
                    return
                end if
            end do
        end do
        do level = 1, layers
            call join(slot(1, level), 2, slot(2, level), 1)
            call join(slot(3, level), 2, slot(4, level), 1)
            call join(slot(1, level), 4, slot(3, level), 3)
            call join(slot(2, level), 4, slot(4, level), 3)
            do sector = 1, radial_sector_count
                id = slot(radial_core_count + sector, level)
                next = slot(radial_core_count + mod(sector, radial_sector_count) + 1, level)
                call join(id, 4, next, 3)
                call join(slot(core_neighbour(sector), level), core_face(sector), id, 1, core_reversed(sector))
            end do
            if (level == 1) cycle
            do i = 1, section_count
                call join(slot(i, level - 1), 6, slot(i, level), 5)
            end do
        end do
        if (.not. volume%err%ok) then
            call reject_volume_build(volume, message)
            return
        end if
        call disjoint_set_map(parent, component)
        if (any(component /= component(1))) then
            call volume%err%set(code = 1466, category = "multipatch", location = "radial", &
                severity = debug_error, message = "The selected spans and sectors are disconnected.", &
                suggestion = "Connect the spans and sectors through matching whole faces.")
            call reject_volume_build(volume, message)
            return
        end if
        call finish_volume_build(volume, frame, message)
        if (.not. volume%err%ok) return
        if (present(patch_ids)) call move_alloc(slot, patch_ids)

    contains

        subroutine join(a, side_a, b, side_b, reverse)
            integer, intent(in) :: a, side_a, b, side_b
            logical, optional, intent(in) :: reverse
            logical :: flip(2)
            type(multipatch_connection) :: connection

            if (a == 0 .or. b == 0 .or. .not. volume%err%ok) return
            flip = .false.
            if (present(reverse)) flip(1) = reverse
            call connection%define(a, side_a, b, side_b, 0, flip = flip)
            call record_connection(volume%patches, part, 3, volume%connections, volume%num_connections, connection, &
                volume%err)
            call disjoint_set_union(parent, a, b)
        end subroutine join
    end subroutine radial

    subroutine make_radial_core(core, z, radius, volume)
        integer, intent(in) :: core
        real(rk), intent(in) :: z(3), radius(3)
        type(nurbs_volume), intent(out) :: volume
        real(rk) :: x(3), y(3), points(27, 3)
        integer :: u, v, w, row

        x = half_square(mod(core - 1, 2))
        y = half_square((core - 1) / 2)
        row = 0
        do w = 1, 3
            do v = 1, 3
                do u = 1, 3
                    row = row + 1
                    points(row, :) = [x(u) * radius(w), y(v) * radius(w), z(w)]
                end do
            end do
        end do
        call volume%define(knots_u = quadratic, knots_v = quadratic, knots_w = quadratic, points = points, &
            weights = spread(1.0_rk, 1, size(points, 1)), degree = [2, 2, 2])
    end subroutine make_radial_core

    pure function half_square(side) result(positions)
        integer, intent(in) :: side
        real(rk) :: positions(3)

        positions = square_scale * (real(side, rk) + [-1.0_rk, -0.5_rk, 0.0_rk])
    end function half_square

    subroutine make_radial_sector(sector, z, radius, volume)
        integer, intent(in) :: sector
        real(rk), intent(in) :: z(3), radius(3)
        type(nurbs_volume), intent(out) :: volume
        real(rk) :: inside(2, 3), outside(2, 3), points(18, 3), weights(18)
        integer :: next, v, w, row

        ! The outside uses the exact quadratic rational arc on a circle.
        ! Unit weights on the inner edge match the planar square core.

        next = mod(sector, radial_sector_count) + 1
        inside(:, 1) = square(:, sector)
        inside(:, 3) = square(:, next)
        inside(:, 2) = 0.5_rk * (inside(:, 1) + inside(:, 3))
        outside(:, 1) = direction(:, sector)
        outside(:, 3) = direction(:, next)
        outside(:, 2) = (outside(:, 1) + outside(:, 3)) / (2.0_rk * arc_weight**2)
        weights = 1.0_rk
        do w = 1, 3
            do v = 1, 3
                row = 6 * (w - 1) + 2 * (v - 1) + 1
                points(row, :) = [radius(w) * inside(:, v), z(w)]
                points(row + 1, :) = [radius(w) * outside(:, v), z(w)]
                if (v == 2) weights(row + 1) = arc_weight
            end do
        end do
        call volume%define(knots_u = linear, knots_v = quadratic, knots_w = quadratic, points = points, &
            weights = weights, degree = [1, 2, 2])
    end subroutine make_radial_sector

    logical function positive_volume(volume) result(valid)
        type(nurbs_volume), intent(inout) :: volume
        real(rk) :: measure

        valid = .false.
        if (.not. volume%is_valid()) return
        call volume%volume(measure, strict = .true.)
        valid = volume%err%ok .and. ieee_is_finite(measure) .and. measure > 0.0_rk
    end function positive_volume

    !> Split one member and propagate its cut across tangentially connected interfaces.
    !! Lower children retain their parent IDs. For each original member, upper_ids
    !! gives its new child and cut_axes gives its local split axis. Both are zero
    !! for members outside the propagated cut.
    pure subroutine split_member(self, member, axis, parameter, upper_ids, cut_axes)
        class(nurbs_multipatch_volume), intent(inout) :: self
        integer, intent(in) :: member, axis
        real(rk), intent(in) :: parameter
        integer, allocatable, optional, intent(out) :: upper_ids(:), cut_axes(:)
        type(nurbs_multipatch_volume) :: result

        call self%split_member_copy(member, axis, parameter, result, upper_ids, cut_axes)
        self%err = result%err
        if (.not. self%err%ok) return
        self%num_patches = result%num_patches
        self%num_connections = result%num_connections
        call move_alloc(result%patches, self%patches)
        call move_alloc(result%connections, self%connections)
    end subroutine split_member

    !> Prepare the complete split as a separate assembly without copying the input before subdivision.
    pure subroutine split_member_copy(self, member, axis, parameter, result, upper_ids, cut_axes)
        class(nurbs_multipatch_volume), intent(in) :: self
        type(nurbs_multipatch_volume), intent(out) :: result
        integer, intent(in) :: member, axis
        real(rk), intent(in) :: parameter
        integer, allocatable, optional, intent(out) :: upper_ids(:), cut_axes(:)
        type(nurbs_volume), allocatable :: parts(:)
        type(multipatch_connection), allocatable :: joins(:)
        integer, allocatable :: dirs(:), upper(:)
        real(rk), allocatable :: values(:)
        integer :: i, njoin

        result%err = self%err
        call plan_member_split(self%patches, self%num_patches, self%connections, self%num_connections, 3, member, &
            axis, parameter, dirs, values, upper, result%err)
        if (.not. result%err%ok) return
        allocate(parts(self%num_patches + count(dirs /= 0)))
        do i = 1, self%num_patches
            if (dirs(i) == 0) cycle
            if (self%patches(i)%parameter_wrapping(dirs(i))) then
                call wrapped_split(result%err)
                return
            end if
            call self%patches(i)%split(dirs(i), values(i), parts(i), parts(upper(i)))
            result%err = parts(i)%err
            if (.not. result%err%ok) return
        end do
        do i = 1, self%num_patches
            if (dirs(i) == 0) parts(i) = self%patches(i)
        end do
        call rebuild_split_interfaces(parts, 3, self%connections, self%num_connections, dirs, upper, joins, njoin, &
            result%err)
        if (.not. result%err%ok) return
        call check_assembly(parts, size(parts), joins, njoin, 3, result%err)
        if (.not. result%err%ok) return
        result%num_patches = size(parts)
        result%num_connections = njoin
        call move_alloc(parts, result%patches)
        call move_alloc(joins, result%connections)
        if (present(upper_ids)) call move_alloc(upper, upper_ids)
        if (present(cut_axes)) call move_alloc(dirs, cut_axes)
    end subroutine split_member_copy

    !> Extend an unoccupied face by a displacement directed out of the parent at its centre.
    !! Preserves the parent's handedness and records a C0 connection to the new W-min face.
    !! Extension diagnostics distinguish wrapped seams (1401), occupied faces (1402),
    !! missing members (1403), invalid face indices (1404), invalid displacements (1405),
    !! non-3D coordinates (1406), singular faces (1407) and inward or tangent directions (1408).
    !! Inspect `err` and reset it before retrying a failed edit.
    pure subroutine extend_face(self, member, side, vector, id)
        class(nurbs_multipatch_volume), intent(inout) :: self
        integer, intent(in) :: member, side
        real(rk), contiguous, intent(in) :: vector(:)
        integer, optional, intent(out) :: id
        type(nurbs_volume) :: solid
        type(multipatch_connection) :: join
        type(debug) :: status
        integer :: new_id

        if (present(id)) id = 0
        call self%prepare_face_extension(member, side, vector, solid, join, status)
        self%err = status
        if (.not. self%err%ok) return
        call self%add_patch(solid, new_id)
        if (.not. self%err%ok) return
        call record_connection(self%patches, self%num_patches, 3, self%connections, self%num_connections, join, &
            self%err)
        if (.not. self%err%ok) then
            call self%patches(new_id)%clear()
            self%num_patches = self%num_patches - 1
            return
        end if
        if (present(id)) id = new_id
    end subroutine extend_face

    !> Prepare only the extrusion and join without copying the complete assembly.
    pure subroutine prepare_face_extension(self, member, side, vector, solid, join, err)
        class(nurbs_multipatch_volume), intent(in) :: self
        integer, intent(in) :: member, side
        real(rk), contiguous, intent(in) :: vector(:)
        type(debug), intent(out) :: err
        type(nurbs_surface) :: face, oriented
        type(nurbs_volume), intent(out) :: solid
        type(multipatch_connection), intent(out) :: join
        real(rk), allocatable :: knot(:), derivative(:)
        real(rk) :: t(3), tangent(3, 3), normal(3), offset, along, outward, magnitude
        integer :: i, j, d, axis, axes(3), order(3)
        logical :: flip_first

        err = self%err
        if (.not. err%ok) return
        if (member < 1 .or. member > self%num_patches) then
            call err%set(code = 1403, category = "multipatch", location = "extend_face", &
                message = "The source volume is not a member of this assembly.", &
                suggestion = "Select a volume in the target assembly.", severity = debug_error)
            return
        end if
        if (side < 1 .or. side > 6) then
            call err%set(code = 1404, category = "multipatch", location = "extend_face", &
                message = "The volume face index is outside the range 1 to 6.", &
                suggestion = "Select a face of the source volume.", severity = debug_error)
            return
        end if
        if (size(vector) /= 3 .or. .not. all(ieee_is_finite(vector))) then
            call err%set(code = 1405, category = "multipatch", location = "extend_face", &
                message = "The displacement requires three finite components.", &
                suggestion = "Supply finite X, Y and Z values.", severity = debug_error)
            return
        end if
        axis = (side + 1) / 2
        if (self%patches(member)%parameter_wrapping(axis)) then
            call err%set(code = 1401, category = "multipatch", location = "extend_face", &
                message = "A periodic seam cannot be extended.", &
                suggestion = "Select an exterior face in an open direction.", severity = debug_error)
            return
        end if
        do i = 1, self%num_connections
            associate (c => self%connections(i))
                if ((c%patch_id_a() == member .and. c%side_id_a() == side) .or. (c%patch_id_b() == member .and. &
                    c%side_id_b() == side)) then
                    call err%set(code = 1402, category = "multipatch", location = "extend_face", &
                        message = "The selected face already has a connection.", &
                        suggestion = "Select an unconnected exterior face.", severity = debug_error)
                    return
                end if
            end associate
        end do
        axes = boundary_axes(side)
        associate (patch => self%patches(member))
            do d = 1, 3
                knot = patch%knots(d)
                i = patch%degree(d) + 1
                j = patch%control_count(d) + 1
                t(d) = 0.5_rk * knot(i) + 0.5_rk * knot(j)
                if (d == axis) t(d) = knot(merge(i, j, mod(side, 2) == 1))
            end do
            do d = 1, 3
                order = 0
                order(axes(d)) = 1
                derivative = patch%evaluate(t, order)
                if (size(derivative) /= 3) then
                    call err%set(code = 1406, category = "multipatch", location = "extend_face", &
                        message = "The volume requires three physical coordinates.", &
                        suggestion = "Select a three-dimensional volume.", severity = debug_error)
                    return
                end if
                tangent(:, d) = derivative
                magnitude = maxval(abs(derivative))
                if (magnitude > 0.0_rk) tangent(:, d) = derivative / magnitude
            end do
            normal = tangent([2, 3, 1], 1) * tangent([3, 1, 2], 2) - tangent([3, 1, 2], 1) * tangent([2, 3, 1], 2)
            along = dot_product(normal, tangent(:, 3))
            if (.not. ieee_is_finite(along) .or. along == 0.0_rk) then
                call err%set(code = 1407, category = "multipatch", location = "extend_face", &
                    message = "The volume has no regular outward direction at the face centre.", &
                    suggestion = "Repair the volume or select another face.", severity = debug_error)
                return
            end if
            magnitude = maxval(abs(vector))
            offset = 0.0_rk
            if (magnitude > 0.0_rk) offset = dot_product(normal, vector / magnitude)
            outward = merge(-1.0_rk, 1.0_rk, mod(side, 2) == 1)
            if (offset * sign(1.0_rk, along) * outward <= 0.0_rk) then
                call err%set(code = 1408, category = "multipatch", location = "extend_face", &
                    message = "The displacement must point outside the volume at the face centre.", &
                    suggestion = "Choose a nonzero direction pointing out of the selected face.", &
                    severity = debug_error)
                return
            end if
            face = patch%slice(axis, t(axis))
            if (face%err%has_error()) then
                err = face%err
                return
            end if
        end associate
        flip_first = any(side == [1, 4, 5])
        if (flip_first) then
            oriented = face%reverse(1)
            if (oriented%err%has_error()) then
                err = oriented%err
                return
            end if
            call solid%extrude(oriented, vector)
        else
            call solid%extrude(face, vector)
        end if
        err = solid%err
        if (.not. err%ok) return
        call join%define(member, side, self%num_patches + 1, 5, 0, flip = [flip_first, .false.])
    end subroutine prepare_face_extension

    !> Append a copy of a valid volume patch.
    pure subroutine add_patch(self, patch, id)
        class(nurbs_multipatch_volume), intent(inout) :: self
            !! Multipatch container.
        type(nurbs_volume), intent(in) :: patch
            !! Complete, internally consistent volume geometry with a clear diagnostic state.
        integer, intent(out), optional :: id
            !! Assigned one-based patch identifier; zero is returned on failure.
        type(nurbs_volume), allocatable :: tmp(:)

        call check_new_patch(3, patch, patch%err%ok, self%err, id)
        if (.not. self%err%ok) return
        if (.not. allocated(self%patches)) then
            allocate(self%patches(multipatch_growth_capacity(0)))
        else if (self%num_patches == size(self%patches)) then
            allocate(tmp(multipatch_growth_capacity(self%num_patches)))
            tmp(:self%num_patches) = self%patches
            call move_alloc(tmp, self%patches)
        end if
        self%num_patches = self%num_patches + 1
        self%patches(self%num_patches) = patch
        if (present(id)) id = self%num_patches
    end subroutine add_patch

    !> Apply one common affine transformation to all volume patches.
    !!
    !! Every control lattice and existing sampled-geometry cache receives
    !! \(\widetilde{\mathbf x}=\mathbf c+\mathbf A(\mathbf x-\mathbf c)+
    !! \mathbf b\). A common affine map preserves matching interface jets and
    !! homogeneous projective relations, so recorded \(C^n\) and \(G^n\)
    !! connections remain valid whenever the original multipatch was valid.
    pure subroutine transform_matrix(self, linear, offset, pivot, spatial, invertible, angles)
        class(nurbs_multipatch_volume), intent(inout) :: self
        real(rk), intent(in), contiguous, optional :: linear(:, :)
            !! Square linear map shared by every patch.
        real(rk), intent(in), contiguous, optional :: offset(:)
            !! Shared offset vector.
        real(rk), intent(in), contiguous, optional :: pivot(:)
            !! Shared transformation pivot.
        real(rk), optional, intent(in) :: angles(3)
        logical, optional, intent(in) :: spatial, invertible

        if (.not. self%err%ok .or. self%num_patches < 1) return
        call transform_volume_set(self%patches(:self%num_patches), self%err, linear, offset, pivot, spatial, angles, &
            invertible)
    end subroutine transform_matrix

    !> Export one combined visualization dataset without merging patch points.
    !!
    !! Keeping each patch's points distinct preserves discontinuous point data
    !! and projective patch ownership. `patch_id` records the one-based owner
    !! of every output cell.
    impure subroutine export_combined_volume(self, filename, source, res, encoding)
        class(nurbs_multipatch_volume), intent(inout) :: self
        character(len = *), intent(in) :: filename
        character(len = *), intent(in) :: source
        integer, intent(in), optional :: res
        character(len = *), intent(in), optional :: encoding

        character(len = 8), parameter :: cell_field_names(1) = ["patch_id"]
        real(rk), allocatable :: patch_points(:, :), points(:, :), cell_data(:, :)
        real(rk), allocatable :: knot1(:), knot2(:), knot3(:)
        integer, allocatable :: patch_elem(:, :), elemconn(:, :)
        integer :: cell, cell_offset, i, line, node, point_offset, vtk_cell_type
        integer :: ncell, ncoord, nnode, npoint, patch_npoint, span_count1, span_count2, span_count3

        if (.not. self%err%ok) return
        if (self%num_patches == 0) then
            call missing_data(self%err)
            return
        end if
        npoint = 0
        ncell = 0
        nnode = 0
        do i = 1, self%patch_count()
            if (.not. self%patches(i)%err%ok) then
                self%err = self%patches(i)%err
                return
            end if
            select case (source)
            case ("Xc")
                patch_npoint = product(self%patches(i)%control_count())
                ncoord = self%patches(i)%coordinate_count()
                patch_elem = self%patches(i)%control_cells()
            case ("Xg")
                patch_npoint = product(self%patches(i)%sample_count())
                if (patch_npoint < 1) then
                    call missing_data(self%err)
                    return
                end if
                ncoord = size(self%patches(i)%samples(1))
                patch_elem = self%patches(i)%sample_cells()
            case ("Xth")
                knot1 = self%patches(i)%knots(1)
                knot2 = self%patches(i)%knots(2)
                knot3 = self%patches(i)%knots(3)
                span_count1 = active_span_count(knot1, self%patches(i)%control_count(1), self%patches(i)%degree(1))
                span_count2 = active_span_count(knot2, self%patches(i)%control_count(2), self%patches(i)%degree(2))
                span_count3 = active_span_count(knot3, self%patches(i)%control_count(3), self%patches(i)%degree(3))
                ncoord = self%patches(i)%coordinate_count()
                call check_line_extent([span_count1, span_count2, span_count3], res, ncoord, npoint, nnode, ncell, &
                    self%err)
                if (.not. self%err%ok) return
                cycle
            case default
                call unsupported_export(self%err)
                return
            end select
            if (.not. allocated(patch_elem)) then
                call missing_data(self%err)
                return
            end if
            call check_export_extent(patch_npoint, size(patch_elem, 2), size(patch_elem, 1), ncoord, npoint, nnode, &
                ncell, self%err)
            if (.not. self%err%ok) return
        end do

        if (source == "Xth") then
            nnode = 2
            vtk_cell_type = 3
        else
            vtk_cell_type = 12
        end if
        allocate(points(npoint, 3), elemconn(ncell, nnode), cell_data(ncell, 1))
        points = 0.0_rk
        point_offset = 0
        cell_offset = 0
        do i = 1, self%patch_count()
            select case (source)
            case ("Xc")
                patch_points = self%patches(i)%control_points()
                patch_elem = self%patches(i)%control_cells()
            case ("Xg")
                patch_points = self%patches(i)%samples()
                patch_elem = self%patches(i)%sample_cells()
            case ("Xth")
                call self%patches(i)%map_parameters(xg = patch_points, elemconn = patch_elem, res = res)
            case default
                return
            end select
            points(point_offset + 1:point_offset + size(patch_points, 1), 1:size(patch_points, 2)) = patch_points
            if (source == "Xth") then
                do line = 1, size(patch_elem, 1)
                    do node = 1, size(patch_elem, 2) - 1
                        cell_offset = cell_offset + 1
                        elemconn(cell_offset, :) = [patch_elem(line, node) + point_offset, patch_elem(line, &
                            node + 1) + point_offset]
                        cell_data(cell_offset, 1) = real(i, rk)
                    end do
                end do
            else
                do cell = 1, size(patch_elem, 1)
                    cell_offset = cell_offset + 1
                    elemconn(cell_offset, :) = patch_elem(cell, :) + point_offset
                    cell_data(cell_offset, 1) = real(i, rk)
                end do
            end if
            point_offset = point_offset + size(patch_points, 1)
        end do
        if (point_offset /= npoint .or. cell_offset /= ncell) then
            call export_size_error(self%err)
            return
        end if

        call write_vtk(filename = filename, points = points, elemconn = elemconn, vtkcelltype = vtk_cell_type, &
            encoding = encoding, cell_data = cell_data, cell_field_names = cell_field_names, err = self%err)
    end subroutine export_combined_volume

    !> Record two volume faces with parametric \(C^n\) or geometric metadata.
    !! `geometric` defaults to `.false.` for C^n continuity.
    !! For the compact G^n representation, `reparameterization` stores the
    !! scalar normal transition derivatives. The general representation uses
    !! `transition_jet(i,j,c,r)`, the tensor-product Bernstein coefficient
    !! `(i,j)` of \(\partial_{\eta_A}^r\Phi_c(\tau_1,\tau_2,0)\).
    !! Components `c=1:2` follow the two mapped patch-B tangential directions
    !! after orientation and `c=3` is the patch-B normal coordinate.
    !! `projective_jet(i,j,r+1)` stores the corresponding homogeneous
    !! projective-factor derivatives. Do not pass both compact and full
    !! transition jets.
    !!
    !! The mapped tangential degrees must match. At order zero with an implicit
    !! weight scale, interpolating normal endpoints also accept a whole clamped
    !! face refined by knot insertion in either or both tangential directions.
    !! Call `is_valid` to verify physical geometry and denominator compatibility.
    !!
    pure subroutine connect(self, patch_a, side_a, patch_b, side_b, continuity, reverse, swap, flip, geometric, &
        reparameterization, transition_jet, projective_jet)
        class(nurbs_multipatch_volume), intent(inout) :: self
            !! Multipatch container.
        integer, intent(in) :: patch_a
            !! One-based first patch identifier.
        integer, intent(in) :: patch_b
            !! One-based second patch identifier.
        character(len = *), intent(in) :: side_a
            !! First face label (`u_min` through `w_max`).
        character(len = *), intent(in) :: side_b
            !! Second face label.
        integer, intent(in), optional :: continuity
            !! Requested order, default zero; `-1` disables constraints.
        logical, intent(in), optional :: reverse
            !! Reverse both mapped tangential orientations.
        logical, intent(in), optional :: swap
            !! Exchange patch-B tangential axes before matching.
        logical, intent(in), optional :: geometric
            !! Select geometric rather than parametric continuity.
        logical, intent(in), optional, contiguous :: flip(:)
            !! Reverse either mapped patch-B tangential axis.
        real(rk), intent(in), contiguous, optional :: reparameterization(:)
            !! Compact normalized normal transition derivatives for \(G^n\).
        real(rk), intent(in), contiguous, optional :: transition_jet(:, :, :, :)
            !! Full Bernstein transition coefficients `[q1+1,q2+1,3,n]`.
        real(rk), intent(in), contiguous, optional :: projective_jet(:, :, :)
            !! Bernstein projective-factor coefficients `[q1+1,q2+1,n+1]`.
        type(multipatch_connection) :: conn
        integer :: side_a_id, side_b_id, join_order

        call resolve_patch_interface(self%patches, self%num_patches, 3, patch_a, side_a, patch_b, side_b, continuity, &
            side_a_id, side_b_id, join_order, self%err)
        if (.not. self%err%ok) return
        call conn%define(patch_a, side_a_id, patch_b, side_b_id, join_order, reverse, geometric = geometric, &
            swap = swap, flip = flip, reparameterization = reparameterization, transition_jet = transition_jet, &
            projective_jet = projective_jet)
        call record_connection(self%patches, self%num_patches, 3, self%connections, self%num_connections, conn, &
            self%err)
    end subroutine connect

    !> Release all owned volume patches and connections.
    !!
    !! Active counts are reset to zero and the multipatch diagnostic is
    !! preserved.
    pure elemental subroutine clear(self)
        class(nurbs_multipatch_volume), intent(inout) :: self

        if (allocated(self%patches)) deallocate(self%patches)
        if (allocated(self%connections)) deallocate(self%connections)
        self%num_patches = 0
        self%num_connections = 0
    end subroutine clear

    !> Return the number of active volume patches.
    pure elemental integer function patch_count(self) result(n)
        class(nurbs_multipatch_volume), intent(in) :: self

        n = self%num_patches
    end function patch_count

    !> Return the number of recorded face connections.
    pure elemental integer function connection_count(self) result(n)
        class(nurbs_multipatch_volume), intent(in) :: self

        n = self%num_connections
    end function connection_count

    !> Return a value copy of patch `i`.
    !!
    !! An out-of-range one-based identifier returns a default empty patch.
    pure function patch_copy(self, i) result(patch)
        class(nurbs_multipatch_volume), intent(in) :: self
        integer, intent(in) :: i
        type(nurbs_volume) :: patch

        if (i < 1 .or. i > self%num_patches) return
        patch = self%patches(i)
    end function patch_copy

    !> Return a value copy of connection `i`.
    !!
    !! An out-of-range one-based identifier returns a default connection.
    pure function connection(self, i) result(conn)
        class(nurbs_multipatch_volume), intent(in) :: self
        integer, intent(in) :: i
        type(multipatch_connection) :: conn

        if (i < 1 .or. i > self%num_connections) return
        conn = self%connections(i)
    end function connection

    !> Return prefix offsets into patch-concatenated control-variable numbering.
    !! The result starts at zero and its final entry is the total unmerged
    !! control-point count across all volume patches.
    pure function dof_offsets(self) result(offsets)
        class(nurbs_multipatch_volume), intent(in) :: self
        integer, allocatable :: offsets(:)

        offsets = multipatch_dof_offsets(self%patches, self%num_patches)
    end function dof_offsets

    !> Number scalar controls across periodic seams and directly shareable faces.
    !! The input index follows patch storage order. A directly shared trace requires
    !! an interpolatory endpoint on each side and proportional oriented trace weights.
    !! Call `is_valid` to check the geometry. General traces use
    !! [[nurbs_multipatch_volume:dof_constraint]].
    pure function dof_map(self, active_only) result(map)
        class(nurbs_multipatch_volume), intent(in) :: self
        logical, optional, intent(in) :: active_only
            !! Number participating controls in first-active storage order and return zero elsewhere.
        integer, allocatable :: map(:)

        call multipatch_dof_map(self%patches, self%connections, self%num_connections, self%dof_offsets(), active_only, &
            map)
    end function dof_map

    !> Quadrature on both trace meshes. See `interface_quadrature`.
    pure subroutine integrate_interface(self, connection, xt_a, xt_b, weight, ngauss, physical, err)
        class(nurbs_multipatch_volume), intent(in) :: self
        integer, intent(in) :: connection
        real(rk), allocatable, intent(out) :: xt_a(:, :), xt_b(:, :), weight(:)
        integer, optional, intent(in) :: ngauss(:)
        logical, optional, intent(in) :: physical
        type(debug), optional, intent(out) :: err
        call interface_quadrature(self%patches, self%num_patches, self%connections, self%num_connections, 3, self%err, &
            connection, xt_a, xt_b, weight, ngauss, physical, err)
    end subroutine integrate_interface

    !> Assemble patch-local partials in independent design variables. See `assemble_design_gradient`.
    pure subroutine assemble_sensitivities(self, local_dxc, local_dlogwc, dxc, dlogwc, err, map)
        class(nurbs_multipatch_volume), intent(in) :: self
        real(rk), optional, intent(in) :: local_dxc(:, :), local_dlogwc(:)
        real(rk), optional, allocatable, intent(out) :: dxc(:, :), dlogwc(:)
        type(debug), optional, intent(out) :: err
        integer, optional, allocatable, intent(out) :: map(:)
        type(debug) :: status

        call self%check_interfaces(status)
        call assemble_design_gradient(self%patches, self%connections, self%num_connections, self%dof_offsets(), &
            status%ok, local_dxc, local_dlogwc, dxc, dlogwc, err, map, validation = status)
    end subroutine assemble_sensitivities

    !> Assemble one-based sparse continuity equations for connected faces.
    !! Call `is_valid` to verify the geometry. See `constraint_rows`
    !! for the field, solver-numbering and connection-filter options.
    pure subroutine dof_constraint(self, rowptr, col, val, geometric, field, err, active_only)
        class(nurbs_multipatch_volume), intent(in) :: self
        integer, allocatable, intent(out) :: rowptr(:), col(:)
        real(rk), allocatable, intent(out) :: val(:)
        logical, optional, intent(in) :: geometric, field, active_only
        type(debug), optional, intent(out) :: err
        call constraint_rows(self%patches, self%connections, self%num_connections, self%dof_offsets(), rowptr, col, &
            val, geometric, field, err, active_only = active_only)
    end subroutine dof_constraint

    !> Concatenate active tensor-product elements from all volume patches.
    !! Rows follow patch insertion order and direction-1-fastest local element
    !! order. Different local basis sizes are zero-padded to the largest row.
    !! `shared=.true.` applies direct sharing from the compact map; the default
    !! retains unmerged patch-offset numbering. General unclamped traces and
    !! rational traces with nonconstant projective scale still require
    !! `dof_constraint`.
    pure function elements(self, shared, active_only) result(elem)
        class(nurbs_multipatch_volume), intent(in) :: self
        logical, intent(in), optional :: shared
        logical, intent(in), optional :: active_only
            !! Use the shared active solver IDs, with zero padding for shorter element rows.
        integer, allocatable :: elem(:, :), map(:)

        if (requested(shared) .or. requested(active_only)) map = self%dof_map(active_only)
        call multipatch_elements(self%patches, self%dof_offsets(), elem, map)
    end function elements

    !> Return the owning patch identifier for every concatenated element.
    !!
    !! Result ordering is identical to [[nurbs_multipatch_volume:elements]].
    pure function element_patch(self) result(patch_id)
        class(nurbs_multipatch_volume), intent(in) :: self
        integer, allocatable :: patch_id(:)
        integer, allocatable :: rows(:)

        call element_layout(self%patches, self%patch_count(), rows)
        call multipatch_element_ids(rows, local = .false., ids = patch_id)
    end function element_patch

    !> Return each concatenated element's one-based patch-local identifier.
    !!
    !! Result ordering is identical to [[nurbs_multipatch_volume:elements]].
    pure function local_element(self) result(local_id)
        class(nurbs_multipatch_volume), intent(in) :: self
        integer, allocatable :: local_id(:)
        integer, allocatable :: rows(:)

        call element_layout(self%patches, self%patch_count(), rows)
        call multipatch_element_ids(rows, local = .true., ids = local_id)
    end function local_element

    !> Check a single connection independently of other interfaces.
    pure subroutine check_stored(self, index, err, rtol, atol)
        class(nurbs_multipatch_volume), intent(in) :: self
        integer, intent(in) :: index
        type(debug), intent(out) :: err
        real(rk), optional, intent(in) :: rtol, atol
        call check_stored_connection(self%patches, self%num_patches, self%connections, self%num_connections, 3, index, &
            err, rtol, atol)
    end subroutine check_stored

    !> Test a proposed mapping without adding it to the assembly.
    pure subroutine check_candidate(self, candidate, err, rtol, atol)
        class(nurbs_multipatch_volume), intent(in) :: self
        type(multipatch_connection), intent(in) :: candidate
        type(debug), intent(out) :: err
        real(rk), optional, intent(in) :: rtol, atol
        call check_candidate_connection(self%patches, self%num_patches, 3, candidate, err, rtol, atol)
    end subroutine check_candidate

    !> Check the specified rows against the same physical origin and tolerances as is_valid.
    pure subroutine check_interfaces(self, err, selected, rtol, atol)
        class(nurbs_multipatch_volume), intent(in) :: self
        type(debug), intent(out) :: err
        integer, optional, intent(in) :: selected(:)
        real(rk), optional, intent(in) :: rtol, atol
        if (.not. self%err%ok) then
            err = self%err
            return
        end if
        call check_assembly(self%patches, self%num_patches, self%connections, self%num_connections, 3, err, rtol, &
            atol, selected = selected)
    end subroutine check_interfaces

    !> Validate the stored volume patches, their oriented interfaces and homogeneous continuity residuals.
    !! See `valid_multipatch` for the residual test used by geometry sensitivity assembly.
    pure function is_valid(self, rtol, atol) result(ok)
        class(nurbs_multipatch_volume), intent(in) :: self
        real(rk), intent(in), optional :: rtol
            !! Relative trace and homogeneous-residual tolerance; default `sqrt(epsilon(rk))`.
        real(rk), intent(in), optional :: atol
            !! Absolute homogeneous-residual tolerance; default zero.
        logical :: ok

        ok = self%err%ok
        if (ok) ok = valid_multipatch(self%patches, self%num_patches, self%connections, self%num_connections, 3, rtol, &
            atol)
    end function is_valid

    !> Sample every volume patch with common directional sampling arguments.
    !! Counts alone synchronize shared directions by default. Explicit axes
    !! and paired parameter rows are passed to each patch unchanged.
    pure subroutine sample_common(self, counts, synchronize, u, v, w, parameters)
        class(nurbs_multipatch_volume), intent(inout) :: self
        integer, contiguous, optional, intent(in) :: counts(:)
        logical, optional, intent(in) :: synchronize
        real(rk), contiguous, optional, intent(in) :: u(:), v(:), w(:), parameters(:, :)
        integer :: i

        call require_patches(3, self%num_patches, self%err)
        if (.not. self%err%ok) return
        if (present(counts)) then
            if (size(counts) /= 3) then
                call invalid_counts(self%err)
                return
            end if
            if (.not. (present(u) .or. present(v) .or. present(w) .or. present(parameters))) then
                call sample_patches(self, spread(counts, 2, self%num_patches), synchronize)
                return
            end if
        end if
        do i = 1, self%patch_count()
            call self%patches(i)%sample(counts, u, v, w, parameters)
            if (.not. self%patches(i)%err%ok) then
                self%err = self%patches(i)%err
                return
            end if
        end do
    end subroutine sample_common

    !> Sample volume patches with independent directional resolutions.
    !!
    !! `counts(d,k)` requests the sample count in parameter direction `d` of patch
    !! `k`. With synchronization enabled, requested counts are lower bounds.
    !! The largest count in every transitive connected tangential-direction
    !! component is propagated after applying each face-axis swap. Reversal and
    !! flips change parameter order but not the count.
    pure subroutine sample_patches(self, counts, synchronize)
        class(nurbs_multipatch_volume), intent(inout) :: self
        integer, intent(in), contiguous :: counts(:, :)
            !! Positive resolution matrix with shape `[3,npatch]`.
        logical, intent(in), optional :: synchronize
            !! Synchronize connected tangential counts; default is true.
        integer, allocatable :: resolution(:, :)
        integer :: i

        call interface_sampling(3, self%num_patches, self%connections, self%num_connections, counts, synchronize, &
            resolution, self%err)
        if (.not. self%err%ok) return
        do i = 1, self%patch_count()
            call self%patches(i)%sample(counts = resolution(:, i))
            if (.not. self%patches(i)%err%ok) then
                self%err = self%patches(i)%err
                return
            end if
        end do
    end subroutine sample_patches

    !> Choose volume-patch resolutions from a physical target edge size.
    !!
    !! In each parameter direction, the estimator takes the longest
    !! corresponding control-polygon line and applies
    !! \(n=\min(n_{\max},\max(n_{\min},1+\lceil L/h\rceil))\).
    !! Connected tangential directions are subsequently synchronized unless
    !! disabled. This is a scale-aware visualization-density estimate, not a
    !! certified volumetric tessellation error bound.
    pure subroutine sample_automatic(self, target_size, min_res, max_res, synchronize)
        class(nurbs_multipatch_volume), intent(inout) :: self
        real(rk), intent(in) :: target_size
            !! Positive finite target physical edge size.
        integer, intent(in), contiguous, optional :: min_res(:)
            !! Three minimum directional counts; defaults to `[2,2,2]`.
        integer, intent(in), contiguous, optional :: max_res(:)
            !! Three maximum directional counts; defaults to the integer range limit.
        logical, intent(in), optional :: synchronize
            !! Synchronize connected tangential counts; default is true.
        integer, allocatable :: res(:, :)
        type(debug) :: status

        if (.not. self%err%ok) return
        call self%target_samples(target_size, res, status, min_res, max_res)
        if (.not. status%ok) then
            self%err = status
            return
        end if
        call sample_patches(self, res, synchronize)
    end subroutine sample_automatic

    !> Estimate physical sizing without sampling or mutating the assembly.
    pure subroutine target_samples(self, target_size, res, err, min_res, max_res)
        class(nurbs_multipatch_volume), intent(in) :: self
        real(rk), intent(in) :: target_size
            !! Positive finite target physical edge size.
        integer, intent(in), contiguous, optional :: min_res(:)
            !! Three minimum directional counts; defaults to `[2,2,2]`.
        integer, intent(in), contiguous, optional :: max_res(:)
            !! Three maximum directional counts; defaults to the integer range limit.
        type(debug), intent(inout) :: err
        integer, allocatable, intent(out) :: res(:, :)
        real(rk) :: delta, length(3), line_length, segment
        integer :: c, i, j, k, maximum(3), minimum(3), nc(3), ncoord, p

        call sampling_bounds(self%num_patches, target_size, min_res, max_res, minimum, maximum, err)
        if (.not. err%ok) return
        allocate(res(3, self%patch_count()))
        do p = 1, self%patch_count()
            nc = self%patches(p)%control_count()
            ncoord = self%patches(p)%coordinate_count()
            length = 0.0_rk
            do k = 1, nc(3)
                do j = 1, nc(2)
                    line_length = 0.0_rk
                    do i = 2, nc(1)
                        segment = 0.0_rk
                        do c = 1, ncoord
                            delta = self%patches(p)%control_points(i + nc(1) * (j - 1 + nc(2) * (k - 1)), &
                                c) - self%patches(p)%control_points(i - 1 + nc(1) * (j - 1 + nc(2) * (k - 1)), c)
                            segment = hypot(segment, delta)
                        end do
                        line_length = line_length + segment
                    end do
                    length(1) = max(length(1), line_length)
                end do
            end do
            do k = 1, nc(3)
                do i = 1, nc(1)
                    line_length = 0.0_rk
                    do j = 2, nc(2)
                        segment = 0.0_rk
                        do c = 1, ncoord
                            delta = self%patches(p)%control_points(i + nc(1) * (j - 1 + nc(2) * (k - 1)), &
                                c) - self%patches(p)%control_points(i + nc(1) * (j - 2 + nc(2) * (k - 1)), c)
                            segment = hypot(segment, delta)
                        end do
                        line_length = line_length + segment
                    end do
                    length(2) = max(length(2), line_length)
                end do
            end do
            do j = 1, nc(2)
                do i = 1, nc(1)
                    line_length = 0.0_rk
                    do k = 2, nc(3)
                        segment = 0.0_rk
                        do c = 1, ncoord
                            delta = self%patches(p)%control_points(i + nc(1) * (j - 1 + nc(2) * (k - 1)), &
                                c) - self%patches(p)%control_points(i + nc(1) * (j - 1 + nc(2) * (k - 2)), c)
                            segment = hypot(segment, delta)
                        end do
                        line_length = line_length + segment
                    end do
                    length(3) = max(length(3), line_length)
                end do
            end do
            res(:, p) = sample_count(length, target_size, minimum, maximum)
        end do
    end subroutine target_samples

    !> Report whether at least one active patch uses nonuniform rational weights.
    pure elemental logical function is_rational(self) result(r)
        class(nurbs_multipatch_volume), intent(in) :: self
        integer :: i

        r = .false.
        do i = 1, self%patch_count()
            if (self%patches(i)%is_rational()) then
                r = .true.
                return
            end if
        end do
    end function is_rational

    !> Export patch control lattices in legacy VTK format.
    !!
    !! By default patch `i` is written as `<prefix>_Xc_<i>.vtk`. With
    !! `combined=.true.`, all cells are written to `<prefix>_Xc.vtk` and retain
    !! their one-based owner in the cell field `patch_id`.
    impure subroutine export_controls(self, prefix, encoding, combined)
        class(nurbs_multipatch_volume), intent(inout) :: self
        character(len = *), intent(in) :: prefix
        character(len = *), intent(in), optional :: encoding
        logical, intent(in), optional :: combined
        character(len = 512) :: vtkfile
        integer :: i

        if (.not. self%err%ok) return

        if (present(combined)) then
            if (combined) then
                vtkfile = trim(prefix) // "_Xc.vtk"
                call export_combined_volume(self = self, filename = vtkfile, source = "Xc", encoding = encoding)
                return
            end if
        end if
        do i = 1, self%patch_count()
            write(vtkfile, "(a,a,i0,a)") trim(prefix), "_Xc_", i, ".vtk"
            call self%patches(i)%export_controls(vtkfile, encoding = encoding)
            if (.not. self%patches(i)%err%ok) then
                self%err = self%patches(i)%err
                return
            end if
        end do
    end subroutine export_controls

    !> Export cached patch geometry in legacy VTK format.
    !!
    !! By default patch `i` is written as `<prefix>_Xg_<i>.vtk`. With
    !! `combined=.true.`, all cells are written to `<prefix>_Xg.vtk` and retain
    !! their one-based owner in the cell field `patch_id`.
    impure subroutine export_samples(self, prefix, encoding, combined)
        class(nurbs_multipatch_volume), intent(inout) :: self
        character(len = *), intent(in) :: prefix
        character(len = *), intent(in), optional :: encoding
        logical, intent(in), optional :: combined
        character(len = 512) :: vtkfile
        integer :: i

        if (.not. self%err%ok) return

        if (present(combined)) then
            if (combined) then
                vtkfile = trim(prefix) // "_Xg.vtk"
                call export_combined_volume(self = self, filename = vtkfile, source = "Xg", encoding = encoding)
                return
            end if
        end if
        do i = 1, self%patch_count()
            write(vtkfile, "(a,a,i0,a)") trim(prefix), "_Xg_", i, ".vtk"
            call self%patches(i)%export_samples(vtkfile, encoding = encoding)
            if (.not. self%patches(i)%err%ok) then
                self%err = self%patches(i)%err
                return
            end if
        end do
    end subroutine export_samples

    !> Export parameter lines mapped into every volume patch.
    !!
    !! By default patch `i` is written as `<prefix>_Xth_<i>.vtk`. With
    !! `combined=.true.`, all line segments are written to
    !! `<prefix>_Xth.vtk` with cell field `patch_id`.
    impure subroutine export_mapped_parameters(self, prefix, res, encoding, combined)
        class(nurbs_multipatch_volume), intent(inout) :: self
        character(len = *), intent(in) :: prefix
        integer, intent(in), optional :: res
        character(len = *), intent(in), optional :: encoding
        logical, intent(in), optional :: combined
        character(len = 512) :: vtkfile
        integer :: i

        if (.not. self%err%ok) return

        if (present(combined)) then
            if (combined) then
                vtkfile = trim(prefix) // "_Xth.vtk"
                call export_combined_volume(self = self, filename = vtkfile, source = "Xth", res = res, &
                    encoding = encoding)
                return
            end if
        end if
        do i = 1, self%patch_count()
            write(vtkfile, "(a,a,i0,a)") trim(prefix), "_Xth_", i, ".vtk"
            call self%patches(i)%export_mapped_parameters(vtkfile, res = res, encoding = encoding)
            if (.not. self%patches(i)%err%ok) then
                self%err = self%patches(i)%err
                return
            end if
        end do
    end subroutine export_mapped_parameters

    !> Snapshot sampled curves in patch order. Only recorded interfaces share IDs.
    subroutine from_curve_assembly(self, assembly, ok, diagnostic, node_map, node_offsets, cell_offsets)
        class(structured_mesh_part), intent(inout) :: self
        type(nurbs_multipatch_curve), intent(in) :: assembly
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        integer, optional, allocatable, intent(out) :: node_map(:), node_offsets(:), cell_offsets(:)
        type(debug) :: issue
        type(structured_mesh_part), allocatable :: parts(:)
        type(multipatch_connection), allocatable :: joins(:)
        integer :: i

        issue = assembly%err
        call require_patches(1, assembly%patch_count(), issue)
        if (issue%ok) then
            allocate(parts(assembly%patch_count()))
            do i = 1, size(parts)
                associate (part => parts(i))
                    call read_curve_grid(assembly, i, part%samples, part%points, part%cells, issue)
                    if (issue%ok .and. .not. allocated(part%points)) call missing_samples(issue)
                end associate
                if (.not. issue%ok) exit
            end do
        end if
        ok = issue%ok
        if (ok) then
            allocate(joins(assembly%connection_count()))
            do i = 1, size(joins)
                joins(i) = assembly%connection(i)
            end do
            call self%join(parts, joins, ok, issue, &
                node_map, node_offsets, cell_offsets)
        end if
        if (present(diagnostic)) diagnostic = issue
    end subroutine from_curve_assembly

    !> Snapshot sampled surfaces in patch order. Only recorded interfaces share IDs.
    subroutine from_surface_assembly(self, assembly, ok, diagnostic, node_map, node_offsets, cell_offsets)
        class(structured_mesh_part), intent(inout) :: self
        type(nurbs_multipatch_surface), intent(in) :: assembly
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        integer, optional, allocatable, intent(out) :: node_map(:), node_offsets(:), cell_offsets(:)
        type(debug) :: issue
        type(structured_mesh_part), allocatable :: parts(:)
        type(multipatch_connection), allocatable :: joins(:)
        integer :: i

        issue = assembly%err
        call require_patches(2, assembly%patch_count(), issue)
        if (issue%ok) then
            allocate(parts(assembly%patch_count()))
            do i = 1, size(parts)
                associate (part => parts(i))
                    call read_surface_grid(assembly, i, part%samples, part%points, part%cells, issue)
                    if (issue%ok .and. .not. allocated(part%points)) call missing_samples(issue)
                end associate
                if (.not. issue%ok) exit
            end do
        end if
        ok = issue%ok
        if (ok) then
            allocate(joins(assembly%connection_count()))
            do i = 1, size(joins)
                joins(i) = assembly%connection(i)
            end do
            call self%join(parts, joins, ok, issue, &
                node_map, node_offsets, cell_offsets)
        end if
        if (present(diagnostic)) diagnostic = issue
    end subroutine from_surface_assembly

    !> Snapshot sampled volumes in patch order. Only recorded interfaces share IDs.
    subroutine from_assembly(self, assembly, ok, diagnostic, node_map, node_offsets, cell_offsets)
        class(structured_mesh_part), intent(inout) :: self
        type(nurbs_multipatch_volume), intent(in) :: assembly
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        integer, optional, allocatable, intent(out) :: node_map(:), node_offsets(:), cell_offsets(:)
        type(debug) :: issue
        type(structured_mesh_part), allocatable :: parts(:)
        type(multipatch_connection), allocatable :: no_joins(:)
        integer :: i

        issue = assembly%err
        call require_patches(3, assembly%num_patches, issue)
        ok = issue%ok
        if (ok) then
            allocate(parts(assembly%num_patches))
            do i = 1, assembly%num_patches
                call parts(i)%from_samples(assembly%patches(i), ok, issue)
                if (.not. ok) exit
            end do
        end if
        if (ok) then
            if (assembly%num_connections > 0) then
                call self%join(parts, assembly%connections(:assembly%num_connections), ok, issue, &
                    node_map, node_offsets, cell_offsets)
            else
                allocate(no_joins(0))
                call self%join(parts, no_joins, ok, issue, &
                    node_map, node_offsets, cell_offsets)
            end if
        end if
        if (present(diagnostic)) diagnostic = issue
    end subroutine from_assembly

    !> Check endpoint, edge or face sample counts. Trailing singleton directions are inactive.
    subroutine check_structured_joins(samples, joins, error, diagnostic)
        integer, intent(in) :: samples(:, :)
        type(multipatch_connection), intent(in) :: joins(:)
        character(:), allocatable, intent(out) :: error
        type(debug), optional, intent(out) :: diagnostic
        type(debug) :: issue
        integer :: ndim

        ndim = 0
        if (size(samples, 2) > 0) ndim = count(samples(:, 1) > 1)
        call check_mesh_joins(ndim, samples, joins, issue)
        call mesh_result(issue, error, diagnostic)
    end subroutine check_structured_joins

    subroutine mesh_result(issue, error, diagnostic)
        type(debug), intent(in) :: issue
        character(:), allocatable, intent(out) :: error
        type(debug), optional, intent(out) :: diagnostic

        error = trim(issue%get_message())
        if (present(diagnostic)) diagnostic = issue
    end subroutine mesh_result

    pure subroutine missing_samples(issue)
        type(debug), intent(out) :: issue

        call issue%set(code = 1506, category = "mesh", location = "check_structured_joins", severity = debug_error, &
            message = "A structured mesh needs sample counts on each patch.", &
            suggestion = "Use at least two samples per active direction and one on each unused axis.")
    end subroutine missing_samples

    subroutine check_mesh_joins(ndim, samples, joins, issue)
        integer, intent(in) :: ndim, samples(:, :)
        type(multipatch_connection), intent(in) :: joins(:)
        type(debug), intent(out) :: issue
        integer :: join, a, b, axes_a(3), axes_b(3)

        if (ndim < 1 .or. ndim > 3) then
            call issue%set(code = 1507, category = "mesh", location = "check_structured_joins", &
                severity = debug_error, message = "The mesh dimension is unsupported.", &
                suggestion = "Choose structured line, quad or hex elements.")
            return
        end if
        if (size(samples, 2) < 1 .or. size(samples, 1) < ndim .or. size(samples, 1) > 3) then
            call missing_samples(issue)
            return
        end if
        if (any(samples(:ndim, :) < 2) .or. any(samples(ndim + 1:, :) /= 1)) then
            call missing_samples(issue)
            return
        end if
        do join = 1, size(joins)
            associate (seam => joins(join))
                call check_sample_axes(seam, size(samples, 2), ndim, axes_a, axes_b, issue)
                if (.not. issue%ok) return
                if (ndim == 1) cycle
                a = seam%patch_id_a()
                b = seam%patch_id_b()
                if (any(samples(axes_a(:ndim - 1), a) /= samples(axes_b(:ndim - 1), b))) then
                    call check_mesh_conformity(.true., issue)
                    return
                end if
            end associate
        end do
    end subroutine check_mesh_joins

    !> Commit the joined grid only on success. A joined mesh has no single tensor grid.
    !! Optional node_map maps concatenated local nodes to global IDs.
    !! Both offset vectors have one entry per part plus a final total, starting at zero.
    subroutine join_mesh(self, parts, joins, ok, diagnostic, node_map, node_offsets, cell_offsets)
        class(structured_mesh_part), intent(inout) :: self
        class(structured_mesh_part), intent(in) :: parts(:)
        type(multipatch_connection), intent(in) :: joins(:)
        logical, intent(out) :: ok
        type(debug), optional, intent(out) :: diagnostic
        integer, optional, allocatable, intent(out) :: node_map(:), node_offsets(:), cell_offsets(:)
        real(rk), allocatable :: points(:, :)
        integer, allocatable :: cells(:, :)
        character(:), allocatable :: error
        type(debug) :: issue
        integer :: ndim

        if (size(parts) == 0) then
            call missing_samples(issue)
        else
            ndim = count(parts(1)%samples > 1)
            if (ndim == 0) then
                call missing_samples(issue)
            else
                call join_structured_mesh(ndim, parts, joins, points, cells, error, issue, &
                    node_map, node_offsets, cell_offsets)
            end if
        end if
        ok = issue%ok
        if (ok) then
            call move_alloc(points, self%points)
            call move_alloc(cells, self%cells)
            self%samples = 1
            if (size(parts) == 1 .and. size(joins) == 0) self%samples = parts(1)%samples
        end if
        if (present(diagnostic)) diagnostic = issue
    end subroutine join_mesh

    !> Join line, quad or hex parts with the same oriented node numbering.
    subroutine join_structured_mesh(ndim, parts, joins, connected_points, connected_cells, error, diagnostic, &
        map, nodes, cells_by_part)
        integer, intent(in) :: ndim
        class(structured_mesh_part), intent(in) :: parts(:)
        type(multipatch_connection), intent(in) :: joins(:)
        character(:), allocatable, intent(out) :: error
        integer, allocatable, intent(out) :: connected_cells(:, :)
        real(rk), allocatable, intent(out) :: connected_points(:, :)
        type(debug), optional, intent(out) :: diagnostic
        integer, optional, allocatable, intent(out) :: map(:), nodes(:), cells_by_part(:)
        integer, allocatable :: node_map(:), cells(:, :)
        integer :: node_offsets(0:size(parts)), cell_offsets(0:size(parts))
        real(rk), allocatable :: points(:, :)
        integer :: part, i, j, offset_node, offset_cell, local, used(8), filled, global, width, ncoord

        type(debug) :: issue

        call mesh_node_map(ndim, parts, joins, node_offsets, cell_offsets, node_map, issue, check_all_points = .true.)
        if (.not. issue%ok) then
            call mesh_result(issue, error, diagnostic)
            return
        end if
        width = 2**ndim
        allocate(points(maxval(node_map), 3), cells(cell_offsets(size(parts)), width))
        ncoord = size(parts(1)%points, 2)
        if (ncoord < 3) points(:, ncoord + 1:) = 0
        filled = 0
        do part = 1, size(parts)
            offset_node = node_offsets(part - 1)
            offset_cell = cell_offsets(part - 1)
            associate (item => parts(part))
                do local = 1, size(item%points, 1)
                    global = node_map(offset_node + local)
                    if (global <= filled) cycle
                    points(global, :ncoord) = item%points(local, :)
                    filled = global
                end do
                do i = 1, size(item%cells, 1)
                    used(:width) = node_map(offset_node + item%cells(i, :))
                    do j = 2, width
                        if (any(used(:j - 1) == used(j))) then
                            call issue%set(code = 1508, category = "mesh", location = "join_structured_mesh", &
                                severity = debug_error, message = "A joined cell has repeated node indices.", &
                                suggestion = "Check for collapsed cells or increase the periodic sample count.")
                            call mesh_result(issue, error, diagnostic)
                            return
                        end if
                    end do
                    cells(offset_cell + i, :) = used(:width)
                end do
            end associate
        end do
        call move_alloc(points, connected_points)
        call move_alloc(cells, connected_cells)
        if (present(map)) call move_alloc(node_map, map)
        if (present(nodes)) nodes = node_offsets(:)
        if (present(cells_by_part)) cells_by_part = cell_offsets(:)
        error = ""
    end subroutine join_structured_mesh

    !> Compare saved connectivity to oriented line, quad or hex interfaces.
    logical function mesh_connectivity_matches(parts, joins, cells) result(matches)
        class(structured_mesh_part), intent(in) :: parts(:)
        type(multipatch_connection), intent(in) :: joins(:)
        integer, intent(in) :: cells(:, :)
        integer :: node_offsets(0:size(parts)), cell_offsets(0:size(parts)), part, corner, ndim
        integer, allocatable :: node_map(:)
        type(debug) :: issue

        matches = .false.
        if (size(parts) == 0) return
        ndim = count(parts(1)%samples > 1)
        call mesh_node_map(ndim, parts, joins, node_offsets, cell_offsets, node_map, issue, check_all_points = .false.)
        if (.not. issue%ok) return
        if (any(shape(cells) /= [cell_offsets(size(parts)), 2**ndim])) return
        do part = 1, size(parts)
            do corner = 1, 2**ndim
                if (any(cells(cell_offsets(part - 1) + 1:cell_offsets(part), corner) /= node_map(node_offsets(part - &
                    1) + parts(part)%cells(:, corner)))) return
            end do
        end do
        matches = .true.
    end function mesh_connectivity_matches

    subroutine mesh_node_map(ndim, parts, joins, node_offsets, cell_offsets, node_map, issue, check_all_points)
        integer, intent(in) :: ndim
        logical, intent(in) :: check_all_points
        class(structured_mesh_part), intent(in) :: parts(:)
        type(multipatch_connection), intent(in) :: joins(:)
        integer, intent(out) :: node_offsets(0:), cell_offsets(0:)
        integer, allocatable, intent(out) :: node_map(:)
        type(debug), intent(out) :: issue
        integer, allocatable :: parent(:), face_a(:), face_b(:)
        integer :: sample_nodes, part_cells, part, i, join, a, b, stride_a, stride_b

        call check_mesh_joins(ndim, reshape([(parts(part)%samples, part = 1, size(parts))], [3, size(parts)]), joins, &
            issue)
        if (.not. issue%ok) return
        node_offsets(0) = 0
        cell_offsets(0) = 0
        do part = 1, size(parts)
            associate (item => parts(part))
                if (.not. valid_mesh_part(item, ndim)) then
                    call issue%set(code = 1509, category = "mesh", location = "join_structured_mesh", &
                        severity = debug_error, &
                        message = "The mesh does not contain the expected native sample data.", &
                        suggestion = "Recreate the samples and connectivity using the same directional counts.")
                    return
                end if
                sample_nodes = size(item%points, 1)
                part_cells = size(item%cells, 1)
                if (check_all_points) then
                    if (.not. all(ieee_is_finite(item%points))) then
                        call issue%set(code = 1510, category = "mesh", location = "join_structured_mesh", &
                            severity = debug_error, message = "A mesh node has a nonfinite coordinate.", &
                            suggestion = "Check the patch coordinates and weights before resampling.")
                        return
                    end if
                end if
                if (size(item%points, 2) /= size(parts(1)%points, 2)) then
                    call issue%set(code = 1509, category = "mesh", location = "join_structured_mesh", &
                        severity = debug_error, message = "Joined patches use different coordinate counts.", &
                        suggestion = "Use the same physical coordinate layout for every patch.")
                    return
                end if
                if (sample_nodes > huge(1) - node_offsets(part - 1) .or. part_cells > huge(1) - cell_offsets(part - &
                    1)) then
                    call sampling_limit(issue)
                    return
                end if
                node_offsets(part) = node_offsets(part - 1) + sample_nodes
                cell_offsets(part) = cell_offsets(part - 1) + part_cells
            end associate
        end do

        parent = [(i, i = 1, node_offsets(size(parts)))]
        do join = 1, size(joins)
            associate (seam => joins(join))
                a = seam%patch_id_a()
                b = seam%patch_id_b()
                select case (ndim)
                case (1)
                    call boundary_index(parts(a)%samples(1), seam%side_id_a(), .false., face_a)
                    call boundary_index(parts(b)%samples(1), seam%side_id_b(), .false., face_b)
                case (2)
                    call boundary_index(parts(a)%samples(:2), seam%side_id_a(), .false., face_a)
                    call boundary_index(parts(b)%samples(:2), seam%side_id_b(), seam%is_reversed(), face_b)
                case default
                    call boundary_index(parts(a)%samples, seam%side_id_a(), .false., .false., [.false., .false.], &
                        face_a)
                    call boundary_index(parts(b)%samples, seam%side_id_b(), seam%is_reversed(), seam%is_swapped(), &
                        seam%is_flipped([1, 2]), face_b)
                end select
                stride_a = inward_stride(parts(a)%samples, seam%side_id_a())
                stride_b = inward_stride(parts(b)%samples, seam%side_id_b())
                if (.not. matching_nodes(parts(a)%points, face_a, stride_a, parts(b)%points, face_b, stride_b)) then
                    call issue%set(code = 1511, category = "mesh", location = "join_structured_mesh", &
                        severity = debug_error, message = "Mesh samples do not coincide across a planned join.", &
                        suggestion = "Verify positions, orientation and matching sample parameters.")
                    return
                end if
                do i = 1, size(face_a)
                    call disjoint_set_union(parent, node_offsets(a - 1) + face_a(i), node_offsets(b - 1) + face_b(i))
                end do
            end associate
        end do
        call disjoint_set_map(parent, node_map)
    end subroutine mesh_node_map

    ! A step into the part gives a local length scale, independent of remote nodes and translation.
    pure integer function inward_stride(samples, side) result(stride)
        integer, intent(in) :: samples(3), side

        stride = product(samples(:(side - 1) / 2))
        if (mod(side, 2) == 0) stride = -stride
    end function inward_stride

    pure logical function matching_nodes(a, left, step_a, b, right, step_b) result(matches)
        real(rk), intent(in) :: a(:, :), b(:, :)
        integer, intent(in) :: left(:), right(:), step_a, step_b
        real(rk) :: extent, tolerance
        integer :: i, j, k

        matches = .false.
        if (size(left) /= size(right)) return
        do i = 1, size(left)
            j = left(i)
            k = right(i)
            extent = max(maxval(abs(a(j + step_a, :) - a(j, :))), maxval(abs(b(k + step_b, :) - b(k, :))))
            tolerance = 512.0_rk * epsilon(1.0_rk) * extent
            if (any(abs(a(j, :) - b(k, :)) > tolerance + 8.0_rk * spacing(max(abs(a(j, :)), abs(b(k, :)))))) return
        end do
        matches = .true.
    end function matching_nodes

    pure logical function valid_mesh_part(item, ndim) result(valid)
        class(structured_mesh_part), intent(in) :: item
        integer, intent(in) :: ndim
        integer :: nodes

        valid = .false.
        if (.not. allocated(item%points) .or. .not. allocated(item%cells)) return
        if (size(item%points, 2) < ndim .or. size(item%points, 2) > 3) return
        if (size(item%cells, 2) /= 2**ndim) return
        nodes = size(item%points, 1)
        if (int(item%samples(1), int64) * item%samples(2) > nodes) return
        if (product(int(item%samples, int64)) /= nodes .or. product(int(item%samples(:ndim) - 1, &
            int64)) /= size(item%cells, 1)) return
        valid = all(item%cells >= 1 .and. item%cells <= nodes)
    end function valid_mesh_part
end module forcad_core_multipatch_volume

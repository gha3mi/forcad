! author: Seyed Ali Ghasemi
! license: BSD 3-Clause

!> Topology, continuity constraints, and assembly data for curve patches.
!!
!! Patches remain complete [[nurbs_curve]] objects. The container records
!! oriented endpoint connections; [[nurbs_multipatch_curve:is_valid]] verifies
!! their physical and derivative traces. Two complementary global algebraic
!! objects are exposed:
!!
!! * [[nurbs_multipatch_curve:dof_map]] composes intrinsic periodic equivalences and corresponding \(C^0\)
!!   interface controls only where both endpoint bases are interpolatory;
!! * [[nurbs_multipatch_curve:dof_constraint]] returns sparse equations for
!!   derivative continuity through any requested order
!!   \(0\le n\le\min(p_A,p_B)\).
!!
!! Element rows are concatenated in patch insertion order. Within a patch they
!! retain the single-patch active-span ordering. This module stores topology and
!! algebraic constraints; it does not assemble a PDE matrix or choose boundary
!! conditions for an analysis.
!!
!! If patch \(k\) owns \(n_k\) control variables, unmerged numbering is
!!
!! \[
!! \mathbf q=
!! [(\mathbf q^{(1)})^T,\ldots,(\mathbf q^{(n_p)})^T]^T,\qquad
!! o_k=1+\sum_{\ell<k}n_\ell .
!! \]
!!
!! The degree-of-freedom map identifies paired order-zero controls only when
!! each endpoint basis contains one unit coefficient. A general unclamped trace
!! is a linear combination of controls and remains in the sparse homogeneous
!! system \(\mathbf A\mathbf q=\mathbf0\), which can be eliminated, constrained
!! with multipliers, or supplied to another analysis package. Call `is_valid`
!! before using either object. For polynomial fields, \(\mathbf q\) contains
!! ordinary B-spline coefficients. For rational geometry, apply the matrix to
!! homogeneous controls \((w\mathbf P,w)\). A rational scalar field with
!! coefficients \(q_i\) uses weighted numerator controls \(w_iq_i\), not the
!! unweighted coefficient vector, while the denominator must satisfy the same
!! projective interface compatibility.
module forcad_core_multipatch_curve

    use fordebug, only: debug

    use forcad_core_analysis, only: analysis_data, spline_analysis
    use forcad_core_connections, only: check_sampling_bounds, mesh_axis_conflict, resolve_mesh_cells, &
        multipatch_connection, multipatch_growth_capacity, check_new_patch, check_assembly, check_stored_connection, &
        check_candidate_connection, constraint_rows, valid_multipatch, sample_count, plan_member_split, &
        rebuild_split_interfaces, wrapped_split, invalid_counts, missing_data, unsupported_export, &
        check_export_extent, export_size_error, check_line_extent, resolve_patch_interface, record_connection, &
        require_patches, multipatch_dof_map, multipatch_dof_offsets, assemble_design_gradient, multipatch_elements, &
        element_layout, multipatch_element_ids, requested, erase_member, erase_interface
    use forcad_core_curve, only: nurbs_curve, transform_curve_set
    use forcad_core_export, only: write_vtk
    use forcad_core_kinds, only: rk
    use forcad_core_knots, only: active_span_count
    use forcad_core_transforms, only: spatial_transform

    implicit none(type, external)

    private

    public :: nurbs_multipatch_curve, read_curve_grid

    !> Ordered collection of connected NURBS curve patches.
    !!
    !! Valid side labels accepted by `connect` are `left`, `right`, `min`, and
    !! `max` (case variants shown in the implementation are accepted).
    !! `continuity=-1` retains an interface without continuity equations.
    !! Nonnegative orders appear in the sparse constraint matrix; direct
    !! endpoint sharing is additionally available for interpolatory endpoints.
    !!
    !! Sampling is independent of the IGA knot discretization. In
    !! `sample(res=n)`, `n` is broadcast to every patch; `sample(res=r)` with
    !! rank-one integer `r` uses `r(k)` for patch `k`; and
    !! `sample(target_size=h)` estimates every patch count from its physical
    !! control-polygon length.
    !!
    !! Invalid patch state uses 205. Connection, split and sensitivity diagnostics use
    !! the multipatch category. Sampling and export preserve the originating failure.
    type :: nurbs_multipatch_curve
        type(nurbs_curve), allocatable, private :: patches(:) !! Owned patch copies with spare append capacity.
        type(multipatch_connection), allocatable, private :: connections(:) !! Validated interface metadata.
        integer, private :: num_patches = 0 !! Number of active patches.
        integer, private :: num_connections = 0 !! Number of active connections.

        type(debug) :: err !! Recoverable diagnostic state for the most recent failed operation.
    contains

        ! Assembly
        procedure :: add_patch !! Append a validated patch copy and optionally return its identifier.
        procedure :: remove_patch
        procedure :: connect !! Validate connection metadata and record an oriented endpoint interface.
        procedure :: disconnect
        procedure :: split_member, split_member_copy
        procedure, private :: transform_matrix, transform_object
        generic :: transform => transform_matrix, transform_object
        procedure :: clear !! Release patches and connections and reset counts.

        ! Queries and validation
        procedure :: patch_count !! Return the active patch count.
        procedure :: connection_count !! Return the active connection count.
        procedure :: patch => patch_copy !! Return a copy of one patch.
        procedure :: connection !! Return a copy of one connection.
        procedure :: is_valid !! Validate patch states, interfaces, orientations, and requested continuity.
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
        procedure :: dof_offsets !! Return prefix offsets for unmerged patch control variables.
        procedure :: dof_map !! Compact directly shareable \(C^0\) controls.
        procedure :: dof_constraint !! Assemble derivative-continuity equations in CSR form.
        procedure :: assemble_sensitivities !! Assemble independent control and log-weight gradients.

        ! Exchange
        procedure :: export_controls !! Export separate or combined patch control polygons.
        procedure :: export_samples !! Export separate or combined cached patch geometry.
        procedure :: export_mapped_parameters !! Export separate or combined embedded parameter lines.
    end type nurbs_multipatch_curve

contains

    !> The same switches as %elements select stored, shared or active-only IDs.
    pure subroutine analysis(self, data, shared, active_only)
        class(nurbs_multipatch_curve), intent(in) :: self
        type(analysis_data), intent(inout) :: data
        logical, optional, intent(in) :: shared, active_only
        integer, allocatable :: rows(:), numbering(:)

        call self%check_interfaces(data%err)
        if (.not. data%err%ok) return
        call element_layout(self%patches, self%patch_count(), rows)
        if (requested(shared) .or. requested(active_only)) numbering = self%dof_map(active_only)
        call spline_analysis(data, 1, self%dof_offsets(), rows, numbering)
    end subroutine analysis

    pure subroutine evaluate_field(self, data, id, parameters, values, ok, patch)
        class(nurbs_multipatch_curve), intent(in) :: self
        type(analysis_data), intent(in) :: data
        integer, intent(in) :: id
        real(rk), intent(in) :: parameters
        real(rk), intent(out) :: values(:)
        logical, intent(out) :: ok
        integer, intent(in) :: patch

        ok = .false.
        if (.not. self%err%ok .or. patch < 1 .or. patch > self%patch_count()) return
        call self%patches(patch)%evaluate_field(data, id, parameters, values, ok, patch)
    end subroutine evaluate_field

    pure subroutine sample_field(self, data, id, samples, values, ok, patch, centers)
        class(nurbs_multipatch_curve), intent(in) :: self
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

    ! Internal mesh transfer. Read the cached arrays directly without copying a member's
    ! control net, knot vectors or derivative caches through the public patch query.
    pure subroutine read_curve_grid(assembly, i, counts, points, cells, issue)
        type(nurbs_multipatch_curve), intent(in) :: assembly
        integer, intent(in) :: i
        integer, intent(out) :: counts(3)
        real(rk), allocatable, intent(out) :: points(:, :)
        integer, allocatable, intent(out) :: cells(:, :)
        type(debug), intent(out) :: issue

        counts = 1
        associate (patch => assembly%patches(i))
            issue = patch%err
            if (.not. issue%ok) return
            counts(:1) = patch%sample_count()
            if (any(counts(:1) < 2)) return
            points = patch%samples()
            cells = patch%sample_cells()
        end associate
    end subroutine read_curve_grid

    !> Drop incident joins and renumber subsequent members. Keep append capacity.
    pure subroutine remove_patch(self, index)
        class(nurbs_multipatch_curve), intent(inout) :: self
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
        class(nurbs_multipatch_curve), intent(inout) :: self
        integer, intent(in) :: index
        call erase_interface(self%connections, self%num_connections, index, self%err)
    end subroutine disconnect

    pure subroutine transform_object(self, placement)
        class(nurbs_multipatch_curve), intent(inout) :: self
        type(spatial_transform), intent(in) :: placement

        call self%transform_matrix(placement%linear, placement%offset, placement%pivot, spatial = .true., &
            invertible = .true.)
    end subroutine transform_object

    !> Size a grid against the active connections without copying patch or trace data.
    pure subroutine resolve_patch_cells(self, requested, resolved, err, synchronize, conflicts, total, &
        requested_total, synchronized, conforming)
        class(nurbs_multipatch_curve), intent(in) :: self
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
        call resolve_mesh_cells(1, self%num_patches, self%connections, self%num_connections, requested, resolved, err, &
            synchronize, conflicts, total, requested_total, synchronized, conforming)
    end subroutine resolve_patch_cells

    !> Split one member and propagate its cut across tangentially connected interfaces.
    !! Lower children retain their parent IDs. For each original member, upper_ids
    !! gives its new child and cut_axes gives its local split axis. Both are zero
    !! for members outside the propagated cut.
    pure subroutine split_member(self, member, axis, parameter, upper_ids, cut_axes)
        class(nurbs_multipatch_curve), intent(inout) :: self
        integer, intent(in) :: member, axis
        real(rk), intent(in) :: parameter
        integer, allocatable, optional, intent(out) :: upper_ids(:), cut_axes(:)
        type(nurbs_multipatch_curve) :: result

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
        class(nurbs_multipatch_curve), intent(in) :: self
        type(nurbs_multipatch_curve), intent(out) :: result
        integer, intent(in) :: member, axis
        real(rk), intent(in) :: parameter
        integer, allocatable, optional, intent(out) :: upper_ids(:), cut_axes(:)
        type(nurbs_curve), allocatable :: parts(:)
        type(multipatch_connection), allocatable :: joins(:)
        integer, allocatable :: dirs(:), upper(:)
        real(rk), allocatable :: values(:)
        integer :: i, njoin

        result%err = self%err
        call plan_member_split(self%patches, self%num_patches, self%connections, self%num_connections, 1, member, &
            axis, parameter, dirs, values, upper, result%err)
        if (.not. result%err%ok) return
        allocate(parts(self%num_patches + count(dirs /= 0)))
        do i = 1, self%num_patches
            if (dirs(i) == 0) cycle
            if (self%patches(i)%parameter_wrapping()) then
                call wrapped_split(result%err)
                return
            end if
            call self%patches(i)%split(values(i), parts(i), parts(upper(i)))
            result%err = parts(i)%err
            if (.not. result%err%ok) return
        end do
        do i = 1, self%num_patches
            if (dirs(i) == 0) parts(i) = self%patches(i)
        end do
        call rebuild_split_interfaces(parts, 1, self%connections, self%num_connections, dirs, upper, joins, njoin, &
            result%err)
        if (.not. result%err%ok) return
        call check_assembly(parts, size(parts), joins, njoin, 1, result%err)
        if (.not. result%err%ok) return
        result%num_patches = size(parts)
        result%num_connections = njoin
        call move_alloc(parts, result%patches)
        call move_alloc(joins, result%connections)
        if (present(upper_ids)) call move_alloc(upper, upper_ids)
        if (present(cut_axes)) call move_alloc(dirs, cut_axes)
    end subroutine split_member_copy

    !> Append a copy of a valid curve patch.
    pure subroutine add_patch(self, patch, id)
        class(nurbs_multipatch_curve), intent(inout) :: self
            !! Multipatch container.
        type(nurbs_curve), intent(in) :: patch
            !! Complete, internally consistent curve geometry with a clear diagnostic state.
        integer, intent(out), optional :: id
            !! Assigned one-based patch identifier; zero is returned on failure.
        type(nurbs_curve), allocatable :: tmp(:)

        call check_new_patch(1, patch, patch%err%ok, self%err, id)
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

    !> Apply one common affine transformation to all curve patches.
    !!
    !! Every control polygon and existing sampled-geometry cache receives
    !! \(\widetilde{\mathbf x}=\mathbf c+\mathbf A(\mathbf x-\mathbf c)+
    !! \mathbf b\). A common affine map preserves matching interface jets and
    !! homogeneous projective relations, so recorded \(C^n\) and \(G^n\)
    !! connections remain valid whenever the original multipatch was valid.
    pure subroutine transform_matrix(self, linear, offset, pivot, spatial, invertible, angles)
        class(nurbs_multipatch_curve), intent(inout) :: self
        real(rk), intent(in), contiguous, optional :: linear(:, :)
            !! Square linear map shared by every patch.
        real(rk), intent(in), contiguous, optional :: offset(:)
            !! Shared offset vector.
        real(rk), intent(in), contiguous, optional :: pivot(:)
            !! Shared transformation pivot.
        real(rk), optional, intent(in) :: angles(3)
        logical, optional, intent(in) :: spatial, invertible

        if (.not. self%err%ok .or. self%num_patches < 1) return
        call transform_curve_set(self%patches(:self%num_patches), self%err, linear, offset, pivot, spatial, angles, &
            invertible)
    end subroutine transform_matrix

    !> Export one combined visualization dataset without merging patch points.
    !!
    !! Keeping patch-local points distinct preserves discontinuous point data.
    !! `patch_id` records the one-based owner of every output cell.
    impure subroutine export_combined_curve(self, filename, source, res, encoding)
        class(nurbs_multipatch_curve), intent(inout) :: self
        character(len = *), intent(in) :: filename
        character(len = *), intent(in) :: source
        integer, intent(in), optional :: res
        character(len = *), intent(in), optional :: encoding

        character(len = 8), parameter :: cell_field_names(1) = ["patch_id"]
        real(rk), allocatable :: patch_points(:, :), points(:, :), cell_data(:, :)
        real(rk), allocatable :: knot(:)
        integer, allocatable :: patch_elem(:, :), elemconn(:, :)
        integer :: cell, cell_offset, i, line, node, point_offset, vtk_cell_type
        integer :: ncell, ncoord, nnode, npoint, patch_npoint, span_count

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
                patch_npoint = self%patches(i)%control_count()
                ncoord = self%patches(i)%coordinate_count()
                patch_elem = self%patches(i)%control_cells()
            case ("Xg")
                patch_npoint = self%patches(i)%sample_count()
                if (patch_npoint < 1) then
                    call missing_data(self%err)
                    return
                end if
                ncoord = size(self%patches(i)%samples(1))
                patch_elem = self%patches(i)%sample_cells()
            case ("Xth")
                knot = self%patches(i)%knots()
                span_count = active_span_count(knot, self%patches(i)%control_count(), self%patches(i)%degree())
                ncoord = self%patches(i)%coordinate_count()
                call check_line_extent([span_count], res, ncoord, npoint, nnode, ncell, self%err)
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

        vtk_cell_type = 3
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
    end subroutine export_combined_curve

    !> Record two curve endpoints with parametric \(C^n\) or geometric \(G^n\) metadata.
    !! `continuity` defaults to zero and `geometric` defaults to `.false.`.
    !! A G^n connection requires `reparameterization(k)` to
    !! contain the kth derivative of patch B's normalized parameter with
    !! respect to patch A's normalized local parameter at the interface. The
    !! scalar transition is the complete local reparameterization model for a
    !! curve endpoint. `reverse` has no mathematical effect because an endpoint
    !! has no tangential coordinate; it is stored only for API symmetry.
    !!
    !! This routine validates identifiers, side labels, continuity order, and
    !! transition-jet shape before recording the connection. Endpoint
    !! coincidence, derivative residuals, coordinate dimensions, and rational
    !! projective compatibility are checked later by
    !! [[nurbs_multipatch_curve:is_valid]].
    !!
    !! @warning A recorded connection is not proof of a valid geometric join;
    !! call [[nurbs_multipatch_curve:is_valid]] before assembly or analysis.
    !! @endwarning
    pure subroutine connect(self, patch_a, side_a, patch_b, side_b, continuity, reverse, geometric, reparameterization)
        class(nurbs_multipatch_curve), intent(inout) :: self
            !! Multipatch container.
        integer, intent(in) :: patch_a
            !! One-based first patch identifier.
        integer, intent(in) :: patch_b
            !! One-based second patch identifier.
        character(len = *), intent(in) :: side_a
            !! First endpoint label: `left`/`min` or `right`/`max`.
        character(len = *), intent(in) :: side_b
            !! Second endpoint label.
        integer, intent(in), optional :: continuity
            !! Requested order, default zero; `-1` disables constraints.
        logical, intent(in), optional :: reverse
            !! Rank-consistent metadata flag; it has no effect for a single endpoint.
        logical, intent(in), optional :: geometric
            !! Select geometric rather than parametric continuity.
        real(rk), intent(in), contiguous, optional :: reparameterization(:)
            !! Normalized transition derivatives for \(G^n\).
        type(multipatch_connection) :: conn
        integer :: side_a_id, side_b_id, join_order

        call resolve_patch_interface(self%patches, self%num_patches, 1, patch_a, side_a, patch_b, side_b, continuity, &
            side_a_id, side_b_id, join_order, self%err)
        if (.not. self%err%ok) return
        call conn%define(patch_a, side_a_id, patch_b, side_b_id, join_order, reverse, geometric = geometric, &
            reparameterization = reparameterization)
        call record_connection(self%patches, self%num_patches, 1, self%connections, self%num_connections, conn, &
            self%err)
    end subroutine connect

    !> Release all owned curve patches and connections.
    !!
    !! Active counts are reset to zero and the multipatch diagnostic is
    !! preserved.
    pure elemental subroutine clear(self)
        class(nurbs_multipatch_curve), intent(inout) :: self

        if (allocated(self%patches)) deallocate(self%patches)
        if (allocated(self%connections)) deallocate(self%connections)
        self%num_patches = 0
        self%num_connections = 0
    end subroutine clear

    !> Return the number of active curve patches.
    pure elemental integer function patch_count(self) result(n)
        class(nurbs_multipatch_curve), intent(in) :: self

        n = self%num_patches
    end function patch_count

    !> Return the number of recorded endpoint connections.
    pure elemental integer function connection_count(self) result(n)
        class(nurbs_multipatch_curve), intent(in) :: self

        n = self%num_connections
    end function connection_count

    !> Return a value copy of patch `i`.
    !!
    !! An out-of-range one-based identifier returns a default empty patch.
    pure function patch_copy(self, i) result(patch)
        class(nurbs_multipatch_curve), intent(in) :: self
        integer, intent(in) :: i
        type(nurbs_curve) :: patch

        if (i < 1 .or. i > self%num_patches) return
        patch = self%patches(i)
    end function patch_copy

    !> Return a value copy of connection `i`.
    !!
    !! An out-of-range one-based identifier returns a default connection.
    pure function connection(self, i) result(conn)
        class(nurbs_multipatch_curve), intent(in) :: self
        integer, intent(in) :: i
        type(multipatch_connection) :: conn

        if (i < 1 .or. i > self%num_connections) return
        conn = self%connections(i)
    end function connection

    !> Return prefix offsets into patch-concatenated control-variable numbering.
    !! The result has size `patch_count()+1`, starts at zero, and the final entry
    !! is the total number of unmerged patch control points.
    pure function dof_offsets(self) result(offsets)
        class(nurbs_multipatch_curve), intent(in) :: self
        integer, allocatable :: offsets(:)

        offsets = multipatch_dof_offsets(self%patches, self%num_patches)
    end function dof_offsets

    !> Number scalar controls across periodic seams and directly shareable endpoints.
    !! The input index follows patch storage order. A directly shared trace requires
    !! an interpolatory endpoint on each side and proportional oriented trace weights.
    !! Call `is_valid` to check the geometry. General traces use
    !! [[nurbs_multipatch_curve:dof_constraint]].
    pure function dof_map(self, active_only) result(map)
        class(nurbs_multipatch_curve), intent(in) :: self
        logical, optional, intent(in) :: active_only
            !! Number participating controls in first-active storage order and return zero elsewhere.
        integer, allocatable :: map(:)

        call multipatch_dof_map(self%patches, self%connections, self%num_connections, self%dof_offsets(), active_only, &
            map)
    end function dof_map

    !> Assemble patch-local partials in independent design variables. See `assemble_design_gradient`.
    pure subroutine assemble_sensitivities(self, local_dxc, local_dlogwc, dxc, dlogwc, err, map)
        class(nurbs_multipatch_curve), intent(in) :: self
        real(rk), optional, intent(in) :: local_dxc(:, :), local_dlogwc(:)
        real(rk), optional, allocatable, intent(out) :: dxc(:, :), dlogwc(:)
        type(debug), optional, intent(out) :: err
        integer, optional, allocatable, intent(out) :: map(:)
        type(debug) :: status

        call self%check_interfaces(status)
        call assemble_design_gradient(self%patches, self%connections, self%num_connections, self%dof_offsets(), &
            status%ok, local_dxc, local_dlogwc, dxc, dlogwc, err, map, validation = status)
    end subroutine assemble_sensitivities

    !> Assemble one-based sparse continuity equations for connected endpoints.
    !! Call `is_valid` to verify the geometry. See `constraint_rows`
    !! for the field, solver-numbering and connection-filter options.
    pure subroutine dof_constraint(self, rowptr, col, val, geometric, field, err, active_only)
        class(nurbs_multipatch_curve), intent(in) :: self
        integer, allocatable, intent(out) :: rowptr(:), col(:)
        real(rk), allocatable, intent(out) :: val(:)
        logical, optional, intent(in) :: geometric, field, active_only
        type(debug), optional, intent(out) :: err
        call constraint_rows(self%patches, self%connections, self%num_connections, self%dof_offsets(), rowptr, col, &
            val, geometric, field, err, active_only = active_only)
    end subroutine dof_constraint

    !> Concatenate active-span element connectivity from all patches.
    !!
    !! Rows follow patch insertion order and then each patch's span order.
    !! Columns are padded with zero when patch degrees differ. By default node
    !! identifiers use unmerged patch offsets; with `shared=.true.`, the result
    !! uses identifiers from [[nurbs_multipatch_curve:dof_map]]. Unclamped
    !! traces that are not directly shareable still require the returned sparse
    !! constraint matrix.
    !!
    pure function elements(self, shared, active_only) result(elem)
        class(nurbs_multipatch_curve), intent(in) :: self
            !! Multipatch curve.
        logical, intent(in), optional :: shared
            !! Compact directly shareable \(C^0\) controls; default false.
        logical, intent(in), optional :: active_only
            !! Use the shared active solver IDs, with zero padding for shorter element rows.
        integer, allocatable :: elem(:, :), map(:)

        if (requested(shared) .or. requested(active_only)) map = self%dof_map(active_only)
        call multipatch_elements(self%patches, self%dof_offsets(), elem, map)
    end function elements

    !> Return the owning patch identifier for every concatenated element.
    !!
    !! Result ordering is identical to [[nurbs_multipatch_curve:elements]].
    pure function element_patch(self) result(patch_id)
        class(nurbs_multipatch_curve), intent(in) :: self
        integer, allocatable :: patch_id(:)
        integer, allocatable :: rows(:)

        call element_layout(self%patches, self%patch_count(), rows)
        call multipatch_element_ids(rows, local = .false., ids = patch_id)
    end function element_patch

    !> Return each concatenated element's one-based patch-local identifier.
    !!
    !! Result ordering is identical to [[nurbs_multipatch_curve:elements]].
    pure function local_element(self) result(local_id)
        class(nurbs_multipatch_curve), intent(in) :: self
        integer, allocatable :: local_id(:)
        integer, allocatable :: rows(:)

        call element_layout(self%patches, self%patch_count(), rows)
        call multipatch_element_ids(rows, local = .true., ids = local_id)
    end function local_element

    !> Check a single connection independently of other interfaces.
    pure subroutine check_stored(self, index, err, rtol, atol)
        class(nurbs_multipatch_curve), intent(in) :: self
        integer, intent(in) :: index
        type(debug), intent(out) :: err
        real(rk), optional, intent(in) :: rtol, atol
        call check_stored_connection(self%patches, self%num_patches, self%connections, self%num_connections, 1, index, &
            err, rtol, atol)
    end subroutine check_stored

    !> Test a proposed mapping without adding it to the assembly.
    pure subroutine check_candidate(self, candidate, err, rtol, atol)
        class(nurbs_multipatch_curve), intent(in) :: self
        type(multipatch_connection), intent(in) :: candidate
        type(debug), intent(out) :: err
        real(rk), optional, intent(in) :: rtol, atol
        call check_candidate_connection(self%patches, self%num_patches, 1, candidate, err, rtol, atol)
    end subroutine check_candidate

    !> Check the specified rows against the same physical origin and tolerances as is_valid.
    pure subroutine check_interfaces(self, err, selected, rtol, atol)
        class(nurbs_multipatch_curve), intent(in) :: self
        type(debug), intent(out) :: err
        integer, optional, intent(in) :: selected(:)
        real(rk), optional, intent(in) :: rtol, atol
        if (.not. self%err%ok) then
            err = self%err
            return
        end if
        call check_assembly(self%patches, self%num_patches, self%connections, self%num_connections, 1, err, rtol, &
            atol, selected = selected)
    end subroutine check_interfaces

    !> Validate the stored curve patches, their oriented interfaces and homogeneous continuity residuals.
    !! See `valid_multipatch` for the residual test used by geometry sensitivity assembly.
    pure function is_valid(self, rtol, atol) result(ok)
        class(nurbs_multipatch_curve), intent(in) :: self
        real(rk), intent(in), optional :: rtol
            !! Relative trace and homogeneous-residual tolerance; default `sqrt(epsilon(rk))`.
        real(rk), intent(in), optional :: atol
            !! Absolute homogeneous-residual tolerance; default zero.
        logical :: ok

        ok = self%err%ok
        if (ok) ok = valid_multipatch(self%patches, self%num_patches, self%connections, self%num_connections, 1, rtol, &
            atol)
    end function is_valid

    !> Sample every patch and cache its single-patch geometry data.
    !! `counts` is passed to every patch. When `parameters` is present, the same explicit
    !! parameter vector is used for every patch and `counts` is ignored by the
    !! corresponding single-patch overload.
    pure subroutine sample_common(self, counts, parameters)
        class(nurbs_multipatch_curve), intent(inout) :: self
        integer, intent(in), optional :: counts
        real(rk), intent(in), contiguous, optional :: parameters(:)
        integer :: i

        call require_patches(1, self%num_patches, self%err)
        if (.not. self%err%ok) return
        do i = 1, self%patch_count()
            call self%patches(i)%sample(counts = counts, parameters = parameters)
            if (.not. self%patches(i)%err%ok) then
                self%err = self%patches(i)%err
                return
            end if
        end do
    end subroutine sample_common

    !> Sample curve patches with independent resolutions.
    !!
    !! `res(i)` is the number of cached parameter samples for patch `i`.
    !! Curve interfaces are points and therefore impose no tangential sampling
    !! compatibility between neighboring patches.
    pure subroutine sample_patches(self, counts)
        class(nurbs_multipatch_curve), intent(inout) :: self
        integer, intent(in), contiguous :: counts(:)
            !! Positive sample count for every active patch.
        integer :: i

        call require_patches(1, self%num_patches, self%err)
        if (.not. self%err%ok) return
        if (size(counts) /= self%patch_count() .or. any(counts < 1)) then
            call invalid_counts(self%err)
            return
        end if
        do i = 1, self%patch_count()
            call self%patches(i)%sample(counts = counts(i))
            if (.not. self%patches(i)%err%ok) then
                self%err = self%patches(i)%err
                return
            end if
        end do
    end subroutine sample_patches

    !> Choose patch resolutions from a physical target segment size.
    !!
    !! For patch \(k\), let \(L_k\) be the length of its control polygon. The
    !! generated sample count is
    !!
    !! \[
    !! n_k=\min\!\left(n_{\max},
    !!     \max\!\left(n_{\min},1+\left\lceil L_k/h\right\rceil\right)\right),
    !! \]
    !!
    !! where \(h=\mathtt{target\_size}\). Positive rational weights preserve
    !! the convex-hull and variation-diminishing construction underlying this
    !! inexpensive physical-space density estimate. It controls visualization
    !! density; it is not a certified Hausdorff-error bound.
    pure subroutine sample_automatic(self, target_size, min_res, max_res)
        class(nurbs_multipatch_curve), intent(inout) :: self
        real(rk), intent(in) :: target_size
            !! Positive finite target physical segment size.
        integer, intent(in), optional :: min_res
            !! Minimum samples per patch; default is two.
        integer, intent(in), optional :: max_res
            !! Maximum samples per patch; default is the integer range limit.
        integer, allocatable :: res(:)
        type(debug) :: status

        if (.not. self%err%ok) return
        call self%target_samples(target_size, res, status, min_res, max_res)
        if (.not. status%ok) then
            self%err = status
            return
        end if
        call sample_patches(self, res)
    end subroutine sample_automatic

    !> Estimate physical sizing without sampling or mutating the assembly.
    pure subroutine target_samples(self, target_size, res, err, min_res, max_res)
        class(nurbs_multipatch_curve), intent(in) :: self
        real(rk), intent(in) :: target_size
            !! Positive finite target physical segment size.
        integer, intent(in), optional :: min_res
            !! Minimum samples per patch; default is two.
        integer, intent(in), optional :: max_res
            !! Maximum samples per patch; default is the integer range limit.
        type(debug), intent(inout) :: err
        integer, allocatable, intent(out) :: res(:)
        real(rk) :: delta, length, segment
        integer :: c, i, j, maximum, minimum, nc, ncoord

        call require_patches(1, self%num_patches, err)
        if (.not. err%ok) return
        minimum = 2
        maximum = huge(0)
        if (present(min_res)) minimum = min_res
        if (present(max_res)) maximum = max_res
        call check_sampling_bounds(target_size, [minimum], [maximum], err)
        if (.not. err%ok) return
        allocate(res(self%patch_count()))
        do i = 1, self%patch_count()
            nc = self%patches(i)%control_count()
            ncoord = self%patches(i)%coordinate_count()
            length = 0.0_rk
            do j = 2, nc
                segment = 0.0_rk
                do c = 1, ncoord
                    delta = self%patches(i)%control_points(j, c) - self%patches(i)%control_points(j - 1, c)
                    segment = hypot(segment, delta)
                end do
                length = length + segment
            end do
            res(i) = sample_count(length, target_size, minimum, maximum)
        end do
    end subroutine target_samples

    !> Report whether at least one active patch uses nonuniform rational weights.
    pure elemental logical function is_rational(self) result(r)
        class(nurbs_multipatch_curve), intent(in) :: self
        integer :: i

        r = .false.
        do i = 1, self%patch_count()
            if (self%patches(i)%is_rational()) then
                r = .true.
                return
            end if
        end do
    end function is_rational

    !> Export patch control polygons in legacy VTK format.
    !!
    !! By default patch `i` is written as `<prefix>_Xc_<i>.vtk`. With
    !! `combined=.true.`, all cells are written to `<prefix>_Xc.vtk` and retain
    !! their one-based owner in the cell field `patch_id`.
    impure subroutine export_controls(self, prefix, encoding, combined)
        class(nurbs_multipatch_curve), intent(inout) :: self
        character(len = *), intent(in) :: prefix
        character(len = *), intent(in), optional :: encoding
        logical, intent(in), optional :: combined
        character(len = 512) :: vtkfile
        integer :: i

        if (.not. self%err%ok) return

        if (present(combined)) then
            if (combined) then
                vtkfile = trim(prefix) // "_Xc.vtk"
                call export_combined_curve(self = self, filename = vtkfile, source = "Xc", encoding = encoding)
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
        class(nurbs_multipatch_curve), intent(inout) :: self
        character(len = *), intent(in) :: prefix
        character(len = *), intent(in), optional :: encoding
        logical, intent(in), optional :: combined
        character(len = 512) :: vtkfile
        integer :: i

        if (.not. self%err%ok) return

        if (present(combined)) then
            if (combined) then
                vtkfile = trim(prefix) // "_Xg.vtk"
                call export_combined_curve(self = self, filename = vtkfile, source = "Xg", encoding = encoding)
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

    !> Export parameter lines mapped into every curve patch.
    !!
    !! By default patch `i` is written as `<prefix>_Xth_<i>.vtk`. With
    !! `combined=.true.`, all line segments are written to
    !! `<prefix>_Xth.vtk` with cell field `patch_id`.
    impure subroutine export_mapped_parameters(self, prefix, res, encoding, combined)
        class(nurbs_multipatch_curve), intent(inout) :: self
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
                call export_combined_curve(self = self, filename = vtkfile, source = "Xth", res = res, &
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
end module forcad_core_multipatch_curve

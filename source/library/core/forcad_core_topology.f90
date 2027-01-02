! author: Seyed Ali Ghasemi
! license: BSD 3-Clause

!> Identify cell boundaries and shared nodes and measure element quality.
!!
!! **Reference**
!! - R. E. Tarjan, "Efficiency of a Good But Not Linear Set Union Algorithm,"
!!   *Journal of the ACM* 22 (1975), 215-225.
!!   [doi:10.1145/321879.321884](https://doi.org/10.1145/321879.321884).
module forcad_core_topology

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

    use forcad_core_algebra, only: scaled_norm, structural_nonzero
    use forcad_core_kinds, only: rk
    use forcad_core_splines, only: basis_bspline_der_order_active, oriented_strides

    implicit none(type, external)
    private

    public :: exterior_faces, exclude_interface
    public :: boundary_axes, boundary_index, boundary_index_1d, boundary_index_2d, boundary_index_3d, &
        boundary_layer_index, boundary_layer_index_1d, boundary_layer_index_2d, boundary_layer_index_3d, &
        disjoint_set_map, disjoint_set_union, interpolatory_boundary_layer, mesh_cell_quality

    !> Return flattened indices on a curve endpoint, surface edge, or volume face.
    !!
    !! `reverse`, `swap`, and `flip` options map interface orientation without
    !! copying the associated control net.
    interface boundary_index
        module procedure boundary_index_1d
        module procedure boundary_index_2d
        module procedure boundary_index_3d
    end interface boundary_index

    !> Return flattened indices in a layer measured inward from a boundary.
    !!
    !! Layer zero is the boundary itself. Positive layers support arbitrary
    !! \(C^n\) and \(G^n\) interface stencils.
    interface boundary_layer_index
        module procedure boundary_layer_index_1d
        module procedure boundary_layer_index_2d
        module procedure boundary_layer_index_3d
    end interface boundary_layer_index

contains

    !> Return active volume sides in lower/upper pairs (U, V, W).
    !! Wrapping excludes both caps on that parameter axis. This is the
    !! boundary policy for the requested parameterization, not a periodicity test.
    pure function exterior_faces(wrapped) result(active)
        logical, intent(in) :: wrapped(3)
        logical :: active(6)
        integer :: axis

        do axis = 1, 3
            active(2 * axis - 1:2 * axis) = .not. wrapped(axis)
        end do
    end function exterior_faces

    !> Remove a validated join between two included volume members.
    !! Omit second for two sides of the same volume. Out-of-range pairs
    !! and discontinuous joins leave both masks unchanged.
    pure subroutine exclude_interface(first, side_a, side_b, continuity, second)
        logical, intent(inout) :: first(6)
        logical, optional, intent(inout) :: second(6)
        integer, intent(in) :: side_a, side_b, continuity

        if (continuity < 0 .or. min(side_a, side_b) < 1 .or. max(side_a, side_b) > 6) return
        first(side_a) = .false.
        if (present(second)) then
            second(side_b) = .false.
        else
            first(side_b) = .false.
        end if
    end subroutine exclude_interface

    !> Sample a linear tensor cell at its centre and corners, with U varying fastest.
    !! Surface orientation is relative to the centre normal. A negative volume value
    !! denotes inversion. Both returned measures are dimensionless.
    pure subroutine mesh_cell_quality(points, rank, min_jacobian, edge_ratio)
        real(rk), intent(in) :: points(:, :)
        integer, intent(in) :: rank
        real(rk), intent(out) :: min_jacobian, edge_ratio
        real(rk) :: axes(3, 3), lengths(3), normal(3), reference(3), value
        integer :: sample, axis, low, high, node, n

        min_jacobian = 0.0_rk
        edge_ratio = 0.0_rk
        if (rank < 1 .or. rank > 3 .or. size(points, 1) /= 3) return
        n = 2**rank
        if (size(points, 2) /= n .or. .not. all(ieee_is_finite(points))) return
        min_jacobian = 1.0_rk
        edge_ratio = 1.0_rk
        reference = 0.0_rk
        do sample = -1, n - 1
            axes = 0.0_rk
            do axis = 1, rank
                if (sample < 0) then
                    do node = 0, n - 1
                        if (btest(node, axis - 1)) cycle
                        high = ibset(node, axis - 1)
                        axes(:, axis) = axes(:, axis) + (points(:, high + 1) - points(:, node + 1)) / real(n / 2, rk)
                    end do
                else
                    low = ibclr(sample, axis - 1)
                    high = ibset(low, axis - 1)
                    axes(:, axis) = points(:, high + 1) - points(:, low + 1)
                end if
                lengths(axis) = scaled_norm(axes(:, axis))
                if (lengths(axis) > 0.0_rk) axes(:, axis) = axes(:, axis) / lengths(axis)
            end do
            if (any(lengths(:rank) <= 0.0_rk) .or. .not. all(ieee_is_finite(lengths(:rank)))) then
                edge_ratio = 0.0_rk
                min_jacobian = min(min_jacobian, 0.0_rk)
                cycle
            end if
            edge_ratio = min(edge_ratio, minval(lengths(:rank)) / maxval(lengths(:rank)))
            value = 1.0_rk
            if (rank > 1) then
                normal = axes([2, 3, 1], 1) * axes([3, 1, 2], 2) - axes([3, 1, 2], 1) * axes([2, 3, 1], 2)
                if (rank == 3) then
                    value = dot_product(normal, axes(:, 3))
                else
                    if (sample < 0) reference = normal
                    value = scaled_norm(normal)
                    if (dot_product(normal, reference) < 0.0_rk) value = -value
                end if
            end if
            min_jacobian = min(min_jacobian, value)
        end do
    end subroutine mesh_cell_quality

    !> Find a disjoint-set representative while shortening the search path.
    !!
    !! `parent` must encode a valid one-based forest and `i` must identify one
    !! of its members. Path halving updates traversed parent links in place;
    !! `r` is the root satisfying `parent(r)==r`.
    pure subroutine disjoint_set_root(parent, i, r)
        integer, intent(inout), contiguous :: parent(:)
            !! Parent forest, modified by path halving.
        integer, intent(in) :: i
            !! One-based member whose representative is requested.
        integer, intent(out) :: r
            !! One-based representative of `i`.

        r = i
        do while (parent(r) /= r)
            parent(r) = parent(parent(r))
            r = parent(r)
        end do
    end subroutine disjoint_set_root

    !> Merge two disjoint-set components using path halving.
    !!
    !! Roots are linked deterministically by their integer identifier. This is
    !! the union-find structure analyzed by Tarjan (1975), without a separate
    !! rank array.
    !!
    pure subroutine disjoint_set_union(parent, a, b)
        integer, intent(inout), contiguous :: parent(:)
            !! Parent forest initialized with `parent(i)=i`.
        integer, intent(in) :: a
            !! One-based member of the first component.
        integer, intent(in) :: b
            !! One-based member of the second component.
        integer :: ra, rb

        call disjoint_set_root(parent, a, ra)
        call disjoint_set_root(parent, b, rb)
        if (ra == rb) return
        if (ra < rb) then
            parent(rb) = ra
        else
            parent(ra) = rb
        end if
    end subroutine disjoint_set_union

    !> Compress a disjoint-set forest and return compact component identifiers.
    !!
    !! Identifiers are one-based and assigned in first-member order.
    !!
    pure subroutine disjoint_set_map(parent, map, active, include_aliases)
        integer, intent(inout), contiguous :: parent(:)
            !! Parent forest; paths are shortened in place.
        integer, allocatable, intent(out) :: map(:)
            !! Component identifier for every input member.
        logical, optional, intent(in) :: active(:)
            !! Number components in first active-member order. Entirely inactive components receive zero.
        logical, optional, intent(in) :: include_aliases
            !! Also label inactive occurrences of participating components; used for geometry design variables.
        integer :: i, r, n

        allocate(map(size(parent)), source = 0)
        n = 0
        do i = 1, size(parent)
            if (present(active)) then
                if (.not. active(i)) cycle
            end if
            call disjoint_set_root(parent, i, r)
            if (map(r) == 0) then
                n = n + 1
                map(r) = n
            end if
            map(i) = map(r)
        end do
        if (.not. present(active)) return
        if (present(include_aliases)) then
            if (include_aliases) then
                do i = 1, size(parent)
                    if (active(i)) cycle
                    call disjoint_set_root(parent, i, r)
                    map(i) = map(r)
                end do
                return
            end if
        end if
        ! An inactive representative may have served as temporary storage for its active members.
        where (.not. active) map = 0
    end subroutine disjoint_set_map

    !> Return the selected endpoint index of a one-dimensional control array.
    !!
    !! Side 1 is the minimum endpoint and side 2 the maximum endpoint. Because
    !! an endpoint contains one index, `reverse` has no effect. An invalid side
    !! returns the sentinel array `[0]`.
    pure subroutine boundary_index_1d(nc, side, reverse, idx)
        integer, intent(in) :: nc
            !! Number of controls.
        integer, intent(in) :: side
            !! Endpoint identifier, 1 for minimum or 2 for maximum.
        logical, intent(in) :: reverse
            !! Orientation flag; immaterial for a single endpoint.
        integer, allocatable, intent(out) :: idx(:)
            !! One-element endpoint index, or `[0]` for an invalid side.

        call boundary_layer_index_1d(nc, side, 0, reverse, idx)
    end subroutine boundary_index_1d

    !> Return direction-1-fastest control indices on one surface edge.
    !!
    !! Sides `1:4` denote `u_min`, `u_max`, `v_min`, and `v_max`. The output is
    !! ordered along the tangential direction and `reverse` reverses that
    !! ordering. An invalid side returns an empty array.
    pure subroutine boundary_index_2d(nc, side, reverse, idx)
        integer, intent(in), contiguous :: nc(:)
            !! Directional control counts `[nu,nv]`.
        integer, intent(in) :: side
            !! Surface-edge identifier in `1:4`.
        logical, intent(in) :: reverse
            !! Reverse tangential output ordering when true.
        integer, allocatable, intent(out) :: idx(:)
            !! Flattened one-based edge indices.

        call boundary_layer_index_2d(nc, side, 0, reverse, idx)
    end subroutine boundary_index_2d

    !> Return direction-1-fastest control indices on one volume face.
    !!
    !! Sides `1:6` denote the minimum and maximum faces normal to directions 1,
    !! 2, and 3. `swap` exchanges the two face coordinates, `flip` reverses
    !! either mapped coordinate, and `reverse` reverses the final flattened
    !! ordering. An invalid side returns an empty array.
    pure subroutine boundary_index_3d(nc, side, reverse, swap, flip, idx)
        integer, intent(in), contiguous :: nc(:)
            !! Directional control counts `[nu,nv,nw]`.
        integer, intent(in) :: side
            !! Volume-face identifier in `1:6`.
        logical, intent(in) :: reverse
            !! Reverse the final face ordering when true.
        logical, intent(in) :: swap
            !! Exchange the two tangential face directions when true.
        logical, intent(in), contiguous :: flip(:)
            !! Tangential-axis reversal flags; up to the first two entries apply.
        integer, allocatable, intent(out) :: idx(:)
            !! Flattened one-based face indices.

        call boundary_layer_index_3d(nc, side, 0, reverse, swap, flip, idx)
    end subroutine boundary_index_3d

    !> Return the endpoint-normal control index at a specified inward layer.
    !!
    !! `layer=0` selects the endpoint itself. Side 1 advances from the minimum
    !! endpoint and side 2 from the maximum endpoint. This low-level routine
    !! assumes `0<=layer<nc`; an invalid side returns `[0]`.
    pure subroutine boundary_layer_index_1d(nc, side, layer, reverse, idx)
        integer, intent(in) :: nc
            !! Number of controls.
        integer, intent(in) :: side
            !! Endpoint identifier, 1 for minimum or 2 for maximum.
        integer, intent(in) :: layer
            !! Zero-based inward layer.
        logical, intent(in) :: reverse
            !! Orientation flag; immaterial for a one-entry layer.
        integer, allocatable, intent(out) :: idx(:)
            !! One-element layer index, or `[0]` for an invalid side.

        call control_layer([nc], side, layer, reverse, idx)
    end subroutine boundary_layer_index_1d

    !> Return surface-control indices in an inward layer parallel to one edge.
    !!
    !! Sides and ordering follow `boundary_index`. `layer=0` is the boundary;
    !! positive values advance along its inward normal control direction. This
    !! low-level routine assumes the layer lies inside the control net.
    pure subroutine boundary_layer_index_2d(nc, side, layer, reverse, idx)
        integer, intent(in), contiguous :: nc(:)
            !! Directional control counts `[nu,nv]`.
        integer, intent(in) :: side
            !! Surface-edge identifier in `1:4`.
        integer, intent(in) :: layer
            !! Zero-based inward layer.
        logical, intent(in) :: reverse
            !! Reverse tangential output ordering when true.
        integer, allocatable, intent(out) :: idx(:)
            !! Flattened one-based layer indices; empty for an invalid side.

        call control_layer(nc(:2), side, layer, reverse, idx)
    end subroutine boundary_layer_index_2d

    !> Return volume-control indices in an inward layer parallel to one face.
    !!
    !! Face identifiers and orientation options follow `boundary_index`.
    !! `layer=0` is the boundary face; positive layers advance along the inward
    !! normal control direction. The caller must supply an in-range layer.
    pure subroutine boundary_layer_index_3d(nc, side, layer, reverse, swap, flip, idx)
        integer, intent(in), contiguous :: nc(:)
            !! Directional control counts `[nu,nv,nw]`.
        integer, intent(in) :: side
            !! Volume-face identifier in `1:6`.
        integer, intent(in) :: layer
            !! Zero-based inward layer.
        logical, intent(in) :: reverse
            !! Reverse the final face ordering when true.
        logical, intent(in) :: swap
            !! Exchange the two tangential directions when true.
        logical, intent(in), contiguous :: flip(:)
            !! Tangential-axis reversal flags; up to the first two entries apply.
        integer, allocatable, intent(out) :: idx(:)
            !! Flattened one-based layer indices; empty for an invalid side.

        call control_layer(nc(:3), side, layer, reverse, idx, swap, flip)
    end subroutine boundary_layer_index_3d

    !> Signed tangential storage axes, followed by the normal. An edge uses the first tangent.
    pure function boundary_axes(side, swap, flip, reverse) result(axes)
        integer, intent(in) :: side
        logical, optional, intent(in) :: swap, flip(:), reverse
        integer, parameter :: directions(3) = [1, 2, 3]
        integer :: axes(3), d

        axes = 0
        if (side < 1 .or. side > 6) return
        axes(3) = (side + 1) / 2
        axes(:2) = pack(directions, directions /= axes(3))
        if (present(flip)) then
            do d = 1, min(size(flip), 2)
                if (flip(d)) axes(d) = -axes(d)
            end do
        end if
        if (present(swap)) then
            if (swap) axes(:2) = axes([2, 1])
        end if
        if (present(reverse)) then
            if (reverse) axes(:2) = -axes(:2)
        end if
    end function boundary_axes

    !> Enumerate an endpoint, oriented edge or face at a fixed inward control layer.
    pure subroutine control_layer(nc, side, layer, reverse, idx, swap, flip)
        integer, intent(in) :: nc(:), side, layer
        logical, intent(in) :: reverse
        integer, allocatable, intent(out) :: idx(:)
        logical, optional, intent(in) :: swap, flip(:)
        integer :: ndim, normal, axes(3), extent(2), stride(2), origin, depth, i, j

        ndim = size(nc)
        if (side < 1 .or. side > 2 * ndim) then
            allocate(idx(merge(1, 0, ndim == 1)), source = 0)
            return
        end if
        axes = boundary_axes(side, swap, flip, reverse)
        normal = axes(3)
        extent = 1
        extent(:ndim - 1) = nc(abs(axes(:ndim - 1)))
        stride = 0
        call oriented_strides(nc, axes(:ndim - 1), origin, stride(:ndim - 1))
        depth = merge(layer, nc(normal) - 1 - layer, mod(side, 2) == 1)
        origin = origin + depth * product(nc(:normal - 1))
        allocate(idx(product(extent)))
        do j = 0, extent(2) - 1
            do i = 0, extent(1) - 1
                idx(1 + i + j * extent(1)) = origin + i * stride(1) + j * stride(2)
            end do
        end do
    end subroutine control_layer

    !> Return the inward layer interpolated by an active endpoint.
    !!
    !! The result is the zero-based normal layer whose B-spline basis value is
    !! exactly one at the selected active endpoint, provided every other active
    !! value is exactly zero. A negative result means that the endpoint trace is
    !! a linear combination of multiple layers and therefore cannot be encoded
    !! by direct control-variable identification. Odd side identifiers select
    !! the minimum endpoint and even identifiers select the maximum endpoint.
    !!
    !! The result can be positive for valid knot vectors containing exterior
    !! knots. Open-clamped vectors return layer zero. See L. Piegl and W. Tiller,
    !! *The NURBS Book*, 2nd edition, Sections 2.2 and 3.2.
    !! [doi:10.1007/978-3-642-59223-2](https://doi.org/10.1007/978-3-642-59223-2).
    pure function interpolatory_boundary_layer(knot, nc, degree, side) result(layer)
        real(rk), intent(in), contiguous :: knot(:)
            !! Valid knot vector.
        integer, intent(in) :: nc
            !! Number of basis functions.
        integer, intent(in) :: degree
            !! Polynomial degree.
        integer, intent(in) :: side
            !! Rank-specific side identifier in the range `1:6`.
        integer :: layer
        real(rk) :: b(0:max(0, degree)), endpoint
        integer :: first, i, index

        layer = -1
        if (degree < 0 .or. degree >= nc) return
        if (size(knot) < nc + degree + 1) return
        if (side < 1 .or. side > 6) return

        endpoint = merge(knot(degree + 1), knot(nc + 1), mod(side, 2) == 1)
        call basis_bspline_der_order_active(endpoint, knot, nc, degree, 0, first, b(0:degree))

        index = 0
        do i = 0, degree
            if (.not. structural_nonzero(b(i))) cycle
            if (.not. ieee_is_finite(b(i)) .or. abs(b(i) - 1.0_rk) > 0.0_rk .or. index /= 0) return
            index = first + i
        end do
        if (index < 1 .or. index > nc) return

        layer = merge(index - 1, nc - index, mod(side, 2) == 1)
    end function interpolatory_boundary_layer
end module forcad_core_topology

! author: Seyed Ali Ghasemi
! license: BSD 3-Clause

!> Tensor-product B-spline and NURBS surfaces.
!!
!! For degrees \(p\) and \(q\), the rational tensor-product surface is
!!
!! \[\mathbf{S}(u,v)=
!!   \frac{\sum_{j=1}^{n_2}\sum_{i=1}^{n_1}
!!   N_{i,p}(u)M_{j,q}(v)w_{ij}\mathbf{P}_{ij}}
!!   {\sum_{j=1}^{n_2}\sum_{i=1}^{n_1}
!!   N_{i,p}(u)M_{j,q}(v)w_{ij}}.\]
!!
!! Control subscripts in this module's formulas are one-based to match Fortran
!! storage. This is equivalent to conventional zero-based notation after
!! subtracting one from each control index.
!!
!! Let \(B_{ij}=N_{i,p}M_{j,q}\) and
!! \(W=\sum_{ij}B_{ij}w_{ij}\). The rational tensor basis
!! \(R_{ij}=B_{ij}w_{ij}/W\) is nonnegative and forms a partition of unity on
!! the active domain because the weights are positive. At parameter values
!! where the requested mixed derivative exists,
!! \(\sum_{ij}\partial^{a+b}R_{ij}/(\partial u^a\partial v^b)=0\) for
!! every positive total derivative order \(a+b\).
!! Polynomial tensor-basis derivatives vanish when an order exceeds the degree
!! in its direction, but rational quotient derivatives generally need not.
!! A common positive scaling of all weights is only a projective gauge and
!! cannot change the surface. Rational values scale nonzero weighted basis
!! contributions; derivative recurrences share a weight gauge. Homogeneous
!! refinement selects a common representable gauge for weights and weighted
!! controls and restores the original weights afterward. Geometric derivatives
!! use nested division and do not explicitly form \(W^2\).
!!
!! Control points are flattened with direction 1 varying fastest:
!! `linear(i,j)=i+(j-1)*nc(1)`. The physical coordinate is the second array
!! dimension. Omitting weights selects the polynomial tensor-product
!! B-spline form. Exactly equal weights cancel; every nonconstant positive
!! weight list uses rational normalization.
!!
!! Each direction accepts any valid finite, nondecreasing knot vector,
!! including uniform or nonuniform, clamped, one-sided clamped, unclamped, and
!! periodic-form vectors. A complete cyclic knot extension together with
!! repeated control and weight layers is verified directionally by
!! [[nurbs_surface:parameter_topology]]; malformed periodic-form data remain
!! valid bounded splines. Its active interval is
!! `[knot(degree+1), knot(nc+1)]`. Optional parameter wrapping performs modulo
!! evaluation independently by direction and does not impose geometric closure.
!! At an interior knot of multiplicity \(s_d\), the spline space has guaranteed
!! directional continuity \(C^{p_d-s_d}\), although special control data can be
!! smoother. Geometry and basis queries accept one trace selector per direction
!! (−1 left, 0 default, +1 right). The default takes the right trace internally.
!! At a closed endpoint both sides use the inward trace.
!!
!! Directional refinement applies an exact one-dimensional operator to every
!! homogeneous control line, preserving
!! \(\mathbf S_{\mathrm{old}}(u,v)=\mathbf S_{\mathrm{new}}(u,v)\) to working
!! precision on the active domain. Insertion and degree elevation preserve a
!! verified periodic direction. Other non-clamped directional representations
!! are converted by degree elevation to an equivalent active-domain
!! open-clamped form. Interior knot removal preserves periodic directions by
!! applying the bounded removal test to a guarded cyclic extension.
!! For an embedded surface with Jacobian
!! \(\mathbf J=[\mathbf S_{,u}\ \mathbf S_{,v}]\), metric
!! \(\mathbf G=\mathbf J^T\mathbf J\), and parameter area \(\mathrm du\mathrm dv\),
!!
!! \[
!! \mathrm dA=\sqrt{\det\mathbf G}\,\mathrm du\,\mathrm dv .
!! \]
!!
!! The [[nurbs_surface]] API provides evaluation, mixed basis derivatives, IGA
!! element data, geometry-preserving refinement, surface quadrature, fitting,
!! discrete and local continuous nearest-point searches, transformations, and
!! VTK/IGES export. Recoverable failures are recorded in
!! [[nurbs_surface:err]].
!!
!! **Primary reference:** L. Piegl and W. Tiller, *The NURBS Book*, 2nd ed.,
!! Springer, 1997.
!! [doi:10.1007/978-3-642-59223-2](https://doi.org/10.1007/978-3-642-59223-2).
!! **Finite-range reference:** IEEE, *IEEE Standard for Floating-Point
!! Arithmetic*, IEEE Std 754-2019, 2019.
!! [IEEE 754-2019](https://standards.ieee.org/ieee/754/6210/).
module forcad_core_surface

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

    use fordebug, only: debug

    use forcad_core_analysis, only: analysis_data, spline_analysis, spline_field, sample_spline_field
    use forcad_core_algebra, only: repelem, unique
    use forcad_core_controls, only: check_coordinates, edit_coordinate, edit_coordinates, edit_weight, edit_weights, &
        initialize_weights, get_array, nonuniform_weights, valid_weights
    use forcad_core_curve, only: nurbs_curve
    use forcad_core_diagnostics, only: check_fit_settings, invalid_spline, missing_controls, sample_overflow, &
        check_mapped_cells, invalid_grid_embedding, mapping_dimension_error, mapping_extent_error, mapping_range_error, &
        invalid_query_grid, invalid_trace, missing_knots, nonfinite_query, query_dimension_error, check_fit_data, &
        fit_rational_error, missing_filename, missing_samples, negative_order, fit_control_failure, fit_cost_failure, &
        fit_rank_error, fit_size_error, fit_weight_failure, fit_nonconvergence, invalid_knot_direction, &
        fill_count_error, invalid_boundary, wrapped_boundary
    use forcad_core_export, only: save_iges_sections, write_vtk
    use forcad_core_fill, only: fill_axis, fill_side, transfinite_controls
    use forcad_core_frames, only: coordinate_frame
    use forcad_core_grid, only: cells_c0, ndgrid, rectangle_controls
    use forcad_core_integration, only: tensor_ansatz, tensor_ansatz_element, tensor_measure
    use forcad_core_kinds, only: rk, pi
    use forcad_core_knots, only: breakpoint_count, breakpoint_knots, check_axis_arguments, check_tensor_count, &
        uniform_knots, uniform_space, check_interior_parameter, check_knot_vector, update_knot_values, &
        valid_trace_side, active_knots, active_span, active_span_count, compute_multiplicity, infer_knot_shape, &
        knot_end, knot_start, knot_tolerance, map_parameter, map_parameter_values, periodic_topology, &
        query_parameter_axis, reparameterize_knots, valid_knot_vector
    use forcad_core_projection, only: nearest_sample_index, nearest_spline_point
    use forcad_core_refinement, only: check_refinement_source, coarsen_control_lines, isoparametric_grid, &
        reduce_control_lines, refine_control_net, restrict_control_net, slice_control_net, unpack_refinement_controls
    use forcad_core_splines, only: basis_bspline_der_all_active, tensor_basis_derivative_local, tensor_basis_jet, &
        basis_bspline_der, bezier_element_data, geometry_derivative, normalize_rational_basis, reorient_patch, &
        spline_connectivity, spline_span_plan, tensor_basis_derivative_at
    use forcad_core_transforms, only: spatial_transform, place_frame_controls, affine_map, transform_geometry

    implicit none(type, external)

    private

    public :: fill_boundary
    public :: transform_surface_set
    public :: nurbs_surface
    public :: basis_data_point, basis_data_batch
    public :: surface_geometry_derivative

    !> Mutable tensor-product B-spline or NURBS surface.
    !!
    !! Initialize the object with [[nurbs_surface:define]]. The two entries of
    !! `degree`, `nc`, `ng`, and wrapping options correspond to parameter
    !! directions 1 and 2. `degree(d)` is the polynomial degree, while spline
    !! order is `degree(d)+1`. Weights must be finite and strictly positive.
    !! Control coordinates are required to be finite and have at least one
    !! component; coordinate finiteness is a caller precondition in setter
    !! overloads that do not explicitly diagnose it.
    !!
    !! [[nurbs_surface:sample]] stores a Cartesian product of parameter samples.
    !! Sample and control arrays follow direction-1-fastest ordering. Exact
    !! insertion and elevation operate directionally in homogeneous coordinates;
    !! removal is accepted only when an internal roundoff-scaled geometry test passes.
    !!
    !! Fixed-shape edits retain parameters for sample() to refresh.
    !! Connectivity is computed on demand from the current spline space.
    !!
    !! Inspect `err%has_error()` before using a result. The diagnostic category
    !! identifies the operation's domain and the code identifies the cause.
    !! A warning may accompany a usable result. Read `err%get_suggestion()`
    !! for recovery guidance, then call `err%reset()` before retrying.
    !!
    !! @note Getter generics return allocatable copies of object-owned arrays.
    !! @endnote
    type :: nurbs_surface
        real(rk), private :: sample_bound = -1.0_rk !! Conservative magnitude bound, unknown after resampling.
        real(rk), allocatable, private :: controls(:, :) !! Flattened control net `[product(nc),ncoord]`.
        real(rk), allocatable, private :: sample_points(:, :) !! Cached sampled points `[product(ng),ncoord]`.
        real(rk), allocatable, private :: weights(:) !! Positive flattened control weights `[product(nc)]`.
        real(rk), allocatable, private :: parameters_u(:) !! Cached parameters in direction 1 `[ng(1)]`.
        real(rk), allocatable, private :: parameters_v(:) !! Cached parameters in direction 2 `[ng(2)]`.
        real(rk), allocatable, private :: parameter_grid(:, :) !! Flattened parameter grid `[product(ng),2]`.
        real(rk), allocatable, private :: knots_u(:) !! Knot vector in direction 1.
        real(rk), allocatable, private :: knots_v(:) !! Knot vector in direction 2.
        integer, private :: polynomial_degree(2) = 0 !! Polynomial degrees \([p,q]\).
        integer, private :: control_counts(2) = 0 !! Control-point counts by direction.
        integer, private :: sample_counts(2) = 0 !! Cached sample counts by direction.
        logical, private :: rational = .false. !! True when nonuniform weights affect the basis.
        logical, private :: wrap_parameters(2) = .false. !! Modulo evaluation policy by direction.
        integer, allocatable, private :: mapped_cells(:, :) !! Explicit cells supplied to to_nurbs only.

        type(debug) :: err !! Recoverable diagnostic state for the most recent failed operation.
    contains

        ! Construction
        procedure, private :: define_knots !! Set explicit directional knot vectors, control points, and weights.
        procedure, private :: define_breakpoints !! Build knot vectors from breakpoints, degrees, and continuities.
        procedure, private :: define_bezier !! Construct a Bezier or rational Bezier surface.
        procedure, private :: define_uniform !! Construct an open uniform surface from degrees and sizes.
        !> Define geometry or initialize a spline space for fitting.
        generic :: define => define_knots, define_breakpoints, define_bezier, define_uniform
        procedure :: rectangle !! Construct a bilinear tetragonal surface.
        procedure :: ring !! Construct an exact rational annular surface.
        procedure :: half_ring !! Construct an exact rational half-annulus.
        procedure :: c_shape !! Construct the predefined planar C-shaped surface.
        procedure, non_overridable :: extrude => extrude_surface
        procedure, non_overridable :: revolve => revolve_surface
        procedure, non_overridable :: sweep => sweep_surface
        procedure, non_overridable :: loft => loft_surface
        procedure, non_overridable :: fill => fill_surface
        procedure, private :: adopt
        procedure :: clear !! Release all owned and derived surface data while preserving diagnostics.

        ! Geometry and parameter space
        procedure :: is_valid !! Report whether complete, internally consistent surface geometry is stored.
        procedure :: is_rational !! Report whether nonuniform weights affect the current basis.
        procedure :: in_xy_plane
        procedure :: plane_normal
            !! Unit parameter-oriented normal for a regular planar surface in two or three coordinates.
        procedure :: coordinate_count !! Physical dimension, zero without controls.
        procedure, private :: all_control_counts !! Return control-point counts in both directions.
        procedure, private :: axis_control_count !! Return the control-point count in one direction.
        generic :: control_count => all_control_counts, axis_control_count !! Query directional control-point counts.
        procedure, private :: all_degrees !! Return both polynomial degrees.
        procedure, private :: axis_degree !! Return the degree in one direction.
        generic :: degree => all_degrees, axis_degree !! Query polynomial degrees.
        procedure, private :: knot_vector !! Return the knot vector selected by direction.
        procedure, private :: knot_value !! Return one knot value selected by direction and index.
        generic :: knots => knot_vector, knot_value !! Query knot-vector data.
        procedure :: multiplicity !! Return multiplicities of all distinct stored knots in one direction.
        procedure :: continuity !! Return \(p_d-s\) metadata for each distinct stored knot.
        procedure :: parameter_wrapping !! Report modulo parameter mapping in one direction.
        procedure :: parameter_topology !! Classify one stored parameter topology.

        ! Control data
        procedure, private :: all_control_points !! Return the flattened control net.
        procedure, private :: control_point !! Return one flattened control point.
        procedure, private :: control_coordinate !! Return one coordinate of one control point.
        generic :: control_points => all_control_points, control_point, control_coordinate !! Query control-point data.
        procedure :: weight => effective_weight !! Effective weight at a one-based control index.
        procedure :: stored_weights !! Owned copy, empty for implicit unit weights.
        procedure, private :: set_control_coordinate, replace_controls
        generic :: set_control_points => set_control_coordinate, replace_controls
            !! Replace one coordinate or a fixed-shape control net.
        procedure, private :: set_weight, replace_weights
        generic :: set_weights => set_weight, replace_weights !! Replace one weight or all positive control weights.
        procedure :: set_knots !! Move interior knot groups without changing the controls or weights.
        procedure :: infer_degree !! Infer both degrees from knots and control-net dimensions.
        procedure :: infer_control_count !! Compute control-point counts implied by knots and degrees.

        ! Evaluation and sampling
        procedure, private :: evaluate_point, evaluate_points, evaluate_grid
        generic :: evaluate => evaluate_point, evaluate_points, evaluate_grid
            !! Evaluate a point, paired batch, or tensor grid without changing samples.
        procedure :: sample !! Sample a tensor grid and cache parameters and points.
        procedure :: has_samples !! Whether evaluated points are cached.
        procedure :: sample_count !! Return cached sample counts by direction.
        procedure :: parameters !! Return cached parameter samples in one direction.
        procedure, private :: all_sample_points !! Return all cached geometry points.
        procedure, private :: sample_point !! Return one cached geometry point.
        procedure, private :: sample_coordinate !! Return one coordinate of one cached point.
        generic :: samples => all_sample_points, sample_point, sample_coordinate !! Query cached geometry points.
        procedure :: nearest_sample !! Select the nearest cached geometry sample.
        procedure :: closest_point !! Minimize squared distance with bounded Newton iterations and backtracking.

        ! Editing and fitting
        procedure, non_overridable :: placed => placed_surface
        procedure, private :: transform_matrix, transform_object
        generic :: transform => transform_matrix, transform_object
        procedure :: insert_knots !! Insert knots while preserving active-domain geometry.
        procedure :: remove_knots !! Remove directional knots that pass an internal geometry test.
        procedure :: refine !! Subdivide active knot spans with an optional degree increase.
        procedure :: elevate_degree !! Elevate degree while preserving active-domain geometry in one direction.
        procedure :: reduce_degree !! Reduce degree under one physical geometry-error budget.
        procedure :: reverse !! Reverse one parameter direction and its control/weight ordering.
        procedure, private :: reparameterize_interval, reparameterize_axes
        generic :: reparameterize => reparameterize_interval, reparameterize_axes !! Rescale or reorder parameter axes.
        procedure :: slice !! Extract an exact isoparametric curve by fixing one parameter.
        procedure :: restrict !! Extract a bounded patch on a literal parameter subinterval.
        procedure :: split => split_patch !! Split a patch at an interior parameter, preserving both one-sided traces.
        procedure, private :: bezier_element, bezier_all
        generic :: bezier => bezier_element, bezier_all !! Extract one exact Bezier element or decompose the patch.
        procedure :: fit_bspline !! Fit polynomial control points by structured least squares.
        procedure :: fit_nurbs !! Fit control points and positive weights by damped nonlinear least squares.
        procedure :: to_nurbs !! Map structured points to the current parameter domain and cache them.

        ! Basis values and derivatives
        procedure, private :: basis_batch !! Evaluate all tensor-product basis functions at many points.
        procedure, private :: basis_point !! Evaluate all tensor-product basis functions at one point.
        generic :: basis => basis_batch, basis_point !! Evaluate the dense rational or polynomial basis.
        procedure, private :: derivative_batch !! Evaluate parametric basis gradients at many points.
        procedure, private :: derivative_point !! Evaluate the parametric basis gradient at one point.
        generic :: derivative => derivative_batch, derivative_point !! Evaluate first parametric derivatives.
        procedure, private :: derivative2_batch !! Evaluate packed basis Hessians at many parameter pairs.
        procedure, private :: derivative2_point !! Evaluate one packed basis Hessian.
        generic :: derivative2 => derivative2_batch, derivative2_point !! Evaluate complete parametric Hessians.
        procedure, private :: derivative_order_batch !! Evaluate a requested mixed derivative at many points.
        procedure, private :: derivative_order_point !! Evaluate a requested mixed derivative at one point.
        generic :: derivative_order => derivative_order_batch, derivative_order_point
            !! Evaluate dense mixed derivatives.
        procedure, private :: derivative_order_active_batch !! Evaluate locally active mixed derivatives at many points.
        procedure, private :: derivative_order_active_point !! Evaluate locally active mixed derivatives at one point.
        !> Evaluate only locally active derivatives.
        generic :: derivative_order_active => derivative_order_active_batch, derivative_order_active_point

        ! Elements and integration
        procedure :: analysis !! Initialize named sets and fields in the selected IGA numbering.
        procedure :: evaluate_field !! Evaluate local rational coefficients or a constant span result.
        procedure :: sample_field !! Sample result components on a uniform grid without changing the owner.
        procedure :: elements !! Build nonzero-span tensor-product IGA connectivity.
        procedure :: dof_shape !! Independent control counts after identifying periodic layers.
        procedure :: dof_map !! Map stored periodic controls to independent cyclic degrees of freedom.
        procedure :: ansatz !! Evaluate element-local physical basis data and differential area.
        procedure :: ansatz_element !! Evaluate all quadrature data for one analysis element.
        procedure :: area => integrate_area !! Integrate surface area with elementwise tensor Gauss quadrature.

        ! Display connectivity
        procedure :: control_cells !! Build quadrilateral connectivity for the control net.
        procedure :: sample_cells !! Build quadrilateral connectivity for cached samples.
        procedure :: parameter_cells !! Build quadrilateral connectivity for the parameter grid.
        procedure :: map_parameters !! Build embedded active isoparametric grid lines.

        ! Exchange
        procedure :: export_controls !! Export the control net in legacy VTK format.
        procedure :: export_samples !! Export cached surface samples in legacy VTK format.
        procedure :: export_parameters !! Export the sampled parameter surface in legacy VTK format.
        procedure :: export_mapped_parameters !! Export parameter-grid lines embedded in physical space.
        procedure :: export_iges !! Export the surface as IGES entity 128.
    end type nurbs_surface

    !> Evaluate polynomial or rational surface points from explicit spline data.
    !! This implementation generic is private; user code should normally call
    !! [[nurbs_surface:evaluate]].
    interface evaluate_net
        module procedure evaluate_net_points
        module procedure evaluate_net_point
    end interface evaluate_net

    !> Evaluate requested basis values, gradients, and packed Hessians through one local tensor calculation.
    interface compute_basis_data
        module procedure basis_data_batch
        module procedure basis_data_point
    end interface compute_basis_data

    interface
        !> Construct an exact planar rational half-annulus.
        !!
        !! Two quadratic quarter-arcs form each semicircular boundary and a linear
        !! radial direction connects them. The result has a `5 x 2` control net in
        !! the xy plane at `center(3)`. Use nonzero radii of the same sign and
        !! unequal absolute values for a regular half-annulus. A negative common
        !! sign rotates the template by \(\pi\); opposite signs produce crossing
        !! radial lines.
        pure module subroutine half_ring(self, center, radius1, radius2, frame)
            implicit none(type, external)
            class(nurbs_surface), intent(inout) :: self
            real(rk), contiguous, intent(in) :: center(:)
            real(rk), intent(in) :: radius1, radius2
                !! Signed radii set the orientation. The geometric radius is the absolute value of each input radius.
            type(coordinate_frame), optional, intent(in) :: frame
        end subroutine half_ring

        pure module function placed_surface(self, frame) result(value)
            implicit none(type, external)
            class(nurbs_surface), intent(in) :: self
            type(coordinate_frame), intent(in) :: frame
            type(nurbs_surface) :: value
        end function placed_surface

        pure module subroutine extrude_surface(self, profile, vector)
            implicit none(type, external)
            class(nurbs_surface), intent(inout) :: self
            type(nurbs_curve), intent(in) :: profile
            real(rk), contiguous, intent(in) :: vector(:)
        end subroutine extrude_surface

        pure module subroutine revolve_surface(self, profile, pivot, axis, angle, single_turn)
            implicit none(type, external)
            class(nurbs_surface), intent(inout) :: self
            type(nurbs_curve), intent(in) :: profile
            real(rk), contiguous, intent(in) :: pivot(:), axis(:)
            real(rk), intent(in) :: angle
            logical, optional, intent(in) :: single_turn
        end subroutine revolve_surface

        pure module subroutine sweep_surface(self, profile, path, origin, transport, tolerance, reference, detail)
            implicit none(type, external)
            class(nurbs_surface), intent(inout) :: self
            type(nurbs_curve), intent(in) :: profile
            type(nurbs_curve), intent(in) :: path
            real(rk), optional, contiguous, intent(in) :: origin(:)
            integer, optional, intent(in) :: transport
            real(rk), optional, intent(in) :: tolerance, reference(:)
            character(:), allocatable, optional, intent(out) :: detail
        end subroutine sweep_surface

        pure module subroutine loft_surface(self, sections, parameters, degree, detail, match, axes)
            implicit none(type, external)
            class(nurbs_surface), intent(inout) :: self
            type(nurbs_curve), intent(in) :: sections(:)
            real(rk), optional, contiguous, intent(in) :: parameters(:)
            logical, optional, intent(in) :: match
            integer, optional, intent(in) :: degree, axes(:)
            character(:), allocatable, optional, intent(out) :: detail
        end subroutine loft_surface

        pure module subroutine fill_surface(self, boundaries, error, orient, anchor, side_sources, side_axes, match)
            implicit none(type, external)
            class(nurbs_surface), intent(inout) :: self
            type(nurbs_curve), intent(in) :: boundaries(:)
            character(:), allocatable, optional, intent(out) :: error
            logical, optional, intent(in) :: orient, match
            integer, optional, intent(in) :: anchor
            integer, optional, intent(out) :: side_sources(:), side_axes(:, :)
        end subroutine fill_surface
    end interface

contains

    !> Default IDs index stored controls. Use shared for compact periodic IDs.
    pure subroutine analysis(self, data, shared)
        class(nurbs_surface), intent(in) :: self
        type(analysis_data), intent(inout) :: data
        logical, optional, intent(in) :: shared
        integer, allocatable :: numbering(:)
        integer :: spans

        call data%err%reset()
        if (.not. self%is_valid()) then
            call invalid_spline(data%err, "analysis")
            return
        end if
        spans = active_span_count(self%knots_u, self%control_counts(1), self%polynomial_degree(1)) * &
            active_span_count(self%knots_v, self%control_counts(2), self%polynomial_degree(2))
        if (present(shared)) then
            if (shared) then
                if (any(self%dof_shape() < self%control_counts)) numbering = self%dof_map()
            end if
        end if
        call spline_analysis(data, 2, [0, product(self%control_counts)], [0, spans], numbering)
    end subroutine analysis

    pure subroutine evaluate_field(self, data, id, parameters, values, ok, patch)
        class(nurbs_surface), intent(in) :: self
        type(analysis_data), intent(in) :: data
        integer, intent(in) :: id
        real(rk), intent(in) :: parameters(:)
        real(rk), intent(out) :: values(:)
        logical, intent(out) :: ok
        integer, optional, intent(in) :: patch

        ok = .false.
        if (.not. self%err%ok .or. .not. allocated(self%controls)) return
        call spline_field(data, id, parameters, values, ok, patch, self%control_counts, &
            self%polynomial_degree, self%wrap_parameters, self%weights, self%rational, &
            self%knots_u, self%knots_v)
    end subroutine evaluate_field

    pure subroutine sample_field(self, data, id, samples, values, ok, patch, centers)
        class(nurbs_surface), intent(in) :: self
        type(analysis_data), intent(in) :: data
        integer, intent(in) :: id
        integer, intent(in) :: samples(:)
        real(rk), intent(out) :: values(:, :)
        logical, intent(out) :: ok
        logical, optional, intent(in) :: centers
        integer, optional, intent(in) :: patch

        ok = .false.
        if (.not. self%err%ok .or. .not. allocated(self%controls)) return
        call sample_spline_field(data, id, samples, values, ok, patch, self%control_counts, &
            self%polynomial_degree, self%wrap_parameters, self%weights, self%rational, &
            self%knots_u, self%knots_v, centers = centers)
    end subroutine sample_field

    pure subroutine transform_object(self, placement)
        use forcad_core_transforms, only: placement_map
        class(nurbs_surface), intent(inout) :: self
        type(spatial_transform), intent(in) :: placement

        type(affine_map) :: map
        type(debug) :: issue
        logical :: mirror

        if (.not. self%err%ok) return
        call placement_map(placement, map, mirror, issue)
        if (issue%ok) call place_surface(self, map, issue)
        if (.not. issue%ok) self%err = issue
    end subroutine transform_object

    pure subroutine adopt(self, candidate)
        class(nurbs_surface), intent(inout) :: self
        type(nurbs_surface), intent(inout) :: candidate
        self%err = candidate%err
        if (.not. self%err%ok) return
        self%sample_bound = candidate%sample_bound
        call move_alloc(candidate%controls, self%controls)
        call move_alloc(candidate%sample_points, self%sample_points)
        call move_alloc(candidate%weights, self%weights)
        call move_alloc(candidate%parameters_u, self%parameters_u)
        call move_alloc(candidate%parameters_v, self%parameters_v)
        call move_alloc(candidate%parameter_grid, self%parameter_grid)
        call move_alloc(candidate%knots_u, self%knots_u)
        call move_alloc(candidate%knots_v, self%knots_v)
        self%polynomial_degree = candidate%polynomial_degree
        self%control_counts = candidate%control_counts
        self%sample_counts = candidate%sample_counts
        self%rational = candidate%rational
        self%wrap_parameters = candidate%wrap_parameters
        call move_alloc(candidate%mapped_cells, self%mapped_cells)
    end subroutine adopt

    !> Fill oriented boundaries in U-min/max, V-min/max order.
    !! Opposing parameters need compatible clamped bases. All output parameter intervals are [0,1].
    pure subroutine fill_boundary(self, edges, detail)
        class(nurbs_surface), intent(inout) :: self
        type(nurbs_curve), intent(in) :: edges(:)
        character(:), allocatable, optional, intent(out) :: detail
        type(fill_side) :: sides(4)
        type(fill_axis) :: basis(2)
        real(rk), allocatable :: points(:, :), weights(:)
        integer :: i, degree(2)

        if (present(detail)) detail = ""
        if (size(edges) /= 4) then
            call fill_count_error(self%err, "fill", detail)
            return
        end if
        do i = 1, 4
            if (.not. edges(i)%is_valid()) then
                call invalid_boundary(self%err, edges(i)%err, i, "fill", detail)
                return
            end if
            sides(i)%points = edges(i)%control_points()
            sides(i)%weights = edges(i)%stored_weights()
            if (edges(i)%parameter_wrapping()) then
                call wrapped_boundary(self%err, detail)
                return
            end if
            sides(i)%basis(1)%degree = edges(i)%degree()
            sides(i)%basis(1)%knots = edges(i)%knots()
        end do
        call transfinite_controls(sides, basis, points, weights, self%err, detail)
        if (.not. self%err%ok) return
        degree = basis%degree
        if (all(weights == 1.0_rk)) then
            call self%define(knots_u = basis(1)%knots, knots_v = basis(2)%knots, points = points, degree = degree)
        else
            call self%define(knots_u = basis(1)%knots, knots_v = basis(2)%knots, points = points, weights = weights, &
                degree = degree)
        end if
    end subroutine fill_boundary

    !> True when the control net lies in the world XY plane.
    pure logical function in_xy_plane(self) result(planar)
        class(nurbs_surface), intent(in) :: self
        planar = .false.
        if (.not. allocated(self%controls)) return
        planar = size(self%controls, 2) == 2
        if (size(self%controls, 2) == 3) planar = all(self%controls(:, 3) == 0.0_rk)
    end function in_xy_plane

    !> Apply one affine transformation to the surface in place.
    !!
    !! Control points and an existing sampled-geometry cache are transformed by
    !!
    !! \[
    !! \widetilde{\mathbf x}
    !! =\mathbf c+\mathbf A(\mathbf x-\mathbf c)+\mathbf b .
    !! \]
    !!
    !! The optional vectors `pivot` and `offset` represent \(\mathbf c\)
    !! and \(\mathbf b\). Affine covariance follows from partition of unity, so
    !! the transformed control net represents the exact affine image of the
    !! original NURBS surface. Knots, weights, parameters, and connectivity are
    !! unchanged. A singular matrix remains an exact map but can reduce surface
    !! rank and invalidate an IGA parameterization.
    pure subroutine transform_matrix(self, linear, offset, pivot, spatial, invertible, angles)
        class(nurbs_surface), intent(inout) :: self
        real(rk), intent(in), contiguous, optional :: linear(:, :)
            !! Square linear map `[ncoord,ncoord]`.
        real(rk), intent(in), contiguous, optional :: offset(:)
            !! Offset vector `[ncoord]`; zero when absent.
        real(rk), intent(in), contiguous, optional :: pivot(:)
            !! Transformation pivot `[ncoord]`; the origin when absent.

        logical, intent(in), optional :: spatial
            !! Accept a 3D map on embedded points and add missing physical coordinates when needed.

        logical, optional, intent(in) :: invertible
            !! Require full spatial rank for a 3D edit. Omit to permit projections.

        real(rk), optional, intent(in) :: angles(3)
            !! Extrinsic XYZ rotation angles in radians, mutually exclusive with a linear map.

        call transform_geometry(self%controls, self%sample_points, self%sample_bound, self%err, linear, offset, pivot, &
            spatial, angles, invertible)
    end subroutine transform_matrix

    !> Apply a prepared spatial transform to one checked patch.
    pure subroutine place_surface(patch, map, err)
        type(nurbs_surface), intent(inout) :: patch
        type(affine_map), intent(inout) :: map
        type(debug), intent(inout) :: err

        call map%place(patch%controls, patch%sample_points, patch%sample_bound, err)
    end subroutine place_surface

    !> Validate all members before writing any controls or cached samples.
    pure subroutine transform_surface_set(patches, err, linear, translation, center, spatial, angles, invertible)
        type(nurbs_surface), intent(inout) :: patches(:)
        type(debug), intent(inout) :: err
        real(rk), optional, intent(in) :: linear(:, :), translation(:), center(:), angles(3)
        logical, optional, intent(in) :: spatial, invertible
        type(affine_map) :: map
        integer :: i

        do i = 1, size(patches)
            associate (p => patches(i))
                if (.not. p%err%ok) then
                    err = p%err
                    return
                end if
                call map%check(p%controls, p%sample_points, p%sample_bound, err, linear, translation, center, spatial, &
                    angles, invertible)
                if (.not. err%ok) return
            end associate
        end do
        do i = 1, size(patches)
            associate (p => patches(i))
                call map%apply(p%controls, p%sample_points, p%sample_bound)
            end associate
        end do
    end subroutine transform_surface_set

    pure subroutine plane_normal(self, normal, valid)
        class(nurbs_surface), intent(in) :: self
        real(rk), intent(out) :: normal(3)
        logical, intent(out) :: valid
        real(rk) :: t(2), u(3), v(3), delta(3), scale, length
        integer :: i, n

        valid = .false.
        normal = 0.0_rk
        if (.not. self%is_valid()) return
        n = size(self%controls, 2)
        if (n < 2 .or. n > 3) return
        do i = 1, 2
            t(i) = 0.5_rk * self%knots(i, self%polynomial_degree(i) + 1) + 0.5_rk * self%knots(i, &
                self%control_counts(i) + 1)
        end do
        u = 0.0_rk
        v = 0.0_rk
        u(:n) = self%evaluate(t, order = [1, 0])
        v(:n) = self%evaluate(t, order = [0, 1])
        if (norm2(u) <= 0.0_rk .or. norm2(v) <= 0.0_rk) return
        u = u / norm2(u)
        v = v / norm2(v)
        normal = u([2, 3, 1]) * v([3, 1, 2]) - u([3, 1, 2]) * v([2, 3, 1])
        length = norm2(normal)
        if (.not. ieee_is_finite(length) .or. length <= 64.0_rk * epsilon(length)) return
        normal = normal / length
        scale = 0.0_rk
        do i = 2, size(self%controls, 1)
            scale = max(scale, norm2(self%controls(i, :) - self%controls(1, :)))
        end do
        delta = 0.0_rk
        do i = 2, size(self%controls, 1)
            delta(:n) = self%controls(i, :) - self%controls(1, :)
            if (abs(dot_product(delta, normal)) > 64.0_rk * epsilon(scale) * scale) return
        end do
        valid = .true.
    end subroutine plane_normal

    !> Report whether the defining surface geometry is complete and consistent.
    !!
    !! For directional degrees \(p_d\) and control counts \(n_d\), both knot
    !! vectors must satisfy
    !! \(\operatorname{size}(U_d)=n_d+p_d+1\). The flattened control net must
    !! contain \(n_1n_2\) finite points with at least one physical coordinate.
    !! Explicit weights, when stored, must comprise the same number of finite
    !! positive values and agree with the cached rational classification.
    !! Sample and connectivity caches are derived state and are not inspected.
    pure function is_valid(self) result(ok)
        class(nurbs_surface), intent(in) :: self
            !! Surface geometry to inspect.
        logical :: ok

        ok = .false.
        if (.not. self%err%ok) return
        if (.not. allocated(self%knots_u) .or. .not. allocated(self%knots_v) .or. .not. allocated(self%controls)) return
        if (.not. valid_knot_vector(self%knots_u, self%control_counts(1), self%polynomial_degree(1))) return
        if (.not. valid_knot_vector(self%knots_v, self%control_counts(2), self%polynomial_degree(2))) return
        if (size(self%controls, 1) /= product(self%control_counts) .or. size(self%controls, 2) < 1) return
        if (.not. all(ieee_is_finite(self%controls))) return

        if (allocated(self%weights)) then
            if (size(self%weights) /= product(self%control_counts) .or. .not. valid_weights(self%weights)) return
            if (self%rational .neqv. nonuniform_weights(self%weights)) return
        else if (self%rational) then
            return
        end if

        ok = .true.
    end function is_valid

    !> Report modulo parameter mapping in one surface direction.
    !! Invalid directions or an active diagnostic return `.false.`.
    pure elemental function parameter_wrapping(self, direction) result(wrap_parameters)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: direction
        logical :: wrap_parameters

        wrap_parameters = .false.
        if (.not. self%err%ok .or. direction < 1 .or. direction > 2) return
        wrap_parameters = self%wrap_parameters(direction)
    end function parameter_wrapping

    !> Classify one stored parameter topology.
    !!
    !! The result is `"periodic"` only when the selected knot extension,
    !! every repeated control layer, and any stored weight layer satisfy the
    !! cyclic identities in `periodic_topology`. Every other valid direction
    !! is `"bounded"`. Invalid directions and incomplete or inconsistent
    !! objects return `"invalid"`. Parameter wrapping is independent.
    pure function parameter_topology(self, direction) result(topology)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: direction
        character(len = 8) :: topology

        topology = "invalid"
        if (.not. self%is_valid() .or. direction < 1 .or. direction > 2) return

        topology = "bounded"
        if (periodic_axis(self, direction)) topology = "periodic"
    end function parameter_topology

    !> The caller has already checked the complete patch and direction.
    pure logical function periodic_axis(self, dir) result(periodic)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: dir

        select case (dir)
        case (1)
            periodic = periodic_topology(self%knots_u, self%polynomial_degree(dir), self%controls, self%weights, &
                self%control_counts, dir)
        case (2)
            periodic = periodic_topology(self%knots_v, self%polynomial_degree(dir), self%controls, self%weights, &
                self%control_counts, dir)
        case default
            periodic = .false.
        end select
    end function periodic_axis

    !> Evaluate all quadrature points of one surface analysis element.
    !!
    !! This batched form of [[nurbs_surface:ansatz]] constructs the tensor
    !! Gauss rule and locates the two knot spans once per element. It returns
    !! contiguous quadrature columns with shapes
    !! `Tgc(nlocal,nquadrature)`,
    !! `dTgc_dXg(nlocal,ncoord,nquadrature)`, and `dA(nquadrature)`.
    !! Optional physical points use `Xg(ncoord,nquadrature)` and optional
    !! physical Hessians use
    !! `d2Tgc_dXg2(nlocal,ncoord,ncoord,nquadrature)`.
    !!
    !! Allocatable outputs have `intent(inout)` and retain their allocation when
    !! the required shape is unchanged. Rational values and derivatives use the
    !! same exact radix-power weight normalization and quotient recurrence as
    !! [[nurbs_surface:ansatz]]. A failure at any quadrature point zeros all
    !! element outputs before setting `err`, so callers cannot assemble a
    !! partially evaluated element.
    !!
    !! The planar inverse-Jacobian and embedded contravariant transformations,
    !! strict orientation policy, and mathematical references are documented by
    !! [[nurbs_surface:ansatz]].
    pure subroutine ansatz_element(self, ie, tgc, dtgc_dxg, da, quadrature_order, xg, d2tgc_dxg2, strict, diagnostic, &
        dxg_dxt, dmeasure_dxc, dmeasure_dlogwc, dgradient_dxc, dgradient_dlogwc, djacobian_dxc, djacobian_dlogwc)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in) :: ie
            !! One-based direction-1-fastest active element index.
        real(rk), allocatable, intent(inout) :: tgc(:, :)
            !! Basis values `[nlocal,nquadrature]`.
        real(rk), allocatable, intent(inout) :: dtgc_dxg(:, :, :)
            !! Physical gradients `[nlocal,ncoord,nquadrature]`.
        real(rk), allocatable, intent(inout) :: da(:)
            !! Weighted differential areas `[nquadrature]`.
        integer, intent(in), optional :: quadrature_order(2)
            !! Optional positive directional quadrature counts; default `degree+1`.
        real(rk), allocatable, intent(inout), optional :: xg(:, :)
            !! Optional physical points `[ncoord,nquadrature]`.
        real(rk), allocatable, intent(inout), optional :: d2tgc_dxg2(:, :, :, :)
            !! Optional physical Hessians `[nlocal,ncoord,ncoord,nquadrature]`.
        logical, intent(in), optional :: strict
            !! Reject planar orientation reversal in addition to rank deficiency.
        type(debug), intent(out), optional :: diagnostic
            !! Caller-owned diagnostic; when present, object diagnostics are neither read nor changed.
        real(rk), allocatable, intent(inout), optional :: dxg_dxt(:, :, :)
            !! Raw geometry Jacobians `[ncoord,2,nquadrature]`.
        real(rk), allocatable, intent(inout), optional :: dmeasure_dxc(:, :, :), dmeasure_dlogwc(:, :)
            !! Derivatives of each weighted area w.r.t. local controls and log weights, with Gauss point last.
        real(rk), allocatable, intent(inout), optional :: dgradient_dxc(:, :, :, :, :), dgradient_dlogwc(:, :, :, :)
            !! Physical basis gradient derivatives with respect to controls `(A,i,B,j,q)` and log weights `(A,i,B,q)`.
        real(rk), allocatable, intent(inout), optional :: djacobian_dxc(:, :, :), djacobian_dlogwc(:, :, :, :)
            !! Raw Jacobian derivatives for controls (A,alpha,q) and log weights (i,alpha,A,q).

        call tensor_ansatz_element(self%controls, self%weights, self%rational, self%polynomial_degree, &
            self%control_counts, self%knots_u, self%knots_v, self%err, diagnostic, ie, tgc, dtgc_dxg, da, &
            quadrature_order, strict, xg, dxg_dxt, d2tgc_dxg2, dmeasure_dxc, dmeasure_dlogwc, dgradient_dxc, &
            dgradient_dlogwc, djacobian_dxc = djacobian_dxc, djacobian_dlogwc = djacobian_dlogwc)
    end subroutine ansatz_element

    !> Parameterize rows by two coordinates and cache the mapped surface.
    !!
    !! Columns 1 and 2 of `points` are independently mapped from their data ranges
    !! to the active intervals \([u_a,u_b]\) and \([v_a,v_b]\):
    !!
    !! \[
    !! u_i=u_a+\frac{X_{i1}-x_{\min}}{x_{\max}-x_{\min}}(u_b-u_a),
    !! \qquad
    !! v_i=v_a+\frac{X_{i2}-y_{\min}}{y_{\max}-y_{\min}}(v_b-v_a).
    !! \]
    !!
    !! Remaining columns do not affect the parameterization. The routine
    !! atomically replaces the flattened parameter-point pairs
    !! \(((u_i,v_i),\mathbf S(u_i,v_i))\) and stores their count as
    !! `ng=[size(points,1),1]`. Because arbitrary input rows need not form a Cartesian
    !! product, directional parameter vectors are cleared. When `cells` is
    !! absent, sampled visualization connectivity is reset to an empty
    !! quadrilateral topology.
    pure subroutine to_nurbs(self, points, cells)
        class(nurbs_surface), intent(inout) :: self
            !! Initialized surface whose sampled geometry cache is replaced.
        real(rk), intent(in), contiguous :: points(:, :)
            !! Ordering data `[npoint,ncolumn]`; columns 1 and 2 need nonzero ranges.
        integer, intent(in), contiguous, optional :: cells(:, :)
            !! One-based line, quadrilateral or hexahedral cells for the supplied point rows.
        real(rk), allocatable :: xt(:, :), xg_new(:, :), parameters(:), knot(:)
        real(rk) :: lo, hi
        integer :: d

        if (.not. self%err%ok) return

        if (.not. allocated(self%controls)) then
            call missing_controls(self%err, "to_nurbs")
            return
        end if
        if (.not. allocated(self%knots_u) .or. .not. allocated(self%knots_v)) then
            call missing_knots(self%err, "to_nurbs")
            return
        end if
        if (size(points, 1) < 1 .or. size(points, 2) < 2) then
            call mapping_dimension_error(self%err)
            return
        end if
        call check_mapped_cells(self%err, cells, size(points, 1), 4)
        if (.not. self%err%ok) return

        allocate(xt(size(points, 1), 2))
        do d = 1, 2
            lo = minval(points(:, d))
            hi = maxval(points(:, d))
            if (hi <= lo) then
                call mapping_extent_error(self%err)
                return
            end if
            knot = self%knots(d)
            call map_parameter_values(points(:, d), lo, hi, knot_start(knot, self%control_counts(d), &
                self%polynomial_degree(d)), knot_end(knot, self%control_counts(d), self%polynomial_degree(d)), &
                parameters, self%err)
            if (.not. self%err%ok) return
            xt(:, d) = parameters
        end do
        xg_new = self%evaluate(xt)
        if (size(xg_new, 1) /= size(points, 1) .or. .not. all(ieee_is_finite(xg_new))) then
            call mapping_range_error(self%err)
            return
        end if
        call move_alloc(xt, self%parameter_grid)
        call move_alloc(xg_new, self%sample_points)
        self%sample_bound = -1.0_rk
        self%sample_counts = [size(points, 1), 1]
        if (allocated(self%parameters_u)) deallocate(self%parameters_u)
        if (allocated(self%parameters_v)) deallocate(self%parameters_v)

        if (allocated(self%mapped_cells)) deallocate(self%mapped_cells)
        if (present(cells)) self%mapped_cells = cells
    end subroutine to_nurbs

    !> Replace the surface with explicit directional knots and control data.
    !!
    !! `points` follows direction-1-fastest ordering. If `degree` is absent, an open-clamped
    !! candidate inferred from the initial knot runs takes precedence. If that
    !! candidate is invalid, exhaustive degree/count search must find exactly
    !! one valid pair. Pass explicit degrees whenever this convention is
    !! ambiguous or should not determine the interpretation of non-open data.
    !! `points` must contain at least one flattened control row and one finite
    !! coordinate component. Coordinate, knot, and positive-weight invariants
    !! are validated before any core state is replaced.
    !!
    pure subroutine define_knots(self, knots_u, knots_v, points, weights, degree, wrap_parameters)
        class(nurbs_surface), intent(inout) :: self
        real(rk), intent(in), contiguous :: knots_u(:)
            !! Complete knot vector in direction 1.
        real(rk), intent(in), contiguous :: knots_v(:)
            !! Complete knot vector in direction 2.
        real(rk), intent(in), contiguous :: points(:, :)
            !! Flattened control net `[nc(1)*nc(2),ncoord]`.
        real(rk), intent(in), contiguous, optional :: weights(:)
            !! Optional positive flattened weights `[product(nc)]`.
        integer, intent(in), contiguous, optional :: degree(:)
            !! Optional polynomial degrees `[2]`.
        logical, intent(in), contiguous, optional :: wrap_parameters(:)
            !! Optional modulo evaluation flags `[2]`.
        integer :: effective_degree(2), counts(2), ncp
        logical :: ok
        logical :: wrap(2)

        if (.not. self%err%ok) return

        call check_coordinates(points, "define", self%err)
        if (.not. self%err%ok) return

        call check_axis_arguments(2, self%err, degree, wrapping = wrap_parameters)
        if (.not. self%err%ok) return
        wrap = .false.
        if (present(wrap_parameters)) wrap = wrap_parameters(:2)
        ncp = size(points, 1)
        if (present(degree)) then
            effective_degree = degree(:2)
            counts = [size(knots_u), size(knots_v)] - 1 - max(0, effective_degree)
            call check_knot_vector(knots_u, counts(1), effective_degree(1), ok, self%err)
            if (.not. ok) return
            call check_knot_vector(knots_v, counts(2), effective_degree(2), ok, self%err)
            if (.not. ok) return
            call check_tensor_count(counts, ncp, self%err, points)
        else
            call infer_knot_shape(knots_u, knots_v, ncp, effective_degree, counts, ok, self%err)
        end if
        if (.not. self%err%ok) return

        call initialize_weights(self%weights, weights, ncp, self%rational, self%err)
        if (.not. self%err%ok) return

        call invalidate_samples(self)
        self%knots_u = knots_u
        self%knots_v = knots_v
        self%polynomial_degree = effective_degree
        self%control_counts = counts
        self%controls = points
        self%wrap_parameters = wrap
    end subroutine define_knots

    !> Construct both spline directions from breakpoints and continuities.
    !! `continuity1/2` are converted to knot multiplicities by
    !! `compute_knot_vector`. Optional control data must match the resulting
    !! tensor-product count. In direction \(d\), breakpoints must be finite and
    !! strictly increasing. Values in \([-1,p_d-1]\) retain a breakpoint with
    !! multiplicity \(p_d-c_i\); `-1` gives full multiplicity \(p_d+1\), while
    !! `c_i=p_d` omits that breakpoint. Both generated knot vectors are
    !! validated before object state changes. If `points` is absent, any previous
    !! control net is released and the result is a tensor-product spline space
    !! for subsequent fitting, not complete surface geometry. Optional weights
    !! are retained only when explicitly supplied.
    pure subroutine define_breakpoints(self, breaks_u, breaks_v, degree, continuity_u, continuity_v, points, weights)
        class(nurbs_surface), intent(inout) :: self
        real(rk), intent(in), contiguous :: breaks_u(:)
            !! Finite, strictly increasing breakpoints in direction 1.
        real(rk), intent(in), contiguous :: breaks_v(:)
            !! Finite, strictly increasing breakpoints in direction 2.
        integer, intent(in), contiguous :: degree(:)
            !! Polynomial degrees `[2]`.
        integer, intent(in), contiguous :: continuity_u(:)
            !! One value per direction-1 breakpoint in `-1:degree(1)`; the upper value omits it.
        integer, intent(in), contiguous :: continuity_v(:)
            !! One value per direction-2 breakpoint in `-1:degree(2)`; the upper value omits it.
        real(rk), intent(in), contiguous, optional :: points(:, :)
            !! Optional flattened control net `[product(computed_nc),ncoord]`.
        real(rk), intent(in), contiguous, optional :: weights(:)
            !! Optional positive weights `[product(computed_nc)]`.
        real(rk), allocatable :: u_knots(:), v_knots(:)
        integer :: degrees(2), counts(2), ncp

        if (.not. self%err%ok) return
        call check_axis_arguments(2, self%err, degree)
        if (.not. self%err%ok) return
        degrees = degree(:2)
        call breakpoint_count(breaks_u, degrees(1), continuity_u, counts(1), self%err)
        if (.not. self%err%ok) return
        call breakpoint_count(breaks_v, degrees(2), continuity_v, counts(2), self%err)
        if (.not. self%err%ok) return
        call check_tensor_count(counts, ncp, self%err, points)
        if (.not. self%err%ok) return
        if (present(points)) then
            call check_coordinates(points, "define", self%err)
            if (.not. self%err%ok) return
        end if
        call breakpoint_knots(breaks_u, degrees(1), continuity_u, counts(1) + degrees(1) + 1, u_knots)
        call breakpoint_knots(breaks_v, degrees(2), continuity_v, counts(2) + degrees(2) + 1, v_knots)
        call install_space(self, u_knots, v_knots, counts, degrees, ncp, points, weights)
    end subroutine define_breakpoints

    !> Construct a tensor-product Bezier or rational Bezier surface on \([0,1]^2\).
    !! Directional degrees are `nc(1:2)-1`; all endpoint knots are fully clamped.
    pure subroutine define_bezier(self, counts, points, weights)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in), contiguous :: counts(:)
            !! Control-point counts `[2]`.
        real(rk), intent(in), contiguous :: points(:, :)
            !! Direction-1-fastest control net `[product(counts),ncoord]`.
        real(rk), intent(in), contiguous, optional :: weights(:)
            !! Optional positive weights `[product(counts)]`.

        call initialize_uniform(self, counts, points, weights)
    end subroutine define_bezier

    !> Construct a clamped open-uniform surface on \([0,1]^2\).
    !! Interior knots are uniformly spaced and simple in each direction.
    pure subroutine define_uniform(self, degree, counts, points, weights)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in), contiguous :: degree(:)
            !! Polynomial degrees `[2]`, each smaller than `counts`.
        integer, intent(in), contiguous :: counts(:)
            !! Directional control-point counts `[2]`.
        real(rk), intent(in), contiguous :: points(:, :)
            !! Direction-1-fastest control net `[product(counts),ncoord]`.
        real(rk), intent(in), contiguous, optional :: weights(:)
            !! Optional positive weights `[product(counts)]`.

        call initialize_uniform(self, counts, points, weights, degree)
    end subroutine define_uniform

    pure subroutine initialize_uniform(self, nc, xc, wc, degree)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in) :: nc(:)
        real(rk), intent(in) :: xc(:, :)
        real(rk), optional, intent(in) :: wc(:)
        integer, optional, intent(in) :: degree(:)
        integer :: degrees(2)
        real(rk), allocatable :: u_knots(:), v_knots(:)

        if (.not. self%err%ok) return
        call uniform_space(nc, xc, degrees, self%err, degree)
        if (.not. self%err%ok) return
        call uniform_knots(nc(1), degrees(1), u_knots)
        call uniform_knots(nc(2), degrees(2), v_knots)
        call install_space(self, u_knots, v_knots, nc(:2), degrees, size(xc, 1), xc, wc)
    end subroutine initialize_uniform

    !> Adopt generated knots only after all inputs pass. An absent control net defines a spline space.
    pure subroutine install_space(self, u_knots, v_knots, counts, degrees, ncp, xc, wc)
        class(nurbs_surface), intent(inout) :: self
        real(rk), allocatable, intent(inout) :: u_knots(:), v_knots(:)
        integer, intent(in) :: counts(2), degrees(2), ncp
        real(rk), optional, intent(in) :: xc(:, :), wc(:)

        call initialize_weights(self%weights, wc, ncp, self%rational, self%err)
        if (.not. self%err%ok) return
        call invalidate_samples(self)
        call move_alloc(u_knots, self%knots_u)
        call move_alloc(v_knots, self%knots_v)
        self%polynomial_degree = degrees
        self%control_counts = counts
        self%wrap_parameters = .false.
        if (present(xc)) then
            self%controls = xc
        else if (allocated(self%controls)) then
            deallocate(self%controls)
        end if
    end subroutine install_space

    !> Sample and cache surface geometry.
    !!
    !! Directional `u/v` replace cached vectors; `counts` generate
    !! uniformly spaced vectors when the corresponding explicit vector is
    !! absent. Existing vectors are reused when neither is supplied. Unless
    !! paired rows `parameters(:,1:2)` are supplied, the two vectors form a
    !! direction-1-fastest Cartesian grid. Paired rows ignore directional inputs
    !! and clear directional caches. With no inputs, sample() reuses all retained
    !! parameter rows. Validation and evaluation finish before any cache changes.
    pure subroutine sample(self, counts, u, v, parameters)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in), optional :: counts(2)
            !! Positive counts along each axis. Explicit parameter vectors take precedence.
        real(rk), intent(in), contiguous, optional :: u(:), v(:)
            !! Directional vectors defining a Cartesian product.
        real(rk), intent(in), contiguous, optional :: parameters(:, :)
            !! Paired rows [npoint,at least 2], taking precedence over directional inputs.
        real(rk), allocatable :: grid(:, :), axis1(:), axis2(:), points(:, :)
        integer :: grid_shape(2)
        logical :: valid1, valid2, grid_request

        if (.not. self%err%ok) return
        if (.not. self%is_valid()) then
            call invalid_spline(self%err, "sample")
            return
        end if
        grid_request = present(counts) .or. present(u) .or. present(v)
        if (present(parameters)) then
            if (size(parameters, 1) < 1 .or. size(parameters, 2) < 2) then
                call query_dimension_error(self%err, "sample")
                return
            end if
            if (.not. all(ieee_is_finite(parameters(:, 1:2)))) then
                call nonfinite_query(self%err, "sample")
                return
            end if
            grid = parameters
            grid_shape = [size(parameters, 1), 1]
        else if (.not. grid_request .and. allocated(self%parameter_grid)) then
            grid = self%parameter_grid
            grid_shape = self%sample_counts
        else
            if (present(counts)) then
                call query_parameter_axis(self%knots_u, self%control_counts(1), self%polynomial_degree(1), &
                    self%parameters_u, axis1, valid1, counts(1), u)
                call query_parameter_axis(self%knots_v, self%control_counts(2), self%polynomial_degree(2), &
                    self%parameters_v, axis2, valid2, counts(2), v)
            else
                call query_parameter_axis(self%knots_u, self%control_counts(1), self%polynomial_degree(1), &
                    self%parameters_u, axis1, valid1, explicit = u)
                call query_parameter_axis(self%knots_v, self%control_counts(2), self%polynomial_degree(2), &
                    self%parameters_v, axis2, valid2, explicit = v)
            end if
            if (.not. valid1 .or. .not. valid2) then
                call invalid_query_grid(self%err, "sample")
                return
            end if
            grid_shape = [size(axis1), size(axis2)]
            call ndgrid(axis1, axis2, grid)
        end if
        if (self%is_rational()) then
            points = evaluate_net(grid, self%knots_u, self%knots_v, self%polynomial_degree, self%control_counts, &
                grid_shape, self%controls, wc = self%weights, wrap_parameters = self%wrap_parameters)
        else
            points = evaluate_net(grid, self%knots_u, self%knots_v, self%polynomial_degree, self%control_counts, &
                grid_shape, self%controls, wrap_parameters = self%wrap_parameters)
        end if
        if (.not. all(ieee_is_finite(points))) then
            call sample_overflow(self%err)
            return
        end if
        if (grid_request .or. present(parameters)) then
            if (allocated(self%mapped_cells)) deallocate(self%mapped_cells)
        end if
        call move_alloc(grid, self%parameter_grid)
        call move_alloc(points, self%sample_points)
        self%sample_bound = -1.0_rk
        self%sample_counts = grid_shape
        if (allocated(axis1)) call move_alloc(axis1, self%parameters_u)
        if (allocated(axis2)) call move_alloc(axis2, self%parameters_v)
        if (present(parameters)) then
            if (allocated(self%parameters_u)) deallocate(self%parameters_u)
            if (allocated(self%parameters_v)) deallocate(self%parameters_v)
        end if
    end subroutine sample

    !> Inspect geometry dimensions without scanning the control net on every point query.
    pure logical function geometry_ready(self) result(ready)
        class(nurbs_surface), intent(in) :: self
        ready = .false.
        if (.not. self%err%ok .or. .not. allocated(self%controls) .or. .not. allocated(self%knots_u) .or. &
            .not. allocated(self%knots_v)) return
        if (any(self%polynomial_degree < 0) .or. any(self%control_counts <= self%polynomial_degree)) return
        if (size(self%knots_u) /= self%control_counts(1) + self%polynomial_degree(1) + 1 .or. &
            size(self%knots_v) /= self%control_counts(2) + self%polynomial_degree(2) + 1) return
        if (size(self%controls, 1) /= product(self%control_counts) .or. size(self%controls, 2) < 1) return
        if (allocated(self%weights)) then
            if (size(self%weights) /= product(self%control_counts)) return
        else if (self%rational) then
            return
        end if
        ready = .true.
    end function geometry_ready

    !> Evaluate a point or mixed parametric derivative without changing caches or diagnostics.
    !! At least two finite parameters are required; later entries are ignored.
    pure function evaluate_point(self, parameters, order, side) result(xg)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in), optional :: side(:) !! Trace per direction: -1 left, 0 default, +1 right.
        real(rk), intent(in) :: parameters(:)
        integer, intent(in), optional :: order(:) !! Nonnegative parametric derivative order; omitted means position.
        real(rk), allocatable :: xg(:), rows(:, :)

        rows = evaluate_points(self, reshape(parameters, [1, size(parameters)]), order, side)
        xg = reshape(rows, [size(rows)])
    end function evaluate_point

    !> Extract an exact isoparametric curve by fixing parameter direction `dir`.
    !! The remaining direction keeps its knots, degree, control ordering and wrapping.
    !! Rational controls are contracted homogeneously; no geometry is sampled.
    !! Interior knots use the right trace; an unwrapped upper endpoint uses the left trace.
    !! Source wrapping is applied, mapping the upper endpoint to the lower endpoint when enabled.
    !! Errors are returned on the curve, including an existing source diagnostic.
    !! Source geometry, parameters and samples remain unchanged.
    pure function slice(self, direction, parameter, wrap) result(curve)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: direction
        real(rk), intent(in) :: parameter
        logical, optional, intent(in) :: wrap
            !! Override wrapping in the fixed direction, e.g. false for a literal upper trace.
        logical :: apply_wrap
        type(nurbs_curve) :: curve
        real(rk), allocatable :: xc(:, :), wc(:), knot(:)

        call check_direction(self, direction, "slice", curve%err)
        if (.not. curve%err%ok) return
        apply_wrap = self%wrap_parameters(direction)
        if (present(wrap)) apply_wrap = wrap
        knot = self%knots(direction)
        call slice_control_net(self%controls, self%weights, self%control_counts, direction, knot, &
            self%polynomial_degree(direction), parameter, apply_wrap, xc, wc, curve%err)
        if (curve%err%ok) call curve%define(knots_u = self%knots(3 - direction), points = xc, weights = wc, &
            degree = self%polynomial_degree(3 - direction), wrap_parameters = self%wrap_parameters(3 - direction))
    end function slice

    !> Extract one exact element; optional polynomial extraction satisfies N=C*B.
    !! Element and support IDs use direction-1-fastest stored-control ordering.
    !! Bounds have shape [2,2]. The piece retains literal span coordinates,
    !! with clamped knots, right/left endpoint traces and disabled wrapping.
    !! An optional `diagnostic` leaves source diagnostics, geometry and caches untouched.
    pure subroutine bezier_element(self, ie, piece, c, ids, bounds, diagnostic)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: ie
        type(nurbs_surface), intent(out), optional :: piece
        real(rk), allocatable, intent(out), optional :: c(:, :), bounds(:, :)
        integer, allocatable, intent(out), optional :: ids(:)
        type(debug), intent(out), optional :: diagnostic

        call bezier_extract(self, ie, piece, c, ids, bounds, diagnostic)
    end subroutine bezier_element

    !> Share extraction between direct queries and a decomposition's precomputed span plan.
    pure subroutine bezier_extract(self, ie, piece, c, ids, bounds, err, spans)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: ie
        integer, intent(in), optional :: spans(:)
        type(nurbs_surface), intent(out), optional :: piece
        real(rk), allocatable, intent(out), optional :: c(:, :), bounds(:, :)
        integer, allocatable, intent(out), optional :: ids(:)
        type(debug), intent(out), optional :: err
        real(rk), allocatable :: xc(:, :), wc(:)
        integer, allocatable :: nodes(:)
        real(rk) :: limits(2, 2)
        integer :: p(2)
        type(debug) :: status

        call bezier_check(self, status, present(err))
        if (status%ok) then
            p = self%polynomial_degree
            call bezier_element_data(self%knots_u, self%control_counts, p, ie, self%controls, self%weights, &
                present(piece), xc, wc, nodes, limits, status, c = c, knot2 = self%knots_v, rational = self%rational, &
                spans = spans)
            if (status%ok .and. present(piece)) then
                call piece%define(knots_u = repelem(limits(:, 1), [p(1) + 1, p(1) + 1]), knots_v = repelem(limits(:, &
                    2), [p(2) + 1, p(2) + 1]), points = xc, weights = wc, degree = p)
                status = piece%err
            end if
        end if
        if (status%ok) then
            if (present(ids)) ids = nodes
            if (present(bounds)) bounds = limits
        else
            if (present(c)) then
                if (allocated(c)) deallocate(c)
                allocate(c(0, 0))
            end if
            if (present(ids)) allocate(ids(0))
            if (present(bounds)) allocate(bounds(0, 0))
        end if
        if (present(piece)) piece%err = status
        if (present(err)) err = status
    end subroutine bezier_extract

    !> Decompose all positive active spans in elements ordering, without source sampling.
    !! Failure returns an empty array. Request `diagnostic` for details.
    pure subroutine bezier_all(self, pieces, diagnostic)
        class(nurbs_surface), intent(in) :: self
        type(nurbs_surface), allocatable, intent(out) :: pieces(:)
        type(debug), intent(out), optional :: diagnostic
        type(debug) :: status
        integer, allocatable :: plan(:, :)
        integer :: ie, d, element, ne(2), selected(2)

        call bezier_check(self, status, present(diagnostic))
        if (status%ok) then
            plan = spline_span_plan(self%control_counts, self%polynomial_degree, self%knots_u, knot2 = self%knots_v)
            ne = count(plan > 0, dim = 1)
            allocate(pieces(product(ne)))
            do ie = 1, size(pieces)
                element = ie - 1
                do d = 1, 2
                    selected(d) = plan(mod(element, ne(d)) + 1, d)
                    element = element / ne(d)
                end do
                call bezier_extract(self, ie, pieces(ie), err = status, spans = selected)
                if (.not. status%ok) exit
            end do
        end if
        if (.not. status%ok) then
            if (allocated(pieces)) deallocate(pieces)
            allocate(pieces(0))
        end if
        if (present(diagnostic)) diagnostic = status
    end subroutine bezier_all

    !> Validate owned geometry presence independently of optional caller diagnostics.
    pure subroutine bezier_check(self, err, bypass)
        class(nurbs_surface), intent(in) :: self
        type(debug), intent(out) :: err
        logical, intent(in) :: bypass

        err = self%err
        if (bypass) call err%reset()
        if (.not. err%ok) return
        if (.not. allocated(self%controls) .or. .not. allocated(self%knots_u) .or. &
            .not. allocated(self%knots_v)) call invalid_spline(err, "bezier")
    end subroutine bezier_check

    !> Restrict one parameter to a literal interval inside its active domain.
    !! The selected direction is clamped on [a,b] without rescaling parameters;
    !! its wrapping is disabled and the other direction is unchanged. At a
    !! discontinuity, the lower endpoint takes the right trace and the upper
    !! endpoint the left trace. The result owns fresh geometry and diagnostics.
    pure function restrict(self, direction, a, b) result(patch)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: direction
        real(rk), intent(in) :: a, b
        type(nurbs_surface) :: patch
        real(rk), allocatable :: knot(:), knots(:), xc(:, :), wc(:)
        logical :: wrapping(2)

        call check_direction(self, direction, "restrict", patch%err)
        if (.not. patch%err%ok) return
        knot = self%knots(direction)
        call restrict_control_net(self%controls, self%weights, self%control_counts, direction, knot, &
            self%polynomial_degree(direction), a, b, knots, xc, wc, patch%err)
        if (.not. patch%err%ok) return
        wrapping = self%wrap_parameters
        wrapping(direction) = .false.
        call set_direction(patch, direction, knots, self%knots(3 - direction), xc, wc, self%polynomial_degree, wrapping)
    end function restrict

    !> Reverse one parameter while retaining the full knot vector and explicit weights.
    !! On smooth spans, Q(u)=S(lo+hi-u) in the selected direction. At a break,
    !! the new right trace is the old left trace; the endpoint traces are exchanged.
    !! Wrapping is preserved, including this choice of trace at a nonclosed seam.
    !! The result owns geometry only; source geometry and caches remain unchanged.
    pure function reverse(self, direction) result(patch)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: direction
        type(nurbs_surface) :: patch
        integer :: axes(2)

        call check_direction(self, direction, "reverse", patch%err)
        if (.not. patch%err%ok) return
        axes = [1, 2]
        axes(direction) = -direction
        call orient(self, axes, patch)
    end function reverse

    !> New axis d takes source axis abs(axes(d)); a negative entry reverses its original interval.
    pure function reparameterize_axes(self, axes) result(patch)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: axes(:)
        type(nurbs_surface) :: patch

        call check_direction(self, 1, "reparameterize", patch%err)
        if (patch%err%ok) call orient(self, axes, patch)
    end function reparameterize_axes

    pure subroutine orient(self, axes, patch)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: axes(:)
        type(nurbs_surface), intent(inout) :: patch
        integer :: source(2)

        call reorient_patch(self%control_counts, self%polynomial_degree, axes, self%knots_u, self%controls, &
            self%weights, patch%knots_u, patch%controls, patch%weights, patch%err, self%knots_v, patch%knots_v)
        if (.not. patch%err%ok) return
        source = abs(axes)
        patch%polynomial_degree = self%polynomial_degree(source)
        patch%control_counts = self%control_counts(source)
        patch%wrap_parameters = self%wrap_parameters(source)
        patch%rational = self%rational
    end subroutine orient

    !> Affinely map one active domain to a finite increasing interval, preserving exterior knots.
    !! Parameters retain their relative position; geometry, degree, control order,
    !! explicit weights and wrapping are preserved. Mapped derivatives scale by
    !! ((old_hi-old_lo)/(b-a))**order in the selected direction.
    pure function reparameterize_interval(self, direction, a, b) result(patch)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: direction
        real(rk), intent(in) :: a, b
        type(nurbs_surface) :: patch
        real(rk), allocatable :: knot(:), knots(:)

        call check_direction(self, direction, "reparameterize", patch%err)
        if (.not. patch%err%ok) return
        knot = self%knots(direction)
        call reparameterize_knots(knot, self%control_counts(direction), self%polynomial_degree(direction), a, b, &
            knots, patch%err, category = "forcad_surface")
        if (patch%err%ok) call set_direction(patch, direction, knots, self%knots(3 - direction), self%controls, &
            self%weights, self%polynomial_degree, self%wrap_parameters)
    end function reparameterize_interval

    !> Commit one changed knot vector; callers snapshot the unchanged vector before mutation.
    pure subroutine set_direction(self, dir, knot, other_knot, xc, wc, degree, wrapping)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in) :: dir, degree(2)
        real(rk), intent(in), contiguous :: knot(:), other_knot(:), xc(:, :)
        real(rk), allocatable, intent(in) :: wc(:)
        logical, intent(in) :: wrapping(2)

        if (dir == 1) then
            call self%define(knots_u = knot, knots_v = other_knot, points = xc, weights = wc, degree = degree, &
                wrap_parameters = wrapping)
        else
            call self%define(knots_u = other_knot, knots_v = knot, points = xc, weights = wc, degree = degree, &
                wrap_parameters = wrapping)
        end if
    end subroutine set_direction

    !> Split at a strictly interior parameter, retaining the original coordinates.
    !! Each output is a restriction with the appropriate one-sided boundary trace.
    !! Failure clears both outputs and reports the same diagnostic on each.
    pure subroutine split_patch(self, direction, parameter, left, right)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: direction
        real(rk), intent(in) :: parameter
        type(nurbs_surface), intent(out) :: left, right
        real(rk), allocatable :: knot(:)
        type(debug) :: failure

        call check_direction(self, direction, "split", left%err)
        if (left%err%ok) then
            knot = self%knots(direction)
            call check_interior_parameter(parameter, knot(self%polynomial_degree(direction) + 1), &
                knot(self%control_counts(direction) + 1), "split", left%err)
            if (left%err%ok) then
                left = self%restrict(direction, knot(self%polynomial_degree(direction) + 1), parameter)
                if (left%err%ok) right = self%restrict(direction, parameter, knot(self%control_counts(direction) + 1))
            end if
        end if
        if (left%err%ok .and. right%err%ok) return
        failure = left%err
        if (left%err%ok) failure = right%err
        call left%clear()
        call right%clear()
        left%err = failure
        right%err = failure
    end subroutine split_patch

    !> Inspect directional knot sizes without allocating getter copies.
    pure function knot_sizes(self) result(lengths)
        class(nurbs_surface), intent(in) :: self
        integer :: lengths(2)

        lengths = 0
        if (allocated(self%knots_u)) lengths(1) = size(self%knots_u)
        if (allocated(self%knots_v)) lengths(2) = size(self%knots_v)
    end function knot_sizes

    !> Validate source geometry and direction for geometry-only extraction results.
    pure subroutine check_direction(self, dir, location, err)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: dir
        character(len = *), intent(in) :: location
        type(debug), intent(out) :: err

        err = self%err
        if (.not. err%ok) return
        if (dir < 1 .or. dir > 2) then
            call invalid_knot_direction(err, location)
        else if (.not. self%is_valid()) then
            call invalid_spline(err, location)
        end if
    end subroutine check_direction

    !> Evaluate paired parameter rows without changing caches or diagnostics.
    !! Only the first two columns are used. A valid empty batch returns [0,ncoord];
    !! invalid parameters or missing geometry return [0,0]. Strided inputs are accepted.
    pure function evaluate_points(self, parameters, order, side) result(xg)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in), optional :: side(:) !! Trace per direction: -1 left, 0 default, +1 right.
        real(rk), intent(in) :: parameters(:, :)
        integer, intent(in), optional :: order(:) !! Nonnegative order; omitted means position.
        real(rk), allocatable :: xg(:, :)

        call surface_geometry_derivative(self, parameters, order, xg, side)
    end function evaluate_points

    !> Evaluate the Cartesian product of two parameter axes, with direction 1 varying fastest.
    pure function evaluate_grid(self, u, v, side) result(xg)
        class(nurbs_surface), intent(in) :: self
        real(rk), intent(in) :: u(:), v(:)
        integer, intent(in), optional :: side(:) !! Trace at interior knots in each direction.
        real(rk), allocatable :: xg(:, :)
        integer :: trace(2)

        if (.not. geometry_ready(self) .or. .not. valid_trace_side(side, 2)) then
            allocate(xg(0, 0))
            return
        end if
        if (.not. all(ieee_is_finite(u)) .or. .not. all(ieee_is_finite(v))) then
            allocate(xg(0, 0))
            return
        end if
        if (size(u) == 0 .or. size(v) == 0) then
            allocate(xg(0, size(self%controls, 2)))
            return
        end if
        if (size(u) > huge(1) / size(v)) then
            allocate(xg(0, 0))
            return
        end if
        trace = 0
        if (present(side)) trace = side(:2)
        if (self%is_rational()) then
            call grid_points(xg, self%weights)
        else
            call grid_points(xg)
        end if

    contains

        pure subroutine grid_points(points, weights)
            real(rk), intent(in), contiguous, optional :: weights(:)
            real(rk), allocatable, intent(out) :: points(:, :)
            real(rk), allocatable :: basis_u(:, :, :)
            integer, allocatable :: first_u(:)
            real(rk) :: basis_v(1, self%polynomial_degree(2) + 1), basis(product(self%polynomial_degree + 1))
            real(rk), parameter :: identity(1, 1) = 1.0_rk
            integer :: iu, iv, first_v, row

            allocate(first_u(size(u)), basis_u(1, self%polynomial_degree(1) + 1, size(u)))
            do iu = 1, size(u)
                call basis_bspline_der_all_active(u(iu), self%knots_u, self%control_counts(1), &
                    self%polynomial_degree(1), 0, first_u(iu), basis_u(:, :, iu), trace(1), self%wrap_parameters(1))
            end do
            allocate(points(size(u) * size(v), size(self%controls, 2)))
            do iv = 1, size(v)
                call basis_bspline_der_all_active(v(iv), self%knots_v, self%control_counts(2), &
                    self%polynomial_degree(2), 0, first_v, basis_v, trace(2), self%wrap_parameters(2))
                do iu = 1, size(u)
                    call tensor_basis_derivative_local(first_u(iu), self%control_counts(1), basis_u(:, :, iu), &
                        first_v, self%control_counts(2), basis_v, 1, 1, identity, basis, weights)
                    row = iu + (iv - 1) * size(u)
                    points(row, :) = point_from_basis([first_u(iu), first_v], self%polynomial_degree, &
                        self%control_counts(1), basis, self%controls)
                end do
            end do
        end subroutine grid_points
    end function evaluate_grid

    !> Evaluate patch geometry, optionally retaining a common binary exponent per derivative row.
    pure subroutine surface_geometry_derivative(patch, xt, order, xg, side, row_power)
        class(nurbs_surface), intent(in) :: patch
        real(rk), intent(in) :: xt(:, :)
        integer, optional, intent(in) :: order(:), side(:)
        real(rk), allocatable, intent(out) :: xg(:, :)
        integer, optional, allocatable, intent(out) :: row_power(:)
        integer :: selected(2)

        selected = 0
        if (present(order)) then
            selected = -1
            if (size(order) == 2) selected = order
        end if
        if (any(selected < 0) .or. .not. geometry_ready(patch) .or. size(xt, 2) < 2 .or. .not. valid_trace_side(side, &
            2)) then
            allocate(xg(0, 0))
            if (present(row_power)) allocate(row_power(0))
            return
        end if
        if (.not. all(ieee_is_finite(xt(:, 1:2)))) then
            allocate(xg(0, 0))
            if (present(row_power)) allocate(row_power(0))
            return
        end if
        if (any(selected > 0)) then
            call geometry_derivative(xt(:, 1), patch%control_counts, patch%polynomial_degree, patch%knots_u, &
                patch%controls, patch%weights, selected, patch%wrap_parameters, xg, knot2 = patch%knots_v, xt2 = xt(:, &
                2), side = side, row_power = row_power)
        else if (patch%is_rational()) then
            xg = evaluate_net(xt, patch%knots_u, patch%knots_v, patch%polynomial_degree, patch%control_counts, &
                xc = patch%controls, wrap_parameters = patch%wrap_parameters, wc = patch%weights, side = side)
        else
            xg = evaluate_net(xt, patch%knots_u, patch%knots_v, patch%polynomial_degree, patch%control_counts, &
                xc = patch%controls, wrap_parameters = patch%wrap_parameters, side = side)
        end if
        if (present(row_power) .and. all(selected == 0)) allocate(row_power(size(xg, 1)), source = 0)
    end subroutine surface_geometry_derivative

    !> Return an allocated copy of the flattened control net.
    !!
    !! The result has shape `[product(nc),ncoord]` and uses
    !! direction-1-fastest ordering. An active diagnostic or unset control net
    !! produces an allocated `[0,0]` result.
    pure function all_control_points(self) result(xc)
        class(nurbs_surface), intent(in) :: self
        real(rk), allocatable :: xc(:, :)

        call get_array(self%controls, xc, self%err%ok)
    end function all_control_points

    !> Return one control point from the flattened control net.
    !!
    !! `n` is the one-based, direction-1-fastest control index. An invalid
    !! index or unavailable control net produces an allocated empty result.
    pure function control_point(self, index) result(xc)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: index
        real(rk), allocatable :: xc(:)

        if (.not. self%err%ok .or. .not. allocated(self%controls)) then
            allocate(xc(0))
            return
        end if
        if (index < lbound(self%controls, 1) .or. index > ubound(self%controls, 1)) then
            allocate(xc(0))
            return
        end if

        xc = self%controls(index, :)
    end function control_point

    !> Return one Cartesian component of one flattened control point.
    !!
    !! The elemental query returns zero when `n` or `dir` is outside
    !! the stored control-net bounds, or when the object has an active
    !! diagnostic.
    pure elemental function control_coordinate(self, index, coordinate) result(xc)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: index
        integer, intent(in) :: coordinate
        real(rk) :: xc

        xc = 0.0_rk
        if (.not. self%err%ok .or. .not. allocated(self%controls)) return
        if (index < lbound(self%controls, 1) .or. index > ubound(self%controls, 1)) return
        if (coordinate < lbound(self%controls, 2) .or. coordinate > ubound(self%controls, 2)) return

        xc = self%controls(index, coordinate)
    end function control_coordinate

    !> Return an allocated copy of all cached physical samples.
    !!
    !! The result has shape `[product(ng),ncoord]` and direction 1 varies
    !! fastest. An active diagnostic or absent cache produces `[0,0]`.
    pure function all_sample_points(self) result(xg)
        class(nurbs_surface), intent(in) :: self
        real(rk), allocatable :: xg(:, :)

        call get_array(self%sample_points, xg, self%err%ok)
    end function all_sample_points

    !> Return one cached physical sample.
    !!
    !! `n` is the one-based flattened sample index. Invalid or unavailable
    !! data produces an allocated empty result.
    pure function sample_point(self, index) result(xg)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: index
        real(rk), allocatable :: xg(:)

        if (.not. self%err%ok .or. .not. allocated(self%sample_points)) then
            allocate(xg(0))
            return
        end if
        if (index < lbound(self%sample_points, 1) .or. index > ubound(self%sample_points, 1)) then
            allocate(xg(0))
            return
        end if

        xg = self%sample_points(index, :)
    end function sample_point

    !> Return one Cartesian component of one cached physical sample.
    !!
    !! The elemental query returns zero for an invalid sample or coordinate
    !! index and while the object has an active diagnostic.
    pure elemental function sample_coordinate(self, index, coordinate) result(xg)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: index
        integer, intent(in) :: coordinate
        real(rk) :: xg

        xg = 0.0_rk
        if (.not. self%err%ok .or. .not. allocated(self%sample_points)) return
        if (index < lbound(self%sample_points, 1) .or. index > ubound(self%sample_points, 1)) return
        if (coordinate < lbound(self%sample_points, 2) .or. coordinate > ubound(self%sample_points, 2)) return

        xg = self%sample_points(index, coordinate)
    end function sample_coordinate

    !> Return an allocated copy of the flattened control weights.
    !!
    !! The result has size `product(nc)`. Polynomial surfaces, unset
    !! weights, and active diagnostics produce an allocated empty result.
    pure function stored_weights(self) result(wc)
        class(nurbs_surface), intent(in) :: self
        real(rk), allocatable :: wc(:)

        call get_array(self%weights, wc, self%err%ok)
    end function stored_weights

    !> Return one flattened control weight.
    !!
    !! Implicit weights are one. Invalid indices, missing controls and
    !! active diagnostics return zero.
    pure elemental function effective_weight(self, index) result(weight)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: index
        real(rk) :: weight

        weight = 0.0_rk
        if (.not. self%err%ok .or. .not. allocated(self%controls)) return
        if (index < 1 .or. index > size(self%controls, 1)) return
        weight = 1.0_rk
        if (allocated(self%weights)) weight = self%weights(index)
    end function effective_weight

    pure elemental integer function coordinate_count(self) result(ncoord)
        class(nurbs_surface), intent(in) :: self
        ncoord = 0
        if (allocated(self%controls)) ncoord = size(self%controls, 2)
    end function coordinate_count

    pure elemental logical function has_samples(self)
        class(nurbs_surface), intent(in) :: self
        has_samples = allocated(self%sample_points)
    end function has_samples

    !> Return cached parameter samples in direction `dir`.
    !!
    !! Valid directions are 1 and 2. For a Cartesian cache created from
    !! directional vectors, the result contains the corresponding vector.
    !! A row-wise cache created by `to_nurbs`, an invalid direction, absent
    !! directional data, or an active diagnostic produces an allocated empty
    !! result.
    pure function parameters(self, direction) result(parameter)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: direction
        real(rk), allocatable :: parameter(:)

        select case (direction)
        case (1)
            call get_array(self%parameters_u, parameter, self%err%ok)
        case (2)
            call get_array(self%parameters_v, parameter, self%err%ok)
        case default
            allocate(parameter(0))
        end select
    end function parameters

    !> Return the two directional sample counts.
    !!
    !! A Cartesian cache reports its two directional counts. A row-wise cache
    !! reports `[npoint,1]`. The result is zero before sampling and while a
    !! diagnostic is active. The parameter grid is retained after control or
    !! weight edits, but counts remain zero until sample() regenerates geometry.
    pure function sample_count(self) result(ng)
        class(nurbs_surface), intent(in) :: self
        integer :: ng(2)

        ng = 0
        if (.not. self%err%ok .or. .not. allocated(self%sample_points)) return

        ng = self%sample_counts
    end function sample_count

    !> Infer one or both polynomial degrees from the stored spline dimensions.
    !!
    !! When a control count is known, direction \(d\) uses
    !! \(p_d=m_d-n_d-1\), where \(m_d\) is the knot-vector size and \(n_d\)
    !! is the number of control points. Otherwise the leading knot
    !! multiplicity is interpreted as \(p_d+1\). Optional `dir` restricts
    !! the update to direction 1 or 2.
    pure subroutine infer_degree(self, direction)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in), optional :: direction
        integer :: first, last, d, lengths(2), values(2)

        if (.not. self%err%ok) return
        first = 1
        last = 2
        if (present(direction)) then
            if (direction < 1 .or. direction > 2) then
                call invalid_knot_direction(self%err, "infer_degree")
                return
            end if
            first = direction
            last = direction
        end if
        lengths = knot_sizes(self)
        values = self%polynomial_degree
        do d = first, last
            if (lengths(d) == 0) then
                call missing_knots(self%err, "infer_degree")
                return
            end if
            if (self%control_counts(d) > 0) then
                values(d) = lengths(d) - self%control_counts(d) - 1
            else if (d == 1) then
                values(d) = compute_multiplicity(self%knots_u, self%knots_u(1)) - 1
            else
                values(d) = compute_multiplicity(self%knots_v, self%knots_v(1)) - 1
            end if
        end do
        self%polynomial_degree = values
    end subroutine infer_degree

    !> Return both polynomial degrees \([p,q]\).
    !!
    !! An active diagnostic produces zeros.
    pure function all_degrees(self) result(degree)
        class(nurbs_surface), intent(in) :: self
        integer :: degree(2)

        degree = 0
        if (.not. self%err%ok) return

        degree = self%polynomial_degree
    end function all_degrees

    !> Return the polynomial degree in one parameter direction.
    !!
    !! Valid directions are 1 and 2. Invalid input or an active diagnostic
    !! returns zero.
    pure elemental function axis_degree(self, direction) result(degree)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: direction
        integer :: degree

        degree = 0
        if (self%err%ok .and. direction >= 1 .and. direction <= size(self%polynomial_degree)) degree = &
            self%polynomial_degree(direction)
    end function axis_degree

    !> Return an allocated copy of one directional knot vector.
    !!
    !! Valid directions are 1 and 2. Invalid input, unavailable knots, or an
    !! active diagnostic produces an allocated empty result.
    pure function knot_vector(self, direction) result(knot)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: direction
        real(rk), allocatable :: knot(:)

        select case (direction)
        case (1)
            call get_array(self%knots_u, knot, self%err%ok)
        case (2)
            call get_array(self%knots_v, knot, self%err%ok)
        case default
            allocate(knot(0))
        end select
    end function knot_vector

    !> Return one knot from a selected parameter direction.
    !!
    !! The elemental query returns zero for an invalid direction or index,
    !! unavailable knots, or an active diagnostic.
    pure elemental function knot_value(self, direction, index) result(knot)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: direction
        integer, intent(in) :: index
        real(rk) :: knot

        knot = 0.0_rk
        if (.not. self%err%ok) return

        if (direction == 1) then
            if (allocated(self%knots_u)) then
                if (index >= 1 .and. index <= size(self%knots_u)) knot = self%knots_u(index)
            end if
        else if (direction == 2) then
            if (allocated(self%knots_v)) then
                if (index >= 1 .and. index <= size(self%knots_v)) knot = self%knots_v(index)
            end if
        end if
    end function knot_value

    !> Release all owned surface arrays and reset derived state.
    !!
    !! The diagnostic object is deliberately preserved so callers can inspect
    !! an error after cleanup.
    pure elemental subroutine clear(self)
        class(nurbs_surface), intent(inout) :: self
        if (allocated(self%controls)) deallocate(self%controls)
        if (allocated(self%sample_points)) deallocate(self%sample_points)
        if (allocated(self%weights)) deallocate(self%weights)
        if (allocated(self%parameters_u)) deallocate(self%parameters_u)
        if (allocated(self%parameters_v)) deallocate(self%parameters_v)
        if (allocated(self%parameter_grid)) deallocate(self%parameter_grid)
        if (allocated(self%knots_u)) deallocate(self%knots_u)
        if (allocated(self%knots_v)) deallocate(self%knots_v)
        if (allocated(self%mapped_cells)) deallocate(self%mapped_cells)
        self%control_counts = 0
        self%sample_counts = 0
        self%polynomial_degree = 0
        self%sample_bound = -1.0_rk
        self%rational = .false.
        self%wrap_parameters = .false.
    end subroutine clear

    !> Build structured quadrilateral connectivity for the control net.
    !!
    !! Optional `order=[p_1,p_2]` selects the visualization cell order;
    !! the default is bilinear. Numbering follows direction-1-fastest storage.
    pure function control_cells(self, order) result(elemconn)
        class(nurbs_surface), intent(in) :: self
        integer, allocatable :: elemconn(:, :)
        integer, intent(in), contiguous, optional :: order(:)

        if (.not. self%err%ok .or. .not. allocated(self%controls)) then
            allocate(elemconn(0, 0))
            return
        end if

        if (present(order)) then
            if (size(order) /= 2) then
                allocate(elemconn(0, 0))
                return
            end if
            elemconn = cells_c0(self%control_counts(1), self%control_counts(2), order(1), order(2))
        else
            elemconn = cells_c0(self%control_counts(1), self%control_counts(2), 1, 1)
        end if
    end function control_cells

    !> Build structured quadrilateral connectivity for cached geometry samples.
    !!
    !! Optional `order=[p_1,p_2]` selects the visualization cell order;
    !! the default is bilinear. Numbering follows direction-1-fastest storage.
    !! An absent physical sample cache returns allocated empty connectivity.
    !! For to_nurbs, the supplied one-based cells take precedence over structured order.
    pure function sample_cells(self, order) result(elemconn)
        class(nurbs_surface), intent(in) :: self
        integer, allocatable :: elemconn(:, :)
        integer, intent(in), contiguous, optional :: order(:)

        if (.not. self%err%ok .or. .not. allocated(self%sample_points)) then
            allocate(elemconn(0, 0))
            return
        end if

        if (allocated(self%mapped_cells)) then
            elemconn = self%mapped_cells
        else if (present(order)) then
            if (size(order) /= 2) then
                allocate(elemconn(0, 0))
                return
            end if
            elemconn = cells_c0(self%sample_counts(1), self%sample_counts(2), order(1), order(2))
        else
            elemconn = cells_c0(self%sample_counts(1), self%sample_counts(2), 1, 1)
        end if
    end function sample_cells

    !> Build quadrilateral connectivity for the active parameter-span grid.
    !!
    !! Grid vertices are the distinct active knots in both directions.
    !! Optional `order` selects cell order and defaults to `[1,1]`.
    pure function parameter_cells(self, order) result(elemconn)
        class(nurbs_surface), intent(in) :: self
        integer, allocatable :: elemconn(:, :)
        integer, intent(in), contiguous, optional :: order(:)

        if (.not. self%err%ok .or. .not. allocated(self%knots_u)) then
            allocate(elemconn(0, 0))
            return
        end if

        if (present(order)) then
            if (size(order) /= 2) then
                allocate(elemconn(0, 0))
                return
            end if
            elemconn = cells_c0(active_span_count(self%knots_u, self%control_counts(1), self%polynomial_degree(1)) + &
                1, active_span_count(self%knots_v, self%control_counts(2), self%polynomial_degree(2)) + 1, order(1), order(2))
        else
            elemconn = cells_c0(active_span_count(self%knots_u, self%control_counts(1), self%polynomial_degree(1)) + &
                1, active_span_count(self%knots_v, self%control_counts(2), self%polynomial_degree(2)) + 1, 1, 1)
        end if
    end function parameter_cells

    !> Export the control net as legacy VTK quadrilateral cells.
    !!
    !! The control grid uses bilinear connectivity. Optional `point_data` is
    !! point-associated data with matching `field_names`. `encoding`
    !! is forwarded to the VTK writer.
    impure subroutine export_controls(self, filename, point_data, field_names, encoding)
        class(nurbs_surface), intent(inout) :: self
        character(len = *), intent(in) :: filename
        real(rk), intent(in), contiguous, optional :: point_data(:, :)
        character(len = *), intent(in), contiguous, optional :: field_names(:)
        character(len = *), intent(in), optional :: encoding
        integer, allocatable :: elemconn(:, :)

        if (.not. self%err%ok) return

        if (.not. allocated(self%controls)) then
            call missing_controls(self%err, "export_controls")
            return
        end if

        elemconn = self%control_cells()

        call write_vtk(filename = filename, points = self%controls, elemconn = elemconn, vtkcelltype = 9, &
            point_data = point_data, field_names = field_names, encoding = encoding, err = self%err)
    end subroutine export_controls

    !> Export cached physical samples as legacy VTK quadrilateral cells.
    !!
    !! Call [[nurbs_surface:sample]] before this operation. Stored visualization
    !! connectivity is used when available; otherwise bilinear connectivity is
    !! generated.
    impure subroutine export_samples(self, filename, point_data, field_names, encoding)
        class(nurbs_surface), intent(inout) :: self
        character(len = *), intent(in) :: filename
        real(rk), intent(in), contiguous, optional :: point_data(:, :)
        character(len = *), intent(in), contiguous, optional :: field_names(:)
        character(len = *), intent(in), optional :: encoding
        integer, allocatable :: elemconn(:, :)

        if (.not. self%err%ok) return

        if (.not. allocated(self%sample_points)) then
            call missing_samples(self%err)
            return
        end if

        elemconn = self%sample_cells()

        call write_vtk(filename = filename, points = self%sample_points, elemconn = elemconn, vtkcelltype = 9, &
            point_data = point_data, field_names = field_names, encoding = encoding, err = self%err)
    end subroutine export_samples

    !> Export the active tensor-product parameter grid in parameter space.
    !!
    !! Vertices are pairs of distinct active knots and quadrilateral cells span
    !! adjacent values. The written coordinates are \((u,v)\), not physical
    !! surface points.
    impure subroutine export_parameters(self, filename, point_data, field_names, encoding, err)
        type(debug), optional, intent(out) :: err
        class(nurbs_surface), intent(in) :: self
        character(len = *), intent(in) :: filename
        real(rk), intent(in), contiguous, optional :: point_data(:, :)
        character(len = *), intent(in), contiguous, optional :: field_names(:)
        character(len = *), intent(in), optional :: encoding
        integer, allocatable :: elemconn(:, :)
        real(rk), allocatable :: xth(:, :), xth1(:), xth2(:)

        if (.not. self%err%ok) then
            if (present(err)) err = self%err
            return
        end if
        ! A parameter grid is defined by the knots, even before controls are fitted.
        if (.not. allocated(self%knots_u) .or. .not. allocated(self%knots_v)) then
            if (present(err)) call missing_knots(err, "export_parameters")
            return
        end if

        elemconn = self%parameter_cells()
        xth1 = active_knots(self%knots_u, self%control_counts(1), self%polynomial_degree(1))
        xth2 = active_knots(self%knots_v, self%control_counts(2), self%polynomial_degree(2))
        call ndgrid(xth1, xth2, xth)

        call write_vtk(filename = filename, points = xth, elemconn = elemconn, vtkcelltype = 9, &
            point_data = point_data, field_names = field_names, encoding = encoding, err = err)
    end subroutine export_parameters

    !> Export active isoparametric grid lines embedded in physical space.
    !!
    !! Every distinct active knot in one direction defines a line sampled over
    !! all active spans of the other direction. Optional `res` sets the
    !! minimum number of points per span and defaults to 10.
    impure subroutine export_mapped_parameters(self, filename, res, encoding)
        class(nurbs_surface), intent(inout) :: self
        character(len = *), intent(in) :: filename
        integer, intent(in), optional :: res
        character(len = *), intent(in), optional :: encoding

        real(rk), allocatable :: xg_all(:, :)
        integer, allocatable :: elemconn(:, :)

        call self%map_parameters(xg = xg_all, elemconn = elemconn, res = res)
        if (.not. self%err%ok) return

        call write_vtk(filename = filename, points = xg_all, elemconn = elemconn, vtkcelltype = 4, &
            encoding = encoding, err = self%err)
    end subroutine export_mapped_parameters

    !> Build active isoparametric grid lines embedded in physical space.
    !!
    !! The returned rows of `elemConn` are VTK polyline connectivities into
    !! `Xg`. No file is written.
    impure subroutine map_parameters(self, xg, elemconn, res)
        class(nurbs_surface), intent(inout) :: self
        real(rk), allocatable, intent(out) :: xg(:, :)
        integer, allocatable, intent(out) :: elemconn(:, :)
        integer, intent(in), optional :: res
        real(rk), allocatable :: xt_all(:, :)

        if (.not. self%err%ok) return
        if (.not. allocated(self%controls)) then
            call missing_controls(self%err, "map_parameters")
            return
        end if
        if (.not. allocated(self%knots_u) .or. .not. allocated(self%knots_v)) then
            call missing_knots(self%err, "map_parameters")
            return
        end if
        if (size(self%controls, 2) < 2 .or. size(self%controls, 2) > 3) then
            call invalid_grid_embedding(self%err, "map_parameters")
            return
        end if
        if (.not. self%is_valid()) then
            call invalid_spline(self%err, "map_parameters")
            return
        end if
        call isoparametric_grid(self%knots_u, self%knots_v, self%control_counts, self%polynomial_degree, xt_all, &
            elemconn, res)
        xg = self%evaluate(xt_all)
    end subroutine map_parameters

    !> Export the current surface as IGES entity 128.
    !!
    !! Both knot vectors, degrees, control-net ordering, weights, and active
    !! parameter ranges are transferred to a Rational B-Spline Surface entity.
    !! One- and two-dimensional embeddings are padded with zero coordinates;
    !! for embeddings above three dimensions, only the first three coordinates
    !! are written because entity 128 stores three Cartesian coordinates.
    !! Closed and periodic properties are classified independently of parameter
    !! wrapping. A direction is closed only when its two boundary traces agree
    !! throughout every positive tangential knot span. On each span, the
    !! comparison uses \(2p_t+1\) interior points: after clearing the positive
    !! rational denominators, each coordinate difference has degree at most
    !! \(2p_t\), so these values determine equality of the two trace pieces.
    !! A direction is periodic only when it is closed and its final \(p\)
    !! control layers repeat the first \(p\) layers while its knot sequence
    !! repeats after \(n_c-p\) intervals. Rational periodicity also requires
    !! repeated weights. The polynomial/rational property follows
    !! [[nurbs_surface:is_rational]], including its roundoff-scale uniform-weight
    !! classification.
    !!
    !! The routine requires initialized surface data. File-system and writer
    !! failures are delegated to `forIGES` and are not converted to
    !! [[nurbs_surface:err]].
    !!
    !! **Format reference:** U.S. National Bureau of Standards, *Initial
    !! Graphics Exchange Specification (IGES), Version 4.0*, NBSIR 88-3813
    !! (1988), Rational B-Spline Surface Entity 128.
    !! [NIST publication](https://nvlpubs.nist.gov/nistpubs/Legacy/IR/nbsir88-3813.pdf).
    impure subroutine export_iges(self, filename)
        use foriges, only: gsection_t, dentry_t, entity128_t, delist_t, pelist_t, makessection, makegsection, &
            makedpsections, wp

        class(nurbs_surface), intent(inout) :: self
            !! Valid initialized surface. Existing diagnostic errors suppress export.
        character(len = *), intent(in) :: filename
            !! Nonempty destination path for the IGES text file.

        type(gsection_t) :: g
        type(dentry_t) :: d
        type(entity128_t) :: surf128
        type(delist_t), target :: dlist
        type(pelist_t), target :: plist
        character(80), allocatable :: ssection(:), gsection(:), dsection(:), psection(:), ssec_out(:)
        real(wp), allocatable :: x(:, :), y(:, :), z(:, :), w(:, :), s(:), t(:)
        integer :: i, j, idx, dimension_count, dim_export
        integer :: sample, span, sample_count
        integer :: k1, k2, m1, m2, n1, n2, prop3
        real(wp) :: u(0:1), v(0:1)
        real(rk), allocatable :: xg_start(:), xg_end(:)
        real(rk) :: limits(2, 2), xt_boundary(2)
        real(rk) :: geometry_tol
        real(rk) :: span_midpoint, span_radius
        logical :: closed(2), periodic(2)

        if (.not. self%err%ok) return
        if (len_trim(filename) == 0) then
            call missing_filename(self%err, "export_iges")
            return
        end if
        if (.not. self%is_valid()) then
            call invalid_spline(self%err, "export_iges")
            return
        end if

        ! Parameters consistent with the IGES definition
        k1 = self%control_counts(1) - 1
        k2 = self%control_counts(2) - 1
        m1 = self%polynomial_degree(1)
        m2 = self%polynomial_degree(2)
        dimension_count = size(self%controls, 2)
        dim_export = min(dimension_count, 3)

        ! Compute required N1 and N2 based on IGES standard
        n1 = 1 + k1 - m1
        n2 = 1 + k2 - m2

        allocate(s(-m1:k1 + 1), t(-m2:k2 + 1))
        allocate(x(0:k1, 0:k2), y(0:k1, 0:k2), z(0:k1, 0:k2), w(0:k1, 0:k2))

        ! Copy knots explicitly, matching IGES indexing exactly
        do i = -m1, k1 + 1
            s(i) = real(self%knots_u(i + m1 + 1), kind = wp)
        end do

        do i = -m2, k2 + 1
            t(i) = real(self%knots_v(i + m2 + 1), kind = wp)
        end do

        ! Correctly map control points and weights
        x = real(0.0_rk, kind = wp)
        y = real(0.0_rk, kind = wp)
        z = real(0.0_rk, kind = wp)
        if (self%is_rational()) then
            do j = 0, k2
                do i = 0, k1
                    idx = j * self%control_counts(1) + i + 1
                    if (dimension_count >= 1) x(i, j) = real(self%controls(idx, 1), kind = wp)
                    if (dimension_count >= 2) y(i, j) = real(self%controls(idx, 2), kind = wp)
                    if (dimension_count >= 3) z(i, j) = real(self%controls(idx, 3), kind = wp)
                    w(i, j) = real(self%weights(idx), kind = wp)
                end do
            end do
            prop3 = 0
        else
            do j = 0, k2
                do i = 0, k1
                    idx = j * self%control_counts(1) + i + 1
                    if (dimension_count >= 1) x(i, j) = real(self%controls(idx, 1), kind = wp)
                    if (dimension_count >= 2) y(i, j) = real(self%controls(idx, 2), kind = wp)
                    if (dimension_count >= 3) z(i, j) = real(self%controls(idx, 3), kind = wp)
                    w(i, j) = real(1.0_rk, kind = wp)
                end do
            end do
            prop3 = 1
        end if

        limits(1, :) = [knot_start(self%knots_u, self%control_counts(1), self%polynomial_degree(1)), &
            knot_end(self%knots_u, self%control_counts(1), self%polynomial_degree(1))]
        limits(2, :) = [knot_start(self%knots_v, self%control_counts(2), self%polynomial_degree(2)), &
            knot_end(self%knots_v, self%control_counts(2), self%polynomial_degree(2))]
        u = real(limits(1, :), kind = wp)
        v = real(limits(2, :), kind = wp)

        allocate(xg_start(dimension_count), xg_end(dimension_count))
        geometry_tol = 64.0_rk * real(m1 + 1, rk) * real(m2 + 1, rk) * epsilon(1.0_rk) * max(1.0_rk, &
            maxval(abs(self%controls(:, 1:dim_export))))
        closed = .true.

        sample_count = 2 * m2 + 1
        do span = m2 + 1, self%control_counts(2)
            if (self%knots_v(span + 1) <= self%knots_v(span)) cycle
            span_midpoint = 0.5_rk * (self%knots_v(span) + self%knots_v(span + 1))
            span_radius = 0.5_rk * (self%knots_v(span + 1) - self%knots_v(span))
            do sample = 1, sample_count
                xt_boundary = [limits(1, 1), span_midpoint + span_radius * cos(real(2 * sample - 1, &
                    rk) * pi / real(2 * sample_count, rk))]
                if (prop3 == 0) then
                    xg_start = evaluate_net(xt_boundary, self%knots_u, self%knots_v, self%polynomial_degree, &
                        self%control_counts, self%controls, wc = self%weights)
                else
                    xg_start = evaluate_net(xt_boundary, self%knots_u, self%knots_v, self%polynomial_degree, &
                        self%control_counts, self%controls)
                end if
                xt_boundary(1) = limits(1, 2)
                if (prop3 == 0) then
                    xg_end = evaluate_net(xt_boundary, self%knots_u, self%knots_v, self%polynomial_degree, &
                        self%control_counts, self%controls, wc = self%weights)
                else
                    xg_end = evaluate_net(xt_boundary, self%knots_u, self%knots_v, self%polynomial_degree, &
                        self%control_counts, self%controls)
                end if
                if (any(abs(xg_start(1:dim_export) - xg_end(1:dim_export)) > geometry_tol)) then
                    closed(1) = .false.
                    exit
                end if
            end do
            if (.not. closed(1)) exit
        end do

        sample_count = 2 * m1 + 1
        do span = m1 + 1, self%control_counts(1)
            if (self%knots_u(span + 1) <= self%knots_u(span)) cycle
            span_midpoint = 0.5_rk * (self%knots_u(span) + self%knots_u(span + 1))
            span_radius = 0.5_rk * (self%knots_u(span + 1) - self%knots_u(span))
            do sample = 1, sample_count
                xt_boundary = [span_midpoint + span_radius * cos(real(2 * sample - 1, rk) * pi / real(2 * &
                    sample_count, rk)), limits(2, 1)]
                if (prop3 == 0) then
                    xg_start = evaluate_net(xt_boundary, self%knots_u, self%knots_v, self%polynomial_degree, &
                        self%control_counts, self%controls, wc = self%weights)
                else
                    xg_start = evaluate_net(xt_boundary, self%knots_u, self%knots_v, self%polynomial_degree, &
                        self%control_counts, self%controls)
                end if
                xt_boundary(2) = limits(2, 2)
                if (prop3 == 0) then
                    xg_end = evaluate_net(xt_boundary, self%knots_u, self%knots_v, self%polynomial_degree, &
                        self%control_counts, self%controls, wc = self%weights)
                else
                    xg_end = evaluate_net(xt_boundary, self%knots_u, self%knots_v, self%polynomial_degree, &
                        self%control_counts, self%controls)
                end if
                if (any(abs(xg_start(1:dim_export) - xg_end(1:dim_export)) > geometry_tol)) then
                    closed(2) = .false.
                    exit
                end if
            end do
            if (.not. closed(2)) exit
        end do

        if (prop3 == 0) then
            periodic(1) = closed(1) .and. periodic_topology(self%knots_u, self%polynomial_degree(1), self%controls, &
                self%weights, self%control_counts, 1)
            periodic(2) = closed(2) .and. periodic_topology(self%knots_v, self%polynomial_degree(2), self%controls, &
                self%weights, self%control_counts, 2)
        else
            periodic(1) = closed(1) .and. periodic_topology(self%knots_u, self%polynomial_degree(1), self%controls, &
                nc = self%control_counts, dir = 1)
            periodic(2) = closed(2) .and. periodic_topology(self%knots_v, self%polynomial_degree(2), self%controls, &
                nc = self%control_counts, dir = 2)
        end if

        ! Initialize IGES entity 128 (Rational B-spline Surface).
        surf128%entity_type = 128
        surf128%dep = 1
        surf128%form = 0
        surf128%k1 = k1
        surf128%k2 = k2
        surf128%m1 = m1
        surf128%m2 = m2
        surf128%prop1 = merge(1, 0, closed(1))
        surf128%prop2 = merge(1, 0, closed(2))
        surf128%prop3 = prop3
        surf128%prop4 = merge(1, 0, periodic(1))
        surf128%prop5 = merge(1, 0, periodic(2))
        allocate(surf128%s(lbound(s, 1):ubound(s, 1)))
        allocate(surf128%t(lbound(t, 1):ubound(t, 1)))
        allocate(surf128%w(0:k1, 0:k2), surf128%x(0:k1, 0:k2), surf128%y(0:k1, 0:k2), surf128%z(0:k1, 0:k2))
        surf128%s = s
        surf128%t = t
        surf128%w = w
        surf128%x = x
        surf128%y = y
        surf128%z = z
        surf128%u = u
        surf128%v = v

        ! Directory entry
        call d%init(entity_type = 128, param_data = 1, transformation_matrix = 0, form_number = 0)

        ! Create entity and directory lists
        call dlist%init()
        call plist%init()
        call dlist%append(d)
        call plist%append(surf128)

        ! Global section initialization
        call g%init(filename = filename(scan(filename, "/" // achar(92), back = .true.) + 1:))

        ! S-section description
        allocate(ssection(1))
        ssection(1) = "ForCAD"

        ! Create IGES sections
        call makessection(ssection, ssec_out)
        call makegsection(g, gsection)
        call makedpsections(dlist, plist, dsection, psection)

        ! Write IGES file
        call save_iges_sections(filename, ssec_out, gsection, dsection, psection, self%err)

        ! Cleanup
        call dlist%delete()
        call plist%delete()
    end subroutine export_iges

    !> Replace the interior knot values, keeping repeated groups and the active domain intact.
    pure subroutine set_knots(self, direction, knots, changed)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in) :: direction
        real(rk), intent(in) :: knots(:)
        logical, optional, intent(out) :: changed
        logical :: edited

        if (present(changed)) changed = .false.
        if (.not. self%err%ok) return
        select case (direction)
        case (1)
            call update_knot_values(self%knots_u, self%control_counts(direction), self%polynomial_degree(direction), &
                knots, edited, self%err)
        case (2)
            call update_knot_values(self%knots_v, self%control_counts(direction), self%polynomial_degree(direction), &
                knots, edited, self%err)
        case default
            call invalid_knot_direction(self%err)
            return
        end select
        if (edited) call invalidate_samples(self)
        if (present(changed)) changed = edited
    end subroutine set_knots

    !> Keep the parameter grid and its optional mapped cells for resampling.
    pure subroutine invalidate_samples(self)
        class(nurbs_surface), intent(inout) :: self

        if (allocated(self%sample_points)) deallocate(self%sample_points)
        self%sample_bound = -1.0_rk
    end subroutine invalidate_samples

    !> Replace one finite control coordinate; index and coordinate are one-based.
    !! After a change, call sample() to refresh samples on the retained grid.
    pure subroutine set_control_coordinate(self, value, index, coordinate, changed)
        class(nurbs_surface), intent(inout) :: self
        real(rk), intent(in) :: value
        integer, intent(in) :: index, coordinate
        logical, optional, intent(out) :: changed !! True only if the stored values changed.
        logical :: edited

        call edit_coordinate(self%controls, value, index, coordinate, edited, self%err)
        if (edited) call invalidate_samples(self)
        if (present(changed)) changed = edited
    end subroutine set_control_coordinate

    !> Atomically replace a finite control net of the same shape.
    !! A change clears physical samples and retains knots and control connectivity.
    !! sample() reuses the retained parameter grid.
    !! Set spatial=.true. to replace one- or two-coordinate controls with XYZ.
    pure subroutine replace_controls(self, points, spatial, changed)
        class(nurbs_surface), intent(inout) :: self
        real(rk), intent(in) :: points(:, :)
        logical, optional, intent(in) :: spatial
        logical, optional, intent(out) :: changed !! True only if the stored values changed.
        logical :: edited

        call edit_coordinates(self%controls, points, spatial, edited, self%err)
        if (edited) call invalidate_samples(self)
        if (present(changed)) changed = edited
    end subroutine replace_controls

    !> Replace one positive weight; polynomial surfaces initially have unit weights.
    !! After a change, call sample() to refresh samples on the retained grid.
    pure subroutine set_weight(self, value, index, changed)
        class(nurbs_surface), intent(inout) :: self
        real(rk), intent(in) :: value
        integer, intent(in) :: index
        logical, optional, intent(out) :: changed !! True only if the stored values changed.
        logical :: edited

        call edit_weight(self%weights, product(self%control_counts), value, index, self%rational, edited, self%err)
        if (edited) call invalidate_samples(self)
        if (present(changed)) changed = edited
    end subroutine set_weight

    !> Atomically replace all positive weights at fixed control counts.
    !! After a change, call sample() to refresh samples on the retained grid.
    pure subroutine replace_weights(self, weights, changed)
        class(nurbs_surface), intent(inout) :: self
        real(rk), intent(in) :: weights(:)
        logical, optional, intent(out) :: changed !! True only if the stored values changed.
        logical :: edited

        call edit_weights(self%weights, product(self%control_counts), weights, self%rational, edited, self%err)
        if (edited) call invalidate_samples(self)
        if (present(changed)) changed = edited
    end subroutine replace_weights

    !> Return multiplicities of the distinct knots in one direction.
    !!
    !! Result entries correspond, in nondecreasing order, to the unique values
    !! in the complete selected knot vector. Invalid input or unavailable state
    !! produces an allocated empty result.
    pure function multiplicity(self, direction) result(m)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: direction
        integer, allocatable :: m(:)

        if (self%err%ok) then
            if (direction == 1 .and. allocated(self%knots_u)) m = compute_multiplicity(self%knots_u)
            if (direction == 2 .and. allocated(self%knots_v)) m = compute_multiplicity(self%knots_v)
        end if
        if (.not. allocated(m)) allocate(m(0))
    end function multiplicity

    !> Return \(p_d-s_i\) at every distinct stored directional knot.
    !!
    !! For degree \(p_d\) and knot multiplicity \(s_i\), entry \(i\) is
    !! \(c_i=p_d-s_i\). At interior active knots this is guaranteed spline-space
    !! continuity; a particular surface can be smoother. Endpoint entries and
    !! entries outside the active interval describe representation multiplicity,
    !! not continuity between two active spans.
    pure function continuity(self, direction) result(c)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: direction
        integer, allocatable :: c(:)

        c = self%multiplicity(direction)
        c = self%degree(direction) - c
    end function continuity

    !> Infer one or both directional control counts from knots and degree.
    !!
    !! Each selected direction uses \(n_d=m_d-p_d-1\), where \(m_d\) is the
    !! knot-vector size. Optional `dir` must be 1 or 2.
    pure subroutine infer_control_count(self, direction)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in), optional :: direction
        integer :: first, last, d, lengths(2), values(2)

        if (.not. self%err%ok) return
        first = 1
        last = 2
        if (present(direction)) then
            if (direction < 1 .or. direction > 2) then
                call invalid_knot_direction(self%err, "infer_control_count")
                return
            end if
            first = direction
            last = direction
        end if
        lengths = knot_sizes(self)
        values = self%control_counts
        do d = first, last
            if (lengths(d) == 0) then
                call missing_knots(self%err, "infer_control_count")
                return
            end if
            values(d) = lengths(d) - self%polynomial_degree(d) - 1
        end do
        self%control_counts = values
    end subroutine infer_control_count

    !> Return control-point counts \([n_1,n_2]\).
    !!
    !! An active diagnostic produces zeros.
    pure function all_control_counts(self) result(nc)
        class(nurbs_surface), intent(in) :: self
        integer :: nc(2)

        nc = 0
        if (.not. self%err%ok) return

        nc = self%control_counts
    end function all_control_counts

    !> Return the control-point count in one direction.
    !!
    !! Invalid input, unavailable knots, or an active diagnostic returns zero.
    pure elemental function axis_control_count(self, direction) result(nc)
        class(nurbs_surface), intent(in) :: self
        integer, intent(in) :: direction
        integer :: nc

        nc = 0
        if (.not. self%err%ok) return

        if (direction == 1) then

            if (allocated(self%knots_u)) nc = self%control_counts(1)

        else if (direction == 2) then

            if (allocated(self%knots_v)) nc = self%control_counts(2)
        end if
    end function axis_control_count

    !> Validate the state required by all surface derivative evaluators.
    pure subroutine check_derivative_state(self, location, valid, side)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in), optional :: side(:)
        character(len = *), intent(in) :: location
        logical, intent(out) :: valid

        valid = .false.
        if (.not. self%err%ok) return
        if (.not. valid_trace_side(side, 2)) then
            call invalid_trace(self%err, location)
            return
        end if
        if (.not. allocated(self%knots_u) .or. .not. allocated(self%knots_v)) then
            call missing_knots(self%err, location)
            return
        end if
        valid = all(self%polynomial_degree >= 0) .and. all(self%control_counts > self%polynomial_degree) .and. &
            size(self%knots_u) == self%control_counts(1) + self%polynomial_degree(1) + 1 .and. &
            size(self%knots_v) == self%control_counts(2) + self%polynomial_degree(2) + 1
        if (valid .and. allocated(self%weights)) then
            valid = size(self%weights) == product(self%control_counts)
        end if
        if (.not. valid) then
            call invalid_spline(self%err, location)
        end if
    end subroutine check_derivative_state

    !> Validate stored basis state and the two active scalar parameter entries.
    pure subroutine check_scalar_query(self, xt, location, valid, side)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in), optional :: side(:)
        real(rk), intent(in) :: xt(:)
        character(len = *), intent(in) :: location
        logical, intent(out) :: valid

        call check_derivative_state(self, location, valid, side)
        if (.not. valid) return
        if (size(xt) < 2) then
            call query_dimension_error(self%err, location)
        else if (.not. all(ieee_is_finite(xt(1:2)))) then
            call nonfinite_query(self%err, location)
        end if
        valid = self%err%ok
    end subroutine check_scalar_query

    !> Select paired cached rows or a directional grid without changing samples.
    pure subroutine prepare_surface_query(self, location, parameters, query_ng, valid, counts, xt1, xt2, side)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in), optional :: side(:)
        character(len = *), intent(in) :: location
        real(rk), allocatable, intent(out) :: parameters(:, :)
        integer, intent(out) :: query_ng(2)
        logical, intent(out) :: valid
        integer, intent(in), optional :: counts(2)
        real(rk), intent(in), optional :: xt1(:), xt2(:)
        real(rk), allocatable :: axis1(:), axis2(:)
        logical :: valid1, valid2

        query_ng = 0
        call check_derivative_state(self, location, valid, side)
        if (.not. valid) return
        if (.not. present(counts) .and. .not. present(xt1) .and. .not. present(xt2) .and. &
            allocated(self%parameter_grid)) then
            parameters = self%parameter_grid
            query_ng = self%sample_counts
            return
        end if
        if (present(counts)) then
            call query_parameter_axis(self%knots_u, self%control_counts(1), self%polynomial_degree(1), &
                self%parameters_u, axis1, valid1, counts(1), xt1)
            call query_parameter_axis(self%knots_v, self%control_counts(2), self%polynomial_degree(2), &
                self%parameters_v, axis2, valid2, counts(2), xt2)
        else
            call query_parameter_axis(self%knots_u, self%control_counts(1), self%polynomial_degree(1), &
                self%parameters_u, axis1, valid1, explicit = xt1)
            call query_parameter_axis(self%knots_v, self%control_counts(2), self%polynomial_degree(2), &
                self%parameters_v, axis2, valid2, explicit = xt2)
        end if
        valid = valid1 .and. valid2
        if (.not. valid) then
            call invalid_query_grid(self%err, location)
            return
        end if
        query_ng = [size(axis1), size(axis2)]
        call ndgrid(axis1, axis2, parameters)
    end subroutine prepare_surface_query

    !> Evaluate one arbitrary mixed surface basis derivative on its local support.
    pure subroutine evaluate_basis_order(self, xt, order, values, side, first_active, elem)
        class(nurbs_surface), intent(in) :: self
        real(rk), intent(in) :: xt(:)
        integer, intent(in) :: order(:)
        real(rk), intent(out) :: values(:)
        integer, intent(in), optional :: side(:)
        integer, intent(out), optional :: first_active(:)
        integer, contiguous, intent(in), optional :: elem(:)

        call tensor_basis_derivative_at(xt, self%control_counts, self%polynomial_degree, self%knots_u, order, &
            self%wrap_parameters, values, first_active, elem, self%weights, knot2 = self%knots_v, side = side, &
            rational = self%rational)
    end subroutine evaluate_basis_order

    !> Compute active mixed derivatives on an explicit surface parameter grid.
    !! Grid points use
    !! \(g=i_1+(i_2-1)\operatorname{size}(Xt1)\). For local offsets
    !! \(a_d=0,\ldots,p_d\), define
    !!
    !! \[
    !! \ell=1+a_1+(p_1+1)a_2,\qquad
    !! A=(f_2+a_2-1)n_{c,1}+f_1+a_1,
    !! \]
    !!
    !! where \(f_d=\mathtt{first\_active(d,g)}\). Then
    !! `Dgc(ell,g)` is
    !! \(\partial^{k_1+k_2}R_A/(\partial u^{k_1}\partial v^{k_2})\)
    !! for `order=[k1,k2]`. Wrapping is applied directionally. If an unwrapped
    !! coordinate is outside its active interval, the derivative column is zero
    !! and the corresponding first-active index is 1.
    pure subroutine derivative_order_active_batch(self, u, v, order, first_active, dgc, side)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in), optional :: side(:) !! Trace per direction: -1 left, 0 default, +1 right.
        real(rk), intent(in), contiguous :: u(:), v(:)
            !! Finite directional parameter vectors defining a Cartesian grid.
        integer, intent(in) :: order(2)
            !! Nonnegative mixed-derivative orders `[du,dv]`.
        integer, allocatable, intent(out) :: first_active(:, :)
            !! First active control-point indices `[2,npoint]`.
        real(rk), allocatable, intent(out) :: dgc(:, :)
            !! Local derivatives `[product(degree+1),size(u)*size(v)]`.
#if defined(__NVCOMPILER_STDPAR_GPU)
        integer :: point2, point1
#endif
        logical :: valid

        call check_derivative_state(self, "derivative_order_active", valid, side)
        if (.not. valid) then
            allocate(first_active(0, 0))
            allocate(dgc(0, 0))
            return
        end if
        if (any(order < 0)) then
            call negative_order(self%err, "derivative_order_active")
        else if (.not. all(ieee_is_finite(u)) .or. .not. all(ieee_is_finite(v))) then
            call nonfinite_query(self%err, "derivative_order_active")
        end if
        if (.not. self%err%ok) then
            allocate(first_active(0, 0))
            allocate(dgc(0, 0))
            return
        end if

        allocate(dgc(product(self%polynomial_degree + 1), size(u) * size(v)), source = 0.0_rk)
        allocate(first_active(2, size(u) * size(v)), source = 0)
#if defined(__NVCOMPILER_STDPAR_GPU)
        do point2 = 1, size(v)
            do point1 = 1, size(u)
                call evaluate_basis_order(self, [u(point1), v(point2)], order, dgc(:, point1 + (point2 - 1) * &
                    size(u)), side, first_active = first_active(:, point1 + (point2 - 1) * size(u)))
            end do
        end do
#else
        do concurrent (integer :: point2 = 1:size(v), point1 = 1:size(u))
            call evaluate_basis_order(self, [u(point1), v(point2)], order, dgc(:, point1 + (point2 - 1) * size(u)), &
                side, first_active = first_active(:, point1 + (point2 - 1) * size(u)))
        end do
#endif
    end subroutine derivative_order_active_batch

    !> Compute one active mixed surface derivative.
    !! Local and global control indices use the same direction-1-fastest
    !! formulas as the vector overload, with one parameter pair.
    pure subroutine derivative_order_active_point(self, parameters, order, first_active, dgc, side)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in), optional :: side(:) !! Trace per direction: -1 left, 0 default, +1 right.
        real(rk), intent(in), contiguous :: parameters(:)
            !! Finite parameter pair `[u,v]`.
        integer, intent(in) :: order(2)
            !! Nonnegative mixed-derivative orders `[du,dv]`.
        integer, intent(out) :: first_active(2)
            !! First active control-point index in each direction.
        real(rk), allocatable, intent(out) :: dgc(:)
            !! Local derivatives `[product(degree+1)]`.
        logical :: valid

        first_active = 0
        call check_derivative_state(self, "derivative_order_active", valid, side)
        if (.not. valid) then
            allocate(dgc(0))
            return
        end if
        if (any(order < 0)) then
            call negative_order(self%err, "derivative_order_active")
        else if (size(parameters) /= 2) then
            call query_dimension_error(self%err, "derivative_order_active")
        end if
        if (.not. self%err%ok) then
            allocate(dgc(0))
            return
        end if
        if (.not. all(ieee_is_finite(parameters))) then
            call nonfinite_query(self%err, "derivative_order_active")
            allocate(dgc(0))
            return
        end if

        allocate(dgc(product(self%polynomial_degree + 1)), source = 0.0_rk)
        call evaluate_basis_order(self, parameters, order, dgc, side, first_active = first_active)
    end subroutine derivative_order_active_point

    !> Compute one requested mixed derivative on a tensor grid of surface parameters.
    !! For `order=[k1,k2]`, the dense matrix stores
    !!
    !! \[
    !! \mathtt{Dgc(g,A)}=
    !! \frac{\partial^{k_1+k_2}R_A}
    !!      {\partial u^{k_1}\partial v^{k_2}},\qquad
    !! g=i_1+(i_2-1)n_{g,1}.
    !! \]
    !!
    !! Explicit directional vectors take precedence over positive resolutions;
    !! omitted directions reuse cached sample parameters. Query parameters and
    !! counts are local, so stored samples remain unchanged. With no arguments,
    !! cached paired rows are reused. Nonfinite explicit
    !! parameters and unavailable omitted directions produce a diagnostic.
    pure subroutine derivative_order_batch(self, order, dgc, counts, u, v, side)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in), optional :: side(:) !! Trace per direction: -1 left, 0 default, +1 right.
        integer, intent(in) :: order(2)
            !! Nonnegative mixed-derivative orders `[du,dv]`.
        real(rk), allocatable, intent(out) :: dgc(:, :)
            !! Dense derivative matrix `[product(ng),product(nc)]`.
        integer, intent(in), optional :: counts(2)
            !! Optional positive generated counts by direction.
        real(rk), intent(in), contiguous, optional :: u(:), v(:)
            !! Optional explicit directional parameter vectors.
        real(rk), allocatable :: parameters(:, :)
        integer :: query_ng(2)
#if defined(__NVCOMPILER_STDPAR_GPU)
        integer :: point
#endif
        logical :: valid

        if (.not. self%err%ok) then
            allocate(dgc(0, 0))
            return
        end if
        if (any(order < 0)) then
            call negative_order(self%err, "derivative_order")
            allocate(dgc(0, 0))
            return
        end if

        call prepare_surface_query(self, "derivative_order", parameters, query_ng, valid, counts, u, v, &
            side = side)
        if (.not. valid) then
            allocate(dgc(0, 0))
            return
        end if

        allocate(dgc(product(query_ng), product(self%control_counts)), source = 0.0_rk)
#if defined(__NVCOMPILER_STDPAR_GPU)
        do point = 1, size(parameters, 1)
            call evaluate_basis_order(self, parameters(point, :), order, dgc(point, :), side)
        end do
#else
        do concurrent (integer :: point = 1:size(parameters, 1))
            call evaluate_basis_order(self, parameters(point, :), order, dgc(point, :), side)
        end do
#endif
    end subroutine derivative_order_batch

    !> Compute one requested mixed derivative at one surface parameter pair.
    !! Without `elem`, the result follows direction-1-fastest global control
    !! order. With `elem`, entries follow the supplied one-based flattened
    !! indices and an out-of-range index returns zero. A finite pair in `parameters`
    !! and nonnegative derivative orders are required.
    pure subroutine derivative_order_point(self, parameters, order, dgc, elem, side)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in), optional :: side(:) !! Trace per direction: -1 left, 0 default, +1 right.
        real(rk), intent(in), contiguous :: parameters(:)
            !! Parameter pair `[u,v]`.
        integer, intent(in) :: order(2)
            !! Nonnegative mixed-derivative orders `[du,dv]`.
        real(rk), allocatable, intent(out) :: dgc(:)
            !! Dense `[product(nc)]` or selected `[size(elem)]` derivative vector.
        integer, intent(in), contiguous, optional :: elem(:)
            !! Optional ordered one-based flattened control indices.
        logical :: valid

        call check_derivative_state(self, "derivative_order", valid, side)
        if (.not. valid) then
            allocate(dgc(0))
            return
        end if
        if (any(order < 0)) then
            call negative_order(self%err, "derivative_order")
        else if (size(parameters) /= 2) then
            call query_dimension_error(self%err, "derivative_order")
        else if (.not. all(ieee_is_finite(parameters))) then
            call nonfinite_query(self%err, "derivative_order")
        end if
        if (.not. self%err%ok) then
            allocate(dgc(0))
            return
        end if

        if (present(elem)) then
            allocate(dgc(size(elem)), source = 0.0_rk)
        else
            allocate(dgc(product(self%control_counts)), source = 0.0_rk)
        end if
        call evaluate_basis_order(self, parameters, order, dgc, side, elem = elem)
    end subroutine derivative_order_point

    !> Evaluate first parametric derivatives on a tensor-product grid.
    !!
    !! Explicit directional parameter vectors take precedence over resolutions;
    !! omitted directions reuse their caches. With no arguments, cached paired
    !! rows are reused. Flattened grid rows follow
    !! direction-1-fastest `ndgrid` ordering. Query parameters and counts are
    !! local, preserving all cached samples. Missing parameter vectors, invalid
    !! resolutions, and nonfinite explicit parameters produce a diagnostic.
    pure subroutine derivative_batch(self, counts, u, v, dtgc, tgc, side)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in), optional :: side(:)
        integer, intent(in), optional :: counts(2)
            !! Optional positive uniform-grid sizes in directions 1 and 2.
        real(rk), intent(in), contiguous, optional :: u(:), v(:)
            !! Optional directional parameter vectors.
        real(rk), allocatable, intent(out) :: dtgc(:, :, :)
            !! Parametric gradients `[ng_total,nc_total,2]`, ordered as \((u,v)\).
        real(rk), allocatable, intent(out), optional :: tgc(:, :)
            !! Optional basis matrix `[ng_total,nc_total]`.
        call query_basis_grid(self, "derivative", counts, u, v, side, tgc = tgc, dtgc = dtgc)
    end subroutine derivative_batch

    !> Evaluate the parametric basis gradient at one parameter pair.
    !! Optional `elem` selects and orders a local control subset. `parameters` must have
    !! at least two finite entries; later entries are ignored. The spline must
    !! be initialized. This convenience overload does not diagnose those
    !! preconditions.
    pure subroutine derivative_point(self, parameters, dtgc, tgc, elem, side)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in), optional :: side(:)
        real(rk), intent(in), contiguous :: parameters(:)
            !! Parameter pair \([u,v]\).
        integer, intent(in), optional :: elem(:)
            !! Optional one-based flattened control indices.
        real(rk), allocatable, intent(out) :: dtgc(:, :)
            !! Selected parametric gradients `[nselected,2]`.
        real(rk), allocatable, intent(out), optional :: tgc(:)
            !! Optional selected basis values `[nselected]`.
        call query_basis_point(self, "derivative", parameters, elem, side, tgc = tgc, dtgc = dtgc)
    end subroutine derivative_point

    !> Evaluate complete parametric basis Hessians on a tensor-product grid.
    !!
    !! Let `ncp=product(nc)`. The packed output has shape
    !! `[ng_total,2*ncp,2]`, with
    !! `d2Tgc(g,(a-1)*ncp+A,b)` equal to
    !! \(\partial^2R_A/(\partial\xi_a\partial\xi_b)\). Thus both pure and
    !! mixed derivatives are available and symmetry is represented explicitly.
    !! Parameter selection and validation are the same as for the vector
    !! [[nurbs_surface:derivative]] overload.
    pure subroutine derivative2_batch(self, counts, u, v, d2tgc, dtgc, tgc, side)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in), optional :: side(:)
        integer, intent(in), optional :: counts(2)
        real(rk), intent(in), contiguous, optional :: u(:), v(:)
        real(rk), allocatable, intent(out) :: d2tgc(:, :, :)
            !! Packed Hessians `[ng_total,2*nc_total,2]`.
        real(rk), allocatable, intent(out), optional :: dtgc(:, :, :)
            !! Optional first derivatives `[ng_total,nc_total,2]`.
        real(rk), allocatable, intent(out), optional :: tgc(:, :)
            !! Optional basis matrix `[ng_total,nc_total]`.
        call query_basis_grid(self, "derivative2", counts, u, v, side, tgc = tgc, dtgc = dtgc, d2tgc = d2tgc)
    end subroutine derivative2_batch

    !> Evaluate a complete parametric basis Hessian at one parameter pair.
    !!
    !! For `nselected=product(nc)` or `size(elem)`, the Hessian entry
    !! `d2Tgc((a-1)*nselected+i,b)` stores the selected basis derivative
    !! \(\partial^2R_i/(\partial\xi_a\partial\xi_b)\). Both mixed entries
    !! are populated. Rational normalization uses the complete active support,
    !! including controls omitted by `elem`. `parameters` must have at least
    !! two finite entries; later entries are ignored. Missing spline state or
    !! invalid active parameters produce a diagnostic and empty requested outputs.
    pure subroutine derivative2_point(self, parameters, d2tgc, dtgc, tgc, elem, side)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in), optional :: side(:)
        real(rk), intent(in), contiguous :: parameters(:)
            !! Parameter pair \([u,v]\).
        real(rk), allocatable, intent(out) :: d2tgc(:, :)
            !! Packed selected Hessian `[2*nselected,2]`.
        real(rk), allocatable, intent(out), optional :: dtgc(:, :)
            !! Optional selected first derivatives `[nselected,2]`.
        real(rk), allocatable, intent(out), optional :: tgc(:)
            !! Optional selected basis values `[nselected]`.
        integer, intent(in), optional :: elem(:)
            !! Optional one-based global controls; ordering and repeats are preserved, invalid entries are zero.
        call query_basis_point(self, "derivative2", parameters, elem, side, tgc = tgc, dtgc = dtgc, &
            d2tgc = d2tgc)
    end subroutine derivative2_point

    !> Evaluate the dense surface basis on a tensor-product parameter grid.
    !! Explicit directional vectors take precedence over resolutions; every
    !! in-domain output row sums to one. Omitted directions reuse cached sample
    !! parameters. Query parameters and counts are local, preserving stored
    !! samples. With no arguments, cached paired rows are reused.
    !! Invalid resolutions, missing parameters, and nonfinite explicit
    !! parameters produce a diagnostic.
    pure subroutine basis_batch(self, counts, u, v, tgc, side)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in), optional :: side(:)
        integer, intent(in), optional :: counts(2)
            !! Optional positive uniform-grid sizes in directions 1 and 2.
        real(rk), intent(in), contiguous, optional :: u(:), v(:)
            !! Optional directional parameter vectors.
        real(rk), allocatable, intent(out) :: tgc(:, :)
            !! Basis matrix `[ng_total,nc_total]`.
        call query_basis_grid(self, "basis", counts, u, v, side, tgc = tgc)
    end subroutine basis_batch

    !> Evaluate the requested basis values, gradients, and Hessians on a grid.
    pure subroutine query_basis_grid(self, location, counts, xt1, xt2, side, tgc, dtgc, d2tgc)
        class(nurbs_surface), intent(inout) :: self
        character(*), intent(in) :: location
        integer, intent(in), optional :: counts(2)
        real(rk), intent(in), contiguous, optional :: xt1(:), xt2(:)
        integer, intent(in), optional :: side(:)
        real(rk), allocatable, intent(out), optional :: tgc(:, :), dtgc(:, :, :), d2tgc(:, :, :)
        real(rk), allocatable :: xt(:, :)
        integer :: query_ng(2)
        logical :: valid

        call prepare_surface_query(self, location, xt, query_ng, valid, counts, xt1, xt2, side = side)
        if (.not. valid) then
            if (present(d2tgc)) allocate(d2tgc(0, 0, 0))
            if (present(dtgc)) allocate(dtgc(0, 0, 0))
            if (present(tgc)) allocate(tgc(0, 0))
            return
        end if

        if (self%is_rational()) then
            call compute_basis_data(xt, self%knots_u, self%knots_v, self%polynomial_degree, self%control_counts, &
                tgc = tgc, dtgc = dtgc, d2tgc = d2tgc, wrap_parameters = self%wrap_parameters, wc = self%weights, &
                side = side)
        else
            call compute_basis_data(xt, self%knots_u, self%knots_v, self%polynomial_degree, self%control_counts, &
                tgc = tgc, dtgc = dtgc, d2tgc = d2tgc, wrap_parameters = self%wrap_parameters, side = side)
        end if
    end subroutine query_basis_grid

    !> Evaluate the surface basis at one parameter pair.
    !! Optional `elem` selects and orders a local control subset. `parameters` must have
    !! at least two finite entries; later entries are ignored. The spline must
    !! be initialized. This convenience overload does not diagnose those
    !! preconditions.
    pure subroutine basis_point(self, parameters, tgc, elem, side)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in), optional :: side(:)
        real(rk), intent(in), contiguous :: parameters(:)
            !! Parameter pair \([u,v]\).
        integer, intent(in), optional :: elem(:)
            !! Optional one-based flattened control indices.
        real(rk), allocatable, intent(out) :: tgc(:)
            !! Dense or selected basis vector.

        call query_basis_point(self, "basis", parameters, elem, side, tgc = tgc)
    end subroutine basis_point

    !> Evaluate the requested basis values, gradients, and Hessians at one point.
    pure subroutine query_basis_point(self, location, xt, elem, side, tgc, dtgc, d2tgc)
        class(nurbs_surface), intent(inout) :: self
        character(*), intent(in) :: location
        real(rk), intent(in) :: xt(:)
        integer, intent(in), optional :: elem(:)
        integer, intent(in), optional :: side(:)
        real(rk), allocatable, intent(out), optional :: tgc(:), dtgc(:, :), d2tgc(:, :)
        logical :: valid

        call check_scalar_query(self, xt, location, valid, side = side)
        if (.not. valid) then
            if (present(d2tgc)) allocate(d2tgc(0, 0))
            if (present(dtgc)) allocate(dtgc(0, 0))
            if (present(tgc)) allocate(tgc(0))
            return
        end if

        if (self%is_rational()) then
            call compute_basis_data(xt, self%knots_u, self%knots_v, self%polynomial_degree, self%control_counts, &
                tgc = tgc, dtgc = dtgc, d2tgc = d2tgc, elem = elem, wrap_parameters = self%wrap_parameters, &
                wc = self%weights, side = side)
        else
            call compute_basis_data(xt, self%knots_u, self%knots_v, self%polynomial_degree, self%control_counts, &
                tgc = tgc, dtgc = dtgc, d2tgc = d2tgc, elem = elem, wrap_parameters = self%wrap_parameters, side = side)
        end if
    end subroutine query_basis_point

    !> Insert knots in one tensor direction without changing the surface.
    !!
    !! Requests are applied in array order. The resulting multiplicity may not
    !! exceed `degree(direction)+1`; equality represents a \(C^{-1}\) break in the
    !! selected direction. For a verified periodic direction, the maximum is
    !! `degree(direction)` and insertion also updates the cyclic exterior knots and
    !! repeated control layers. Let \([a,b]\) be its current active interval
    !! and \(\tau\) the value returned by `knot_tolerance`. Writing \(u_i\) for
    !! `knots(i)`, validation accepts \(u_i\in[a-\tau,b+\tau]\), but inserts the
    !! supplied value exactly: no endpoint snapping or tolerance-based
    !! multiplicity matching is applied.
    !!
    !! Rational data are refined in homogeneous coordinates. Writing
    !! \(\mathbf P\) and \(\mathbf Q\) for the old and new Euclidean control
    !! arrays, after the new weights are fixed `scalar_map[new_control,old_control]` is
    !! the full flattened tensor-product operator satisfying
    !! \(\mathbf Q_{:,c}=\mathrm{scalar\_map}\,\mathbf P_{:,c}\) for every coordinate
    !! \(c\). `coordinate_map` is its coordinate-block expansion for control-point-major
    !! vectors. For rational data these are Euclidean fixed-weight maps that
    !! depend on the old and new weights, not homogeneous refinement maps.
    !!
    !! **Algorithm:** W. Boehm, *Computer-Aided Design* 12 (1980), 199--201.
    !! [doi:10.1016/0010-4485(80)90154-2](https://doi.org/10.1016/0010-4485(80)90154-2).
    !! Applied directionally using Piegl and Tiller, Algorithm A5.1.
    pure subroutine insert_knots(self, direction, knots, multiplicity, coordinate_map, scalar_map)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in) :: direction
            !! Refined parameter direction, 1 or 2.
        real(rk), contiguous, intent(in) :: knots(:)
            !! Finite values in the tolerance-expanded closed active interval; values are not snapped.
        integer, contiguous, intent(in) :: multiplicity(:)
            !! Nonnegative counts; final multiplicity is at most `degree(direction)+1`, or `degree(direction)` if
            !! periodic.
        real(rk), allocatable, optional, intent(out) :: coordinate_map(:, :)
            !! Optional coordinate-expanded refinement operator.
        real(rk), allocatable, optional, intent(out) :: scalar_map(:, :)
            !! Optional scalar refinement operator.
        real(rk), allocatable :: updated_knots(:), xc(:, :), wc(:)

        if (.not. self%err%ok) return
        call check_refinement_source(self%is_valid(), direction, 2, "insert_knots", self%err)
        if (.not. self%err%ok) return
        call refine_control_net(self%knots(direction), self%degree(direction), self%controls, self%weights, &
            self%control_counts, direction, updated_knots, xc, wc, self%err, coordinate_map, scalar_map, &
            xth = knots, r = multiplicity)
        if (.not. self%err%ok .or. .not. allocated(xc)) return
        call set_direction(self, direction, updated_knots, self%knots(3 - direction), xc, wc, &
            [self%polynomial_degree], [self%wrap_parameters])
    end subroutine insert_knots

    !> Raise the degree in one tensor direction while preserving active-domain geometry.
    !! Optional `scalar_map` and `coordinate_map` are the full scalar and coordinate-expanded
    !! tensor-product mappings from old to elevated Euclidean control values
    !! after fixing the output weights. For rational data they depend on the old
    !! and new weights and are not homogeneous elevation operators.
    !! For `degree_steps>0`, a verified periodic direction retains its cyclic knot
    !! extension and repeated control layers. Other non-clamped input in the
    !! selected direction is converted to an equivalent open-clamped
    !! representation on its active interval. Other tensor directions are
    !! unchanged.
    !!
    !! **Algorithm:** H. Prautzsch, *Computer Aided Geometric Design* 1 (1984),
    !! 193--198.
    !! [doi:10.1016/0167-8396(84)90031-1](https://doi.org/10.1016/0167-8396(84)90031-1).
    !! Applied directionally using Piegl and Tiller, Algorithm A5.9.
    pure subroutine elevate_degree(self, direction, degree_steps, coordinate_map, scalar_map)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in) :: direction
            !! Elevated parameter direction, 1 or 2.
        integer, intent(in) :: degree_steps
            !! Nonnegative degree increment; zero is the identity operation.
        real(rk), allocatable, optional, intent(out) :: coordinate_map(:, :)
            !! Optional coordinate-expanded elevation operator.
        real(rk), allocatable, optional, intent(out) :: scalar_map(:, :)
            !! Optional scalar elevation operator.

        call refine_direction(self, direction, degree_steps, coordinate_map, scalar_map)
    end subroutine elevate_degree

    !> Elevate once, then divide each nonempty active span into equal parameter intervals.
    !! Publish both changes together. An identity request leaves sampled data intact.
    pure subroutine refine(self, direction, divisions, degree_steps, coordinate_map, scalar_map)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in) :: direction
        integer, intent(in) :: divisions
        integer, optional, intent(in) :: degree_steps
        real(rk), allocatable, optional, intent(out) :: coordinate_map(:, :), scalar_map(:, :)
        integer :: steps

        steps = 0
        if (present(degree_steps)) steps = degree_steps
        call refine_direction(self, direction, steps, coordinate_map, scalar_map, divisions)
    end subroutine refine

    pure subroutine refine_direction(self, dir, degree_steps, coordinate_map, scalar_map, divisions)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in) :: dir
        integer, intent(in) :: degree_steps
        real(rk), allocatable, optional, intent(out) :: coordinate_map(:, :), scalar_map(:, :)
        integer, optional, intent(in) :: divisions
        real(rk), allocatable :: knots(:), xc(:, :), wc(:)
        integer :: degree(2)

        if (.not. self%err%ok) return
        call check_refinement_source(self%is_valid(), dir, 2, trim(merge("refine        ", "elevate_degree", &
            present(divisions))), self%err)
        if (.not. self%err%ok) return
        call refine_control_net(self%knots(dir), self%degree(dir), self%controls, self%weights, self%control_counts, &
            dir, knots, xc, wc, self%err, coordinate_map, scalar_map, &
            t = degree_steps, divisions = divisions)
        if (.not. self%err%ok .or. .not. allocated(xc)) return
        degree = self%polynomial_degree
        degree(dir) = degree(dir) + degree_steps
        call set_direction(self, dir, knots, self%knots(3 - dir), xc, wc, degree, [self%wrap_parameters])
    end subroutine refine_direction

    !> Reduce degree under one Euclidean error budget for the complete call.
    !! Each candidate is compared with the call-entry geometry. Return the longest
    !! accepted prefix in reduced; over-budget proposals are normal rejections.
    !! Commit once, clearing derived caches only when at least one step succeeds.
    pure subroutine reduce_degree(self, direction, degree_steps, tolerance, reduced, error_bound, diagnostic)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in) :: direction
        integer, intent(in) :: degree_steps
            !! Requested decrement, 0 <= degree_steps <= the selected degree.
        real(rk), intent(in) :: tolerance
            !! Finite nonnegative physical error budget, including every accepted step.
        integer, optional, intent(out) :: reduced
            !! Number of committed decrements; zero on failure or complete rejection.
        real(rk), optional, intent(out) :: error_bound
            !! Conservative whole-call bound for the committed geometry.
        type(debug), optional, intent(out) :: diagnostic
            !! The original failure or a nonfatal explanation when fewer than degree_steps steps were accepted.

        call try_reduction(self, direction, degree_steps, tolerance, reduced, error_bound, diagnostic)
        if (present(diagnostic)) then
            if (.not. self%err%ok) diagnostic = self%err
        end if
    end subroutine reduce_degree

    pure subroutine try_reduction(self, dir, t, tol, reduced, error_bound, notice)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in) :: dir
        integer, intent(in) :: t
        real(rk), intent(in) :: tol
        integer, optional, intent(out) :: reduced
        real(rk), optional, intent(out) :: error_bound
        type(debug), optional, intent(out) :: notice
        real(rk), allocatable :: knots(:), controls(:, :)
        real(rk) :: bound
        integer :: accepted, weight_exponent
        integer :: nc(2), degree(2)
        real(rk), allocatable :: xc(:, :), wc(:)

        if (present(reduced)) reduced = 0
        if (present(error_bound)) error_bound = 0.0_rk
        if (.not. self%err%ok) return
        call check_refinement_source(self%is_valid(), dir, 2, "reduce_degree", self%err)
        if (.not. self%err%ok) return
        knots = self%knots(dir)
        call reduce_control_lines(knots, self%polynomial_degree(dir), self%controls, self%weights, &
            self%control_counts, dir, t, tol, self%err, controls, weight_exponent, accepted, bound, notice)
        if (.not. self%err%ok .or. accepted == 0) return
        nc = self%control_counts
        degree = self%polynomial_degree
        degree(dir) = degree(dir) - accepted
        nc(dir) = size(controls, 1)
        call unpack_refinement_controls(controls, nc, dir, size(self%controls, 2), weight_exponent, xc, wc)
        call set_direction(self, dir, knots, self%knots(3 - dir), xc, wc, degree, [self%parameter_wrapping(1), &
            self%parameter_wrapping(2)])
        if (.not. self%err%ok) return
        if (present(reduced)) reduced = accepted
        if (present(error_bound)) error_bound = bound
    end subroutine try_reduction

    !> Report whether stored nonuniform weights affect basis evaluation.
    !!
    !! Exactly equal weights select the polynomial basis. Every nonconstant
    !! positive weight list selects rational evaluation; no tolerance discards
    !! weight variation. An active diagnostic or absent weights returns false.
    pure elemental function is_rational(self) result(r)
        class(nurbs_surface), intent(in) :: self
        logical :: r

        r = .false.
        if (.not. self%err%ok) return
        r = self%rational .and. allocated(self%weights)
    end function is_rational

    !> Remove interior knots with optional physical geometry-error control.
    !! Requests use exact stored knots and are processed in array order. Each
    !! request accepts its longest removable prefix; a rejected candidate is
    !! not an error. Without `tolerance`, the original roundoff-scaled homogeneous
    !! control test applies. With `tolerance`, every candidate is compared with the
    !! call-entry geometry in a common basis, bounding Euclidean error over the
    !! complete active domain. The bound includes all accepted requests in this
    !! call; it is conservative, subject to floating-point arithmetic, and is
    !! not a sampled or measured maximum. Periodic removals preserve complete
    !! cyclic knot orbits. Invalid requests leave geometry unchanged and return
    !! zero counts and bound.
    !!
    !! **Algorithm:** Piegl and Tiller, Algorithm A5.8; W. Tiller,
    !! [doi:10.1016/0010-4485(92)90012-Y](https://doi.org/10.1016/0010-4485(92)90012-Y).
    pure subroutine remove_knots(self, direction, knots, multiplicity, removed, tolerance, error_bound)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in) :: direction
            !! Modified parameter direction, 1 through 2.
        real(rk), intent(in), contiguous :: knots(:)
            !! Exact stored knot values strictly inside the active interval.
        integer, intent(in), contiguous :: multiplicity(:)
            !! Nonnegative requested counts, not exceeding current multiplicity.
        integer, allocatable, intent(out), optional :: removed(:)
            !! Committed counts per request; zero on failure or rejection.
        real(rk), intent(in), optional :: tolerance
            !! Finite nonnegative bound in physical units for this complete call.
        real(rk), intent(out), optional :: error_bound
            !! Conservative Euclidean bound for the committed update; zero on failure.
        integer, allocatable :: counts(:)
        real(rk), allocatable :: controls(:, :), updated_knots(:)
        real(rk), allocatable :: xc(:, :), wc(:)
        integer :: nc(2), weight_exponent

        if (present(removed)) allocate(removed(size(multiplicity)), source = 0)
        if (present(error_bound)) error_bound = 0.0_rk
        if (.not. self%err%ok) return
        if (.not. self%is_valid()) then
            call invalid_spline(self%err, "remove_knots")
            return
        end if
        if (direction < 1 .or. direction > 2) then
            call invalid_knot_direction(self%err, "remove_knots")
            return
        end if
        nc = self%control_counts
        updated_knots = self%knots(direction)
        call coarsen_control_lines(updated_knots, self%polynomial_degree(direction), self%controls, self%weights, nc, &
            direction, knots, multiplicity, self%err, controls, weight_exponent, counts, tolerance, error_bound)
        if (.not. self%err%ok .or. .not. any(counts > 0)) return
        nc(direction) = size(controls, 1)
        call unpack_refinement_controls(controls, nc, direction, size(self%controls, 2), weight_exponent, xc, wc)
        call set_direction(self, direction, updated_knots, self%knots(3 - direction), xc, wc, &
            [self%polynomial_degree], [self%wrap_parameters])
        if (.not. self%err%ok) then
            if (present(error_bound)) error_bound = 0.0_rk
            return
        end if
        if (present(removed)) removed = counts
    end subroutine remove_knots

    !> Construct an axis-aligned rectangular tensor-product surface.
    !!
    !! The control net is uniformly distributed on
    !! `[0,L(1)] x [0,L(2)]` in the plane `z=0`; direction 1 varies fastest.
    !! The generated knot vectors follow the standard `define(degree=...,counts=...,points=...)`
    !! policy.
    !!
    pure subroutine rectangle(self, lengths, counts, weights, frame)
        class(nurbs_surface), intent(inout) :: self
            !! Surface replaced by the generated rectangle.
        real(rk), intent(in), contiguous :: lengths(:)
            !! Finite side lengths `[Lx,Ly]`.
        integer, intent(in), contiguous :: counts(:)
            !! Directional control counts `[nu,nv]`, both greater than one.
        real(rk), intent(in), contiguous, optional :: weights(:)
            !! Optional finite positive weights `[product(counts)]`.

        real(rk), allocatable :: xc(:, :)
        type(coordinate_frame), optional, intent(in) :: frame
            !! Express the defining coordinates in this frame. Defaults to World.

        if (.not. self%err%ok) return

        xc = rectangle_controls(lengths, counts)
        if (present(frame)) call place_frame_controls(xc, frame, self%err)
        call self%define(counts = counts, points = xc, weights = weights)
    end subroutine rectangle

    !> Build IGA connectivity over all nonzero tensor-product knot spans.
    !!
    !! Each row contains \((p+1)(q+1)\) flattened control indices in
    !! direction-1-fastest order. Repeated knots change adjacent overlap
    !! according to their multiplicities. For verified periodic directions,
    !! apply [[nurbs_surface:dof_map]] before assembling independent cyclic
    !! degrees of freedom.
    pure function elements(self) result(elemconn)
        class(nurbs_surface), intent(in) :: self
        integer, allocatable :: elemconn(:, :)

        if (.not. self%err%ok .or. .not. allocated(self%knots_u) .or. .not. allocated(self%knots_v)) then
            allocate(elemconn(0, 0))
        else
            elemconn = spline_connectivity(self%control_counts, self%polynomial_degree, self%knots_u, &
                knot2 = self%knots_v)
        end if
    end function elements

    !> Number of independent controls per axis, or zero for an invalid patch.
    pure function dof_shape(self) result(counts)
        class(nurbs_surface), intent(in) :: self
        integer :: counts(2)
        integer :: dir

        counts = 0
        if (.not. self%is_valid()) return
        counts = self%control_counts
        do dir = 1, 2
            if (periodic_axis(self, dir)) counts(dir) = self%control_counts(dir) - self%polynomial_degree(dir)
        end do
    end function dof_shape

    !> Map stored controls to independent cyclic IGA degrees of freedom.
    !!
    !! The returned one-based array follows direction-1-fastest storage.
    !! A bounded direction keeps all stored controls; a verified periodic
    !! degree-\(p_d\) direction identifies its final \(p_d\) layers with its
    !! first layers. Apply this map to [[nurbs_surface:elements]] connectivity.
    pure function dof_map(self) result(map)
        class(nurbs_surface), intent(in) :: self
        integer, allocatable :: map(:)
        integer :: independent_count(2)

        independent_count = self%dof_shape()
        if (any(independent_count == 0)) return
        allocate(map(product(self%control_counts)))
        if (all(independent_count == self%control_counts)) then
            do concurrent (integer :: i = 1:product(self%control_counts))
                map(i) = i
            end do
            return
        end if
        do concurrent (integer :: i = 0:product(self%control_counts) - 1)
            map(i + 1) = modulo(modulo(i, self%control_counts(1)), independent_count(1)) + 1 + modulo(i / &
                self%control_counts(1), independent_count(2)) * independent_count(1)
        end do
    end function dof_map

    !> Construct an exact planar rational annulus.
    !!
    !! Three quadratic rational arcs form each circular boundary and a linear
    !! radial direction connects them. The result has a `7 x 2` control net in
    !! the xy plane at `center(3)`. The two boundary radii are
    !! `abs(radius1)` and `abs(radius2)`. For the named nondegenerate annulus,
    !! use nonzero scales of the same sign and unequal magnitudes (conventionally
    !! `0<radius1<radius2`). Opposite signs make corresponding radial lines
    !! cross the center; these cases are accepted but are not a regular annulus.
    !!
    pure subroutine ring(self, center, radius1, radius2, frame)
        class(nurbs_surface), intent(inout) :: self
            !! Surface replaced by the annulus.
        real(rk), intent(in), contiguous :: center(:)
            !! Common center; at least three finite components are required.
        real(rk), intent(in) :: radius1
            !! Finite signed scale of the first circular boundary.
        real(rk), intent(in) :: radius2
            !! Finite signed scale of the second circular boundary.
        real(rk), allocatable :: xc(:, :), wc(:), knot1(:), knot2(:)

        type(coordinate_frame), optional, intent(in) :: frame
            !! Express the defining coordinates in this frame. Defaults to World.

        if (.not. self%err%ok) return

        ! Define control points for ring
        allocate(xc(14, 3))
        xc(1, :) = [1.0_rk, 0.0_rk, 0.0_rk]
        xc(2, :) = [1.0_rk, sqrt(3.0_rk), 0.0_rk]
        xc(3, :) = [-0.5_rk, sqrt(3.0_rk) / 2.0_rk, 0.0_rk]
        xc(4, :) = [-2.0_rk, 0.0_rk, 0.0_rk]
        xc(5, :) = [-0.5_rk, -sqrt(3.0_rk) / 2.0_rk, 0.0_rk]
        xc(6, :) = [1.0_rk, -sqrt(3.0_rk), 0.0_rk]
        xc(7, :) = [1.0_rk, 0.0_rk, 0.0_rk]

        xc(1:7, 1:2) = xc(1:7, 1:2) * radius1

        xc(8, :) = [1.0_rk, 0.0_rk, 0.0_rk]
        xc(9, :) = [1.0_rk, sqrt(3.0_rk), 0.0_rk]
        xc(10, :) = [-0.5_rk, sqrt(3.0_rk) / 2.0_rk, 0.0_rk]
        xc(11, :) = [-2.0_rk, 0.0_rk, 0.0_rk]
        xc(12, :) = [-0.5_rk, -sqrt(3.0_rk) / 2.0_rk, 0.0_rk]
        xc(13, :) = [1.0_rk, -sqrt(3.0_rk), 0.0_rk]
        xc(14, :) = [1.0_rk, 0.0_rk, 0.0_rk]

        xc(8:14, 1:2) = xc(8:14, 1:2) * radius2

        ! Translate the control points
        do concurrent (integer :: i = 1:size(xc, 1), d = 1:size(xc, 2))
            xc(i, d) = center(d) + xc(i, d)
        end do

        ! Define weights for the control points
        wc = [1.0_rk, 0.5_rk, 1.0_rk, 0.5_rk, 1.0_rk, 0.5_rk, 1.0_rk, 1.0_rk, 0.5_rk, 1.0_rk, 0.5_rk, 1.0_rk, 0.5_rk, &
            1.0_rk]

        ! Define knot vector
        knot1 = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk / 3.0_rk, 1.0_rk / 3.0_rk, 2.0_rk / 3.0_rk, 2.0_rk / 3.0_rk, 1.0_rk, &
            1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        ! Set knot vector, control points, and weights
        if (present(frame)) call place_frame_controls(xc, frame, self%err)
        call self%define(knot1, knot2, xc, wc)
    end subroutine ring

    !> Construct an exact planar rational C-shaped annular sector.
    !!
    !! Two quadratic rational arcs span 240 degrees on each circular boundary;
    !! a linear radial direction connects the boundaries. The result has a
    !! `5 x 2` control net in the xy plane at `center(3)`. Boundary radii are
    !! the absolute scale values. Use nonzero scales of the same sign and
    !! unequal magnitudes for a regular C-shaped annular sector; opposite signs
    !! create crossing radial lines.
    !!
    pure subroutine c_shape(self, center, radius1, radius2, frame)
        class(nurbs_surface), intent(inout) :: self
            !! Surface replaced by the annular sector.
        real(rk), intent(in), contiguous :: center(:)
            !! Common center; at least three finite components are required.
        real(rk), intent(in) :: radius1
            !! Finite signed scale of the first circular boundary.
        real(rk), intent(in) :: radius2
            !! Finite signed scale of the second circular boundary.
        real(rk), allocatable :: xc(:, :), wc(:), knot1(:), knot2(:)

        type(coordinate_frame), optional, intent(in) :: frame
            !! Express the defining coordinates in this frame. Defaults to World.

        if (.not. self%err%ok) return

        ! Define control points for C-shape
        allocate(xc(10, 3))
        xc(1, :) = [1.0_rk, 0.0_rk, 0.0_rk]
        xc(2, :) = [1.0_rk, sqrt(3.0_rk), 0.0_rk]
        xc(3, :) = [-0.5_rk, sqrt(3.0_rk) / 2.0_rk, 0.0_rk]
        xc(4, :) = [-2.0_rk, 0.0_rk, 0.0_rk]
        xc(5, :) = [-0.5_rk, -sqrt(3.0_rk) / 2.0_rk, 0.0_rk]

        xc(1:5, 1:2) = xc(1:5, 1:2) * radius1

        xc(6, :) = [1.0_rk, 0.0_rk, 0.0_rk]
        xc(7, :) = [1.0_rk, sqrt(3.0_rk), 0.0_rk]
        xc(8, :) = [-0.5_rk, sqrt(3.0_rk) / 2.0_rk, 0.0_rk]
        xc(9, :) = [-2.0_rk, 0.0_rk, 0.0_rk]
        xc(10, :) = [-0.5_rk, -sqrt(3.0_rk) / 2.0_rk, 0.0_rk]

        xc(6:10, 1:2) = xc(6:10, 1:2) * radius2

        ! Translate the control points
        do concurrent (integer :: i = 1:size(xc, 1), d = 1:size(xc, 2))
            xc(i, d) = center(d) + xc(i, d)
        end do

        ! Define weights for the control points
        wc = [1.0_rk, 0.5_rk, 1.0_rk, 0.5_rk, 1.0_rk, 1.0_rk, 0.5_rk, 1.0_rk, 0.5_rk, 1.0_rk]

        ! Define knot vector
        knot1 = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk / 2.0_rk, 1.0_rk / 2.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        ! Set knot vector, control points, and weights
        if (present(frame)) call place_frame_controls(xc, frame, self%err)
        call self%define(knot1, knot2, xc, wc)
    end subroutine c_shape

    !> Find the closest cached sample in the shared physical coordinate prefix.
    !! Extra query coordinates are ignored and a longer output is zero-padded.
    !! Ties select the first cached sample. Missing/sticky state, empty data or
    !! nonfinite inputs return zero outputs. Call sample() before this discrete search.
    pure subroutine nearest_sample(self, point, position, parameters, id)
        class(nurbs_surface), intent(in) :: self
        real(rk), intent(in), contiguous :: point(:)
        real(rk), intent(out), optional :: position(size(point)), parameters(2)
        integer, intent(out), optional :: id
        integer :: index, npoint, ncopy

        if (present(position)) position = 0.0_rk
        if (present(parameters)) parameters = 0.0_rk
        if (present(id)) id = 0
        if (.not. self%err%ok .or. .not. allocated(self%sample_points) .or. .not. allocated(self%parameter_grid)) return
        npoint = min(size(self%sample_points, 1), size(self%parameter_grid, 1))
        index = nearest_sample_index(self%sample_points(:npoint, :), point)
        if (index == 0) return
        ncopy = min(size(point), size(self%sample_points, 2))
        if (present(position)) position(:ncopy) = self%sample_points(index, :ncopy)
        if (present(parameters)) parameters = self%parameter_grid(index, 1:2)
        if (present(id)) id = index
    end subroutine nearest_sample

    !> Find a bounded local closest-point candidate without changing sample caches.
    !! Span-aware coarse seeds or optional literal initial_parameters initialize a shared
    !! projected Newton solve with Gauss-Newton/descent fallback and backtracking.
    !! Rational geometry jets use local support; no dense basis matrices are formed.
    !! This is a local numerical candidate, without a global-nearest guarantee.
    !! The optional `diagnostic` resets for this call and leaves `self%err` unchanged.
    !! Without it, sticky object diagnostics are respected and failures stored there.
    !! Invalid input returns zero outputs. A failed iteration retains its candidate;
    !! `max_iterations=0` returns the bounded initial candidate with nonconvergence diagnostic 109.
    pure subroutine closest_point(self, point, tolerance, max_iterations, parameters, position, initial_parameters, &
        diagnostic)
        class(nurbs_surface), intent(inout) :: self
        real(rk), intent(in), contiguous :: point(:)
            !! Finite query with at least ncoord entries; extra coordinates are ignored.
        real(rk), intent(in) :: tolerance
            !! Finite nonnegative convergence tolerance.
        integer, intent(in) :: max_iterations
            !! Nonnegative iteration limit.
        real(rk), intent(out) :: parameters(2)
        real(rk), intent(out), optional :: position(:)
            !! Optional point output with exactly ncoord entries.
        real(rk), intent(in), optional :: initial_parameters(:)
            !! Optional finite parameter pair inside the literal active box.
        type(debug), intent(out), optional :: diagnostic
        type(debug) :: status

        parameters = 0.0_rk
        if (present(position)) position = 0.0_rk
        call status%reset()
        if (.not. present(diagnostic)) status = self%err
        if (status%ok) then
            if (.not. allocated(self%controls) .or. .not. allocated(self%knots_u) .or. &
                .not. allocated(self%knots_v)) then
                call invalid_spline(status, "closest_point")
            else
                call nearest_spline_point(self%controls, self%weights, self%control_counts, self%polynomial_degree, &
                    self%knots_u, point, tolerance, max_iterations, parameters, position, status, &
                    knot2 = self%knots_v, initial_xt = initial_parameters, wrap = self%wrap_parameters)
            end if
        end if
        if (present(diagnostic)) then
            diagnostic = status
        else
            self%err = status
        end if
    end subroutine closest_point

    !> Compute element-local IGA basis data at one quadrature point.
    !!
    !! Element and local basis ordering agree with `elements`. `dA` includes the
    !! tensor Gauss weight, span maps, and either the absolute planar Jacobian or
    !! \(\sqrt{\det G}\) for an embedded surface metric \(G\). For a planar
    !! two-coordinate mapping, gradients are physical Cartesian gradients. For
    !! an embedded surface, they are ambient Cartesian components of the
    !! tangential gradient; optional Hessians are intrinsic covariant surface
    !! Hessians represented as ambient tangential tensors. A singular Jacobian
    !! or rank-deficient metric sets diagnostic code 108. With
    !! `strict=.true.`, a two-coordinate physical map must additionally have a
    !! positive Jacobian determinant. For an embedded surface, strict mode
    !! verifies rank but cannot assign a signed orientation without an external
    !! reference normal. The check is local to the requested quadrature point
    !! and does not prove global injectivity between quadrature points.
    !!
    !! With \(\mathbf J=[\mathbf S_{,u}\ \mathbf S_{,v}]\),
    !! \(\mathbf G=\mathbf J^T\mathbf J\), and
    !! \(\mathbf J^+=\mathbf G^{-1}\mathbf J^T\), the ambient tangential
    !! gradient is
    !!
    !! \[
    !! \nabla_\Gamma R_a=(\mathbf J^+)^T
    !! \begin{bmatrix}R_{a,u}\\R_{a,v}\end{bmatrix},
    !! \qquad
    !! dA=\omega_g\,\Delta u_e\,\Delta v_e\,\sqrt{\det\mathbf G}.
    !! \]
    !!
    !! Let \(\mathbf g^\alpha\) denote the contravariant tangent vectors, the
    !! columns of \(\mathbf J\mathbf G^{-1}\). The optional ambient
    !! representation of the covariant Hessian is
    !!
    !! \[
    !! R_{a\mid\alpha\beta}
    !!   =R_{a,\alpha\beta}
    !!    -\nabla_\Gamma R_a\mathbin{\cdot}\mathbf S_{,\alpha\beta},
    !! \qquad
    !! \operatorname{Hess}_\Gamma R_a
    !!   =\sum_{\alpha,\beta=1}^{2}
    !!      R_{a\mid\alpha\beta}\,
    !!      \mathbf g^\alpha\mathbin{\otimes}\mathbf g^\beta .
    !! \]
    !!
    !! IGA formulation reference: T. J. R. Hughes, J. A. Cottrell, and
    !! Y. Bazilevs, *CMAME* 194 (2005), 4135--4195.
    !! [doi:10.1016/j.cma.2004.10.008](https://doi.org/10.1016/j.cma.2004.10.008).
    !!
    !! Elementwise analysis assumes an invertible geometry map with a smooth
    !! inverse: Y. Bazilevs et al., *MMMAS* 16 (2006), 1031--1090.
    !! [doi:10.1142/S0218202506001455](https://doi.org/10.1142/S0218202506001455).
    pure subroutine ansatz(self, ie, ig, tgc, dtgc_dxg, da, quadrature_order, d2tgc_dxg2, strict, diagnostic, xg, &
        dxg_dxt, dmeasure_dxc, dmeasure_dlogwc, dgradient_dxc, dgradient_dlogwc, djacobian_dxc, djacobian_dlogwc)
        class(nurbs_surface), intent(inout) :: self
        integer, intent(in) :: ie
            !! One-based direction-1-fastest active element index.
        integer, intent(in) :: ig
            !! One-based flattened tensor quadrature-point index.
        real(rk), intent(out) :: da
            !! Weighted differential area contribution.
        real(rk), allocatable, intent(out) :: tgc(:)
            !! Local basis values, size `(degree(1)+1)*(degree(2)+1)`.
        real(rk), allocatable, intent(out) :: dtgc_dxg(:, :)
            !! Local physical or ambient tangential gradients `[nlocal,physical_dim]`.
        integer, intent(in), optional :: quadrature_order(2)
            !! Optional positive point counts `[2]`; defaults to `degree+1`.
        real(rk), allocatable, intent(out), optional :: d2tgc_dxg2(:, :, :)
            !! Optional planar physical or embedded covariant Hessians `[nlocal,ncoord,ncoord]`.
        logical, intent(in), optional :: strict
            !! Reject orientation reversal in addition to rank deficiency.
        type(debug), intent(out), optional :: diagnostic
            !! Caller-owned diagnostic; when present, object diagnostics are neither read nor changed.
        real(rk), allocatable, intent(out), optional :: xg(:), dxg_dxt(:, :)
            !! Physical point `[ncoord]` and raw geometry Jacobian `[ncoord,2]`.
        real(rk), allocatable, intent(out), optional :: dmeasure_dxc(:, :), dmeasure_dlogwc(:)
            !! Derivatives of this weighted area w.r.t. local controls and log weights.
        real(rk), allocatable, intent(out), optional :: dgradient_dxc(:, :, :, :), dgradient_dlogwc(:, :, :)
            !! Physical basis gradient derivatives with respect to controls `(A,i,B,j)` and log weights `(A,i,B)`.
        real(rk), allocatable, intent(out), optional :: djacobian_dxc(:, :), djacobian_dlogwc(:, :, :)
            !! Raw Jacobian derivatives for controls (A,alpha) and log weights (i,alpha,A).

        call tensor_ansatz(self%controls, self%weights, self%rational, self%polynomial_degree, self%control_counts, &
            self%knots_u, self%knots_v, self%err, diagnostic, ie, ig, tgc, dtgc_dxg, da, quadrature_order, strict, xg, &
            dxg_dxt, d2tgc_dxg2, dmeasure_dxc, dmeasure_dlogwc, dgradient_dxc, dgradient_dlogwc, &
            djacobian_dxc = djacobian_dxc, djacobian_dlogwc = djacobian_dlogwc)
    end subroutine ansatz

    !> Integrate nonnegative physical area over the active knot-span cells.
    !! Each cell uses degree+1 points per direction by default, with at
    !! least 12 where the weights vary. Local rational
    !! derivatives and the conditioned Jacobian frame match ansatz_element.
    !! Invalid, singular, or strictly inverted points are omitted while valid
    !! contributions remain in area. An active object diagnostic returns zero.
    !! With caller-owned err, object diagnostics are neither read nor changed.
    pure subroutine integrate_area(self, area, quadrature_order, strict, diagnostic)
        class(nurbs_surface), intent(inout) :: self
        real(rk), intent(out) :: area
            !! Accumulated nonnegative area, including valid points preceding any failure.
        integer, intent(in), optional :: quadrature_order(2)
            !! Optional positive point counts per direction override the default.
        logical, intent(in), optional :: strict
            !! Reject planar orientation reversal as well as rank deficiency.
        type(debug), intent(out), optional :: diagnostic
            !! Caller-owned diagnostic, reset at entry and independent of the object diagnostic.
        call tensor_measure(self%controls, self%polynomial_degree, self%control_counts, self%knots_u, self%knots_v, &
            self%weights, self%rational, area, self%err, diagnostic, quadrature_order, strict)
    end subroutine integrate_area

    !> Contract support-sized basis values with controls, without a dense design matrix.
    pure function evaluate_net_point(xt, knot1, knot2, degree, nc, xc, wrap_parameters, wc, side) result(xg)
        real(rk), intent(in) :: xt(:)
        integer, intent(in), optional :: side(:)
        real(rk), intent(in), contiguous :: knot1(:), knot2(:), xc(:, :)
        integer, intent(in) :: degree(2), nc(2)
        logical, intent(in), optional :: wrap_parameters(:)
        real(rk), intent(in), contiguous, optional :: wc(:)
        real(rk) :: xg(size(xc, 2)), basis(product(degree + 1))
        integer :: first(2)

        call compute_basis_jet_2d(xt, knot1, knot2, degree, nc, 0, first, basis, wrap_parameters = wrap_parameters, &
            wc = wc, side = side)
        xg = point_from_basis(first, degree, nc(1), basis, xc)
    end function evaluate_net_point

    pure function point_from_basis(first, degree, nc1, basis, xc) result(xg)
        integer, intent(in) :: first(2), degree(2), nc1
        real(rk), intent(in), contiguous :: basis(:), xc(:, :)
        real(rk) :: xg(size(xc, 2))
        integer :: l1, l2, local, global, d

        xg = 0.0_rk
        do l2 = 0, degree(2)
            do l1 = 0, degree(1)
                global = first(1) + l1 + nc1 * (first(2) + l2 - 1)
                local = l1 + (degree(1) + 1) * l2 + 1
                do d = 1, size(xc, 2)
                    xg(d) = xg(d) + basis(local) * xc(global, d)
                end do
            end do
        end do
    end function point_from_basis

    !> Contract local basis values for paired rows; strided parameter batches are accepted.
    pure function evaluate_net_points(xt, knot1, knot2, degree, nc, ng, xc, wrap_parameters, wc, side) result(xg)
        real(rk), intent(in) :: xt(:, :)
        integer, intent(in), optional :: side(:)
        real(rk), intent(in), contiguous :: knot1(:), knot2(:), xc(:, :)
        integer, intent(in) :: degree(2), nc(2)
        integer, intent(in), optional :: ng(:)
        logical, intent(in), optional :: wrap_parameters(:)
        real(rk), intent(in), contiguous, optional :: wc(:)
        real(rk), allocatable :: xg(:, :)
        integer :: npoint
#if defined(__NVCOMPILER_STDPAR_GPU)
        integer :: point
#endif

        npoint = size(xt, 1)
        if (present(ng)) npoint = product(ng)
        allocate(xg(npoint, size(xc, 2)))
#if defined(__NVCOMPILER_STDPAR_GPU)
        do point = 1, npoint
            xg(point, :) = evaluate_net_point(xt(point, :), knot1, knot2, degree, nc, xc, wrap_parameters, wc, side)
        end do
#else
        do concurrent (integer :: point = 1:npoint)
            xg(point, :) = evaluate_net_point(xt(point, :), knot1, knot2, degree, nc, xc, wrap_parameters, wc, side)
        end do
#endif
    end function evaluate_net_points

    !> Evaluate only the requested local derivative order through the shared tensor kernels.
    pure subroutine compute_basis_jet_2d(xt, knot1, knot2, degree, nc, order, first, basis, gradient, hessian, &
        wrap_parameters, wc, elem, side)
        real(rk), intent(in) :: xt(:)
        integer, intent(in), optional :: side(:)
        real(rk), intent(in), contiguous :: knot1(:), knot2(:)
        integer, intent(in) :: degree(2), nc(2), order
        integer, intent(out) :: first(2)
        real(rk), intent(out), contiguous :: basis(:)
        real(rk), intent(out), contiguous, optional :: gradient(:, :), hessian(:, :, :)
        logical, intent(in), optional :: wrap_parameters(:)
        real(rk), intent(in), contiguous, optional :: wc(:)
        integer, intent(in), optional :: elem(:)
        real(rk) :: ders1(0:order, 0:degree(1)), ders2(0:order, 0:degree(2)), identity(0:order, 0:0)

        call tensor_basis_jet(xt, knot1, knot2, degree = degree, nc = nc, order = order, wrap = wrap_parameters, &
            first = first, basis = basis, gradient = gradient, hessian = hessian, ders1 = ders1, ders2 = ders2, &
            ders3 = identity, wc = wc, elem = elem, side = side)
    end subroutine compute_basis_jet_2d

    !> Scatter requested basis data into dense rows, allocating only requested outputs.
    pure subroutine basis_data_batch(xt, knot1, knot2, degree, nc, tgc, dtgc, d2tgc, wrap_parameters, wc, ng, side)
        real(rk), intent(in) :: xt(:, :)
        integer, intent(in), optional :: side(:)
        real(rk), intent(in), contiguous :: knot1(:), knot2(:)
        integer, intent(in) :: degree(2), nc(2)
        real(rk), allocatable, intent(out), optional :: tgc(:, :), dtgc(:, :, :), d2tgc(:, :, :)
        logical, intent(in), optional :: wrap_parameters(:)
        real(rk), intent(in), contiguous, optional :: wc(:)
        integer, intent(in), optional :: ng(2)
        real(rk) :: basis(product(degree + 1)), gradient(product(degree + 1), 2), hessian(product(degree + 1), 2, 2)
        integer :: ncp, npoint, order
#if defined(__NVCOMPILER_STDPAR_GPU) || defined(__GFORTRAN__)
        integer :: point
#endif

        ncp = product(nc)
        npoint = size(xt, 1)
        if (present(ng)) npoint = product(ng)
        if (npoint < 0 .or. npoint > size(xt, 1) .or. size(xt, 2) < 2) npoint = 0
        if (present(tgc)) allocate(tgc(npoint, ncp), source = 0.0_rk)
        if (present(dtgc)) allocate(dtgc(npoint, ncp, 2), source = 0.0_rk)
        if (present(d2tgc)) allocate(d2tgc(npoint, 2 * ncp, 2), source = 0.0_rk)
        order = 0
        if (present(dtgc)) order = 1
        if (present(d2tgc)) order = 2
#if defined(__NVCOMPILER_STDPAR_GPU) || defined(__GFORTRAN__)
        do point = 1, npoint
            call store_basis_row(point, tgc, dtgc, d2tgc, basis, gradient, hessian)
        end do
#else
        do concurrent (integer :: point = 1:npoint) local(basis, gradient, hessian)
            call store_basis_row(point, tgc, dtgc, d2tgc, basis, gradient, hessian)
        end do
#endif

    contains

        pure subroutine store_basis_row(point, tgc, dtgc, d2tgc, basis, gradient, hessian)
            integer, intent(in) :: point
            real(rk), allocatable, optional, intent(inout) :: tgc(:, :), dtgc(:, :, :), d2tgc(:, :, :)
            real(rk), contiguous, intent(out) :: basis(:), gradient(:, :), hessian(:, :, :)
            integer :: first(2), l1, l2, local, global

            call compute_basis_jet_2d(xt(point, :), knot1, knot2, degree, nc, order, first, basis, gradient, hessian, &
                wrap_parameters, wc, side = side)
            do l2 = 0, degree(2)
                do l1 = 0, degree(1)
                    global = first(1) + l1 + nc(1) * (first(2) + l2 - 1)
                    local = l1 + (degree(1) + 1) * l2 + 1
                    if (present(tgc)) tgc(point, global) = basis(local)
                    if (present(dtgc)) dtgc(point, global, :) = gradient(local, :)
                    if (present(d2tgc)) then
                        d2tgc(point, global, :) = hessian(local, 1, :)
                        d2tgc(point, ncp + global, :) = hessian(local, 2, :)
                    end if
                end do
            end do
        end subroutine store_basis_row
    end subroutine basis_data_batch

    !> Scatter one local calculation in global order or the supplied control selection.
    pure recursive subroutine basis_data_point(xt, knot1, knot2, degree, nc, tgc, dtgc, d2tgc, elem, wrap_parameters, wc, side)
        real(rk), intent(in) :: xt(:)
        integer, intent(in), optional :: side(:)
        real(rk), intent(in), contiguous :: knot1(:), knot2(:)
        integer, intent(in) :: degree(2), nc(2)
        real(rk), allocatable, intent(out), optional :: tgc(:), dtgc(:, :), d2tgc(:, :)
        integer, intent(in), optional :: elem(:)
        logical, intent(in), optional :: wrap_parameters(:)
        real(rk), intent(in), contiguous, optional :: wc(:)
        real(rk) :: basis(product(degree + 1)), gradient(product(degree + 1), 2), hessian(product(degree + 1), 2, 2)
        integer :: first(2), l1, l2, local, global, selected, target, nselected, nwork, order

        ! For local weights, select the polynomial controls before applying the quotient rule.
        if (present(wc) .and. present(elem)) then
            if (size(wc) == size(elem) .and. size(wc) /= product(nc)) then
                block
                    real(rk), allocatable :: values(:), gradients(:, :)

                    if (present(dtgc) .or. present(d2tgc)) then
                        call basis_data_point(xt, knot1, knot2, degree, nc, values, gradients, &
                            d2tgc, elem, wrap_parameters, side = side)
                        if (present(d2tgc)) then
                            call normalize_rational_basis(values, wc, gradients, d2tgc)
                        else
                            call normalize_rational_basis(values, wc, gradients)
                        end if
                        if (present(dtgc)) call move_alloc(gradients, dtgc)
                    else if (present(tgc)) then
                        ! Apply local weights before the tensor product can underflow.
                        allocate(values(size(elem)))
                        call compute_basis_jet_2d(xt, knot1, knot2, degree, nc, 0, first, values, &
                            wrap_parameters = wrap_parameters, wc = wc, elem = elem, side = side)
                    end if
                    if (present(tgc)) call move_alloc(values, tgc)
                end block
                return
            end if
        end if

        nselected = product(nc)
        nwork = product(degree + 1)
        if (present(elem)) then
            nselected = size(elem)
            nwork = nselected
        end if
        if (present(tgc)) allocate(tgc(nselected), source = 0.0_rk)
        if (present(dtgc)) allocate(dtgc(nselected, 2), source = 0.0_rk)
        if (present(d2tgc)) allocate(d2tgc(2 * nselected, 2), source = 0.0_rk)
        order = 0
        if (present(dtgc)) order = 1
        if (present(d2tgc)) order = 2
        call compute_basis_jet_2d(xt, knot1, knot2, degree, nc, order, first, basis, gradient, hessian, &
            wrap_parameters, wc, side = side)
        do selected = 1, nwork
            local = selected
            global = first(1) + mod(local - 1, degree(1) + 1) + nc(1) * (first(2) + (local - 1) / (degree(1) + 1) - 1)
            target = global
            if (present(elem)) then
                global = elem(selected)
                if (global < 1 .or. global > product(nc)) cycle
                l1 = mod(global - 1, nc(1)) + 1 - first(1)
                l2 = (global - 1) / nc(1) + 1 - first(2)
                if (l1 < 0 .or. l1 > degree(1) .or. l2 < 0 .or. l2 > degree(2)) cycle
                local = l1 + (degree(1) + 1) * l2 + 1
                target = selected
            end if
            if (present(tgc)) tgc(target) = basis(local)
            if (present(dtgc)) dtgc(target, :) = gradient(local, :)
            if (present(d2tgc)) then
                d2tgc(target, :) = hessian(local, 1, :)
                d2tgc(nselected + target, :) = hessian(local, 2, :)
            end if
        end do
    end subroutine basis_data_point

    !> Fit polynomial tensor-product B-spline control points to parameterized data.
    !!
    !! `counts=[n1,n2]` defines the number of rows used. For a recognized
    !! direction-1-fastest Cartesian parameter grid, Kronecker separability is
    !! exploited through two directional banded normal-equation solves. If a
    !! directional factorization fails, two directional Householder QR solves
    !! preserve the Kronecker structure and avoid a dense tensor design.
    !! The grid test requires exactly `product(counts)` parameter and data rows.
    !! Repeated coordinates are compared componentwise against 32 times the
    !! larger of their ULPs and `epsilon(rk)` times that parameter direction's
    !! sampled span. No absolute unit floor is used. Otherwise the first
    !! `product(counts)` rows use one banded tensor-product normal equation, with
    !! a dense pivoted-QR fallback allocated only if Cholesky fails.
    !!
    !! The routine fits a polynomial tensor-product B-spline model. A surface
    !! with nonuniform weights is rejected without changing its controls; use
    !! [[nurbs_surface:fit_nurbs]] for a rational model. Uniform weights
    !! produce the same polynomial basis. `parameters` and `points` must provide enough finite rows,
    !! `parameters` must have at least two columns, `points` at least one, and each
    !! directional parameter set must give full-rank active-domain coverage.
    !! A successful fit invalidates cached sample points.
    !!
    !! All paths require numerical full column rank. The QR fallback diagnoses
    !! rank deficiency with code 1322 instead of returning nonunique controls.
    pure subroutine fit_bspline(self, parameters, points, counts)
        use forcad_core_algebra, only: solve_least_squares_qr, solve_spd_banded
        class(nurbs_surface), intent(inout) :: self
        real(rk), intent(in), contiguous :: parameters(:, :)
            !! Parameter pairs `[at least product(counts),2]`.
        real(rk), intent(in), contiguous :: points(:, :)
            !! Data coordinates `[at least product(counts),ncoord]`.
        integer, intent(in) :: counts(2)
            !! Directional data counts `[2]`, each at least the corresponding `nc`.
        real(rk), allocatable :: ttt(:, :), ttx(:, :), xsol(:, :), design(:, :)
        real(rk), allocatable :: g1band(:, :), g2band(:, :), rhs(:, :), rhs12(:, :), rhs21(:, :), sol12(:, :), &
            sol21(:, :)
        real(rk), allocatable :: phi1(:, :), phi2(:, :), design1(:, :), design2(:, :)
        real(rk), allocatable :: qr_rhs1(:, :), qr_rhs2(:, :)
        real(rk) :: n1(0:self%polynomial_degree(1)), n2(0:self%polynomial_degree(2)), ba, bb
        integer, allocatable :: f1(:), f2(:)
        real(rk) :: grid_tol, grid_scale(2), grid_value, reference_value
        integer :: i, n, dimension_count, ncp, row, col, i1, i2, bandwidth
        integer :: a1, a2, b1, b2, k, ia, ib, first1, first2
        logical :: tensor_grid, normal_ok
        logical :: ready

        call check_derivative_state(self, "fit_bspline", ready)
        if (.not. ready) return
        call check_fit_data(self%err, "fit_bspline", counts, self%control_counts, points, grid=parameters)
        if (.not. self%err%ok) return

        if (self%is_rational()) then
            call fit_rational_error(self%err)
            return
        end if

        n = counts(1) * counts(2)
        dimension_count = size(points, 2)
        ncp = self%control_counts(1) * self%control_counts(2)

        tensor_grid = size(parameters, 1) == n .and. size(points, 1) == n
        if (tensor_grid) then
            grid_scale(1) = maxval(parameters(:, 1)) - minval(parameters(:, 1))
            grid_scale(2) = maxval(parameters(:, 2)) - minval(parameters(:, 2))
            do i2 = 1, counts(2)
                do i1 = 1, counts(1)
                    row = (i2 - 1) * counts(1) + i1
                    grid_value = parameters(row, 1)
                    reference_value = parameters(i1, 1)
                    grid_tol = 32.0_rk * max(epsilon(1.0_rk) * grid_scale(1), abs(grid_value - nearest(grid_value, &
                        merge(-1.0_rk, 1.0_rk, grid_value > 0.0_rk))), abs(reference_value - nearest(reference_value, &
                        merge(-1.0_rk, 1.0_rk, reference_value > 0.0_rk))))
                    if (abs(grid_value - reference_value) > grid_tol) then
                        tensor_grid = .false.
                        exit
                    end if
                    grid_value = parameters(row, 2)
                    reference_value = parameters((i2 - 1) * counts(1) + 1, 2)
                    grid_tol = 32.0_rk * max(epsilon(1.0_rk) * grid_scale(2), abs(grid_value - nearest(grid_value, &
                        merge(-1.0_rk, 1.0_rk, grid_value > 0.0_rk))), abs(reference_value - nearest(reference_value, &
                        merge(-1.0_rk, 1.0_rk, reference_value > 0.0_rk))))
                    if (abs(grid_value - reference_value) > grid_tol) then
                        tensor_grid = .false.
                        exit
                    end if
                end do
                if (.not. tensor_grid) exit
            end do
        end if

        if (tensor_grid) then
            allocate(phi1(0:self%polynomial_degree(1), counts(1)), phi2(0:self%polynomial_degree(2), counts(2)))
            allocate(f1(counts(1)), f2(counts(2)))
            allocate(g1band(0:self%polynomial_degree(1), self%control_counts(1)), g2band(0:self%polynomial_degree(2), &
                self%control_counts(2)), rhs(ncp, dimension_count), source = 0.0_rk)

            do i1 = 1, counts(1)
                call basis_bspline_der(map_parameter(parameters(i1, 1), self%knots_u, self%control_counts(1), &
                    self%polynomial_degree(1), self%wrap_parameters(1)), self%knots_u, self%control_counts(1), &
                    self%polynomial_degree(1), 0, f1(i1), phi1(:, i1))
                do a1 = 0, self%polynomial_degree(1)
                    ia = f1(i1) + a1
                    if (ia < 1 .or. ia > self%control_counts(1)) cycle
                    ba = phi1(a1, i1)
                    do b1 = 0, self%polynomial_degree(1)
                        ib = f1(i1) + b1
                        if (ib < 1 .or. ib > self%control_counts(1)) cycle
                        if (ia >= ib) g1band(ia - ib, ib) = g1band(ia - ib, ib) + ba * phi1(b1, i1)
                    end do
                end do
            end do

            do i2 = 1, counts(2)
                row = (i2 - 1) * counts(1) + 1
                call basis_bspline_der(map_parameter(parameters(row, 2), self%knots_v, self%control_counts(2), &
                    self%polynomial_degree(2), self%wrap_parameters(2)), self%knots_v, self%control_counts(2), &
                    self%polynomial_degree(2), 0, f2(i2), phi2(:, i2))
                do a2 = 0, self%polynomial_degree(2)
                    ia = f2(i2) + a2
                    if (ia < 1 .or. ia > self%control_counts(2)) cycle
                    ba = phi2(a2, i2)
                    do b2 = 0, self%polynomial_degree(2)
                        ib = f2(i2) + b2
                        if (ib < 1 .or. ib > self%control_counts(2)) cycle
                        if (ia >= ib) g2band(ia - ib, ib) = g2band(ia - ib, ib) + ba * phi2(b2, i2)
                    end do
                end do
            end do

            do i2 = 1, counts(2)
                do i1 = 1, counts(1)
                    row = (i2 - 1) * counts(1) + i1
                    do a2 = 0, self%polynomial_degree(2)
                        if (f2(i2) + a2 < 1 .or. f2(i2) + a2 > self%control_counts(2)) cycle
                        do a1 = 0, self%polynomial_degree(1)
                            if (f1(i1) + a1 < 1 .or. f1(i1) + a1 > self%control_counts(1)) cycle
                            ia = (f2(i2) + a2 - 1) * self%control_counts(1) + f1(i1) + a1
                            ba = phi2(a2, i2) * phi1(a1, i1)
                            do k = 1, dimension_count
                                rhs(ia, k) = rhs(ia, k) + ba * points(row, k)
                            end do
                        end do
                    end do
                end do
            end do

            allocate(xsol(ncp, dimension_count))
            allocate(rhs12(self%control_counts(1), self%control_counts(2)), rhs21(self%control_counts(2), &
                self%control_counts(1)))
            normal_ok = .true.
            do k = 1, dimension_count
                do i2 = 1, self%control_counts(2)
                    do i1 = 1, self%control_counts(1)
                        rhs12(i1, i2) = rhs((i2 - 1) * self%control_counts(1) + i1, k)
                    end do
                end do
                sol12 = solve_spd_banded(g1band, rhs12)
                if (size(sol12, 1) /= self%control_counts(1) .or. size(sol12, 2) /= self%control_counts(2)) then
                    normal_ok = .false.
                    exit
                end if
                do i2 = 1, self%control_counts(2)
                    do i1 = 1, self%control_counts(1)
                        rhs21(i2, i1) = sol12(i1, i2)
                    end do
                end do
                sol21 = solve_spd_banded(g2band, rhs21)
                if (size(sol21, 1) /= self%control_counts(2) .or. size(sol21, 2) /= self%control_counts(1)) then
                    normal_ok = .false.
                    exit
                end if
                do i2 = 1, self%control_counts(2)
                    do i1 = 1, self%control_counts(1)
                        xsol((i2 - 1) * self%control_counts(1) + i1, k) = sol21(i2, i1)
                    end do
                end do
            end do
            if (normal_ok) then
                call move_alloc(xsol, self%controls)
                call invalidate_samples(self)
                return
            end if

            allocate(design1(counts(1), self%control_counts(1)), source = 0.0_rk)
            allocate(design2(counts(2), self%control_counts(2)), source = 0.0_rk)
            do i1 = 1, counts(1)
                do a1 = 0, self%polynomial_degree(1)
                    ia = f1(i1) + a1
                    if (ia < 1 .or. ia > self%control_counts(1)) cycle
                    design1(i1, ia) = phi1(a1, i1)
                end do
            end do
            do i2 = 1, counts(2)
                do a2 = 0, self%polynomial_degree(2)
                    ia = f2(i2) + a2
                    if (ia < 1 .or. ia > self%control_counts(2)) cycle
                    design2(i2, ia) = phi2(a2, i2)
                end do
            end do

            allocate(qr_rhs1(counts(1), counts(2) * dimension_count))
            do k = 1, dimension_count
                do i2 = 1, counts(2)
                    col = (k - 1) * counts(2) + i2
                    do i1 = 1, counts(1)
                        row = (i2 - 1) * counts(1) + i1
                        qr_rhs1(i1, col) = points(row, k)
                    end do
                end do
            end do
            sol12 = solve_least_squares_qr(design1, qr_rhs1)
            if (size(sol12, 1) /= self%control_counts(1) .or. size(sol12, 2) /= counts(2) * dimension_count) then
                call fit_rank_error(self%err)
                return
            end if

            allocate(qr_rhs2(counts(2), self%control_counts(1) * dimension_count))
            do k = 1, dimension_count
                do i1 = 1, self%control_counts(1)
                    col = (k - 1) * self%control_counts(1) + i1
                    do i2 = 1, counts(2)
                        qr_rhs2(i2, col) = sol12(i1, (k - 1) * counts(2) + i2)
                    end do
                end do
            end do
            sol21 = solve_least_squares_qr(design2, qr_rhs2)
            if (size(sol21, 1) /= self%control_counts(2) .or. size(sol21, 2) /= self%control_counts(1) * &
                dimension_count) then
                call fit_rank_error(self%err)
                return
            end if
            do k = 1, dimension_count
                do i2 = 1, self%control_counts(2)
                    do i1 = 1, self%control_counts(1)
                        xsol((i2 - 1) * self%control_counts(1) + i1, k) = sol21(i2, (k - 1) * self%control_counts(1) + &
                            i1)
                    end do
                end do
            end do
            call move_alloc(xsol, self%controls)
            call invalidate_samples(self)
            return
        end if

        bandwidth = self%polynomial_degree(2) * self%control_counts(1) + self%polynomial_degree(1)
        allocate(ttt(0:bandwidth, ncp), ttx(ncp, dimension_count), source = 0.0_rk)
        do i = 1, n
            call basis_bspline_der(map_parameter(parameters(i, 1), self%knots_u, self%control_counts(1), &
                self%polynomial_degree(1), self%wrap_parameters(1)), self%knots_u, self%control_counts(1), &
                self%polynomial_degree(1), 0, first1, n1)
            call basis_bspline_der(map_parameter(parameters(i, 2), self%knots_v, self%control_counts(2), &
                self%polynomial_degree(2), self%wrap_parameters(2)), self%knots_v, self%control_counts(2), &
                self%polynomial_degree(2), 0, first2, n2)
            do a2 = 0, self%polynomial_degree(2)
                if (first2 + a2 < 1 .or. first2 + a2 > self%control_counts(2)) cycle
                do a1 = 0, self%polynomial_degree(1)
                    if (first1 + a1 < 1 .or. first1 + a1 > self%control_counts(1)) cycle
                    ia = (first2 + a2 - 1) * self%control_counts(1) + first1 + a1
                    ba = n2(a2) * n1(a1)
                    do k = 1, dimension_count
                        ttx(ia, k) = ttx(ia, k) + ba * points(i, k)
                    end do
                    do b2 = 0, self%polynomial_degree(2)
                        if (first2 + b2 < 1 .or. first2 + b2 > self%control_counts(2)) cycle
                        do b1 = 0, self%polynomial_degree(1)
                            if (first1 + b1 < 1 .or. first1 + b1 > self%control_counts(1)) cycle
                            ib = (first2 + b2 - 1) * self%control_counts(1) + first1 + b1
                            bb = n2(b2) * n1(b1)
                            if (ia >= ib) ttt(ia - ib, ib) = ttt(ia - ib, ib) + ba * bb
                        end do
                    end do
                end do
            end do
        end do
        xsol = solve_spd_banded(ttt, ttx)
        if (size(xsol, 1) /= ncp .or. size(xsol, 2) /= dimension_count) then
            allocate(design(n, ncp), source = 0.0_rk)
            do i = 1, n
                call basis_bspline_der(map_parameter(parameters(i, 1), self%knots_u, self%control_counts(1), &
                    self%polynomial_degree(1), self%wrap_parameters(1)), self%knots_u, self%control_counts(1), &
                    self%polynomial_degree(1), 0, first1, n1)
                call basis_bspline_der(map_parameter(parameters(i, 2), self%knots_v, self%control_counts(2), &
                    self%polynomial_degree(2), self%wrap_parameters(2)), self%knots_v, self%control_counts(2), &
                    self%polynomial_degree(2), 0, first2, n2)
                do a2 = 0, self%polynomial_degree(2)
                    if (first2 + a2 < 1 .or. first2 + a2 > self%control_counts(2)) cycle
                    do a1 = 0, self%polynomial_degree(1)
                        if (first1 + a1 < 1 .or. first1 + a1 > self%control_counts(1)) cycle
                        ia = (first2 + a2 - 1) * self%control_counts(1) + first1 + a1
                        design(i, ia) = n2(a2) * n1(a1)
                    end do
                end do
            end do
            xsol = solve_least_squares_qr(design, points(1:n, :))
        end if
        if (size(xsol, 1) /= ncp .or. size(xsol, 2) /= dimension_count) then
            call fit_rank_error(self%err)
            return
        end if
        call move_alloc(xsol, self%controls)
        call invalidate_samples(self)
    end subroutine fit_bspline

    !> Alternately fit surface control points and positive rational weights.
    !!
    !! Control points and log-weights are updated from banded normal equations.
    !! Mean log-weight removal fixes projective scale at geometric mean weight
    !! one. Each trial weight vector is used to recompute its least-squares
    !! controls before the residual is tested. A trial is accepted only when
    !! its residual norm does not increase; otherwise controls and weights
    !! remain at the last accepted iterate and the damping is increased.
    !! Accepted trials reduce the damping. Log-weight steps outside the finite
    !! exponential range are rejected before exponentiation.
    !!
    !! With \(n=\mathtt{product(counts)}\) and residuals
    !! \(r_{ik}=S_k(u_i,v_i)-X_{ik}\), the monitored quantity is
    !!
    !! \[
    !! \rho=\frac{\sqrt{\sum_{i,k}r_{ik}^2}}{n\,n_{coord}}.
    !! \]
    !!
    !! This is not an RMS residual. After an accepted trial, iteration stops
    !! when \(0\le\rho_{old}-\rho\le
    !! \mathtt{tolerance}\max(1,\rho_{old})\), or when
    !! \(\lVert r\rVert_2^2\le\epsilon_{\mathrm{mach}}
    !! \max(1,\lVert X\rVert_2^2)\). The latter recognizes a fit at the
    !! attainable accuracy of the normal-equation solves without accepting an
    !! increasing trial. The default tolerance is
    !! \(\sqrt{\epsilon_{\mathrm{mach}}}\). Exhausting `max_iterations` sets diagnostic
    !! code 109 and retains the last accepted controls and weights. Only
    !! controls, weights and rational-state metadata change. Accepted controls
    !! invalidate cached sample points.
    !! Inputs must provide enough finite rows and at least two parameter columns
    !! and one coordinate column, with `counts>=nc` componentwise, `max_iterations>0`,
    !! `tolerance>=0`, and finite, nonnegative regularization/damping values. The
    !! objective is nonconvex.
    !!
    !! Damped least-squares references: K. Levenberg, "A Method for the Solution
    !! of Certain Non-Linear Problems in Least Squares," *Quarterly of Applied
    !! Mathematics* 2 (1944), 164--168
    !! ([doi:10.1090/qam/10666](https://doi.org/10.1090/qam/10666)); D. W.
    !! Marquardt, "An Algorithm for Least-Squares Estimation of Nonlinear
    !! Parameters," *Journal of the Society for Industrial and Applied
    !! Mathematics* 11 (1963), 431--441
    !! ([doi:10.1137/0111030](https://doi.org/10.1137/0111030)).
    pure subroutine fit_nurbs(self, parameters, points, counts, max_iterations, tolerance, regularization, damping, &
        weight_regularization)
        use forcad_core_algebra, only: solve_spd_banded
        class(nurbs_surface), intent(inout) :: self
        real(rk), intent(in), contiguous :: parameters(:, :)
            !! Parameter pairs `[at least product(counts),2]`.
        real(rk), intent(in), contiguous :: points(:, :)
            !! Data coordinates `[at least product(counts),ncoord]`.
        integer, intent(in) :: counts(2)
            !! Directional data counts `[2]`.
        integer, intent(in), optional :: max_iterations
            !! Optional positive iteration limit; default 30.
        real(rk), intent(in), optional :: tolerance
            !! Optional nonnegative relative decrease tolerance; default `sqrt(epsilon(rk))`.
        real(rk), intent(in), optional :: regularization
            !! Optional nonnegative control-point diagonal regularization.
        real(rk), intent(in), optional :: damping
            !! Optional nonnegative initial log-weight damping.
        real(rk), intent(in), optional :: weight_regularization
            !! Optional nonnegative additional log-weight regularization.
        real(rk), parameter :: damping_max = sqrt(huge(1.0_rk))
        real(rk), parameter :: log_weight_max = log(huge(1.0_rk)) - 1.0_rk
        real(rk), parameter :: log_weight_min = log(tiny(1.0_rk)) + 1.0_rk
        real(rk), allocatable :: ttt(:, :), ttx(:, :), v(:), xsol(:, :)
        real(rk), allocatable :: jband(:, :), jrhs(:, :), delta_u(:, :)
        real(rk) :: n1(0:self%polynomial_degree(1)), n2(0:self%polynomial_degree(2))
        real(rk) :: cg(size(points, 2))
        real(rk) :: bval, cost_prev, cost_now, cost_sum, cost_reduction, damp, data_scale, denom
        real(rk) :: epss, ha, hb, resid, ta, tb
        real(rk) :: fit_tolerance, control_penalty, mu, weight_penalty
        integer :: dimension_count, it, iteration_limit, n, ncp, i, k, a1, a2, b1, b2, ia, ib, first1, first2, bandwidth
        logical :: converged, trial_pending
        logical :: ready

        call check_derivative_state(self, "fit_nurbs", ready)
        if (.not. ready) return
        call check_fit_data(self%err, "fit_nurbs", counts, self%control_counts, points, grid=parameters)
        if (.not. self%err%ok) return

        dimension_count = size(points, 2)
        n = counts(1) * counts(2)
        ncp = self%control_counts(1) * self%control_counts(2)
        iteration_limit = 30
        fit_tolerance = sqrt(epsilon(0.0_rk))
        control_penalty = 0.0_rk
        mu = sqrt(epsilon(0.0_rk))
        weight_penalty = sqrt(epsilon(0.0_rk))
        epss = 10.0_rk * epsilon(0.0_rk)
        if (present(max_iterations)) iteration_limit = max_iterations
        if (present(tolerance)) fit_tolerance = tolerance
        if (present(regularization)) control_penalty = regularization
        if (present(damping)) mu = damping
        if (present(weight_regularization)) weight_penalty = weight_regularization

        call check_fit_settings(iteration_limit, fit_tolerance, control_penalty, mu, weight_penalty, self%err)
        if (.not. self%err%ok) return
        mu = min(mu, damping_max)
        weight_penalty = min(weight_penalty, damping_max)

        if (n <= 0 .or. ncp < 2) then
            call fit_size_error(self%err)
            return
        end if

        if (allocated(self%weights)) then
            if (size(self%weights) /= ncp) deallocate(self%weights)
        end if
        if (.not. allocated(self%weights)) allocate(self%weights(ncp), source = 1.0_rk)

        allocate(v(ncp))
        v = log(max(self%weights, epss))
        v = v - sum(v) / real(ncp, rk)
        self%weights = exp(v)
        self%rational = nonuniform_weights(self%weights)

        bandwidth = self%polynomial_degree(2) * self%control_counts(1) + self%polynomial_degree(1)
        allocate(ttt(0:bandwidth, ncp), ttx(ncp, dimension_count))
        allocate(jband(0:bandwidth, ncp), jrhs(ncp, 1))

        data_scale = 0.0_rk
        do i = 1, n
            do k = 1, dimension_count
                data_scale = data_scale + points(i, k) * points(i, k)
            end do
        end do
        data_scale = max(1.0_rk, data_scale)
        cost_prev = huge(1.0_rk)
        converged = .false.
        trial_pending = .false.

        do it = 1, iteration_limit
            ttt = 0.0_rk
            ttx = 0.0_rk
            do i = 1, n
                call basis_bspline_der(map_parameter(parameters(i, 1), self%knots_u, self%control_counts(1), &
                    self%polynomial_degree(1), self%wrap_parameters(1)), self%knots_u, self%control_counts(1), &
                    self%polynomial_degree(1), 0, first1, n1)
                call basis_bspline_der(map_parameter(parameters(i, 2), self%knots_v, self%control_counts(2), &
                    self%polynomial_degree(2), self%wrap_parameters(2)), self%knots_v, self%control_counts(2), &
                    self%polynomial_degree(2), 0, first2, n2)
                denom = 0.0_rk
                do a2 = 0, self%polynomial_degree(2)
                    if (first2 + a2 < 1 .or. first2 + a2 > self%control_counts(2)) cycle
                    do a1 = 0, self%polynomial_degree(1)
                        if (first1 + a1 < 1 .or. first1 + a1 > self%control_counts(1)) cycle
                        ia = (first2 + a2 - 1) * self%control_counts(1) + first1 + a1
                        denom = denom + n2(a2) * n1(a1) * self%weights(ia)
                    end do
                end do
                if (abs(denom) < epss) denom = sign(epss, denom)
                do a2 = 0, self%polynomial_degree(2)
                    if (first2 + a2 < 1 .or. first2 + a2 > self%control_counts(2)) cycle
                    do a1 = 0, self%polynomial_degree(1)
                        if (first1 + a1 < 1 .or. first1 + a1 > self%control_counts(1)) cycle
                        ia = (first2 + a2 - 1) * self%control_counts(1) + first1 + a1
                        ta = n2(a2) * n1(a1) * self%weights(ia) / denom
                        do k = 1, dimension_count
                            ttx(ia, k) = ttx(ia, k) + ta * points(i, k)
                        end do
                        do b2 = 0, self%polynomial_degree(2)
                            if (first2 + b2 < 1 .or. first2 + b2 > self%control_counts(2)) cycle
                            do b1 = 0, self%polynomial_degree(1)
                                if (first1 + b1 < 1 .or. first1 + b1 > self%control_counts(1)) cycle
                                ib = (first2 + b2 - 1) * self%control_counts(1) + first1 + b1
                                if (ia >= ib) then
                                    tb = n2(b2) * n1(b1) * self%weights(ib) / denom
                                    ttt(ia - ib, ib) = ttt(ia - ib, ib) + ta * tb
                                end if
                            end do
                        end do
                    end do
                end do
            end do
            if (control_penalty > 0.0_rk) then
                do concurrent (integer :: j = 1:ncp)
                    ttt(0, j) = ttt(0, j) + control_penalty
                end do
            end if
            xsol = solve_spd_banded(ttt, ttx)
            if (size(xsol, 1) /= ncp .or. size(xsol, 2) /= dimension_count .or. any(.not. ieee_is_finite(xsol))) then
                if (trial_pending) then
                    do concurrent (integer :: j = 1:ncp)
                        self%weights(j) = exp(v(j))
                    end do
                    mu = min(damping_max, 10.0_rk * max(mu, sqrt(epsilon(1.0_rk))))
                    trial_pending = .false.
                    cycle
                end if
                call fit_control_failure(self%err)
                return
            end if

            cost_sum = 0.0_rk
            jband = 0.0_rk
            jrhs = 0.0_rk
            do i = 1, n
                call basis_bspline_der(map_parameter(parameters(i, 1), self%knots_u, self%control_counts(1), &
                    self%polynomial_degree(1), self%wrap_parameters(1)), self%knots_u, self%control_counts(1), &
                    self%polynomial_degree(1), 0, first1, n1)
                call basis_bspline_der(map_parameter(parameters(i, 2), self%knots_v, self%control_counts(2), &
                    self%polynomial_degree(2), self%wrap_parameters(2)), self%knots_v, self%control_counts(2), &
                    self%polynomial_degree(2), 0, first2, n2)
                denom = 0.0_rk
                do a2 = 0, self%polynomial_degree(2)
                    if (first2 + a2 < 1 .or. first2 + a2 > self%control_counts(2)) cycle
                    do a1 = 0, self%polynomial_degree(1)
                        if (first1 + a1 < 1 .or. first1 + a1 > self%control_counts(1)) cycle
                        ia = (first2 + a2 - 1) * self%control_counts(1) + first1 + a1
                        denom = denom + n2(a2) * n1(a1) * self%weights(ia)
                    end do
                end do
                if (abs(denom) < epss) denom = sign(epss, denom)
                cg = 0.0_rk
                do a2 = 0, self%polynomial_degree(2)
                    if (first2 + a2 < 1 .or. first2 + a2 > self%control_counts(2)) cycle
                    do a1 = 0, self%polynomial_degree(1)
                        if (first1 + a1 < 1 .or. first1 + a1 > self%control_counts(1)) cycle
                        ia = (first2 + a2 - 1) * self%control_counts(1) + first1 + a1
                        ta = n2(a2) * n1(a1) * self%weights(ia) / denom
                        do k = 1, dimension_count
                            cg(k) = cg(k) + ta * xsol(ia, k)
                        end do
                    end do
                end do
                do k = 1, dimension_count
                    resid = cg(k) - points(i, k)
                    cost_sum = cost_sum + resid * resid
                    do a2 = 0, self%polynomial_degree(2)
                        if (first2 + a2 < 1 .or. first2 + a2 > self%control_counts(2)) cycle
                        do a1 = 0, self%polynomial_degree(1)
                            if (first1 + a1 < 1 .or. first1 + a1 > self%control_counts(1)) cycle
                            ia = (first2 + a2 - 1) * self%control_counts(1) + first1 + a1
                            bval = n2(a2) * n1(a1)
                            ha = bval * self%weights(ia) * (xsol(ia, k) - cg(k)) / denom
                            jrhs(ia, 1) = jrhs(ia, 1) + ha * resid
                            do b2 = 0, self%polynomial_degree(2)
                                if (first2 + b2 < 1 .or. first2 + b2 > self%control_counts(2)) cycle
                                do b1 = 0, self%polynomial_degree(1)
                                    if (first1 + b1 < 1 .or. first1 + b1 > self%control_counts(1)) cycle
                                    ib = (first2 + b2 - 1) * self%control_counts(1) + first1 + b1
                                    if (ia >= ib) then
                                        hb = n2(b2) * n1(b1) * self%weights(ib) * (xsol(ib, k) - cg(k)) / denom
                                        jband(ia - ib, ib) = jband(ia - ib, ib) + ha * hb
                                    end if
                                end do
                            end do
                        end do
                    end do
                end do
            end do
            cost_now = sqrt(cost_sum) / real(n * dimension_count, rk)

            if (trial_pending) then
                if (.not. ieee_is_finite(cost_now) .or. cost_now > cost_prev) then
                    do concurrent (integer :: j = 1:ncp)
                        self%weights(j) = exp(v(j))
                    end do
                    mu = min(damping_max, 10.0_rk * max(mu, sqrt(epsilon(1.0_rk))))
                    trial_pending = .false.
                    cycle
                end if
                cost_reduction = cost_prev - cost_now
                call move_alloc(xsol, self%controls)
                call invalidate_samples(self)
                v = log(self%weights)
                v = v - sum(v) / real(ncp, rk)
                self%weights = exp(v)
                self%rational = nonuniform_weights(self%weights)
                mu = max(sqrt(epsilon(1.0_rk)), 0.3_rk * mu)
                trial_pending = .false.
                if (cost_reduction <= fit_tolerance * max(1.0_rk, cost_prev)) then
                    converged = .true.
                    exit
                end if
                cost_prev = cost_now
            else
                if (.not. ieee_is_finite(cost_now)) then
                    call fit_cost_failure(self%err)
                    return
                end if
                call move_alloc(xsol, self%controls)
                call invalidate_samples(self)
                cost_prev = cost_now
            end if

            if (cost_sum <= epsilon(1.0_rk) * data_scale) then
                converged = .true.
                exit
            end if

            damp = max(mu + weight_penalty, sqrt(epsilon(1.0_rk)))
            do concurrent (integer :: j = 1:ncp)
                jband(0, j) = jband(0, j) + damp
            end do

            delta_u = solve_spd_banded(jband, jrhs)
            if (size(delta_u, 1) /= ncp .or. size(delta_u, 2) /= 1 .or. any(.not. ieee_is_finite(delta_u))) then
                call fit_weight_failure(self%err)
                return
            end if
            delta_u(:, 1) = v - delta_u(:, 1)
            delta_u(:, 1) = delta_u(:, 1) - sum(delta_u(:, 1)) / real(ncp, rk)
            if (any(.not. ieee_is_finite(delta_u(:, 1))) .or. maxval(delta_u(:, 1)) > log_weight_max .or. &
                minval(delta_u(:, 1)) < log_weight_min) then
                mu = min(damping_max, 10.0_rk * max(mu, sqrt(epsilon(1.0_rk))))
            else
                do concurrent (integer :: j = 1:ncp)
                    self%weights(j) = exp(delta_u(j, 1))
                end do
                trial_pending = .true.
            end if
        end do

        if (.not. converged) then
            if (trial_pending) then
                do concurrent (integer :: j = 1:ncp)
                    self%weights(j) = exp(v(j))
                end do
            end if
            self%rational = nonuniform_weights(self%weights)
            call fit_nonconvergence(self%err)
        end if
    end subroutine fit_nurbs
end module forcad_core_surface

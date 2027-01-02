! author: Seyed Ali Ghasemi
! license: BSD 3-Clause

!> Curves represented by B-spline and NURBS bases.
!!
!! A curve of degree \(p\), control points \(\mathbf{P}_i\), positive weights
!! \(w_i\), and B-spline basis functions \(N_{i,p}\) is evaluated as
!!
!! \[\mathbf{C}(u)=
!!   \frac{\sum_{i=1}^{n_c}N_{i,p}(u)w_i\mathbf{P}_i}
!!        {\sum_{i=1}^{n_c}N_{i,p}(u)w_i}.\]
!!
!! Control subscripts in this module's formulas are one-based to match Fortran
!! storage; the conventional zero-based \(i=0,\ldots,n\) notation is equivalent
!! under \(n_c=n+1\).
!!
!! With \(W(u)=\sum_jN_{j,p}(u)w_j\), the rational basis is
!! \(R_i(u)=N_{i,p}(u)w_i/W(u)\). Positive weights imply \(W(u)>0\) on
!! the active domain. At parameter values where the requested derivatives
!! exist,
!!
!! \[
!! R_i(u)\ge 0,\qquad \sum_iR_i(u)=1,\qquad
!! \sum_iR_i^{(k)}(u)=0\quad(k>0).
!! \]
!!
!! Polynomial basis derivatives vanish for \(k>p\), but rational derivatives
!! generally do not: differentiating the quotient introduces derivatives of
!! \(1/W\) at all orders supported by the spline's local smoothness.
!! Rational evaluation is invariant under the projective gauge
!! \(w_i\mapsto\alpha w_i\), \(\alpha>0\). Rational values scale nonzero
!! weighted basis contributions; derivative recurrences share a weight gauge.
!! Homogeneous refinement selects a common representable gauge for weights and
!! weighted controls and restores the original weights afterward.
!! Rational geometric derivatives use the nested quotient form
!! \((S'-\mathbf C W')/W\), avoiding an explicit \(W^2\).
!!
!! Omitting weights or using exactly equal weights selects the polynomial
!! B-spline form; every nonconstant positive weight list uses rational
!! normalization. Control points use `[control point, physical coordinate]`
!! storage. The active parameter interval is
!! `[knot(degree+1), knot(nc+1)]` in Fortran indexing.
!!
!! Any finite, nondecreasing knot vector satisfying the spline-space size,
!! multiplicity, and positive-active-interval invariants is accepted. This
!! includes uniform or nonuniform, clamped, one-sided clamped, unclamped, and
!! periodic-form vectors. A complete cyclic knot extension together with
!! repeated control points and weights is verified by
!! [[nurbs_curve:parameter_topology]]; malformed periodic-form data remain
!! valid bounded splines rather than being mislabeled as periodic. Parameter
!! wrapping is an independent evaluation policy and does not impose topology.
!!
!! At an interior knot of multiplicity \(s\), a degree-\(p\) spline space has
!! guaranteed continuity \(C^{p-s}\); special control data may yield smoother
!! geometry. A full multiplicity \(p+1\) separates adjacent pieces. Endpoint
!! interpolation is guaranteed only when the corresponding endpoint is clamped
!! with multiplicity \(p+1\). Geometry and basis queries accept `side=-1` or
!! `side=1` to evaluate the adjacent span at the knot. The default takes the
!! right trace internally. At a closed endpoint both sides use the inward trace.
!!
!! Refinement operates on homogeneous controls
!! \(\mathbf H_i=(w_i\mathbf P_i,w_i)\) and preserves
!! \(\mathbf C_{\mathrm{old}}(u)=\mathbf C_{\mathrm{new}}(u)\) to working
!! precision on the active domain. Knot insertion and positive degree elevation
!! preserve a verified periodic topology, including its exterior extension and
!! repeated control rows. Other non-clamped representations are converted by
!! degree elevation to an equivalent active-domain open-clamped form. Interior
!! knot removal applies the bounded removal test to a guarded cyclic extension
!! for periodic data and commits only complete periodic removals. For integration,
!!
!! \[
!! \mathrm dL=\left\lVert\frac{\partial\mathbf C}{\partial u}\right\rVert
!! \mathrm du .
!! \]
!!
!! The [[nurbs_curve]] API includes evaluation, arbitrary-order basis
!! derivatives, IGA element data, geometry-preserving knot insertion and degree elevation,
!! tolerance-controlled knot removal, quadrature, fitting, discrete and local
!! continuous nearest-point searches, transformations, and VTK/IGES export.
!! Recoverable failures are reported in [[nurbs_curve:err]]. Unless a procedure
!! explicitly documents an output on failure, callers must inspect that
!! diagnostic before using returned data.
!!
!! **Primary reference:** L. Piegl and W. Tiller, *The NURBS Book*, 2nd ed.,
!! Springer, 1997.
!! [doi:10.1007/978-3-642-59223-2](https://doi.org/10.1007/978-3-642-59223-2).
!! **Finite-range reference:** IEEE, *IEEE Standard for Floating-Point
!! Arithmetic*, IEEE Std 754-2019, 2019.
!! [IEEE 754-2019](https://standards.ieee.org/ieee/754/6210/).
module forcad_core_curve

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

    use fordebug, only: debug

    use forcad_core_analysis, only: analysis_data, spline_analysis, spline_field, sample_spline_field
    use forcad_core_algebra, only: repelem, unique
    use forcad_core_controls, only: check_coordinates, edit_coordinate, edit_coordinates, edit_weight, edit_weights, &
        initialize_weights, get_array, nonuniform_weights, valid_weights
    use forcad_core_diagnostics, only: check_fit_settings, empty_knot_interval, missing_controls, check_quadrature, &
        invalid_spline, quadrature_failure, return_issue, sample_overflow, invalid_grid_embedding, &
        check_mapped_cells, mapping_dimension_error, mapping_extent_error, mapping_range_error, invalid_query_grid, invalid_trace, &
        missing_knots, negative_order, nonfinite_query, check_fit_data, fit_rank_error, fit_rational_error, &
        missing_filename, missing_samples, fit_control_failure, fit_cost_failure, fit_size_error, fit_weight_failure, &
        fit_nonconvergence
    use forcad_core_export, only: save_iges_sections, write_vtk
    use forcad_core_frames, only: coordinate_frame
    use forcad_core_grid, only: cells_c0, ndgrid
    use forcad_core_integration, only: curve_frame, tensor_ansatz, tensor_ansatz_element, gauss_legendre, measure_counts
    use forcad_core_kinds, only: rk
    use forcad_core_knots, only: breakpoint_count, breakpoint_knots, check_tensor_count, uniform_knots, uniform_space, &
        check_interior_parameter, check_knot_vector, update_knot_values, valid_trace_side, active_knots, &
        active_span_count, compute_multiplicity, knot_end, knot_start, map_parameter, map_parameter_values, &
        periodic_topology, query_parameter_axis, reparameterize_knots, valid_knot_vector
    use forcad_core_projection, only: nearest_sample_index, nearest_spline_point
    use forcad_core_refinement, only: check_refinement_source, coarsen_control_lines, reduce_control_lines, &
        refine_control_net, restrict_control_net
    use forcad_core_splines, only: basis_bspline_der, basis_bspline_der_all_active, bezier_element_data, &
        geometry_derivative, normalize_rational_basis, reorient_patch, spline_connectivity, spline_span_plan, &
        tensor_basis_derivative_at, tensor_basis_derivatives2_local
    use forcad_core_transforms, only: spatial_transform, place_frame_controls, affine_map, transform_geometry

    implicit none(type, external)

    private
    integer, parameter, public :: fixed_orientation = 1, minimum_twist = 2
    public :: transform_curve_set
    public :: nurbs_curve
    public :: basis_data_point, basis_data_batch

    !> Mutable B-spline or NURBS curve.
    !!
    !! Construct a valid curve with [[nurbs_curve:define]]. Sampling with
    !! [[nurbs_curve:sample]] caches geometry points and their parameters;
    !! [[nurbs_curve:evaluate]] evaluates requested parameters without requiring
    !! that cache. Refinement preserves the spline mapping where the underlying
    !! operation is exact, but changes control and element topology.
    !!
    !! `degree` means polynomial degree; the corresponding order is
    !! `degree+1`. Knot and control-point indices exposed by this API are
    !! one-based. Weights must be finite and strictly positive. Control
    !! coordinates are required to be finite and have at least one component;
    !! every constructor validates these requirements before replacing geometry.
    !!
    !! Inspect `err%has_error()` before using a result. The diagnostic category
    !! identifies the operation's domain and the code identifies the cause.
    !! A warning may accompany a usable result. Read `err%get_suggestion()`
    !! for recovery guidance, then call `err%reset()` before retrying.
    !!
    !! @note Query methods return allocatable copies of owned arrays. Private
    !! storage prevents direct external mutation; mutating methods validate the
    !! core state they replace.
    !! @endnote
    !!
    !! Fixed-shape edits retain parameters for sample() to refresh.
    !! Connectivity is computed on demand from the current spline space.
    type :: nurbs_curve
        real(rk), private :: sample_bound = -1.0_rk !! Conservative magnitude bound, unknown after resampling.
        real(rk), allocatable, private :: controls(:, :) !! Control points `[nc,ncoord]`.
        real(rk), allocatable, private :: sample_points(:, :) !! Cached sampled points `[ng,ncoord]`.
        real(rk), allocatable, private :: weights(:) !! Positive control weights `[nc]`.
        real(rk), allocatable, private :: parameter_grid(:) !! Parameters of cached samples `[ng]`.
        real(rk), allocatable, private :: knots_u(:) !! Nondecreasing knot vector `[nc+degree+1]`.
        integer, private :: polynomial_degree = 0 !! Polynomial degree \(p\).
        integer, private :: control_size = 0 !! Number of control points.
        integer, private :: sample_size = 0 !! Number of cached geometry points.
        logical, private :: rational = .false. !! True when nonuniform weights affect the basis.
        logical, private :: wrap_parameters = .false. !! Apply modulo mapping on evaluation.
        integer, allocatable, private :: mapped_cells(:, :) !! Explicit cells supplied to to_nurbs only.

        type(debug) :: err !! Recoverable diagnostic state for the most recent failed operation.
    contains

        ! Construction
        procedure, private :: define_knots !! Set an explicit knot vector, control points, and optional weights.
        procedure, private :: define_ordinates !! Embed scalar control ordinates on the X axis.
        procedure, private :: define_breakpoints !! Build a knot vector from breakpoints, degree, and continuity.
        procedure, private :: define_bezier !! Construct a Bezier or rational Bezier curve.
        procedure, private :: define_uniform !! Construct an open uniform curve from degree and size.
        !> Define geometry or initialize a spline space for fitting.
        generic :: define => define_knots, define_ordinates, define_breakpoints, define_bezier, define_uniform
        procedure :: circle !! Construct an exact rational circle.
        procedure :: half_circle !! Construct an exact rational semicircle.
        procedure :: c_shape !! Construct the predefined planar C-shaped curve.
        procedure, non_overridable :: arc => arc_curve
        procedure, non_overridable :: fillet => fillet_curve
        procedure, non_overridable :: chamfer => chamfer_curve
        procedure :: clear !! Release all owned and derived curve data while preserving diagnostics.

        ! Geometry and parameter space
        procedure :: is_valid !! Report whether complete, internally consistent curve geometry is stored.
        procedure :: is_rational !! Report whether nonuniform weights affect the current basis.
        procedure :: in_xy_plane
        procedure :: line_axis !! Return the axis of a straight curve embedded in up to three dimensions.
        procedure, non_overridable :: corners => corners_curve
        procedure :: coordinate_count !! Physical dimension, zero without controls.
        procedure, private :: all_control_counts !! Return the control-point count.
        procedure, private :: axis_control_count !! Return the control-point count after validating direction 1.
        generic :: control_count => all_control_counts, axis_control_count !! Query the control-point count.
        procedure, private :: all_degrees !! Return the polynomial degree.
        procedure, private :: axis_degree !! Return the degree after validating direction 1.
        generic :: degree => all_degrees, axis_degree !! Query the polynomial degree.
        procedure, private :: knot_vector !! Return the complete knot vector.
        procedure, private :: knot_value !! Return one knot value.
        generic :: knots => knot_vector, knot_value !! Query knot-vector data.
        procedure :: multiplicity !! Return multiplicities of all distinct stored knots.
        procedure :: continuity !! Return \(p-s\) metadata for all distinct stored knots.
        procedure :: parameter_wrapping !! Report whether modulo parameter mapping is enabled.
        procedure :: parameter_topology !! Classify the stored parameter topology.

        ! Control data
        procedure, private :: all_control_points !! Return all control points.
        procedure, private :: control_point !! Return one control point.
        procedure, private :: control_coordinate !! Return one coordinate of one control point.
        generic :: control_points => all_control_points, control_point, control_coordinate !! Query control-point data.
        procedure :: weight => effective_weight !! Effective weight at a one-based control index.
        procedure :: stored_weights !! Owned copy, empty for implicit unit weights.
        procedure, private :: set_control_coordinate, replace_controls
        generic :: set_control_points => set_control_coordinate, replace_controls
            !! Replace finite controls, retaining the sampling parameters.
        procedure, private :: set_weight, replace_weights
        generic :: set_weights => set_weight, replace_weights
            !! Replace positive weights, retaining the sampling parameters.
        procedure :: set_knots !! Move interior knot groups without changing the controls or weights.
        procedure :: infer_degree !! Infer the degree from knot and control-point counts.
        procedure :: infer_control_count !! Compute the control-point count implied by knots and degree.

        ! Evaluation and sampling
        procedure, private :: evaluate_point, evaluate_points
        generic :: evaluate => evaluate_point, evaluate_points !! Evaluate points without changing sampled geometry.
        procedure :: sample !! Sample the curve and cache parameters and points.
        procedure :: has_samples !! Whether evaluated points are cached.
        procedure :: sample_count !! Return the number of cached geometry points.
        procedure :: parameters !! Return parameters associated with cached geometry points.
        procedure, private :: all_sample_points !! Return all cached geometry points.
        procedure, private :: sample_point !! Return one cached geometry point.
        procedure, private :: sample_coordinate !! Return one coordinate of one cached point.
        generic :: samples => all_sample_points, sample_point, sample_coordinate !! Query cached geometry points.
        procedure :: nearest_sample !! Select the nearest cached geometry sample.
        procedure :: closest_point !! Compute a bounded continuous nearest-point candidate with optional warm start.

        ! Editing and fitting
        procedure, non_overridable :: placed => placed_curve
        procedure, private :: transform_matrix, transform_object
        generic :: transform => transform_matrix, transform_object
        procedure :: insert_knots !! Insert knots while preserving active-domain geometry.
        procedure :: remove_knots !! Remove knots that pass an internal roundoff-scaled geometry test.
        procedure :: refine !! Subdivide active knot spans with an optional degree increase.
        procedure :: elevate_degree !! Elevate degree while preserving the active-domain geometry.
        procedure :: reduce_degree !! Reduce degree under one physical geometry-error budget.
        procedure :: reverse !! Reverse the parameter direction on the original domain.
        procedure, private :: reparameterize_interval, reparameterize_axes
        generic :: reparameterize => reparameterize_interval, reparameterize_axes !! Rescale or reorder parameter axes.
        procedure :: restrict !! Extract a bounded parameter interval without reparameterization.
        procedure :: split => split_patch !! Split into two bounded curves at an interior parameter.
        procedure, private :: bezier_element, bezier_all
        generic :: bezier => bezier_element, bezier_all !! Extract one exact Bezier element or decompose the patch.
        procedure :: fit_bspline !! Fit polynomial control points by structured least squares.
        procedure :: fit_nurbs !! Fit control points and positive weights by damped nonlinear least squares.
        procedure :: to_nurbs !! Map rows by their first coordinate to the parameter interval and cache the curve.

        ! Basis values and derivatives
        procedure, private :: basis_batch !! Evaluate all rational basis functions at many parameters.
        procedure, private :: basis_point !! Evaluate all rational basis functions at one parameter.
        generic :: basis => basis_batch, basis_point !! Evaluate the dense rational or polynomial basis.
        procedure, private :: derivative_batch !! Evaluate first parametric basis derivatives at many points.
        procedure, private :: derivative_point !! Evaluate first parametric basis derivatives at one point.
        generic :: derivative => derivative_batch, derivative_point !! Evaluate first parametric basis derivatives.
        procedure, private :: derivative2_batch !! Evaluate second parametric basis derivatives at many points.
        procedure, private :: derivative2_point !! Evaluate second parametric basis derivatives at one point.
        generic :: derivative2 => derivative2_batch, derivative2_point !! Evaluate second parametric basis derivatives.
        procedure, private :: derivative_order_batch !! Evaluate a requested basis derivative order at many points.
        procedure, private :: derivative_order_point !! Evaluate a requested basis derivative order at one point.
        generic :: derivative_order => derivative_order_batch, derivative_order_point
            !! Evaluate dense derivatives of any order.
        procedure, private :: derivative_order_active_batch !! Evaluate only locally active derivatives at many points.
        procedure, private :: derivative_order_active_point !! Evaluate only locally active derivatives at one point.
        !> Evaluate only locally active derivatives.
        generic :: derivative_order_active => derivative_order_active_batch, derivative_order_active_point

        ! Elements and integration
        procedure :: analysis !! Initialize named sets and fields in the selected IGA numbering.
        procedure :: evaluate_field !! Evaluate local rational coefficients or a constant span result.
        procedure :: sample_field !! Sample result components on a uniform grid without changing the owner.
        procedure :: elements !! Build nonzero-span IGA element connectivity.
        procedure :: dof_shape !! Independent control counts after identifying periodic layers.
        procedure :: dof_map !! Map stored periodic controls to independent cyclic degrees of freedom.
        procedure :: ansatz !! Evaluate element-local physical basis data and differential length.
        procedure :: ansatz_element !! Evaluate all quadrature data for one analysis element.
        procedure :: length => integrate_length !! Integrate curve length with elementwise Gauss-Legendre quadrature.

        ! Display connectivity
        procedure :: control_cells !! Build line connectivity for the control polygon.
        procedure :: sample_cells !! Build line connectivity for cached curve samples.
        procedure :: parameter_cells !! Build line connectivity for the sampled parameter curve.
        procedure :: map_parameters !! Build the embedded active parameter line.

        ! Exchange
        procedure :: export_controls !! Export the control polygon in legacy VTK format.
        procedure :: export_samples !! Export cached curve samples in legacy VTK format.
        procedure :: export_parameters !! Export the sampled parameter curve in legacy VTK format.
        procedure :: export_mapped_parameters !! Export parameter-grid lines embedded in physical space.
        procedure :: export_iges !! Export the curve as IGES entity 126.
    end type nurbs_curve

    !> Evaluate polynomial or rational curve points from explicit spline data.
    !! This implementation generic is private; use [[nurbs_curve:evaluate]] in
    !! user code so validation and parameter-mapping policy remain attached to
    !! the object.
    interface evaluate_net
        module procedure evaluate_net_points
        module procedure evaluate_net_point
    end interface evaluate_net

    !> Evaluate only the requested dense basis data using local-support scratch.
    interface compute_basis_data
        module procedure basis_data_batch
        module procedure basis_data_point
    end interface compute_basis_data

    interface
        !> Construct an exact planar rational semicircle.
        !!
        !! Two quadratic rational quarter-arcs span the upper half-plane over
        !! `[0,1]`; the result is embedded at `center(3)`. A negative radius
        !! rotates the semicircle by \(\pi\); zero collapses it to the center.
        pure module subroutine half_circle(self, center, radius, frame)
            implicit none(type, external)
            class(nurbs_curve), intent(inout) :: self
            real(rk), contiguous, intent(in) :: center(:)
            real(rk), intent(in) :: radius
                !! Signed radii set the orientation. The geometric radius is the absolute value of each input radius.
            type(coordinate_frame), optional, intent(in) :: frame
        end subroutine half_circle

        pure module function placed_curve(self, frame) result(value)
            implicit none(type, external)
            class(nurbs_curve), intent(in) :: self
            type(coordinate_frame), intent(in) :: frame
            type(nurbs_curve) :: value
        end function placed_curve

        pure module subroutine arc_curve(self, frame, radius, start, sweep_angle, error)
            implicit none(type, external)
            class(nurbs_curve), intent(inout) :: self
            type(coordinate_frame), intent(in) :: frame
            real(rk), intent(in) :: radius, start, sweep_angle
            character(:), allocatable, intent(out) :: error
        end subroutine arc_curve

        pure module function corners_curve(self) result(value)
            implicit none(type, external)
            class(nurbs_curve), intent(in) :: self
            integer, allocatable :: value(:)
        end function corners_curve

        pure module subroutine fillet_curve(self, profile, corners, radius, detail, trim_points)
            implicit none(type, external)
            class(nurbs_curve), intent(inout) :: self
            type(nurbs_curve), intent(in) :: profile
            integer, intent(in) :: corners(:)
            real(rk), intent(in) :: radius
            character(:), allocatable, optional, intent(out) :: detail
            real(rk), allocatable, optional, intent(out) :: trim_points(:, :, :)
        end subroutine fillet_curve

        pure module subroutine chamfer_curve(self, profile, corners, distance, detail, distance_out, trim_points)
            implicit none(type, external)
            class(nurbs_curve), intent(inout) :: self
            type(nurbs_curve), intent(in) :: profile
            integer, intent(in) :: corners(:)
            real(rk), intent(in) :: distance
            real(rk), optional, intent(in) :: distance_out
            character(:), allocatable, optional, intent(out) :: detail
            real(rk), allocatable, optional, intent(out) :: trim_points(:, :, :)
        end subroutine chamfer_curve
    end interface

contains

    !> Default IDs index stored controls. Use shared for compact periodic IDs.
    pure subroutine analysis(self, data, shared)
        class(nurbs_curve), intent(in) :: self
        type(analysis_data), intent(inout) :: data
        logical, optional, intent(in) :: shared
        integer, allocatable :: numbering(:)
        integer :: spans

        call data%err%reset()
        if (.not. self%is_valid()) then
            call invalid_spline(data%err, "analysis")
            return
        end if
        spans = active_span_count(self%knots_u, self%control_size, self%polynomial_degree)
        if (present(shared)) then
            if (shared) then
                if (self%dof_shape() < self%control_size) numbering = self%dof_map()
            end if
        end if
        call spline_analysis(data, 1, [0, self%control_size], [0, spans], numbering)
    end subroutine analysis

    pure subroutine evaluate_field(self, data, id, parameters, values, ok, patch)
        class(nurbs_curve), intent(in) :: self
        type(analysis_data), intent(in) :: data
        integer, intent(in) :: id
        real(rk), intent(in) :: parameters
        real(rk), intent(out) :: values(:)
        logical, intent(out) :: ok
        integer, optional, intent(in) :: patch

        ok = .false.
        if (.not. self%err%ok .or. .not. allocated(self%controls)) return
        call spline_field(data, id, [parameters], values, ok, patch, [self%control_size], &
            [self%polynomial_degree], [self%wrap_parameters], self%weights, self%rational, &
            self%knots_u)
    end subroutine evaluate_field

    pure subroutine sample_field(self, data, id, samples, values, ok, patch, centers)
        class(nurbs_curve), intent(in) :: self
        type(analysis_data), intent(in) :: data
        integer, intent(in) :: id
        integer, intent(in) :: samples(:)
        real(rk), intent(out) :: values(:, :)
        logical, intent(out) :: ok
        logical, optional, intent(in) :: centers
        integer, optional, intent(in) :: patch

        ok = .false.
        if (.not. self%err%ok .or. .not. allocated(self%controls)) return
        call sample_spline_field(data, id, samples, values, ok, patch, [self%control_size], &
            [self%polynomial_degree], [self%wrap_parameters], self%weights, self%rational, &
            self%knots_u, centers = centers)
    end subroutine sample_field

    pure subroutine transform_object(self, placement)
        use forcad_core_transforms, only: placement_map
        class(nurbs_curve), intent(inout) :: self
        type(spatial_transform), intent(in) :: placement

        type(affine_map) :: map
        type(debug) :: issue
        logical :: mirror

        if (.not. self%err%ok) return
        call placement_map(placement, map, mirror, issue)
        if (issue%ok) call place_curve(self, map, issue)
        if (.not. issue%ok) self%err = issue
    end subroutine transform_object

    !> Physical coordinate count without evaluating an unavailable allocatable.

    pure subroutine line_axis(self, origin, direction, valid)
        class(nurbs_curve), intent(in) :: self
        real(rk), intent(out) :: origin(3), direction(3)
        logical, intent(out) :: valid
        real(rk) :: chord(3), delta(3), length, scale
        integer :: i, n

        valid = .false.
        origin = 0.0_rk
        direction = 0.0_rk
        if (.not. self%is_valid() .or. self%polynomial_degree < 1) return
        n = size(self%controls, 2)
        if (n > 3 .or. self%parameter_wrapping()) return
        origin(:n) = self%evaluate(self%knots(self%polynomial_degree + 1))
        chord = 0.0_rk
        chord(:n) = self%evaluate(self%knots(self%control_size + 1)) - origin(:n)
        length = norm2(chord)
        if (.not. ieee_is_finite(length) .or. length <= 0.0_rk) return
        direction = chord / length
        delta = 0.0_rk
        do i = 1, self%control_size
            delta(:n) = self%controls(i, :) - origin(:n)
            scale = max(length, norm2(delta))
            if (norm2(delta - dot_product(delta, direction) * direction) > 64.0_rk * epsilon(length) * scale) return
        end do
        valid = .true.
    end subroutine line_axis

    !> True when the control net lies in the world XY plane.
    pure logical function in_xy_plane(self) result(planar)
        class(nurbs_curve), intent(in) :: self
        planar = .false.
        if (.not. allocated(self%controls)) return
        planar = size(self%controls, 2) == 2
        if (size(self%controls, 2) == 3) planar = all(self%controls(:, 3) == 0.0_rk)
    end function in_xy_plane

    !> Apply one affine transformation to the curve in place.
    !!
    !! Control points and an existing sampled-geometry cache are transformed by
    !!
    !! \[
    !! \widetilde{\mathbf x}
    !! =\mathbf c+\mathbf A(\mathbf x-\mathbf c)+\mathbf b ,
    !! \]
    !!
    !! with `linear` \(=\mathbf A\), optional `pivot` \(=\mathbf c\), and
    !! optional `offset` \(=\mathbf b\). Because the NURBS basis is a
    !! partition of unity,
    !!
    !! \[
    !! \sum_i R_i\widetilde{\mathbf P}_i
    !! =\mathbf c+\mathbf A
    !!   \left(\sum_iR_i\mathbf P_i-\mathbf c\right)+\mathbf b ,
    !! \]
    !!
    !! so transforming the control polygon gives the exact affine image of the
    !! curve. Knots, weights, parameters, and connectivity remain unchanged.
    !! A singular `linear` map is mathematically valid but may reduce geometric
    !! rank and therefore invalidate an IGA mapping.
    pure subroutine transform_matrix(self, linear, offset, pivot, spatial, invertible, angles)
        class(nurbs_curve), intent(inout) :: self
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
    pure subroutine place_curve(patch, map, err)
        type(nurbs_curve), intent(inout) :: patch
        type(affine_map), intent(inout) :: map
        type(debug), intent(inout) :: err

        call map%place(patch%controls, patch%sample_points, patch%sample_bound, err)
    end subroutine place_curve

    !> Validate all members before writing any controls or cached samples.
    pure subroutine transform_curve_set(patches, err, linear, translation, center, spatial, angles, invertible)
        type(nurbs_curve), intent(inout) :: patches(:)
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
    end subroutine transform_curve_set

    !> Report whether the defining curve geometry is complete and consistent.
    !!
    !! A valid curve has \(n_c\) finite control points with at least one
    !! physical coordinate, a degree \(0\le p<n_c\), and a finite
    !! nondecreasing knot vector satisfying
    !! \(\operatorname{size}(U)=n_c+p+1\). If explicit weights are stored,
    !! exactly \(n_c\) finite positive values are required and the cached
    !! rational classification must agree with them. Sample and connectivity
    !! caches are derived state and are not inspected.
    pure function is_valid(self) result(ok)
        class(nurbs_curve), intent(in) :: self
            !! Curve geometry to inspect.
        logical :: ok

        ok = .false.
        if (.not. self%err%ok) return
        if (.not. allocated(self%knots_u) .or. .not. allocated(self%controls)) return
        if (.not. valid_knot_vector(self%knots_u, self%control_size, self%polynomial_degree)) return
        if (size(self%controls, 1) /= self%control_size .or. size(self%controls, 2) < 1) return
        if (.not. all(ieee_is_finite(self%controls))) return

        if (allocated(self%weights)) then
            if (size(self%weights) /= self%control_size .or. .not. valid_weights(self%weights)) return
            if (self%rational .neqv. nonuniform_weights(self%weights)) return
        else if (self%rational) then
            return
        end if

        ok = .true.
    end function is_valid

    !> Replace the curve with explicit knot and control data.
    !!
    !! The knot vector must be finite, nondecreasing, have size
    !! `size(points,1)+degree+1`, have no multiplicity above `degree+1`, and define
    !! a positive active interval. If `degree` is absent it is inferred from
    !! this size relation. `points` must contain at least one control row and one
    !! finite coordinate component. The operation validates coordinates, knots,
    !! and weights before replacing any core state.
    !!
    pure subroutine define_knots(self, knots_u, points, weights, degree, wrap_parameters)
        class(nurbs_curve), intent(inout) :: self
            !! Curve to replace; an existing diagnostic must be cleared first.
        real(rk), intent(in), contiguous :: knots_u(:)
            !! Complete knots_u vector, including knots outside the active interval.
        real(rk), intent(in), contiguous :: points(:, :)
            !! Control points `[nc,ncoord]`, with `ncoord>=1`.
        real(rk), intent(in), contiguous, optional :: weights(:)
            !! Optional finite positive weights `[nc]`.
        integer, intent(in), optional :: degree
            !! Optional polynomial degree; inferred when absent.
        logical, intent(in), optional :: wrap_parameters
            !! Enable half-open modulo evaluation on the active interval.
        integer :: effective_degree, counts
        logical :: wrap, ok

        if (.not. self%err%ok) return

        call check_coordinates(points, "define", self%err)
        if (.not. self%err%ok) return

        counts = size(points, 1)
        wrap = .false.
        if (present(wrap_parameters)) wrap = wrap_parameters
        if (present(degree)) then
            effective_degree = degree
        else
            effective_degree = size(knots_u) - counts - 1
        end if

        call check_knot_vector(knots_u, counts, effective_degree, ok, self%err)
        if (.not. ok) return
        call initialize_weights(self%weights, weights, counts, self%rational, self%err)
        if (.not. self%err%ok) return

        call invalidate_samples(self)
        self%controls = points
        self%control_size = counts
        self%knots_u = knots_u
        self%polynomial_degree = effective_degree
        self%wrap_parameters = wrap
    end subroutine define_knots

    !> Evaluate all quadrature points of one curve analysis element.
    !!
    !! This is the batched counterpart of [[nurbs_curve:ansatz]]. It evaluates
    !! the same rational basis, tangential physical gradients, optional
    !! arc-length second derivatives, and weighted differential lengths, while
    !! constructing the quadrature rule and locating the knot span only once.
    !! The local basis index is the first array dimension so every quadrature
    !! column is contiguous:
    !!
    !! - `Tgc(nlocal,nquadrature)`;
    !! - `dTgc_dXg(nlocal,ncoord,nquadrature)`;
    !! - `dL(nquadrature)`;
    !! - optional `Xg(ncoord,nquadrature)` and `dXg_dXt(ncoord,1,nquadrature)`; and
    !! - optional `d2Tgc_dXg2(nlocal,nquadrature)`.
    !!
    !! Allocatable outputs have `intent(inout)`: storage with the required
    !! shape is reused, while a shape change triggers reallocation. This avoids
    !! one allocation per quadrature point in element assembly. If evaluation
    !! fails at any point, every returned entry is reset to zero and the
    !! diagnostic identifies the failure. Optional `diagnostic` uses caller-owned
    !! diagnostics and leaves `self%err` unchanged for parallel element assembly.
    !! Without it, the existing sticky object diagnostic is retained.
    !!
    !! The formulas, strict regularity policy, and references are those of
    !! [[nurbs_curve:ansatz]].
    pure subroutine ansatz_element(self, ie, tgc, dtgc_dxg, dl, quadrature_order, xg, d2tgc_dxg2, strict, diagnostic, &
        dxg_dxt, dmeasure_dxc, dmeasure_dlogwc, dgradient_dxc, dgradient_dlogwc, djacobian_dxc, djacobian_dlogwc)
        class(nurbs_curve), intent(inout) :: self
        integer, intent(in) :: ie
            !! One-based active element index.
        real(rk), allocatable, intent(inout) :: tgc(:, :), dtgc_dxg(:, :, :), dl(:)
            !! Basis `[nlocal,nq]`, physical gradients `[nlocal,ncoord,nq]`, weighted lengths `[nq]`.
        integer, intent(in), optional :: quadrature_order
            !! Positive quadrature count; default degree+1.
        real(rk), allocatable, intent(inout), optional :: xg(:, :), d2tgc_dxg2(:, :)
            !! Points `[ncoord,nq]` and second arc-length derivatives `[nlocal,nq]`.
        logical, intent(in), optional :: strict
            !! Reject singular tangents and reversed one-coordinate mappings.
        type(debug), intent(out), optional :: diagnostic
            !! Caller-owned diagnostic; leaves the object diagnostic unchanged.
        real(rk), allocatable, intent(inout), optional :: dxg_dxt(:, :, :)
            !! Raw parametric Jacobians `[ncoord,1,nq]`, before tangent normalization.
        real(rk), allocatable, intent(inout), optional :: dmeasure_dxc(:, :, :), dmeasure_dlogwc(:, :)
            !! Derivatives of weighted length with respect to active Euclidean controls and log weights.
        real(rk), allocatable, intent(inout), optional :: dgradient_dxc(:, :, :, :, :), dgradient_dlogwc(:, :, :, :)
            !! Physical gradient derivatives indexed by basis, component, active control, and (for coordinates) design
            !! component.
        real(rk), allocatable, intent(inout), optional :: djacobian_dxc(:, :, :), djacobian_dlogwc(:, :, :, :)
            !! Raw Jacobian derivatives for controls (A,alpha,q) and log weights (i,alpha,A,q).
        integer :: counts(1)

        counts = self%polynomial_degree + 1
        if (present(quadrature_order)) counts = quadrature_order
        call tensor_ansatz_element(self%controls, self%weights, self%rational, [self%polynomial_degree], &
            [self%control_size], self%knots_u, object_err = self%err, err = diagnostic, ie = ie, basis = tgc, &
            gradient = dtgc_dxg, measure = dl, ngauss = counts, strict = strict, xg = xg, dxg_dxt = dxg_dxt, &
            curve_second = d2tgc_dxg2, dmeasure_dxc = dmeasure_dxc, dmeasure_dlogwc = dmeasure_dlogwc, &
            dgradient_dxc = dgradient_dxc, dgradient_dlogwc = dgradient_dlogwc, djacobian_dxc = djacobian_dxc, &
            djacobian_dlogwc = djacobian_dlogwc)
    end subroutine ansatz_element

    !> Export knot-span parameter lines evaluated in physical space.
    !! Every nonzero active span receives at least `res` samples, with shared
    !! endpoints emitted once. The curve embedding must have two or three
    !! coordinates. `encoding` is forwarded to the legacy VTK writer.
    impure subroutine export_mapped_parameters(self, filename, res, encoding)
        class(nurbs_curve), intent(inout) :: self
        character(len = *), intent(in) :: filename
            !! Destination VTK path.
        integer, intent(in), optional :: res
            !! Minimum points per active span; default 10, minimum 2.
        character(len = *), intent(in), optional :: encoding
            !! Optional legacy VTK encoding selector.
        real(rk), allocatable :: xg(:, :)
        integer, allocatable :: elemconn(:, :)

        call self%map_parameters(xg = xg, elemconn = elemconn, res = res)
        if (.not. self%err%ok) return

        call write_vtk(filename = filename, points = xg, elemconn = elemconn, vtkcelltype = 4, &
            encoding = encoding, err = self%err)
    end subroutine export_mapped_parameters

    !> Build the active parameter line embedded in physical space.
    !!
    !! `Xg` contains the evaluated line points and the single row of `elemConn`
    !! is VTK polyline connectivity. No file is written.
    impure subroutine map_parameters(self, xg, elemconn, res)
        class(nurbs_curve), intent(inout) :: self
        real(rk), allocatable, intent(out) :: xg(:, :)
        integer, allocatable, intent(out) :: elemconn(:, :)
        integer, intent(in), optional :: res
        real(rk), allocatable :: u(:), ur(:), ur_eval(:)
        integer :: nspan, res_min, n, o, ncoord

        if (.not. self%err%ok) return

        if (.not. allocated(self%controls)) then
            call missing_controls(self%err, "map_parameters")
            return
        end if

        if (.not. allocated(self%knots_u)) then
            call missing_knots(self%err, "map_parameters")
            return
        end if

        ncoord = size(self%controls, 2)
        if (ncoord < 2 .or. ncoord > 3) then
            call invalid_grid_embedding(self%err, "map_parameters")
            return
        end if

        res_min = 10
        if (present(res)) res_min = max(2, res)

        u = active_knots(self%knots_u, self%control_size, self%polynomial_degree)
        if (size(u) < 2) then
            call empty_knot_interval(self%err)
            return
        end if

        nspan = size(u) - 1
        n = nspan * (res_min - 1) + 1
        allocate(ur(n), elemconn(1, n))

        do concurrent (integer :: s = 1:nspan, r = 1:res_min - 1) local(o)
            o = (s - 1) * (res_min - 1)
            ur(o + r) = u(s) + (u(s + 1) - u(s)) * real(r - 1, rk) / real(res_min - 1, rk)
        end do
        ur(n) = u(size(u))
        ur_eval = ur

        if (self%is_rational()) then
            xg = evaluate_net(ur_eval, self%knots_u, self%polynomial_degree, self%control_size, n, self%controls, &
                self%weights, self%wrap_parameters)
        else
            xg = evaluate_net(ur_eval, self%knots_u, self%polynomial_degree, self%control_size, n, self%controls, &
                wrap_parameters = self%wrap_parameters)
        end if

        do concurrent (integer :: r = 1:n)
            elemconn(1, r) = r
        end do
    end subroutine map_parameters

    !> Replace the curve with scalar control ordinates embedded on the x-axis.
    !! The one-dimensional `points` input becomes a three-coordinate control array
    !! `[points,0,0]`. Knot, degree, weight, and wrapping rules are identical to the
    !! rank-two-control-array `define` overload.
    pure subroutine define_ordinates(self, knots_u, points, weights, degree, wrap_parameters)
        class(nurbs_curve), intent(inout) :: self
        real(rk), intent(in), contiguous :: knots_u(:)
            !! Complete knots_u vector.
        real(rk), intent(in), contiguous :: points(:)
            !! Scalar control ordinates `[nc]`.
        real(rk), intent(in), contiguous, optional :: weights(:)
            !! Optional finite positive weights `[nc]`.
        integer, intent(in), optional :: degree
            !! Optional polynomial degree; inferred when absent.
        logical, intent(in), optional :: wrap_parameters
            !! Enable modulo evaluation on the active interval.
        real(rk), allocatable :: controls(:, :)

        if (.not. self%err%ok) return
        allocate(controls(size(points), 3), source = 0.0_rk)
        controls(:, 1) = points
        call self%define_knots(knots_u, controls, weights, degree, wrap_parameters)
    end subroutine define_ordinates

    !> Construct a spline space from breakpoints and requested continuities.
    !!
    !! `continuity(i)` is converted to knot multiplicity `degree-continuity(i)`
    !! for each parameter node according to `compute_knot_vector`. Optional
    !! control data must match the resulting count. Breakpoints must be finite
    !! and strictly increasing. Values
    !! \(-1\leq\mathtt{continuity(i)}\leq p-1\) retain a breakpoint with
    !! multiplicity \(p-\mathtt{continuity(i)}\); `-1` therefore gives full
    !! multiplicity \(p+1\). The value `continuity(i)=p` omits that breakpoint
    !! from the knot vector. The generated vector is validated before object
    !! state changes. If `points` is absent, any previously stored control points
    !! are released and the result is a spline space for subsequent fitting,
    !! not complete curve geometry. Optional weights are retained only when
    !! explicitly supplied.
    pure subroutine define_breakpoints(self, breaks_u, degree, continuity_u, points, weights)
        class(nurbs_curve), intent(inout) :: self
        real(rk), intent(in), contiguous :: breaks_u(:)
            !! Finite, strictly increasing breakpoint values.
        integer, intent(in) :: degree
            !! Polynomial degree.
        integer, intent(in), contiguous :: continuity_u(:)
            !! One value per breakpoint in `-1:degree`; `degree` omits the breakpoint.
        real(rk), intent(in), contiguous, optional :: points(:, :)
            !! Optional control points `[computed_nc,ncoord]`.
        real(rk), intent(in), contiguous, optional :: weights(:)
            !! Optional finite positive weights `[computed_nc]`.
        real(rk), allocatable :: u_knots(:)
        integer :: degrees(1), counts(1), ncp

        if (.not. self%err%ok) return
        degrees = degree
        call breakpoint_count(breaks_u, degrees(1), continuity_u, counts(1), self%err)
        if (.not. self%err%ok) return
        call check_tensor_count(counts, ncp, self%err, points)
        if (.not. self%err%ok) return
        if (present(points)) then
            call check_coordinates(points, "define", self%err)
            if (.not. self%err%ok) return
        end if
        call breakpoint_knots(breaks_u, degrees(1), continuity_u, counts(1) + degrees(1) + 1, u_knots)
        call install_space(self, u_knots, counts, degrees, ncp, points, weights)
    end subroutine define_breakpoints

    !> Construct a Bezier or rational Bezier curve on \([0,1]\).
    !! The degree is `size(points,1)-1` and both endpoint knots have multiplicity
    !! `degree+1`.
    pure subroutine define_bezier(self, points, weights)
        class(nurbs_curve), intent(inout) :: self
        real(rk), intent(in), contiguous :: points(:, :)
            !! Bezier control points `[degree+1,ncoord]`.
        real(rk), intent(in), contiguous, optional :: weights(:)
            !! Optional finite positive Bezier weights `[degree+1]`.

        call initialize_uniform(self, [size(points, 1)], points, weights)
    end subroutine define_bezier

    !> Construct a clamped open-uniform B-spline or NURBS curve on \([0,1]\).
    !! Interior knots are uniformly spaced and simple.
    pure subroutine define_uniform(self, degree, counts, points, weights)
        class(nurbs_curve), intent(inout) :: self
        integer, intent(in) :: degree
            !! Polynomial degree satisfying `0<=degree<counts`.
        integer, intent(in) :: counts
            !! Number of control points.
        real(rk), intent(in), contiguous :: points(:, :)
            !! Control points `[counts,ncoord]`.
        real(rk), intent(in), contiguous, optional :: weights(:)
            !! Optional finite positive weights `[counts]`.

        call initialize_uniform(self, [counts], points, weights, [degree])
    end subroutine define_uniform

    pure subroutine initialize_uniform(self, nc, xc, wc, degree)
        class(nurbs_curve), intent(inout) :: self
        integer, intent(in) :: nc(:)
        real(rk), intent(in) :: xc(:, :)
        real(rk), optional, intent(in) :: wc(:)
        integer, optional, intent(in) :: degree(:)
        integer :: degrees(1)
        real(rk), allocatable :: u_knots(:)

        if (.not. self%err%ok) return
        call uniform_space(nc, xc, degrees, self%err, degree)
        if (.not. self%err%ok) return
        call uniform_knots(nc(1), degrees(1), u_knots)
        call install_space(self, u_knots, nc(:1), degrees, size(xc, 1), xc, wc)
    end subroutine initialize_uniform

    !> Adopt generated knots only after all inputs pass. An absent control net defines a spline space.
    pure subroutine install_space(self, u_knots, counts, degrees, ncp, xc, wc)
        class(nurbs_curve), intent(inout) :: self
        real(rk), allocatable, intent(inout) :: u_knots(:)
        integer, intent(in) :: counts(1), degrees(1), ncp
        real(rk), optional, intent(in) :: xc(:, :), wc(:)

        call initialize_weights(self%weights, wc, ncp, self%rational, self%err)
        if (.not. self%err%ok) return
        call invalidate_samples(self)
        call move_alloc(u_knots, self%knots_u)
        self%polynomial_degree = degrees(1)
        self%control_size = counts(1)
        self%wrap_parameters = .false.
        if (present(xc)) then
            self%controls = xc
        else if (allocated(self%controls)) then
            deallocate(self%controls)
        end if
    end subroutine install_space

    !> Sample and cache curve geometry.
    !!
    !! With explicit `parameters`, those parameters are evaluated. Otherwise, when
    !! `counts` is present, uniformly spaced samples cover the active interval
    !! (both ends are included when `counts>1`). If both are omitted, an existing
    !! cached parameter vector is reused; absence of all three is an error.
    !! Parameters and geometry samples are committed
    !! together after validation; a failed request preserves the previous cache.
    pure subroutine sample(self, counts, parameters)
        class(nurbs_curve), intent(inout) :: self
        integer, intent(in), optional :: counts
            !! Number of generated samples when `parameters` is absent.
        real(rk), intent(in), contiguous, optional :: parameters(:)
            !! Optional explicit parameter vector.
        real(rk), allocatable :: grid(:), points(:, :)
        logical :: valid

        if (.not. self%err%ok) return
        if (.not. allocated(self%controls)) then
            call missing_controls(self%err, "sample")
            return
        end if
        call query_parameters(self, "sample", grid, valid, counts, parameters)
        if (.not. valid) return

        if (self%is_rational()) then
            points = evaluate_net(grid, self%knots_u, self%polynomial_degree, self%control_size, size(grid), &
                self%controls, self%weights, self%wrap_parameters)
        else
            points = evaluate_net(grid, self%knots_u, self%polynomial_degree, self%control_size, size(grid), &
                self%controls, wrap_parameters = self%wrap_parameters)
        end if
        if (.not. all(ieee_is_finite(points))) then
            call sample_overflow(self%err)
            return
        end if
        if (present(counts) .or. present(parameters)) then
            if (allocated(self%mapped_cells)) deallocate(self%mapped_cells)
        end if
        self%sample_size = size(grid)
        call move_alloc(grid, self%parameter_grid)
        call move_alloc(points, self%sample_points)
        self%sample_bound = -1.0_rk
    end subroutine sample

    !> Evaluate one curve point or parametric derivative.
    !! Returns a vector of physical coordinate dimension. Outside-domain values
    !! evaluate to the zero basis unless parameter wrapping is enabled.
    !! A nonfinite parameter or unavailable geometry returns an empty vector.
    pure function evaluate_point(self, parameters, order, side) result(xg)
        class(nurbs_curve), intent(in) :: self
        integer, intent(in), optional :: side !! Trace per direction: -1 left, 0 default, +1 right.
        real(rk), intent(in) :: parameters
        integer, intent(in), optional :: order !! Nonnegative parametric derivative order; omitted means position.
        real(rk), allocatable :: xg(:), rows(:, :)

        rows = evaluate_points(self, [parameters], order, side)
        xg = reshape(rows, [size(rows)])
    end function evaluate_point

    !> Evaluate arbitrary parameter rows without modifying caches or diagnostics.
    !! Strided inputs are accepted. A valid empty batch returns [0,ncoord];
    !! nonfinite parameters or missing geometry return [0,0].
    pure function evaluate_points(self, parameters, order, side) result(xg)
        class(nurbs_curve), intent(in) :: self
        integer, intent(in), optional :: side !! Trace per direction: -1 left, 0 default, +1 right.
        real(rk), intent(in) :: parameters(:)
        integer, intent(in), optional :: order !! Nonnegative order; omitted means position.
        real(rk), allocatable :: xg(:, :)
        integer :: selected(1), trace(1)

        trace = curve_trace(side)
        selected = 0
        if (present(order)) selected(1) = order
        if (any(selected < 0) .or. .not. curve_geometry_ready(self) .or. .not. valid_trace_side(trace, 1) .or. &
            .not. all(ieee_is_finite(parameters))) then
            allocate(xg(0, 0))
            return
        end if
        if (any(selected > 0)) then
            call geometry_derivative(parameters, [self%control_size], [self%polynomial_degree], self%knots_u, &
                self%controls, self%weights, selected, [self%wrap_parameters], xg, side = trace)
        else if (self%is_rational()) then
            xg = evaluate_net(parameters, self%knots_u, self%polynomial_degree, self%control_size, size(parameters), &
                self%controls, self%weights, self%wrap_parameters, side = side)
        else
            xg = evaluate_net(parameters, self%knots_u, self%polynomial_degree, self%control_size, size(parameters), &
                self%controls, wrap_parameters = self%wrap_parameters, side = side)
        end if
    end function evaluate_points

    !> Constant-work validation of stored geometry shapes before read-only queries.
    pure logical function curve_geometry_ready(self) result(ready)
        class(nurbs_curve), intent(in) :: self
        ready = .false.
        if (.not. self%err%ok .or. .not. allocated(self%controls) .or. .not. allocated(self%knots_u)) return
        if (self%polynomial_degree < 0 .or. self%control_size <= self%polynomial_degree) return
        if (size(self%controls, 1) /= self%control_size .or. size(self%controls, 2) < 1) return
        if (size(self%knots_u) /= self%control_size + self%polynomial_degree + 1) return
        if (allocated(self%weights)) then
            if (size(self%weights) /= self%control_size) return
        end if
        ready = .true.
    end function curve_geometry_ready

    !> Parameterize rows by their first coordinate and cache the mapped curve.
    !!
    !! The first column of `points` is affinely mapped from its data range
    !! \([x_{\min},x_{\max}]\) to the active knot interval \([u_a,u_b]\):
    !!
    !! \[
    !! u_i=u_a+\frac{X_{i1}-x_{\min}}{x_{\max}-x_{\min}}(u_b-u_a).
    !! \]
    !!
    !! Other columns of `points` do not affect the parameterization. The routine
    !! atomically replaces the cached parameter-point pairs
    !! \((u_i,\mathbf C(u_i))\), the sample count, and sampled visualization
    !! connectivity. When `cells` is absent, consecutive input rows are
    !! connected as a piecewise-linear curve.
    pure subroutine to_nurbs(self, points, cells)
        class(nurbs_curve), intent(inout) :: self
            !! Initialized curve whose sampled geometry cache is replaced.
        real(rk), intent(in), contiguous :: points(:, :)
            !! Ordering data `[npoint,ncolumn]`; column 1 must have nonzero range.
        integer, intent(in), contiguous, optional :: cells(:, :)
            !! One-based line, quadrilateral or hexahedral cells for the supplied point rows.
        real(rk), allocatable :: xt(:)
        real(rk), allocatable :: xg_new(:, :)
        real(rk) :: min_x1, max_x1

        if (.not. self%err%ok) return

        if (.not. allocated(self%controls)) then
            call missing_controls(self%err, "to_nurbs")
            return
        end if
        if (.not. allocated(self%knots_u)) then
            call missing_knots(self%err, "to_nurbs")
            return
        end if
        if (size(points, 1) < 1 .or. size(points, 2) < 1) then
            call mapping_dimension_error(self%err)
            return
        end if
        call check_mapped_cells(self%err, cells, size(points, 1), 2)
        if (.not. self%err%ok) return

        min_x1 = minval(points(:, 1))
        max_x1 = maxval(points(:, 1))
        if (max_x1 <= min_x1) then
            call mapping_extent_error(self%err)
            return
        end if

        call map_parameter_values(points(:, 1), min_x1, max_x1, knot_start(self%knots_u, self%control_size, &
            self%polynomial_degree), knot_end(self%knots_u, self%control_size, self%polynomial_degree), xt, self%err)
        if (.not. self%err%ok) return
        xg_new = self%evaluate(xt)
        if (size(xg_new, 1) /= size(points, 1) .or. .not. all(ieee_is_finite(xg_new))) then
            call mapping_range_error(self%err)
            return
        end if
        call move_alloc(xt, self%parameter_grid)
        call move_alloc(xg_new, self%sample_points)
        self%sample_bound = -1.0_rk
        self%sample_size = size(self%parameter_grid)

        if (allocated(self%mapped_cells)) deallocate(self%mapped_cells)
        if (present(cells)) self%mapped_cells = cells
    end subroutine to_nurbs

    !> Return an allocatable copy of the complete control polygon.
    !! The result has shape `[nc,ncoord]`, or `[0,0]` when unavailable.
    pure function all_control_points(self) result(xc)
        class(nurbs_curve), intent(in) :: self
        real(rk), allocatable :: xc(:, :)

        call get_array(self%controls, xc, self%err%ok)
    end function all_control_points

    !> Return an allocatable copy of control point `n`.
    !! The result has size `ncoord`, or zero for an invalid index or state.
    pure function control_point(self, index) result(xc)
        class(nurbs_curve), intent(in) :: self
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

    !> Return coordinate `coordinate` of control point `n`.
    !! Zero denotes an invalid index or unavailable control data.
    pure elemental function control_coordinate(self, index, coordinate) result(xc)
        class(nurbs_curve), intent(in) :: self
        integer, intent(in) :: index
        integer, intent(in) :: coordinate
        real(rk) :: xc

        xc = 0.0_rk
        if (.not. self%err%ok .or. .not. allocated(self%controls)) return
        if (index < lbound(self%controls, 1) .or. index > ubound(self%controls, 1)) return
        if (coordinate < lbound(self%controls, 2) .or. coordinate > ubound(self%controls, 2)) return

        xc = self%controls(index, coordinate)
    end function control_coordinate

    !> Return an allocatable copy of all cached geometry points.
    !! The result has shape `[ng,ncoord]`, or `[0,0]` when unavailable.
    pure function all_sample_points(self) result(xg)
        class(nurbs_curve), intent(in) :: self
        real(rk), allocatable :: xg(:, :)

        call get_array(self%sample_points, xg, self%err%ok)
    end function all_sample_points

    !> Return an allocatable copy of cached geometry point `n`.
    !! The result has size `ncoord`, or zero for an invalid index or state.
    pure function sample_point(self, index) result(xg)
        class(nurbs_curve), intent(in) :: self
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

    !> Return coordinate `coordinate` of cached geometry point `n`.
    !! Zero denotes an invalid index or unavailable sampled data.
    pure elemental function sample_coordinate(self, index, coordinate) result(xg)
        class(nurbs_curve), intent(in) :: self
        integer, intent(in) :: index
        integer, intent(in) :: coordinate
        real(rk) :: xg

        xg = 0.0_rk
        if (.not. self%err%ok .or. .not. allocated(self%sample_points)) return
        if (index < lbound(self%sample_points, 1) .or. index > ubound(self%sample_points, 1)) return
        if (coordinate < lbound(self%sample_points, 2) .or. coordinate > ubound(self%sample_points, 2)) return

        xg = self%sample_points(index, coordinate)
    end function sample_coordinate

    !> Return an allocatable copy of all explicit control weights.
    !! Polynomial curves without stored weights return a zero-length array.
    pure function stored_weights(self) result(wc)
        class(nurbs_curve), intent(in) :: self
        real(rk), allocatable :: wc(:)

        call get_array(self%weights, wc, self%err%ok)
    end function stored_weights

    !> Return the effective control weight at `index`.
    !! Unit weights are implicit. Invalid indices and unavailable controls return zero.
    pure elemental function effective_weight(self, index) result(weight)
        class(nurbs_curve), intent(in) :: self
        integer, intent(in) :: index
        real(rk) :: weight

        weight = 0.0_rk
        if (.not. self%err%ok .or. .not. allocated(self%controls)) return
        if (index < 1 .or. index > size(self%controls, 1)) return
        weight = 1.0_rk
        if (allocated(self%weights)) weight = self%weights(index)
    end function effective_weight

    pure elemental integer function coordinate_count(self) result(ncoord)
        class(nurbs_curve), intent(in) :: self
        ncoord = 0
        if (allocated(self%controls)) ncoord = size(self%controls, 2)
    end function coordinate_count

    pure elemental logical function has_samples(self)
        class(nurbs_curve), intent(in) :: self
        has_samples = allocated(self%sample_points)
    end function has_samples

    !> Return an allocatable copy of parameters associated with cached points.
    !! The result has the retained grid size, or zero when no grid exists.
    !! It survives set_control_points/set_weights even while sample_count() reports no sampled points.
    pure function parameters(self) result(parameter)
        class(nurbs_curve), intent(in) :: self
        real(rk), allocatable :: parameter(:)

        call get_array(self%parameter_grid, parameter, self%err%ok)
    end function parameters

    !> Return the number of cached geometry points.
    !! Zero denotes unavailable sampled points, including after set_control_points/set_weights.
    !! Their retained parameters can still be reused by sample().
    pure elemental function sample_count(self) result(ng)
        class(nurbs_curve), intent(in) :: self
        integer :: ng

        ng = 0
        if (.not. self%err%ok .or. .not. allocated(self%sample_points)) return

        ng = self%sample_size
    end function sample_count

    !> Infer the polynomial degree from current knot and control counts.
    !! For a complete knot vector, \(p=\operatorname{size}(U)-n_c-1\).
    pure subroutine infer_degree(self)
        class(nurbs_curve), intent(inout) :: self
        integer, allocatable :: m(:)

        if (.not. self%err%ok) return

        if (allocated(self%knots_u) .and. self%control_size > 0) then
            self%polynomial_degree = size(self%knots_u) - self%control_size - 1
        else
            m = self%multiplicity()
            self%polynomial_degree = m(1) - 1
        end if
    end subroutine infer_degree

    !> Return the current polynomial degree.
    !! The default value zero is returned when the object diagnostic is active.
    pure elemental function all_degrees(self) result(degree)
        class(nurbs_curve), intent(in) :: self
        integer :: degree

        degree = 0
        if (.not. self%err%ok) return

        degree = self%polynomial_degree
    end function all_degrees

    !> Return the polynomial degree after validating curve direction 1.
    !! Directions other than one return zero.
    pure elemental function axis_degree(self, direction) result(degree)
        class(nurbs_curve), intent(in) :: self
        integer, intent(in) :: direction
        integer :: degree

        degree = 0
        if (.not. self%err%ok) return

        if (direction == 1) degree = self%polynomial_degree
    end function axis_degree

    !> Return an allocatable copy of the complete knot vector.
    !! The result is zero length when no valid knot vector is available.
    pure function knot_vector(self) result(knot)
        class(nurbs_curve), intent(in) :: self
        real(rk), allocatable :: knot(:)

        call get_array(self%knots_u, knot, self%err%ok)
    end function knot_vector

    !> Return knot `i`.
    !! Zero denotes an invalid index or object state.
    pure elemental function knot_value(self, index) result(knot)
        class(nurbs_curve), intent(in) :: self
        integer, intent(in) :: index
        real(rk) :: knot

        knot = 0.0_rk
        if (.not. self%err%ok .or. .not. allocated(self%knots_u)) return
        if (index < 1 .or. index > size(self%knots_u)) return

        knot = self%knots_u(index)
    end function knot_value

    !> Release all curve-owned arrays and restore default scalar state.
    !! The diagnostic object is retained and can be cleared through its own API.
    pure elemental subroutine clear(self)
        class(nurbs_curve), intent(inout) :: self
        if (allocated(self%controls)) deallocate(self%controls)
        if (allocated(self%sample_points)) deallocate(self%sample_points)
        if (allocated(self%weights)) deallocate(self%weights)
        if (allocated(self%parameter_grid)) deallocate(self%parameter_grid)
        if (allocated(self%knots_u)) deallocate(self%knots_u)
        if (allocated(self%mapped_cells)) deallocate(self%mapped_cells)
        self%control_size = 0
        self%sample_size = 0
        self%polynomial_degree = 0
        self%sample_bound = -1.0_rk
        self%rational = .false.
        self%wrap_parameters = .false.
    end subroutine clear

    !> Build one-based polyline connectivity for the control polygon.
    !! Optional `order` is the polynomial degree per visualization segment and
    !! defaults to one.
    pure function control_cells(self, order) result(elemconn)
        class(nurbs_curve), intent(in) :: self
        integer, allocatable :: elemconn(:, :)
        integer, intent(in), optional :: order

        if (.not. self%err%ok .or. .not. allocated(self%controls)) then
            allocate(elemconn(0, 0))
            return
        end if

        if (present(order)) then
            elemconn = cells_c0(self%control_size, order)
        else
            elemconn = cells_c0(self%control_size, 1)
        end if
    end function control_cells

    !> Build one-based polyline connectivity for cached geometry points.
    !! Optional `order` defaults to one. Missing samples return an empty array.
    !! For to_nurbs, the supplied one-based cells take precedence over structured order.
    pure function sample_cells(self, order) result(elemconn)
        class(nurbs_curve), intent(in) :: self
        integer, allocatable :: elemconn(:, :)
        integer, intent(in), optional :: order

        if (.not. self%err%ok .or. .not. allocated(self%sample_points)) then
            allocate(elemconn(0, 0))
            return
        end if

        if (allocated(self%mapped_cells)) then
            elemconn = self%mapped_cells
        else if (present(order)) then
            elemconn = cells_c0(self%sample_size, order)
        else
            elemconn = cells_c0(self%sample_size, 1)
        end if
    end function sample_cells

    !> Build polyline connectivity over distinct active knot values.
    !! Repeated knots do not add zero-length visualization cells.
    pure function parameter_cells(self, order) result(elemconn)
        class(nurbs_curve), intent(in) :: self
        integer, allocatable :: elemconn(:, :)
        integer, intent(in), optional :: order

        if (.not. self%err%ok .or. .not. allocated(self%knots_u)) then
            allocate(elemconn(0, 0))
            return
        end if

        if (present(order)) then
            elemconn = cells_c0(active_span_count(self%knots_u, self%control_size, self%polynomial_degree) + 1, order)
        else
            elemconn = cells_c0(active_span_count(self%knots_u, self%control_size, self%polynomial_degree) + 1, 1)
        end if
    end function parameter_cells

    !> Export the control polygon and optional point fields to legacy VTK.
    !! Encoding is `BINARY` by default; `ASCII` is also accepted.
    impure subroutine export_controls(self, filename, point_data, field_names, encoding)
        class(nurbs_curve), intent(inout) :: self
        character(len = *), intent(in) :: filename
        real(rk), intent(in), contiguous, optional :: point_data(:, :)
        character(len = *), intent(in), contiguous, optional :: field_names(:)
        character(len = *), intent(in), optional :: encoding
        integer, allocatable :: elemconn(:, :)

        if (.not. self%err%ok) return

        ! check
        if (.not. allocated(self%controls)) then
            call missing_controls(self%err, "export_controls")
            return
        end if

        elemconn = self%control_cells()

        call write_vtk(filename = filename, points = self%controls, elemconn = elemconn, vtkcelltype = 3, &
            point_data = point_data, field_names = field_names, encoding = encoding, err = self%err)
    end subroutine export_controls

    !> Export cached curve samples and optional point fields to legacy VTK.
    !! Call [[nurbs_curve:sample]] before this routine.
    impure subroutine export_samples(self, filename, point_data, field_names, encoding)
        class(nurbs_curve), intent(inout) :: self
        character(len = *), intent(in) :: filename
        real(rk), intent(in), contiguous, optional :: point_data(:, :)
        character(len = *), intent(in), contiguous, optional :: field_names(:)
        character(len = *), intent(in), optional :: encoding
        integer, allocatable :: elemconn(:, :)

        if (.not. self%err%ok) return

        ! check
        if (.not. allocated(self%sample_points)) then
            call missing_samples(self%err)
            return
        end if

        elemconn = self%sample_cells()

        call write_vtk(filename = filename, points = self%sample_points, elemconn = elemconn, vtkcelltype = 3, &
            point_data = point_data, field_names = field_names, encoding = encoding, err = self%err)
    end subroutine export_samples

    !> Export the one-dimensional active knot mesh to legacy VTK.
    !! Knot coordinates are embedded as \((u,0,0)\).
    impure subroutine export_parameters(self, filename, point_data, field_names, encoding, err)
        type(debug), optional, intent(out) :: err
        class(nurbs_curve), intent(in) :: self
        character(len = *), intent(in) :: filename
        real(rk), intent(in), contiguous, optional :: point_data(:, :)
        character(len = *), intent(in), contiguous, optional :: field_names(:)
        character(len = *), intent(in), optional :: encoding
        integer, allocatable :: elemconn(:, :)
        real(rk), allocatable :: xth(:, :), xth1(:), xth2(:), xth3(:)

        if (.not. self%err%ok) then
            if (present(err)) err = self%err
            return
        end if
        ! A parameter grid is defined by the knots, even before controls are fitted.
        if (.not. allocated(self%knots_u)) then
            if (present(err)) call missing_knots(err, "export_parameters")
            return
        end if

        elemconn = self%parameter_cells()
        xth1 = active_knots(self%knots_u, self%control_size, self%polynomial_degree)
        xth2 = [0.0_rk]
        xth3 = [0.0_rk]
        call ndgrid(xth1, xth2, xth3, xth)

        call write_vtk(filename = filename, points = xth, elemconn = elemconn, vtkcelltype = 3, &
            point_data = point_data, field_names = field_names, encoding = encoding, err = err)
    end subroutine export_parameters

    !> Export the current curve as IGES entity 126.
    !!
    !! Knot values, degree, control points, weights, and the active parameter
    !! range are transferred to a Rational B-Spline Curve entity. One- and
    !! two-dimensional embeddings are padded with zero coordinates; for
    !! embeddings above three dimensions, only the first three coordinates are
    !! written because entity 126 stores three Cartesian coordinates.
    !! The closed and periodic properties are classified independently of the
    !! parameter-wrapping evaluation option. The curve is closed when
    !! \(\mathbf C(u_s)=\mathbf C(u_e)\) at the exported parameter limits.
    !! It is periodic only when it is closed and the final \(p\) control data
    !! repeat the first \(p\) control data while the knot sequence repeats after
    !! \(n_c-p\) intervals. Rational periodicity additionally requires the
    !! corresponding weights to repeat. Comparisons use roundoff-scaled
    !! tolerances; wrapping is deliberately disabled for endpoint evaluation.
    !! The polynomial/rational property follows [[nurbs_curve:is_rational]],
    !! including its exact uniform-weight classification.
    !!
    !! The routine requires initialized curve data. File-system and writer
    !! failures are delegated to `forIGES` and are not converted to
    !! [[nurbs_curve:err]].
    !!
    !! **Format reference:** U.S. National Bureau of Standards, *Initial
    !! Graphics Exchange Specification (IGES), Version 4.0*, NBSIR 88-3813
    !! (1988), Rational B-Spline Curve Entity 126.
    !! [NIST publication](https://nvlpubs.nist.gov/nistpubs/Legacy/IR/nbsir88-3813.pdf).
    impure subroutine export_iges(self, filename)
        use foriges, only: gsection_t, dentry_t, entity126_t, delist_t, pelist_t, makessection, makegsection, &
            makedpsections, wp

        class(nurbs_curve), intent(inout) :: self
            !! Valid initialized curve. Existing diagnostic errors suppress export.
        character(len = *), intent(in) :: filename
            !! Nonempty destination path for the IGES text file.

        type(gsection_t) :: g
        type(dentry_t) :: d
        type(entity126_t) :: curve126
        type(delist_t), target :: dlist
        type(pelist_t), target :: plist
        character(80), allocatable :: ssection(:), gsection(:), dsection(:), psection(:), ssec_out(:)
        integer :: i, k, m, n, prop3, dimension_count, dim_export
        real(wp), allocatable :: t(:), x(:), y(:), z(:), w(:)
        real(wp) :: v(0:1)
        real(wp) :: xnorm, ynorm, znorm
        real(rk), allocatable :: xg_start(:), xg_end(:)
        real(rk) :: geometry_tol
        logical :: closed, periodic

        if (.not. self%err%ok) return
        if (len_trim(filename) == 0) then
            call missing_filename(self%err, "export_iges")
            return
        end if
        if (.not. self%is_valid()) then
            call invalid_spline(self%err, "export_iges")
            return
        end if

        ! Parameters for IGES knot vector
        k = self%control_size - 1
        m = self%polynomial_degree
        n = 1 + k - m
        dimension_count = size(self%controls, 2)
        dim_export = min(dimension_count, 3)

        allocate(t(-m:n + m))
        allocate(x(0:k), y(0:k), z(0:k), w(0:k))

        ! Copy your knot vector to IGES indexing
        do i = -m, k + 1
            t(i) = real(self%knots_u(i + m + 1), kind = wp)
        end do

        ! Copy control points
        x = real(0.0_rk, kind = wp)
        y = real(0.0_rk, kind = wp)
        z = real(0.0_rk, kind = wp)
        if (self%is_rational()) then
            do i = 0, k
                if (dimension_count >= 1) x(i) = real(self%controls(i + 1, 1), kind = wp)
                if (dimension_count >= 2) y(i) = real(self%controls(i + 1, 2), kind = wp)
                if (dimension_count >= 3) z(i) = real(self%controls(i + 1, 3), kind = wp)
                w(i) = real(self%weights(i + 1), kind = wp)
            end do
            prop3 = 0
        else
            do i = 0, k
                if (dimension_count >= 1) x(i) = real(self%controls(i + 1, 1), kind = wp)
                if (dimension_count >= 2) y(i) = real(self%controls(i + 1, 2), kind = wp)
                if (dimension_count >= 3) z(i) = real(self%controls(i + 1, 3), kind = wp)
                w(i) = real(1.0_rk, kind = wp)
            end do
            prop3 = 1
        end if

        xnorm = real(0.0_rk, kind = wp)
        ynorm = real(0.0_rk, kind = wp)
        znorm = real(0.0_rk, kind = wp)

        v = real([knot_start(self%knots_u, self%control_size, self%polynomial_degree), knot_end(self%knots_u, &
            self%control_size, self%polynomial_degree)], kind = wp)

        allocate(xg_start(dimension_count), xg_end(dimension_count))
        if (prop3 == 0) then
            xg_start = evaluate_net(knot_start(self%knots_u, self%control_size, self%polynomial_degree), self%knots_u, &
                self%polynomial_degree, self%control_size, self%controls, self%weights)
            xg_end = evaluate_net(knot_end(self%knots_u, self%control_size, self%polynomial_degree), self%knots_u, &
                self%polynomial_degree, self%control_size, self%controls, self%weights)
        else
            xg_start = evaluate_net(knot_start(self%knots_u, self%control_size, self%polynomial_degree), self%knots_u, &
                self%polynomial_degree, self%control_size, self%controls)
            xg_end = evaluate_net(knot_end(self%knots_u, self%control_size, self%polynomial_degree), self%knots_u, &
                self%polynomial_degree, self%control_size, self%controls)
        end if

        geometry_tol = 64.0_rk * real(self%polynomial_degree + 1, rk) * epsilon(1.0_rk) * max(1.0_rk, &
            maxval(abs(self%controls(:, 1:dim_export))))
        closed = all(abs(xg_start(1:dim_export) - xg_end(1:dim_export)) <= geometry_tol)

        if (prop3 == 0) then
            periodic = closed .and. periodic_topology(self%knots_u, self%polynomial_degree, self%controls, self%weights)
        else
            periodic = closed .and. periodic_topology(self%knots_u, self%polynomial_degree, self%controls)
        end if

        ! Initialize IGES entity126 (Rational B-spline Curve).
        curve126%entity_type = 126
        curve126%dep = 1
        curve126%form = 0
        curve126%k = k
        curve126%m = m
        curve126%prop1 = 0
        curve126%prop2 = merge(1, 0, closed)
        curve126%prop3 = prop3
        curve126%prop4 = merge(1, 0, periodic)
        allocate(curve126%t(lbound(t, 1):ubound(t, 1)))
        allocate(curve126%w(0:k), curve126%x(0:k), curve126%y(0:k), curve126%z(0:k))
        curve126%t = t
        curve126%w = w
        curve126%x = x
        curve126%y = y
        curve126%z = z
        curve126%v = v
        curve126%xnorm = xnorm
        curve126%ynorm = ynorm
        curve126%znorm = znorm

        ! Directory entry
        call d%init(entity_type = 126, param_data = 1, transformation_matrix = 0, form_number = 0)

        ! Entity and directory lists
        call dlist%init()
        call plist%init()
        call dlist%append(d)
        call plist%append(curve126)

        ! Global section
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

    !> Replace one finite control coordinate, preserving the sampling grid.
    !! A changed value clears sampled points and their display connectivity. Call
    !! [[nurbs_curve:sample]] with no arguments to refresh the retained grid.
    pure subroutine set_control_coordinate(self, value, index, coordinate, changed)
        class(nurbs_curve), intent(inout) :: self
        real(rk), intent(in) :: value
        integer, intent(in) :: index, coordinate
        logical, optional, intent(out) :: changed !! True only if the stored values changed.
        logical :: edited

        call edit_coordinate(self%controls, value, index, coordinate, edited, self%err)
        if (edited) call invalidate_samples(self)
        if (present(changed)) changed = edited
    end subroutine set_control_coordinate

    !> Atomically replace all control coordinates with the same shape.
    !! Invalid or identical inputs preserve controls and caches. A change clears only
    !! sampled points and display connectivity, retaining the parameter grid.
    !! Set spatial=.true. to replace one- or two-coordinate controls with XYZ.
    pure subroutine replace_controls(self, points, spatial, changed)
        class(nurbs_curve), intent(inout) :: self
        real(rk), intent(in) :: points(:, :)
        logical, optional, intent(in) :: spatial
        logical, optional, intent(out) :: changed !! True only if the stored values changed.
        logical :: edited

        call edit_coordinates(self%controls, points, spatial, edited, self%err)
        if (edited) call invalidate_samples(self)
        if (present(changed)) changed = edited
    end subroutine replace_controls

    !> Replace one positive weight and recompute the rational state.
    !! Polynomial spaces begin with implicit unit weights.
    !! After a change, call sample() to refresh samples on the retained grid.
    pure subroutine set_weight(self, value, index, changed)
        class(nurbs_curve), intent(inout) :: self
        real(rk), intent(in) :: value
        integer, intent(in) :: index
        logical, optional, intent(out) :: changed !! True only if the stored values changed.
        logical :: edited

        call edit_weight(self%weights, self%control_size, value, index, self%rational, edited, self%err)
        if (edited) call invalidate_samples(self)
        if (present(changed)) changed = edited
    end subroutine set_weight

    !> Atomically replace or initialize the complete positive weight vector.
    !! Invalid or identical weights leave the samples intact. After a change,
    !! call sample() to refresh samples on the retained grid.
    pure subroutine replace_weights(self, weights, changed)
        class(nurbs_curve), intent(inout) :: self
        real(rk), intent(in) :: weights(:)
        logical, optional, intent(out) :: changed !! True only if the stored values changed.
        logical :: edited

        call edit_weights(self%weights, self%control_size, weights, self%rational, edited, self%err)
        if (edited) call invalidate_samples(self)
        if (present(changed)) changed = edited
    end subroutine replace_weights

    !> Replace the interior knot values, keeping repeated groups and the active domain intact.
    pure subroutine set_knots(self, knots, changed)
        class(nurbs_curve), intent(inout) :: self
        real(rk), intent(in) :: knots(:)
        logical, optional, intent(out) :: changed
        logical :: edited

        if (present(changed)) changed = .false.
        if (.not. self%err%ok) return
        call update_knot_values(self%knots_u, self%control_size, self%polynomial_degree, knots, edited, self%err)
        if (edited) call invalidate_samples(self)
        if (present(changed)) changed = edited
    end subroutine set_knots

    !> Keep the parameter grid and its optional mapped cells for resampling.
    pure subroutine invalidate_samples(self)
        class(nurbs_curve), intent(inout) :: self

        if (allocated(self%sample_points)) deallocate(self%sample_points)
        self%sample_bound = -1.0_rk
    end subroutine invalidate_samples

    !> Return multiplicities of every distinct value in the stored knot vector.
    !! Entries follow the nondecreasing order of `unique(this%knots())` and
    !! include knots outside the active interval of unclamped or periodic-form
    !! representations. Invalid or unavailable state returns an empty array.
    pure function multiplicity(self) result(m)
        class(nurbs_curve), intent(in) :: self
        integer, allocatable :: m(:)

        if (.not. self%err%ok .or. .not. allocated(self%knots_u)) then
            allocate(m(0))
            return
        end if

        m = compute_multiplicity(self%knots_u)
    end function multiplicity

    !> Return \(p-s_i\) for every distinct value in the stored knot vector.
    !! At an interior active knot this is the guaranteed continuity of the
    !! spline space; a particular curve can be smoother. Entries at active
    !! endpoints or outside the active interval describe representation
    !! multiplicity, not continuity between two active spans.
    pure function continuity(self) result(c)
        class(nurbs_curve), intent(in) :: self
        integer, allocatable :: c(:)

        c = self%multiplicity()
        c = self%degree() - c
    end function continuity

    !> Recompute the control count implied by knot-vector size and degree.
    !! The relation is \(n_c=\operatorname{size}(U)-p-1\).
    pure subroutine infer_control_count(self)
        class(nurbs_curve), intent(inout) :: self

        if (.not. self%err%ok) return

        if (.not. allocated(self%knots_u)) then
            call missing_knots(self%err, "infer_control_count")
            return
        end if
        self%control_size = size(self%knots_u) - self%polynomial_degree - 1
    end subroutine infer_control_count

    !> Return the current control-point count.
    pure elemental function all_control_counts(self) result(nc)
        class(nurbs_curve), intent(in) :: self
        integer :: nc

        nc = 0
        if (.not. self%err%ok) return

        nc = self%control_size
    end function all_control_counts

    !> Return the control count after validating curve direction 1.
    pure elemental function axis_control_count(self, direction) result(nc)
        class(nurbs_curve), intent(in) :: self
        integer, intent(in) :: direction
        integer :: nc

        nc = 0
        if (.not. self%err%ok) return

        if (direction == 1 .and. allocated(self%knots_u)) nc = self%control_size
    end function axis_control_count

    !> Extract one exact element; optional polynomial extraction satisfies N=C*B.
    !! Element and support IDs use direction-1-fastest stored-control ordering.
    !! Bounds have shape [2,1]. The piece retains literal span coordinates,
    !! with clamped knots, right/left endpoint traces and disabled wrapping.
    !! An optional `diagnostic` leaves source diagnostics, geometry and caches untouched.
    pure subroutine bezier_element(self, ie, piece, c, ids, bounds, diagnostic)
        class(nurbs_curve), intent(in) :: self
        integer, intent(in) :: ie
        type(nurbs_curve), intent(out), optional :: piece
        real(rk), allocatable, intent(out), optional :: c(:, :), bounds(:, :)
        integer, allocatable, intent(out), optional :: ids(:)
        type(debug), intent(out), optional :: diagnostic

        call bezier_extract(self, ie, piece, c, ids, bounds, diagnostic)
    end subroutine bezier_element

    !> Share extraction between direct queries and a decomposition's precomputed span plan.
    pure subroutine bezier_extract(self, ie, piece, c, ids, bounds, err, spans)
        class(nurbs_curve), intent(in) :: self
        integer, intent(in) :: ie
        integer, intent(in), optional :: spans(:)
        type(nurbs_curve), intent(out), optional :: piece
        real(rk), allocatable, intent(out), optional :: c(:, :), bounds(:, :)
        integer, allocatable, intent(out), optional :: ids(:)
        type(debug), intent(out), optional :: err
        real(rk), allocatable :: xc(:, :), wc(:)
        integer, allocatable :: nodes(:)
        real(rk) :: limits(2, 1)
        integer :: p(1)
        type(debug) :: status

        call bezier_check(self, status, present(err))
        if (status%ok) then
            p = [self%polynomial_degree]
            call bezier_element_data(self%knots_u, [self%control_size], p, ie, self%controls, self%weights, &
                present(piece), xc, wc, nodes, limits, status, c = c, rational = self%rational, spans = spans)
            if (status%ok .and. present(piece)) then
                call piece%define(knots_u = repelem(limits(:, 1), [p(1) + 1, p(1) + 1]), points = xc, weights = wc, &
                    degree = p(1))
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
        class(nurbs_curve), intent(in) :: self
        type(nurbs_curve), allocatable, intent(out) :: pieces(:)
        type(debug), intent(out), optional :: diagnostic
        type(debug) :: status
        integer, allocatable :: plan(:, :)
        integer :: ie, ne(1)

        call bezier_check(self, status, present(diagnostic))
        if (status%ok) then
            plan = spline_span_plan([self%control_size], [self%polynomial_degree], self%knots_u)
            ne = count(plan > 0, dim = 1)
            allocate(pieces(product(ne)))
            do ie = 1, size(pieces)
                call bezier_extract(self, ie, pieces(ie), err = status, spans = plan(ie, :))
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
        class(nurbs_curve), intent(in) :: self
        type(debug), intent(out) :: err
        logical, intent(in) :: bypass

        err = self%err
        if (bypass) call err%reset()
        if (.not. err%ok) return
        if (.not. allocated(self%controls) .or. .not. allocated(self%knots_u)) call invalid_spline(err, "bezier")
    end subroutine bezier_check

    !> Extract the curve on the literal active-domain interval `[a,b]`.
    !! Original parameter values and degree are retained, with clamped endpoints
    !! and wrapping disabled. The lower endpoint uses its right trace and the
    !! upper endpoint its left trace, including at a discontinuous interior knot.
    !! The source remains unchanged; the result has no sample or connectivity
    !! caches. Invalid bounds or source diagnostics belong to the returned curve.
    pure function restrict(self, a, b) result(patch)
        class(nurbs_curve), intent(in) :: self
        real(rk), intent(in) :: a, b
        type(nurbs_curve) :: patch
        real(rk), allocatable :: knots(:), xc(:, :), wc(:)

        call prepare_result(self, patch, "restrict")
        if (.not. patch%err%ok) return
        call restrict_control_net(self%controls, self%weights, [self%control_size], 1, self%knots_u, &
            self%polynomial_degree, a, b, knots, xc, wc, patch%err)
        if (patch%err%ok) call patch%define(knots_u = knots, points = xc, weights = wc, degree = self%polynomial_degree)
    end function restrict

    !> Split at a literal parameter strictly inside the active interval.
    !! Each result follows restrict(): fresh caches, original parameters and no
    !! wrapping. At a discontinuity the left result ends with the left trace and
    !! the right result starts with the right trace; these points need not coincide.
    !! Failure leaves both results empty with the same diagnostic.
    pure subroutine split_patch(self, parameter, left, right)
        class(nurbs_curve), intent(in) :: self
        real(rk), intent(in) :: parameter
        type(nurbs_curve), intent(out) :: left, right
        real(rk) :: lo, hi

        call prepare_result(self, left, "split")
        right%err = left%err
        if (.not. left%err%ok) return
        lo = knot_start(self%knots_u, self%control_size, self%polynomial_degree)
        hi = knot_end(self%knots_u, self%control_size, self%polynomial_degree)
        call check_interior_parameter(parameter, lo, hi, "split", left%err)
        if (left%err%ok) then
            left = self%restrict(lo, parameter)
            right = self%restrict(parameter, hi)
        end if
        if (.not. left%err%ok) right%err = left%err
        if (.not. right%err%ok) then
            left%err = right%err
            call left%clear()
            call right%clear()
        end if
    end subroutine split_patch

    !> Reverse the complete knot vector and control order on the original domain.
    !! Degree, explicit weights and wrapping are retained, with fresh caches.
    !! Away from breaks, the kth parameter derivative changes by (-1)**k.
    !! The usual right interior trace becomes the source left trace at a break;
    !! wrapping still maps the upper endpoint to the lower endpoint.
    pure function reverse(self) result(patch)
        class(nurbs_curve), intent(in) :: self
        type(nurbs_curve) :: patch

        call prepare_result(self, patch, "reverse")
        if (patch%err%ok) call orient(self, [-1], patch)
    end function reverse

    !> New axis d takes source axis abs(axes(d)); a negative entry reverses its original interval.
    pure function reparameterize_axes(self, axes) result(patch)
        class(nurbs_curve), intent(in) :: self
        integer, intent(in) :: axes(:)
        type(nurbs_curve) :: patch

        call prepare_result(self, patch, "reparameterize")
        if (patch%err%ok) call orient(self, axes, patch)
    end function reparameterize_axes

    pure subroutine orient(self, axes, patch)
        class(nurbs_curve), intent(in) :: self
        integer, intent(in) :: axes(:)
        type(nurbs_curve), intent(inout) :: patch

        call reorient_patch([self%control_size], [self%polynomial_degree], axes, self%knots_u, self%controls, &
            self%weights, patch%knots_u, patch%controls, patch%weights, patch%err)
        if (.not. patch%err%ok) return
        patch%polynomial_degree = self%polynomial_degree
        patch%control_size = self%control_size
        patch%wrap_parameters = self%wrap_parameters
        patch%rational = self%rational
    end subroutine orient

    !> Affinely map the complete knot vector to the finite active interval [a,b].
    !! Controls, explicit weights, degree and wrapping are retained without samples.
    !! A kth derivative scales by ((old_hi-old_lo)/(b-a))**k. An unrepresentable
    !! knot or a collapsed distinct knot span returns a diagnostic in the result.
    pure function reparameterize_interval(self, a, b) result(patch)
        class(nurbs_curve), intent(in) :: self
        real(rk), intent(in) :: a, b
        type(nurbs_curve) :: patch
        real(rk), allocatable :: knots(:)

        call prepare_result(self, patch, "reparameterize")
        if (.not. patch%err%ok) return
        call reparameterize_knots(self%knots_u, self%control_size, self%polynomial_degree, a, b, knots, patch%err, &
            category = "forcad_curve")
        if (patch%err%ok) call patch%define(knots_u = knots, points = self%controls, weights = self%weights, &
            degree = self%polynomial_degree, wrap_parameters = self%wrap_parameters)
    end function reparameterize_interval

    !> Validate a geometry-only result without copying source geometry or caches.
    pure subroutine prepare_result(self, patch, location)
        class(nurbs_curve), intent(in) :: self
        type(nurbs_curve), intent(out) :: patch
        character(*), intent(in) :: location

        patch%err = self%err
        if (.not. patch%err%ok) return
        if (.not. self%is_valid()) call invalid_spline(patch%err, location)
    end subroutine prepare_result

    !> Decode the packed workspace and commit through the validated constructor.
    pure subroutine commit_refinement_controls(self, knots, controls, weight_exponent)
        class(nurbs_curve), intent(inout) :: self
        real(rk), contiguous, intent(in) :: knots(:)
        real(rk), allocatable, intent(inout) :: controls(:, :)
        integer, intent(in) :: weight_exponent
        integer :: d, ncoord

        ! A curve needs no tensor permutation; decode its workspace in place.

        ncoord = size(self%controls, 2)
        if (allocated(self%weights)) then
            do d = 1, ncoord
                controls(:, d) = controls(:, d) / controls(:, ncoord + 1)
            end do
            controls(:, ncoord + 1) = scale(controls(:, ncoord + 1), weight_exponent)
            call self%define(knots_u = knots, points = controls(:, :ncoord), weights = controls(:, ncoord + 1), &
                wrap_parameters = self%wrap_parameters)
        else
            call self%define(knots_u = knots, points = controls, wrap_parameters = self%wrap_parameters)
        end if
    end subroutine commit_refinement_controls

    !> Insert one or more knots without changing the represented curve.
    !!
    !! Requests are applied in array order. `multiplicity(i)` copies of `knots(i)` are added,
    !! and the resulting multiplicity may not exceed `degree+1`; multiplicity
    !! `degree+1` represents a \(C^{-1}\) break. For a verified periodic
    !! topology, the maximum is `degree` and insertion also updates the cyclic
    !! exterior knots and repeated control rows. Let \([a,b]\) be the current
    !! active interval and \(\tau\) the value returned by `knot_tolerance`.
    !! Writing \(u_i\) for `knots(i)`, validation accepts
    !! \(u_i\in[a-\tau,b+\tau]\), but inserts the supplied value exactly: it is
    !! not snapped to an endpoint and multiplicity uses exact stored-knot
    !! equality.
    !!
    !! Rational curves are refined in homogeneous coordinates. Writing
    !! \(\mathbf P\) and \(\mathbf Q\) for the old and new Euclidean control
    !! arrays, after the new weights are fixed the optional matrix `scalar_map` satisfies
    !! \(\mathbf Q_{:,c}=\mathrm{scalar\_map}\,\mathbf P_{:,c}\) for every coordinate
    !! \(c\), and has shape `[new_nc,old_nc]`. `coordinate_map` is the corresponding
    !! coordinate-block operator of shape
    !! `[new_nc*ncoord,old_nc*ncoord]` for control-point-major vectors. For a
    !! rational curve these operators therefore depend on both old and new
    !! weights; they are not the homogeneous refinement operator.
    !!
    !! **Algorithm:** W. Boehm, "Inserting New Knots into B-Spline Curves,"
    !! *Computer-Aided Design* 12 (1980), 199--201.
    !! [doi:10.1016/0010-4485(80)90154-2](https://doi.org/10.1016/0010-4485(80)90154-2).
    !! Implemented in the equivalent form of Piegl and Tiller, Algorithm A5.1.
    pure subroutine insert_knots(self, knots, multiplicity, coordinate_map, scalar_map)
        class(nurbs_curve), intent(inout) :: self
        real(rk), contiguous, intent(in) :: knots(:)
            !! Finite knot values in the tolerance-expanded closed active interval; values are not snapped.
        integer, contiguous, intent(in) :: multiplicity(:)
            !! Nonnegative insertion counts corresponding to `knots`.
        real(rk), allocatable, optional, intent(out) :: coordinate_map(:, :)
            !! Optional coordinate-expanded refinement operator.
        real(rk), allocatable, optional, intent(out) :: scalar_map(:, :)
            !! Optional scalar refinement operator.
        real(rk), allocatable :: updated_knots(:), xc(:, :), wc(:)

        if (.not. self%err%ok) return
        call check_refinement_source(self%is_valid(), 1, 1, "insert_knots", self%err)
        if (.not. self%err%ok) return
        call refine_control_net(self%knots_u, self%polynomial_degree, self%controls, self%weights, &
            [self%control_size], 1, updated_knots, xc, wc, self%err, coordinate_map, scalar_map, &
            xth = knots, r = multiplicity)
        if (.not. self%err%ok .or. .not. allocated(xc)) return
        call self%define(knots_u = updated_knots, points = xc, weights = wc, wrap_parameters = &
            self%parameter_wrapping())
    end subroutine insert_knots

    !> Raise the polynomial degree by `degree_steps` while preserving active-domain geometry.
    !! Knot multiplicities are elevated consistently and rational data are
    !! transformed homogeneously. For `degree_steps>0`, a verified periodic representation
    !! retains its cyclic knot extension and repeated control rows. Other
    !! non-clamped input is converted to an equivalent open-clamped
    !! representation on the active interval.
    !! `degree_steps=0` is an identity operation. Optional `scalar_map` and `coordinate_map` have the shapes and
    !! Euclidean fixed-weight mapping semantics documented by
    !! [[nurbs_curve:insert_knots]]; for rational data they are not homogeneous
    !! elevation operators.
    !!
    !! **Algorithm:** H. Prautzsch, "Degree Elevation of B-Spline Curves,"
    !! *Computer Aided Geometric Design* 1 (1984), 193--198.
    !! [doi:10.1016/0167-8396(84)90031-1](https://doi.org/10.1016/0167-8396(84)90031-1).
    !! Implemented in the form of Piegl and Tiller, Algorithm A5.9.
    pure subroutine elevate_degree(self, degree_steps, coordinate_map, scalar_map)
        class(nurbs_curve), intent(inout) :: self
        integer, intent(in) :: degree_steps
            !! Nonnegative degree increment.
        real(rk), allocatable, optional, intent(out) :: coordinate_map(:, :)
            !! Optional coordinate-expanded elevation operator.
        real(rk), allocatable, optional, intent(out) :: scalar_map(:, :)
            !! Optional scalar elevation operator.

        call refine_direction(self, degree_steps, coordinate_map, scalar_map)
    end subroutine elevate_degree

    !> Elevate once, then divide each nonempty active span into equal parameter intervals.
    !! Publish both changes together. An identity request leaves sampled data intact.
    pure subroutine refine(self, divisions, degree_steps, coordinate_map, scalar_map)
        class(nurbs_curve), intent(inout) :: self
        integer, intent(in) :: divisions
        integer, optional, intent(in) :: degree_steps
        real(rk), allocatable, optional, intent(out) :: coordinate_map(:, :), scalar_map(:, :)
        integer :: steps

        steps = 0
        if (present(degree_steps)) steps = degree_steps
        call refine_direction(self, steps, coordinate_map, scalar_map, divisions)
    end subroutine refine

    pure subroutine refine_direction(self, degree_steps, coordinate_map, scalar_map, divisions)
        class(nurbs_curve), intent(inout) :: self
        integer, intent(in) :: degree_steps
        real(rk), allocatable, optional, intent(out) :: coordinate_map(:, :), scalar_map(:, :)
        integer, optional, intent(in) :: divisions
        real(rk), allocatable :: knots(:), xc(:, :), wc(:)

        if (.not. self%err%ok) return
        call check_refinement_source(self%is_valid(), 1, 1, trim(merge("refine        ", "elevate_degree", &
            present(divisions))), self%err)
        if (.not. self%err%ok) return
        call refine_control_net(self%knots_u, self%polynomial_degree, self%controls, self%weights, &
            [self%control_size], 1, knots, xc, wc, self%err, coordinate_map, scalar_map, &
            t = degree_steps, divisions = divisions)
        if (.not. self%err%ok .or. .not. allocated(xc)) return
        call self%define(knots_u = knots, points = xc, weights = wc, wrap_parameters = self%parameter_wrapping())
    end subroutine refine_direction

    !> Reduce degree under one Euclidean error budget for the complete call.
    !! Each candidate is compared with the call-entry geometry. Return the longest
    !! accepted prefix in reduced; over-budget proposals are normal rejections.
    !! Commit once, clearing derived caches only when at least one step succeeds.
    pure subroutine reduce_degree(self, degree_steps, tolerance, reduced, error_bound, diagnostic)
        class(nurbs_curve), intent(inout) :: self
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

        call try_reduction(self, degree_steps, tolerance, reduced, error_bound, diagnostic)
        if (present(diagnostic)) then
            if (.not. self%err%ok) diagnostic = self%err
        end if
    end subroutine reduce_degree

    pure subroutine try_reduction(self, t, tol, reduced, error_bound, notice)
        class(nurbs_curve), intent(inout) :: self
        integer, intent(in) :: t
        real(rk), intent(in) :: tol
        integer, optional, intent(out) :: reduced
        real(rk), optional, intent(out) :: error_bound
        type(debug), optional, intent(out) :: notice
        real(rk), allocatable :: knots(:), controls(:, :)
        real(rk) :: bound
        integer :: accepted, weight_exponent

        if (present(reduced)) reduced = 0
        if (present(error_bound)) error_bound = 0.0_rk
        if (.not. self%err%ok) return
        call check_refinement_source(self%is_valid(), 1, 1, "reduce_degree", self%err)
        if (.not. self%err%ok) return
        knots = self%knots_u
        call reduce_control_lines(knots, self%polynomial_degree, self%controls, self%weights, [self%control_size], 1, &
            t, tol, self%err, controls, weight_exponent, accepted, bound, notice)
        if (.not. self%err%ok .or. accepted == 0) return
        call commit_refinement_controls(self, knots, controls, weight_exponent)
        if (.not. self%err%ok) return
        if (present(reduced)) reduced = accepted
        if (present(error_bound)) error_bound = bound
    end subroutine try_reduction

    !> Validate the state required by all curve derivative evaluators.
    pure subroutine check_derivative_state(self, location, valid, side)
        class(nurbs_curve), intent(inout) :: self
        integer, intent(in), optional :: side
        character(len = *), intent(in) :: location
        logical, intent(out) :: valid

        valid = .false.
        if (.not. self%err%ok) return
        if (.not. valid_trace_side(side)) then
            call invalid_trace(self%err, location)
            return
        end if
        if (.not. allocated(self%knots_u)) then
            call missing_knots(self%err, location)
            return
        end if
        valid = self%polynomial_degree >= 0 .and. self%control_size > self%polynomial_degree .and. &
            size(self%knots_u) == self%control_size + self%polynomial_degree + 1
        if (valid .and. allocated(self%weights)) then
            valid = size(self%weights) == self%control_size
        end if
        if (.not. valid) then
            call invalid_spline(self%err, location)
        end if
    end subroutine check_derivative_state

    !> Select finite basis-query parameters without changing sampled geometry.
    pure subroutine query_parameters(self, location, parameters, valid, res, xt, side)
        class(nurbs_curve), intent(inout) :: self
        integer, intent(in), optional :: side
        character(len = *), intent(in) :: location
        real(rk), allocatable, intent(out) :: parameters(:)
        logical, intent(out) :: valid
        integer, intent(in), optional :: res
        real(rk), intent(in), optional :: xt(:)

        call check_derivative_state(self, location, valid, side)
        if (.not. valid) then
            allocate(parameters(0))
            return
        end if
        call query_parameter_axis(self%knots_u, self%control_size, self%polynomial_degree, self%parameter_grid, &
            parameters, valid, res, xt)
        if (.not. valid) then
            if (allocated(parameters)) deallocate(parameters)
            allocate(parameters(0))
            call invalid_query_grid(self%err, location)
        end if
    end subroutine query_parameters

    !> Validate a single public parameter before entering evaluation kernels.
    pure subroutine check_query_parameter(self, location, xt, valid, side)
        class(nurbs_curve), intent(inout) :: self
        integer, intent(in), optional :: side
        character(len = *), intent(in) :: location
        real(rk), intent(in) :: xt
        logical, intent(out) :: valid

        call check_derivative_state(self, location, valid, side)
        if (.not. valid) return
        valid = ieee_is_finite(xt)
        if (.not. valid) then
            call nonfinite_query(self%err, location)
        end if
    end subroutine check_query_parameter

    pure integer function curve_trace(side) result(trace)
        integer, intent(in), optional :: side
        trace = 0
        if (present(side)) trace = side
    end function curve_trace

    !> Evaluate one arbitrary-order curve basis derivative without global work arrays.
    pure subroutine evaluate_basis_order(self, xt, order, values, side, first_active, elem)
        class(nurbs_curve), intent(in) :: self
        real(rk), intent(in) :: xt
        integer, intent(in) :: order
        real(rk), intent(out) :: values(:)
        integer, intent(in) :: side
        integer, intent(out), optional :: first_active
        integer, contiguous, intent(in), optional :: elem(:)
        integer :: first(1)

        if (present(first_active)) then
            call tensor_basis_derivative_at([xt], [self%control_size], [self%polynomial_degree], self%knots_u, &
                [order], [self%wrap_parameters], values, first_active = first, wc = self%weights, side = [side], &
                rational = self%rational)
            first_active = first(1)
        else
            call tensor_basis_derivative_at([xt], [self%control_size], [self%polynomial_degree], self%knots_u, &
                [order], [self%wrap_parameters], values, elem = elem, wc = self%weights, side = [side], &
                rational = self%rational)
        end if
    end subroutine evaluate_basis_order

    !> Compute active arbitrary-order derivatives at explicit curve parameters.
    !! For local offset \(a=0,\ldots,p\) and parameter row \(g\),
    !!
    !! \[
    !! \mathtt{Dgc(a+1,g)}=
    !! \frac{\mathrm d^{k}R_{\mathtt{first\_active(g)}+a}}
    !!      {\mathrm du^{k}},\qquad k=\mathtt{order}.
    !! \]
    !!
    !! Parameter wrapping is applied before support selection. An unwrapped
    !! parameter outside the active interval returns a zero column and
    !! `first_active=1`; that index does not denote a nonzero support there.
    pure subroutine derivative_order_active_batch(self, parameters, order, first_active, dgc, side)
        class(nurbs_curve), intent(inout) :: self
        integer, intent(in), optional :: side !! Trace per direction: -1 left, 0 default, +1 right.
        real(rk), intent(in), contiguous :: parameters(:)
            !! Finite parameters `[npoint]`.
        integer, intent(in) :: order
            !! Nonnegative derivative order (k); zero returns basis values.
        integer, allocatable, intent(out) :: first_active(:)
            !! First active control-point index for every parameter.
        real(rk), allocatable, intent(out) :: dgc(:, :)
            !! Local derivatives `[degree+1,npoint]`.
        integer :: trace
#if defined(__NVCOMPILER_STDPAR_GPU)
        integer :: point
#endif
        logical :: valid

        call check_derivative_state(self, "derivative_order_active", valid, side)
        if (.not. valid) then
            allocate(first_active(0))
            allocate(dgc(0, 0))
            return
        end if
        if (order < 0) then
            call negative_order(self%err, "derivative_order_active")
        else if (.not. all(ieee_is_finite(parameters))) then
            call nonfinite_query(self%err, "derivative_order_active")
        end if
        if (.not. self%err%ok) then
            allocate(first_active(0))
            allocate(dgc(0, 0))
            return
        end if

        allocate(dgc(self%polynomial_degree + 1, size(parameters)), source = 0.0_rk)
        allocate(first_active(size(parameters)), source = 0)
        trace = curve_trace(side)
#if defined(__NVCOMPILER_STDPAR_GPU)
        do point = 1, size(parameters)
            call evaluate_basis_order(self, parameters(point), order, dgc(:, point), trace, &
                first_active = first_active(point))
        end do
#else
        do concurrent (integer :: point = 1:size(parameters))
            call evaluate_basis_order(self, parameters(point), order, dgc(:, point), trace, &
                first_active = first_active(point))
        end do
#endif
    end subroutine derivative_order_active_batch

    !> Compute one active arbitrary-order curve derivative.
    !! Entry `Dgc(a+1)` is the derivative of basis
    !! `first_active+a`, for `a=0:degree`. Wrapping and outside-domain behavior
    !! are identical to the vector overload.
    pure subroutine derivative_order_active_point(self, parameters, order, first_active, dgc, side)
        class(nurbs_curve), intent(inout) :: self
        integer, intent(in), optional :: side !! Trace per direction: -1 left, 0 default, +1 right.
        real(rk), intent(in) :: parameters
            !! Finite parameter value.
        integer, intent(in) :: order
            !! Nonnegative derivative order.
        integer, intent(out) :: first_active
            !! First active control-point index.
        real(rk), allocatable, intent(out) :: dgc(:)
            !! Local derivative values `[degree+1]`.
        logical :: valid

        first_active = 0
        call check_derivative_state(self, "derivative_order_active", valid, side)
        if (.not. valid) then
            allocate(dgc(0))
            return
        end if
        if (order < 0) then
            call negative_order(self%err, "derivative_order_active")
        else if (.not. ieee_is_finite(parameters)) then
            call nonfinite_query(self%err, "derivative_order_active")
        end if
        if (.not. self%err%ok) then
            allocate(dgc(0))
            return
        end if

        allocate(dgc(self%polynomial_degree + 1), source = 0.0_rk)
        call evaluate_basis_order(self, parameters, order, dgc, curve_trace(side), first_active = first_active)
    end subroutine derivative_order_active_point

    !> Compute one requested derivative order at a vector of curve parameters.
    !! The dense result satisfies
    !! `Dgc(g,i)=d**order R_i(Xt(g))/du**order`. Explicit `parameters` takes
    !! precedence over positive `res`; with neither argument the sampling
    !! parameters are reused. Queries do not change sampled geometry or its
    !! matching parameters. Invalid inputs return an empty result and diagnostic.
    pure subroutine derivative_order_batch(self, order, dgc, counts, parameters, side)
        class(nurbs_curve), intent(inout) :: self
        integer, intent(in), optional :: side !! Trace per direction: -1 left, 0 default, +1 right.
        integer, intent(in) :: order
            !! Nonnegative derivative order; zero returns the dense basis.
        real(rk), allocatable, intent(out) :: dgc(:, :)
            !! Dense derivative matrix `[ng,nc]`.
        integer, intent(in), optional :: counts
            !! Optional positive generated parameter count.
        real(rk), intent(in), contiguous, optional :: parameters(:)
            !! Optional explicit parameter vector; takes precedence over `counts`.
        integer :: trace
#if defined(__NVCOMPILER_STDPAR_GPU)
        integer :: point
#endif
        real(rk), allocatable :: local_parameters(:)
        logical :: valid

        if (.not. self%err%ok) then
            allocate(dgc(0, 0))
            return
        end if
        if (order < 0) then
            call negative_order(self%err, "derivative_order")
            allocate(dgc(0, 0))
            return
        end if

        call query_parameters(self, "derivative_order", local_parameters, valid, counts, parameters, side = side)
        if (.not. valid) then
            allocate(dgc(0, 0))
            return
        end if

        allocate(dgc(size(local_parameters), self%control_size), source = 0.0_rk)
        trace = curve_trace(side)
#if defined(__NVCOMPILER_STDPAR_GPU)
        do point = 1, size(local_parameters)
            call evaluate_basis_order(self, local_parameters(point), order, dgc(point, :), trace)
        end do
#else
        do concurrent (integer :: point = 1:size(local_parameters))
            call evaluate_basis_order(self, local_parameters(point), order, dgc(point, :), trace)
        end do
#endif
    end subroutine derivative_order_batch

    !> Compute one requested derivative order at one curve parameter.
    !! Without `elem`, `Dgc(i)=d**order R_i(Xt)/du**order` for all controls.
    !! With `elem`, entries follow the supplied one-based control-index order;
    !! indices outside `1:nc` return zero. Nonfinite parameters return an
    !! empty result and diagnostic.
    pure subroutine derivative_order_point(self, parameters, order, dgc, elem, side)
        class(nurbs_curve), intent(inout) :: self
        integer, intent(in), optional :: side !! Trace per direction: -1 left, 0 default, +1 right.
        real(rk), intent(in) :: parameters
            !! Parameter value, mapped according to the wrapping policy.
        integer, intent(in) :: order
            !! Nonnegative derivative order.
        real(rk), allocatable, intent(out) :: dgc(:)
            !! Dense `[nc]` or selected `[size(elem)]` derivative vector.
        integer, intent(in), contiguous, optional :: elem(:)
            !! Optional ordered one-based control indices.
        logical :: valid

        call check_query_parameter(self, "derivative_order", parameters, valid, side)
        if (.not. valid) then
            allocate(dgc(0))
            return
        end if
        if (order < 0) then
            call negative_order(self%err, "derivative_order")
        end if
        if (.not. self%err%ok) then
            allocate(dgc(0))
            return
        end if

        if (present(elem)) then
            allocate(dgc(size(elem)), source = 0.0_rk)
        else
            allocate(dgc(self%control_size), source = 0.0_rk)
        end if
        call evaluate_basis_order(self, parameters, order, dgc, curve_trace(side), elem = elem)
    end subroutine derivative_order_point

    !> Evaluate first parametric derivatives at a vector of parameters.
    !!
    !! Explicit `parameters` takes precedence over `res`; otherwise `res` creates an
    !! inclusive uniform grid on the active interval. With neither argument,
    !! the existing parameter cache is reused. Output rows correspond to
    !! parameters and columns to all control variables. The sampled geometry
    !! and its matching parameters remain unchanged. Inputs must be finite;
    !! invalid state or parameters return empty outputs and a diagnostic.
    pure subroutine derivative_batch(self, counts, parameters, dtgc, tgc, side)
        class(nurbs_curve), intent(inout) :: self
        integer, intent(in), optional :: side
        integer, intent(in), optional :: counts
            !! Optional positive uniform-grid size.
        real(rk), intent(in), contiguous, optional :: parameters(:)
            !! Optional parameter vector `[ng]`.
        real(rk), allocatable, intent(out) :: dtgc(:, :)
            !! First derivatives \(\partial R_i/\partial u\), shape `[ng,nc]`.
        real(rk), allocatable, intent(out), optional :: tgc(:, :)
            !! Optional basis values computed on the same grid, shape `[ng,nc]`.
        call query_basis_grid(self, "derivative", counts, parameters, side, tgc = tgc, dtgc = dtgc)
    end subroutine derivative_batch

    !> Evaluate first parametric derivatives at one parameter.
    !! Optional `elem` selects and orders a local subset of control variables.
    !! Invalid spline state or a nonfinite parameter returns empty outputs
    !! and a recoverable diagnostic.
    pure subroutine derivative_point(self, parameters, dtgc, tgc, elem, side)
        class(nurbs_curve), intent(inout) :: self
        integer, intent(in), optional :: side
        real(rk), intent(in) :: parameters
            !! Parameter value, mapped according to the wrapping policy.
        integer, intent(in), optional :: elem(:)
            !! Optional one-based control indices.
        real(rk), allocatable, intent(out) :: dtgc(:)
            !! Selected derivatives \(\partial R_i/\partial u\).
        real(rk), allocatable, intent(out), optional :: tgc(:)
            !! Optional selected basis values.
        call query_basis_point(self, "derivative", parameters, elem, side, tgc = tgc, dtgc = dtgc)
    end subroutine derivative_point

    !> Evaluate second parametric derivatives at a vector of parameters.
    !! Optional lower derivatives and values are returned from the same
    !! rational or polynomial evaluation path. Parameter selection and
    !! validation are the same as for the vector [[nurbs_curve:derivative]]
    !! overload; sampled geometry and its matching parameters remain unchanged.
    pure subroutine derivative2_batch(self, counts, parameters, d2tgc, dtgc, tgc, side)
        class(nurbs_curve), intent(inout) :: self
        integer, intent(in), optional :: side
        integer, intent(in), optional :: counts
            !! Optional positive uniform-grid size.
        real(rk), intent(in), contiguous, optional :: parameters(:)
            !! Optional parameter vector `[ng]`; takes precedence over `counts`.
        real(rk), allocatable, intent(out) :: d2tgc(:, :)
            !! Second derivatives \(\partial^2R_i/\partial u^2\), shape `[ng,nc]`.
        real(rk), allocatable, intent(out), optional :: dtgc(:, :)
            !! Optional first derivatives, shape `[ng,nc]`.
        real(rk), allocatable, intent(out), optional :: tgc(:, :)
            !! Optional basis values, shape `[ng,nc]`.
        call query_basis_grid(self, "derivative2", counts, parameters, side, tgc = tgc, dtgc = dtgc, &
            d2tgc = d2tgc)
    end subroutine derivative2_batch

    !> Evaluate second parametric derivatives at one parameter.
    !! Optional elem selects global control indices without changing rational
    !! normalization. Repeated indices retain their order; invalid indices give
    !! zero entries. Invalid spline state or a nonfinite parameter returns empty outputs
    !! and a recoverable diagnostic.
    pure subroutine derivative2_point(self, parameters, d2tgc, dtgc, tgc, elem, side)
        class(nurbs_curve), intent(inout) :: self
        integer, intent(in), optional :: side
        real(rk), intent(in) :: parameters
            !! Parameter value, mapped according to the wrapping policy.
        real(rk), allocatable, intent(out) :: d2tgc(:)
            !! Dense `[nc]` or selected `[size(elem)]` second derivatives.
        real(rk), allocatable, intent(out), optional :: dtgc(:)
            !! Optional first derivatives in the same output order.
        real(rk), allocatable, intent(out), optional :: tgc(:)
            !! Optional basis values in the same output order.
        integer, intent(in), optional :: elem(:)
            !! Optional ordered global indices; outputs have length size(elem).
        call query_basis_point(self, "derivative2", parameters, elem, side, tgc = tgc, dtgc = dtgc, &
            d2tgc = d2tgc)
    end subroutine derivative2_point

    !> Evaluate the dense basis at a vector of parameters.
    !!
    !! Explicit `parameters` takes precedence over `res`; otherwise `res` creates an
    !! inclusive uniform grid. With neither argument, the current parameter
    !! cache is reused. The sampled geometry and its matching parameters
    !! remain unchanged. Invalid state, nonfinite or empty parameters, and
    !! nonpositive resolution return an empty result and diagnostic.
    pure subroutine basis_batch(self, counts, parameters, tgc, side)
        class(nurbs_curve), intent(inout) :: self
        integer, intent(in), optional :: side
        integer, intent(in), optional :: counts
            !! Optional positive uniform-grid size.
        real(rk), intent(in), contiguous, optional :: parameters(:)
            !! Optional parameter vector `[ng]`.
        real(rk), allocatable, intent(out) :: tgc(:, :)
            !! Basis matrix `[ng,nc]`; each valid row sums to one.
        call query_basis_grid(self, "basis", counts, parameters, side, tgc = tgc)
    end subroutine basis_batch

    !> Evaluate the requested basis values, gradients, and Hessians on a grid.
    pure subroutine query_basis_grid(self, location, res, xt, side, tgc, dtgc, d2tgc)
        class(nurbs_curve), intent(inout) :: self
        character(*), intent(in) :: location
        integer, intent(in), optional :: res
        real(rk), intent(in), contiguous, optional :: xt(:)
        integer, intent(in), optional :: side
        real(rk), allocatable, intent(out), optional :: tgc(:, :), dtgc(:, :), d2tgc(:, :)
        real(rk), allocatable :: parameters(:)
        logical :: valid

        call query_parameters(self, location, parameters, valid, res, xt, side = side)
        if (.not. valid) then
            if (present(d2tgc)) allocate(d2tgc(0, 0))
            if (present(dtgc)) allocate(dtgc(0, 0))
            if (present(tgc)) allocate(tgc(0, 0))
            return
        end if

        if (self%is_rational()) then
            call compute_basis_data(parameters, self%knots_u, self%polynomial_degree, self%control_size, tgc = tgc, &
                dtgc = dtgc, d2tgc = d2tgc, wrap_parameters = self%wrap_parameters, wc = self%weights, side = side)
        else
            call compute_basis_data(parameters, self%knots_u, self%polynomial_degree, self%control_size, tgc = tgc, &
                dtgc = dtgc, d2tgc = d2tgc, wrap_parameters = self%wrap_parameters, side = side)
        end if
    end subroutine query_basis_grid

    !> Evaluate the basis at one parameter.
    !! Optional `elem` selects and orders a local subset of control variables.
    !! Invalid spline state or a nonfinite parameter returns empty outputs
    !! and a recoverable diagnostic.
    pure subroutine basis_point(self, parameters, tgc, elem, side)
        class(nurbs_curve), intent(inout) :: self
        integer, intent(in), optional :: side
        real(rk), intent(in) :: parameters
            !! Parameter value, mapped according to the wrapping policy.
        integer, intent(in), optional :: elem(:)
            !! Optional one-based control indices.
        real(rk), allocatable, intent(out) :: tgc(:)
            !! Dense `[nc]` or selected `[size(elem)]` basis vector.

        call query_basis_point(self, "basis", parameters, elem, side, tgc = tgc)
    end subroutine basis_point

    !> Evaluate the requested basis values, gradients, and Hessians at one point.
    pure subroutine query_basis_point(self, location, xt, elem, side, tgc, dtgc, d2tgc)
        class(nurbs_curve), intent(inout) :: self
        character(*), intent(in) :: location
        real(rk), intent(in) :: xt
        integer, intent(in), optional :: elem(:)
        integer, intent(in), optional :: side
        real(rk), allocatable, intent(out), optional :: tgc(:), dtgc(:), d2tgc(:)
        logical :: valid

        call check_query_parameter(self, location, xt, valid, side = side)
        if (.not. valid) then
            if (present(d2tgc)) allocate(d2tgc(0))
            if (present(dtgc)) allocate(dtgc(0))
            if (present(tgc)) allocate(tgc(0))
            return
        end if

        if (self%is_rational()) then
            call compute_basis_data(xt, self%knots_u, self%polynomial_degree, self%control_size, tgc = tgc, &
                dtgc = dtgc, d2tgc = d2tgc, elem = elem, wrap_parameters = self%wrap_parameters, wc = self%weights, &
                side = side)
        else
            call compute_basis_data(xt, self%knots_u, self%polynomial_degree, self%control_size, tgc = tgc, &
                dtgc = dtgc, d2tgc = d2tgc, elem = elem, wrap_parameters = self%wrap_parameters, side = side)
        end if
    end subroutine query_basis_point

    !> Report whether nonuniform explicit weights change the basis.
    !! Exactly equal weights select the polynomial basis. Every nonconstant
    !! positive weight list selects rational evaluation; no tolerance discards
    !! weight variation. An active diagnostic or absent weights returns false.
    pure elemental function is_rational(self) result(r)
        class(nurbs_curve), intent(in) :: self
        logical :: r

        r = .false.
        if (.not. self%err%ok) return
        r = self%rational .and. allocated(self%weights)
    end function is_rational

    !> Report whether modulo parameter mapping is enabled.
    pure elemental function parameter_wrapping(self) result(wrap_parameters)
        class(nurbs_curve), intent(in) :: self
        logical :: wrap_parameters

        wrap_parameters = .false.
        if (.not. self%err%ok) return
        wrap_parameters = self%wrap_parameters
    end function parameter_wrapping

    !> Classify the stored parameter topology.
    !!
    !! The result is `"periodic"` only when the knot extension, repeated
    !! control points, and any stored weights satisfy the cyclic identities in
    !! `periodic_topology`. Every other valid curve is `"bounded"`; an
    !! incomplete or inconsistent object is `"invalid"`. Parameter wrapping is
    !! an independent evaluation policy and does not affect this result.
    pure function parameter_topology(self) result(topology)
        class(nurbs_curve), intent(in) :: self
        character(len = 8) :: topology

        topology = "invalid"
        if (.not. self%is_valid()) return

        topology = "bounded"
        if (periodic_topology(self%knots_u, self%polynomial_degree, self%controls, self%weights)) topology = "periodic"
    end function parameter_topology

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
    pure subroutine remove_knots(self, knots, multiplicity, removed, tolerance, error_bound)
        class(nurbs_curve), intent(inout) :: self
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
        integer :: weight_exponent

        if (present(removed)) allocate(removed(size(multiplicity)), source = 0)
        if (present(error_bound)) error_bound = 0.0_rk
        if (.not. self%err%ok) return
        if (.not. self%is_valid()) then
            call invalid_spline(self%err, "remove_knots")
            return
        end if
        updated_knots = self%knots_u
        call coarsen_control_lines(updated_knots, self%polynomial_degree, self%controls, self%weights, &
            [self%control_size], 1, knots, multiplicity, self%err, controls, weight_exponent, counts, tolerance, &
            error_bound)
        if (.not. self%err%ok .or. .not. any(counts > 0)) return
        call commit_refinement_controls(self, updated_knots, controls, weight_exponent)
        if (.not. self%err%ok) then
            if (present(error_bound)) error_bound = 0.0_rk
            return
        end if
        if (present(removed)) removed = counts
    end subroutine remove_knots

    !> Construct an exact planar rational circle.
    !!
    !! The circle is represented by three quadratic rational arcs over
    !! `[0,1]`, with seven control points and positive weights. The result is
    !! embedded in the xy plane at `center(3)`. The geometric radius is
    !! `abs(radius)`; a negative value rotates the parameterized template by
    !! \(\pi\), while zero collapses it to the center.
    !!
    !! The exact rational construction follows the conic representation in
    !! Piegl and Tiller, *The NURBS Book*, 2nd ed., Springer, 1997, Chapter 7.
    pure subroutine circle(self, center, radius, frame)
        class(nurbs_curve), intent(inout) :: self
            !! Curve replaced by the constructed circle.
        real(rk), intent(in), contiguous :: center(:)
            !! Circle center; at least three finite components are required.
        real(rk), intent(in) :: radius
            !! Finite signed scale; use a nonzero value for a nondegenerate circle.
        real(rk), allocatable :: xc(:, :), wc(:), knot(:)

        type(coordinate_frame), optional, intent(in) :: frame
            !! Express the defining coordinates in this frame. Defaults to World.

        if (.not. self%err%ok) return

        ! Define control points for circle
        allocate(xc(7, 3))
        xc(1, :) = [1.0_rk, 0.0_rk, 0.0_rk]
        xc(2, :) = [1.0_rk, sqrt(3.0_rk), 0.0_rk]
        xc(3, :) = [-0.5_rk, sqrt(3.0_rk) / 2.0_rk, 0.0_rk]
        xc(4, :) = [-2.0_rk, 0.0_rk, 0.0_rk]
        xc(5, :) = [-0.5_rk, -sqrt(3.0_rk) / 2.0_rk, 0.0_rk]
        xc(6, :) = [1.0_rk, -sqrt(3.0_rk), 0.0_rk]
        xc(7, :) = [1.0_rk, 0.0_rk, 0.0_rk]

        ! Scale and translate the control points
        do concurrent (integer :: i = 1:size(xc, 1), d = 1:size(xc, 2))
            xc(i, d) = center(d) + xc(i, d) * radius
        end do

        ! Define weights for the control points
        wc = [1.0_rk, 0.5_rk, 1.0_rk, 0.5_rk, 1.0_rk, 0.5_rk, 1.0_rk]

        ! Define knot vector
        knot = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk / 3.0_rk, 1.0_rk / 3.0_rk, 2.0_rk / 3.0_rk, 2.0_rk / 3.0_rk, 1.0_rk, &
            1.0_rk, 1.0_rk]

        ! Set knot vector, control points, and weights
        if (present(frame)) call place_frame_controls(xc, frame, self%err)
        call self%define(knot, xc, wc)
    end subroutine circle

    !> Construct an exact planar rational C-shaped circular arc.
    !!
    !! The open curve consists of two quadratic rational arcs spanning
    !! 240 degrees. It is embedded in the xy plane at `center(3)`. Its geometric
    !! radius is `abs(radius)`; a negative value rotates the template by
    !! \(\pi\), while zero collapses it to the center.
    !!
    pure subroutine c_shape(self, center, radius, frame)
        class(nurbs_curve), intent(inout) :: self
            !! Curve replaced by the constructed arc.
        real(rk), intent(in), contiguous :: center(:)
            !! Circle center; at least three finite components are required.
        real(rk), intent(in) :: radius
            !! Finite signed scale; use a nonzero value for a nondegenerate arc.
        real(rk), allocatable :: xc(:, :), wc(:), knot(:)

        type(coordinate_frame), optional, intent(in) :: frame
            !! Express the defining coordinates in this frame. Defaults to World.

        if (.not. self%err%ok) return

        ! Define control points for C-shape
        allocate(xc(5, 3))
        xc(1, :) = [1.0_rk, 0.0_rk, 0.0_rk]
        xc(2, :) = [1.0_rk, sqrt(3.0_rk), 0.0_rk]
        xc(3, :) = [-0.5_rk, sqrt(3.0_rk) / 2.0_rk, 0.0_rk]
        xc(4, :) = [-2.0_rk, 0.0_rk, 0.0_rk]
        xc(5, :) = [-0.5_rk, -sqrt(3.0_rk) / 2.0_rk, 0.0_rk]

        ! Scale and translate the control points
        do concurrent (integer :: i = 1:size(xc, 1), d = 1:size(xc, 2))
            xc(i, d) = center(d) + xc(i, d) * radius
        end do

        ! Define weights for the control points
        wc = [1.0_rk, 0.5_rk, 1.0_rk, 0.5_rk, 1.0_rk]

        ! Define knot vector
        knot = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk / 2.0_rk, 1.0_rk / 2.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]

        ! Set knot vector, control points, and weights
        if (present(frame)) call place_frame_controls(xc, frame, self%err)
        call self%define(knot, xc, wc)
    end subroutine c_shape

    !> Build IGA connectivity for every positive-length active knot span.
    !! Each row contains `degree+1` one-based stored-control indices. For a
    !! verified periodic topology, apply [[nurbs_curve:dof_map]] to this
    !! array before assembling a system with independent cyclic degrees of
    !! freedom.
    pure function elements(self) result(elemconn)
        class(nurbs_curve), intent(in) :: self
        integer, allocatable :: elemconn(:, :)

        if (.not. self%err%ok .or. .not. allocated(self%knots_u)) then
            allocate(elemconn(0, 0))
        else
            elemconn = spline_connectivity([self%control_size], [self%polynomial_degree], self%knots_u)
        end if
    end function elements

    !> Number of independent controls per axis, or zero for an invalid patch.
    pure function dof_shape(self) result(counts)
        class(nurbs_curve), intent(in) :: self
        integer :: counts

        counts = 0
        if (.not. self%is_valid()) return
        counts = self%control_size
        if (periodic_topology(self%knots_u, self%polynomial_degree, self%controls, self%weights)) counts = &
            self%control_size - self%polynomial_degree
    end function dof_shape

    !> Map stored controls to independent cyclic IGA degrees of freedom.
    !!
    !! Bounded curves return the identity map. A verified degree-\(p\)
    !! periodic representation stores \(p\) repeated trailing controls, so its
    !! map has `nc` entries but only `nc-degree` distinct identifiers. Apply
    !! the returned one-based map to [[nurbs_curve:elements]] connectivity.
    pure function dof_map(self) result(map)
        class(nurbs_curve), intent(in) :: self
        integer, allocatable :: map(:)
        integer :: independent_count

        independent_count = self%dof_shape()
        if (independent_count == 0) return
        allocate(map(self%control_size))
        if (independent_count == self%control_size) then
            do concurrent (integer :: i = 1:self%control_size)
                map(i) = i
            end do
            return
        end if
        do concurrent (integer :: i = 1:self%control_size)
            map(i) = modulo(i - 1, independent_count) + 1
        end do
    end function dof_map

    !> Find the closest point among cached curve samples.
    !!
    !! This is a discrete search, not continuous projection. Call `sample`
    !! first; accuracy is limited by the cached sampling. Squared Euclidean
    !! distance uses the first
    !! `min(size(point),physical_dimension)` coordinates. Extra query
    !! coordinates are ignored, while missing physical coordinates are omitted
    !! from the metric. A returned physical vector longer than the embedding is
    !! padded with zeros. Equal-distance ties select the earliest cached sample.
    !! Unavailable or empty samples, an empty query, or an active diagnostic
    !! return zero outputs and sample identifier zero. Nonfinite metric inputs
    !! likewise return zero; distances are compared without squared-distance overflow.
    !! After set_control_points/set_weights,
    !! call sample() to refresh the retained parameter grid before searching.
    pure subroutine nearest_sample(self, point, position, parameters, id)
        class(nurbs_curve), intent(in) :: self
        real(rk), intent(in), contiguous :: point(:)
            !! Query point.
        real(rk), intent(out), optional :: position(size(point))
            !! Optional closest cached point.
        real(rk), intent(out), optional :: parameters
            !! Optional parameter of the selected sample.
        integer, intent(out), optional :: id
            !! Optional one-based cached sample identifier.
        integer :: nearest_id, ncopy, npoint

        if (present(position)) position = 0.0_rk
        if (present(parameters)) parameters = 0.0_rk
        if (present(id)) id = 0
        if (.not. self%err%ok .or. .not. allocated(self%sample_points) .or. .not. allocated(self%parameter_grid)) return
        npoint = min(size(self%sample_points, 1), size(self%parameter_grid))
        nearest_id = nearest_sample_index(self%sample_points(:npoint, :), point)
        if (nearest_id == 0) return
        if (present(id)) id = nearest_id
        if (present(parameters)) parameters = self%parameter_grid(nearest_id)
        if (present(position)) then
            ncopy = min(size(point), size(self%sample_points, 2))
            position(:ncopy) = self%sample_points(nearest_id, :ncopy)
        end if
    end subroutine nearest_sample

    !> Compute a bounded continuous nearest-point candidate without sampling the curve.
    !! Active spans supply streamed seeds, including narrow and degree-zero pieces.
    !! Local basis jets drive safeguarded Newton, Gauss-Newton and descent steps.
    !! This numerical candidate has no global closest-point certificate.
    !!
    !! Optional initial_parameters supplies a finite warm start inside the active interval.
    !! Query coordinates must cover the physical dimension; extras are ignored.
    !! The optional `position` must have exactly the physical coordinate count.
    !! Tolerance must be finite and nonnegative, and `max_iterations` nonnegative. `max_iterations=0`
    !! retains the seeded candidate with a nonconvergence diagnostic. Validation
    !! failures zero outputs; iteration failures retain the best bounded candidate.
    !! The optional `diagnostic` resets and bypasses the object's sticky diagnostic. Geometry,
    !! sampled parameters, points and connectivity remain unchanged.
    pure subroutine closest_point(self, point, tolerance, max_iterations, parameters, position, initial_parameters, &
        diagnostic)
        class(nurbs_curve), intent(inout) :: self
        real(rk), intent(in) :: point(:), tolerance
        integer, intent(in) :: max_iterations
        real(rk), intent(out) :: parameters
        real(rk), intent(out), optional :: position(:)
        real(rk), intent(in), optional :: initial_parameters
        type(debug), intent(out), optional :: diagnostic
        real(rk), allocatable :: initial(:)
        real(rk) :: solution(1)
        type(debug) :: status

        parameters = 0.0_rk
        if (present(position)) position = 0.0_rk
        if (present(diagnostic)) then
            call diagnostic%reset()
        else
            if (.not. self%err%ok) return
        end if
        solution = 0.0_rk
        if (.not. allocated(self%controls) .or. .not. allocated(self%knots_u)) then
            call invalid_spline(status, "closest_point")
        else
            if (present(initial_parameters)) initial = [initial_parameters]
            call nearest_spline_point(self%controls, self%weights, [self%control_size], [self%polynomial_degree], &
                self%knots_u, point, tolerance, max_iterations, solution, position, status, initial_xt = initial, &
                wrap = [self%wrap_parameters])
        end if
        parameters = solution(1)
        if (present(diagnostic)) then
            diagnostic = status
        else
            self%err = status
        end if
    end subroutine closest_point

    !> Compute element-local IGA basis data at one quadrature point.
    !!
    !! `ie` addresses nonzero active spans and `ig` addresses the selected
    !! Gauss-Legendre rule. The local basis order agrees with `elements`.
    !! `dTgc_dXg(a,:)` is the tangential physical gradient embedded in Cartesian
    !! space. `dL` already includes quadrature weight and both parameter-to-span
    !! and curve metric factors. Supplying `d2Tgc_dXg2` computes the second
    !! derivative with respect to arc length. By default, a zero tangent returns
    !! zero physical derivatives and zero `dL`, which preserves nonnegative
    !! geometric-measure behavior. With `strict=.true.`, a numerically singular
    !! tangent sets diagnostic code 108 instead. For a one-coordinate physical
    !! map, strict mode also requires a positive derivative; an embedded curve
    !! has no canonical signed orientation without an external reference. At a zero
    !! tangent either measure-sensitivity output also requires diagnostic 108.
    !! The check is local to the requested quadrature point and therefore does
    !! not prove global injectivity between quadrature points.
    !!
    !! With \(\mathbf t=\partial\mathbf C/\partial u\), the first physical
    !! derivative returned for basis \(R_a\) is
    !!
    !! \[
    !! \nabla_\Gamma R_a
    !!   =\frac{\partial R_a/\partial u}{\mathbf t\mathbin{\cdot}\mathbf t}
    !!    \,\mathbf t ,
    !! \]
    !!
    !! while the optional scalar second derivative is the arc-length derivative
    !!
    !! \[
    !! \frac{\mathrm d^2R_a}{\mathrm ds^2}
    !!   =\frac{R_{a,uu}(\mathbf t\mathbin{\cdot}\mathbf t)
    !!           -R_{a,u}(\mathbf t\mathbin{\cdot}\mathbf C_{,uu})}
    !!          {(\mathbf t\mathbin{\cdot}\mathbf t)^2}.
    !! \]
    !!
    !! and the weighted quadrature contribution is
    !!
    !! \[
    !! dL=\omega_g\,(u_{e+1}-u_e)\,\lVert\mathbf t\rVert .
    !! \]
    !!
    !! IGA formulation reference: T. J. R. Hughes, J. A. Cottrell, and
    !! Y. Bazilevs, *CMAME* 194 (2005), 4135--4195.
    !! [doi:10.1016/j.cma.2004.10.008](https://doi.org/10.1016/j.cma.2004.10.008).
    !!
    !! Elementwise analysis assumes an invertible geometry map with a smooth
    !! inverse: Y. Bazilevs et al., *MMMAS* 16 (2006), 1031--1090.
    !! [doi:10.1142/S0218202506001455](https://doi.org/10.1142/S0218202506001455).
    pure subroutine ansatz(self, ie, ig, tgc, dtgc_dxg, dl, quadrature_order, d2tgc_dxg2, strict, diagnostic, xg, &
        dxg_dxt, dmeasure_dxc, dmeasure_dlogwc, dgradient_dxc, dgradient_dlogwc, djacobian_dxc, djacobian_dlogwc)
        class(nurbs_curve), intent(inout) :: self
        integer, intent(in) :: ie, ig
            !! One-based active element and quadrature-point indices.
        real(rk), allocatable, intent(out) :: tgc(:), dtgc_dxg(:, :)
            !! Local basis `[degree+1]` and physical gradients `[degree+1,ncoord]`.
        real(rk), intent(out) :: dl
            !! Complete quadrature-weighted differential length.
        integer, intent(in), optional :: quadrature_order
            !! Positive quadrature count; default degree+1.
        real(rk), allocatable, intent(out), optional :: d2tgc_dxg2(:)
            !! Local second arc-length derivatives.
        logical, intent(in), optional :: strict
            !! Reject singular tangents and reversed one-coordinate mappings.
        type(debug), intent(out), optional :: diagnostic
            !! Caller-owned diagnostic; leaves the object diagnostic unchanged.
        real(rk), allocatable, intent(out), optional :: xg(:), dxg_dxt(:, :)
            !! Physical point `[ncoord]` and raw parametric Jacobian `[ncoord,1]`.
        real(rk), allocatable, intent(out), optional :: dmeasure_dxc(:, :), dmeasure_dlogwc(:)
            !! Derivatives of weighted length with respect to active Euclidean controls and log weights.
        real(rk), allocatable, intent(out), optional :: dgradient_dxc(:, :, :, :), dgradient_dlogwc(:, :, :)
            !! Physical gradient derivatives indexed by basis, component, active control, and (for coordinates) design
            !! component.
        real(rk), allocatable, intent(out), optional :: djacobian_dxc(:, :), djacobian_dlogwc(:, :, :)
            !! Raw Jacobian derivatives for controls (A,alpha) and log weights (i,alpha,A).
        integer :: counts(1)

        counts = self%polynomial_degree + 1
        if (present(quadrature_order)) counts = quadrature_order
        call tensor_ansatz(self%controls, self%weights, self%rational, [self%polynomial_degree], [self%control_size], &
            self%knots_u, object_err = self%err, err = diagnostic, ie = ie, ig = ig, basis = tgc, gradient = dtgc_dxg, &
            measure = dl, ngauss = counts, strict = strict, xg = xg, dxg_dxt = dxg_dxt, curve_second = d2tgc_dxg2, &
            dmeasure_dxc = dmeasure_dxc, dmeasure_dlogwc = dmeasure_dlogwc, dgradient_dxc = dgradient_dxc, &
            dgradient_dlogwc = dgradient_dlogwc, djacobian_dxc = djacobian_dxc, djacobian_dlogwc = djacobian_dlogwc)
    end subroutine ansatz

    !> Integrate arc length over all nonzero active knot spans.
    !!
    !! The computed approximation is
    !!
    !! \[L_h=\sum_e\sum_{g=1}^{n_q}
    !!   \omega_g\,\|\mathbf C'(u_{eg})\|\,|u_{e+1}-u_e|.\]
    !!
    !! Each nonzero active span uses an independent Gauss-Legendre rule, so
    !! repeated knots do not bridge elements. Degenerate tangents contribute
    !! zero measure at the affected quadrature points. Although an \(n_q\)-point
    !! Gauss rule is exact for polynomial integrands through degree \(2n_q-1\),
    !! the arc-length integrand is generally nonpolynomial, including for a
    !! polynomial spline curve; this method therefore provides numerical
    !! quadrature rather than an exact-length guarantee.
    !! Tangents contract the same local, weight-scaled basis derivatives used
    !! by the IGA queries, preserving invariance under a common weight scale.
    !!
    !! Geometry and quadrature counts are validated before integration. Strict
    !! mode uses the tangent and orientation criterion of ansatz. Caller-owned
    !! `diagnostic` bypasses the sticky object diagnostic. Valid quadrature contributions
    !! remain in length if a numerical or strict-mode check fails.
    pure subroutine integrate_length(self, length, quadrature_order, strict, diagnostic)
        class(nurbs_curve), intent(inout) :: self
        real(rk), intent(out) :: length
            !! Sum of valid nonnegative quadrature contributions, including on failure.
        integer, intent(in), optional :: quadrature_order
            !! Default points per span equal degree+1, with at least 12 for nonuniform weights.
        logical, intent(in), optional :: strict
            !! Reject singular tangents and inverted one-coordinate mappings.
        type(debug), intent(out), optional :: diagnostic
            !! Caller-owned issue; resets and leaves the object issue unchanged.
        type(debug) :: issue
        real(rk), allocatable :: xksi(:), wksi(:)
        real(rk) :: basis(0:self%polynomial_degree), gradient(0:self%polynomial_degree, 1), unused_hessian(0, 1, 1)
        real(rk), target :: tangent(coordinate_count(self))
        real(rk) :: partial
        integer :: invalid_points, total_points, counts(1)
#if defined(__NVCOMPILER_STDPAR_GPU) || defined(__GFORTRAN__)
        integer :: span
#endif
        logical :: ready, strict_mode

        length = 0.0_rk
        if (present(diagnostic)) then
            call diagnostic%reset()
        else if (.not. self%err%ok) then
            return
        end if
        counts = self%polynomial_degree + 1
        strict_mode = .false.
        if (present(strict)) strict_mode = strict
        ready = .false.
        if (allocated(self%controls) .and. allocated(self%knots_u)) then
            ready = valid_knot_vector(self%knots_u, self%control_size, self%polynomial_degree) .and. &
                size(self%controls, 1) == self%control_size .and. size(self%controls, 2) > 0 .and. &
                all(ieee_is_finite(self%controls))
            if (allocated(self%weights)) ready = ready .and. size(self%weights) == self%control_size .and. &
                valid_weights(self%weights)
        end if
        if (.not. ready) then
            call invalid_spline(issue, "length")
        else
            if (present(quadrature_order)) then
                counts = quadrature_order
            else if (self%rational) then
                counts = measure_counts([self%polynomial_degree], [self%control_size], self%weights)
            end if
            call check_quadrature(counts, "length", total_points, issue)
        end if
        if (.not. issue%ok) then
            call return_issue(self%err, issue, diagnostic)
            return
        end if
        call gauss_legendre([0.0_rk, 1.0_rk], counts(1) - 1, xksi, wksi)
        partial = 0.0_rk
        invalid_points = 0
#if defined(__NVCOMPILER_STDPAR_GPU) || defined(__GFORTRAN__)
        do span = self%polynomial_degree + 1, self%control_size
            call integrate_span(span, basis, gradient, unused_hessian, tangent, length, partial, invalid_points)
        end do
#else
        do concurrent (integer :: span = self%polynomial_degree + 1:self%control_size) local(basis, gradient, &
            unused_hessian, tangent) reduce(+:length) reduce(max:invalid_points) reduce(max:partial)
            call integrate_span(span, basis, gradient, unused_hessian, tangent, length, partial, invalid_points)
        end do
#endif
        if (.not. ieee_is_finite(length)) then
            length = partial
            invalid_points = max(invalid_points, 2)
        end if
        if (invalid_points /= 0) call quadrature_failure(self%err, "length", invalid_points == 1, diagnostic)

    contains

        pure subroutine integrate_span(span, basis, gradient, unused_hessian, tangent, length, partial, invalid_points)
            integer, intent(in) :: span
            real(rk), contiguous, intent(out) :: basis(0:), gradient(0:, :), unused_hessian(0:, :, :)
            real(rk), contiguous, target, intent(out) :: tangent(:)
            real(rk), intent(inout) :: length, partial
            integer, intent(inout) :: invalid_points
            integer :: point, first
            real(rk) :: parameter, width, speed, contribution, cell_sum
            logical :: valid

            width = self%knots_u(span + 1) - self%knots_u(span)
            if (width <= 0.0_rk) return
            cell_sum = 0.0_rk
            do point = 1, counts(1)
                parameter = self%knots_u(span) + xksi(point) * width
                if (.not. ieee_is_finite(parameter) .or. parameter <= self%knots_u(span) .or. &
                    parameter >= self%knots_u(span + 1)) then
                    invalid_points = max(invalid_points, 1)
                    cycle
                end if
                if (self%rational) then
                    call compute_basis_jet(parameter, self%knots_u, self%polynomial_degree, self%control_size, 1, &
                        first, basis, gradient, unused_hessian, wc = self%weights)
                else
                    call compute_basis_jet(parameter, self%knots_u, self%polynomial_degree, self%control_size, 1, &
                        first, basis, gradient, unused_hessian)
                end if
                call curve_frame(self%controls(first:first + self%polynomial_degree, :), gradient, width, wksi(point), &
                    strict_mode, tangent, speed, contribution, valid)
                if (.not. valid) then
                    invalid_points = max(invalid_points, 2)
                    cycle
                end if
                if (cell_sum > huge(cell_sum) - contribution) then
                    invalid_points = max(invalid_points, 2)
                    cycle
                end if
                cell_sum = cell_sum + contribution
            end do
            length = length + cell_sum
            partial = max(partial, cell_sum)
        end subroutine integrate_span
    end subroutine integrate_length

    !> Evaluate one local basis jet, computing only the requested derivative order.
    pure subroutine compute_basis_jet(xt, knot, degree, nc, order, first, basis, gradient, hessian, wrap_parameters, &
        wc, side)
        real(rk), intent(in) :: xt
        integer, intent(in), optional :: side
        real(rk), intent(in), contiguous :: knot(:)
        integer, intent(in) :: degree, nc, order
        integer, intent(out) :: first
        real(rk), intent(out), contiguous :: basis(0:), gradient(0:, :)
        real(rk), intent(out), contiguous, optional :: hessian(0:, :, :)
        logical, intent(in), optional :: wrap_parameters
        real(rk), intent(in), contiguous, optional :: wc(:)
        real(rk) :: ders(0:order, 0:degree), identity(0:2, 0:0)

        call basis_bspline_der_all_active(xt, knot, nc, degree, order, first, ders, side, wrap_parameters)
        identity = 0.0_rk
        identity(0, 0) = 1.0_rk
        select case (order)
        case (0)
            basis = ders(0, :)
            if (.not. present(wc)) return
            if (size(wc) < nc .or. first + degree > size(wc)) then
                basis = 0.0_rk
            else
                call normalize_rational_basis(basis, wc(first:first + degree))
            end if
        case (1)
            call tensor_basis_derivatives2_local(first, nc, ders, 1, 1, identity, 1, 1, identity, basis, gradient, &
                wc = wc)
        case default
            call tensor_basis_derivatives2_local(first, nc, ders, 1, 1, identity, 1, 1, identity, basis, gradient, &
                hessian, wc)
        end select
    end subroutine compute_basis_jet

    !> Scatter the requested local basis data directly into dense parameter rows.
    pure subroutine basis_data_batch(xt, knot, degree, nc, tgc, dtgc, d2tgc, ng, wrap_parameters, wc, side)
        real(rk), intent(in) :: xt(:)
        integer, intent(in), optional :: side
        real(rk), intent(in), contiguous :: knot(:)
        integer, intent(in) :: degree, nc
        real(rk), allocatable, intent(out), optional :: tgc(:, :), dtgc(:, :), d2tgc(:, :)
        integer, intent(in), optional :: ng
        logical, intent(in), optional :: wrap_parameters
        real(rk), intent(in), contiguous, optional :: wc(:)
        real(rk) :: basis(0:degree), gradient(0:degree, 1), hessian(0:degree, 1, 1)
        logical :: wrap
        integer :: trace, order, npoint
#if defined(__NVCOMPILER_STDPAR_GPU) || defined(__GFORTRAN__)
        integer :: point
#endif

        trace = curve_trace(side)
        wrap = .false.
        if (present(wrap_parameters)) wrap = wrap_parameters
        order = 0
        if (present(dtgc)) order = 1
        if (present(d2tgc)) order = 2
        npoint = size(xt)
        if (present(ng)) npoint = ng
        if (present(tgc)) allocate(tgc(npoint, nc), source = 0.0_rk)
        if (present(dtgc)) allocate(dtgc(npoint, nc), source = 0.0_rk)
        if (present(d2tgc)) allocate(d2tgc(npoint, nc), source = 0.0_rk)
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
            real(rk), allocatable, optional, intent(inout) :: tgc(:, :), dtgc(:, :), d2tgc(:, :)
            real(rk), contiguous, intent(out) :: basis(0:), gradient(0:, :), hessian(0:, :, :)
            integer :: first, local, global

            call compute_basis_jet(xt(point), knot, degree, nc, order, first, basis, gradient, hessian, wrap, wc, trace)
            do local = max(0, 1 - first), min(degree, nc - first)
                global = first + local
                if (present(tgc)) tgc(point, global) = basis(local)
                if (present(dtgc)) dtgc(point, global) = gradient(local, 1)
                if (present(d2tgc)) d2tgc(point, global) = hessian(local, 1, 1)
            end do
        end subroutine store_basis_row
    end subroutine basis_data_batch

    !> Select local basis data after normalization over the complete active support.
    pure recursive subroutine basis_data_point(xt, knot, degree, nc, tgc, dtgc, d2tgc, elem, wrap_parameters, wc, side)
        real(rk), intent(in) :: xt
        integer, intent(in), optional :: side
        real(rk), intent(in), contiguous :: knot(:)
        integer, intent(in) :: degree, nc
        real(rk), allocatable, intent(out), optional :: tgc(:), dtgc(:), d2tgc(:)
        integer, intent(in), optional :: elem(:)
        logical, intent(in), optional :: wrap_parameters
        real(rk), intent(in), contiguous, optional :: wc(:)
        real(rk) :: basis(0:degree), gradient(0:degree, 1), hessian(0:degree, 1, 1)
        integer :: first, local, output, noutput, nwork, global, order, target

        ! For local weights, select the polynomial controls before applying the quotient rule.
        if (present(wc) .and. present(elem)) then
            if (size(wc) == size(elem) .and. size(wc) /= nc) then
                block
                    real(rk), allocatable :: values(:)
                    real(rk), allocatable, target :: gradients(:), hessians(:)

                    if (present(d2tgc)) then
                        call basis_data_point(xt, knot, degree, nc, values, gradients, &
                            hessians, elem, wrap_parameters, side = side)
                        call normalize_rational_basis(values, wc, gradients, hessians)
                        call move_alloc(hessians, d2tgc)
                        if (present(dtgc)) call move_alloc(gradients, dtgc)
                    else if (present(dtgc)) then
                        call basis_data_point(xt, knot, degree, nc, values, gradients, elem = elem, &
                            wrap_parameters = wrap_parameters, side = side)
                        call normalize_rational_basis(values, wc, gradients)
                        call move_alloc(gradients, dtgc)
                    else
                        call basis_data_point(xt, knot, degree, nc, values, elem = elem, &
                            wrap_parameters = wrap_parameters, side = side)
                        call normalize_rational_basis(values, wc)
                    end if
                    if (present(tgc)) call move_alloc(values, tgc)
                end block
                return
            end if
        end if

        order = 0
        if (present(dtgc)) order = 1
        if (present(d2tgc)) order = 2
        noutput = nc
        nwork = degree + 1
        if (present(elem)) then
            noutput = size(elem)
            nwork = noutput
        end if
        if (present(tgc)) allocate(tgc(noutput), source = 0.0_rk)
        if (present(dtgc)) allocate(dtgc(noutput), source = 0.0_rk)
        if (present(d2tgc)) allocate(d2tgc(noutput), source = 0.0_rk)
        call compute_basis_jet(xt, knot, degree, nc, order, first, basis, gradient, hessian, wrap_parameters, wc, &
            side = side)
        do output = 1, nwork
            local = output - 1
            global = first + local
            if (present(elem)) then
                global = elem(output)
                local = global - first
            end if
            if (global < 1 .or. global > nc .or. local < 0 .or. local > degree) cycle
            target = global
            if (present(elem)) target = output
            if (present(tgc)) tgc(target) = basis(local)
            if (present(dtgc)) dtgc(target) = gradient(local, 1)
            if (present(d2tgc)) d2tgc(target) = hessian(local, 1, 1)
        end do
    end subroutine basis_data_point

    !> Evaluate physical points by contracting only active basis values and controls.
    pure function evaluate_net_points(xt, knot, degree, nc, ng, xc, wc, wrap_parameters, side) result(xg)
        real(rk), intent(in) :: xt(:)
        integer, intent(in), optional :: side
        real(rk), intent(in), contiguous :: knot(:), xc(:, :)
        integer, intent(in) :: degree, nc, ng
        real(rk), intent(in), contiguous, optional :: wc(:)
        logical, intent(in), optional :: wrap_parameters
        real(rk), allocatable :: xg(:, :)
        logical :: wrap
        integer :: trace
#if defined(__NVCOMPILER_STDPAR_GPU)
        integer :: point
#endif

        trace = curve_trace(side)
        wrap = .false.
        if (present(wrap_parameters)) wrap = wrap_parameters
        allocate(xg(ng, size(xc, 2)))
#if defined(__NVCOMPILER_STDPAR_GPU)
        do point = 1, ng
            xg(point, :) = evaluate_net_point(xt(point), knot, degree, nc, xc, wc, wrap, trace)
        end do
#else
        do concurrent (integer :: point = 1:ng)
            xg(point, :) = evaluate_net_point(xt(point), knot, degree, nc, xc, wc, wrap, trace)
        end do
#endif
    end function evaluate_net_points

    !> Evaluate one physical point with the same local basis kernel as batch queries.
    pure function evaluate_net_point(xt, knot, degree, nc, xc, wc, wrap_parameters, side) result(xg)
        real(rk), intent(in) :: xt
        integer, intent(in), optional :: side
        real(rk), intent(in), contiguous :: knot(:), xc(:, :)
        logical, intent(in), optional :: wrap_parameters
        integer, intent(in) :: degree, nc
        real(rk), intent(in), contiguous, optional :: wc(:)
        real(rk) :: xg(size(xc, 2)), basis(0:degree), gradient(0:degree, 1), hessian(0:degree, 1, 1)
        integer :: first, local, coordinate

        xg = 0.0_rk
        call compute_basis_jet(xt, knot, degree, nc, 0, first, basis, gradient, hessian, wrap_parameters, wc, side)
        do coordinate = 1, size(xc, 2)
            do local = max(0, 1 - first), min(degree, nc - first)
                xg(coordinate) = xg(coordinate) + basis(local) * xc(first + local, coordinate)
            end do
        end do
    end function evaluate_net_point

    !> Fit polynomial B-spline control points to parameterized data.
    !!
    !! The existing degree, knot vector, and control count define the trial
    !! space. The first `counts` rows minimize the unweighted coordinatewise
    !! residual sum. Local support is accumulated directly into symmetric
    !! banded normal equations and solved by banded Cholesky. If that
    !! factorization rejects a numerically full-rank design, the original
    !! collocation matrix is solved by Householder QR with column pivoting.
    !!
    !! This routine fits a polynomial B-spline model. A curve with nonuniform
    !! weights is rejected without changing its controls; use
    !! [[nurbs_curve:fit_nurbs]] for a rational model. Uniform weights are
    !! harmless because they produce the same polynomial basis. `parameters` and
    !! `points` must contain at least `counts` finite rows, `points` must have at
    !! least one coordinate, and the parameters must give full-rank active-
    !! domain coverage. A successful fit invalidates cached sample points.
    !!
    !! **Numerical method.** The banded normal equations are the low-memory
    !! primary path. `solve_least_squares_qr` is allocated only after their
    !! failure and rejects numerically rank-deficient data with code 1322.
    pure subroutine fit_bspline(self, parameters, points, counts)
        use forcad_core_algebra, only: solve_least_squares_qr, solve_spd_banded
        class(nurbs_curve), intent(inout) :: self
        real(rk), intent(in), contiguous :: parameters(:)
            !! Data parameters with at least `counts` entries.
        real(rk), intent(in), contiguous :: points(:, :)
            !! Data coordinates `[at least counts,ncoord]`.
        integer, intent(in) :: counts
            !! Number of data rows used; must satisfy `counts>=nc`.
        real(rk), allocatable :: ttt(:, :), ttx(:, :), xsol(:, :), design(:, :)
        real(rk) :: n(0:self%polynomial_degree), ba
        integer :: i, a, b, k, ia, ib, first, dimension_count
        logical :: ready

        call check_derivative_state(self, "fit_bspline", ready)
        if (.not. ready) return
        call check_fit_data(self%err, "fit_bspline", [counts], [self%control_size], points, vector=parameters)
        if (.not. self%err%ok) return

        if (self%is_rational()) then
            call fit_rational_error(self%err)
            return
        end if

        dimension_count = size(points, 2)
        allocate(ttt(0:self%polynomial_degree, self%control_size), ttx(self%control_size, dimension_count), &
            source = 0.0_rk)

        do i = 1, counts
            call basis_bspline_der(map_parameter(parameters(i), self%knots_u, self%control_size, &
                self%polynomial_degree, self%wrap_parameters), self%knots_u, self%control_size, &
                self%polynomial_degree, 0, first, n)
            do a = 0, self%polynomial_degree
                ia = first + a
                if (ia < 1 .or. ia > self%control_size) cycle
                ba = n(a)
                do k = 1, dimension_count
                    ttx(ia, k) = ttx(ia, k) + ba * points(i, k)
                end do
                do b = 0, self%polynomial_degree
                    ib = first + b
                    if (ib < 1 .or. ib > self%control_size) cycle
                    if (ia >= ib) ttt(ia - ib, ib) = ttt(ia - ib, ib) + ba * n(b)
                end do
            end do
        end do
        xsol = solve_spd_banded(ttt, ttx)
        if (size(xsol, 1) /= self%control_size .or. size(xsol, 2) /= dimension_count) then
            allocate(design(counts, self%control_size), source = 0.0_rk)
            do i = 1, counts
                call basis_bspline_der(map_parameter(parameters(i), self%knots_u, self%control_size, &
                    self%polynomial_degree, self%wrap_parameters), self%knots_u, self%control_size, &
                    self%polynomial_degree, 0, first, n)
                do a = 0, self%polynomial_degree
                    ia = first + a
                    if (ia < 1 .or. ia > self%control_size) cycle
                    design(i, ia) = n(a)
                end do
            end do
            xsol = solve_least_squares_qr(design, points(1:counts, :))
        end if
        if (size(xsol, 1) /= self%control_size .or. size(xsol, 2) /= dimension_count) then
            call fit_rank_error(self%err)
            return
        end if
        call move_alloc(xsol, self%controls)
        call invalidate_samples(self)
    end subroutine fit_bspline

    !> Alternately fit NURBS control points and positive rational weights.
    !!
    !! For fixed weights, control coordinates are solved from banded normal
    !! equations. Log-weights are then updated by a damped Gauss-Newton normal
    !! equation. Subtracting their mean fixes the projective scale at geometric
    !! mean weight one. Each trial weight vector is used to recompute its
    !! least-squares controls before the residual is tested. A trial is accepted
    !! only when its residual norm does not increase; otherwise controls and
    !! weights remain at the last accepted iterate and the damping is increased.
    !! Accepted trials reduce the damping. Log-weight steps outside the finite
    !! exponential range are rejected before exponentiation.
    !!
    !! With residuals
    !! \(r_{ik}=C_k(u_i)-X_{ik}\), the monitored quantity is
    !!
    !! \[
    !! \rho=\frac{\sqrt{\sum_{i,k}r_{ik}^2}}
    !!            {n_{data}n_{coord}},
    !! \]
    !!
    !! which is a scaled Euclidean norm, not the root-mean-square residual.
    !! After an accepted trial, iteration stops when
    !! \(0\le\rho_{old}-\rho\le\mathtt{tolerance}\max(1,\rho_{old})\), or when
    !! \(\lVert r\rVert_2^2\le\epsilon_{\mathrm{mach}}
    !! \max(1,\lVert X\rVert_2^2)\). The latter recognizes a fit at the
    !! attainable accuracy of the normal-equation solves without accepting an
    !! increasing trial. The default tolerance is
    !! \(\sqrt{\epsilon_{\mathrm{mach}}}\). Exhausting `max_iterations` sets diagnostic
    !! code 109 and retains the last accepted controls and weights. Only controls,
    !! weights and rational-state metadata change. Accepted controls invalidate
    !! cached sample points.
    !!
    !! @warning This nonlinear problem is nonconvex and uses normal equations;
    !! the result depends on the initial weights and may be a local fit. Inputs
    !! must provide at least `counts` finite parameter/data rows and at least one
    !! coordinate, with `counts>=nc`, `max_iterations>0`, `tolerance>=0`, and finite,
    !! nonnegative regularization/damping values.
    !! @endwarning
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
        class(nurbs_curve), intent(inout) :: self
        real(rk), intent(in), contiguous :: parameters(:)
            !! Data parameters with at least `counts` entries.
        real(rk), intent(in), contiguous :: points(:, :)
            !! Data coordinates `[at least counts,ncoord]`.
        integer, intent(in) :: counts
            !! Number of rows used; must satisfy `counts>=nc`.
        integer, intent(in), optional :: max_iterations
            !! Optional positive iteration limit; default 30.
        real(rk), intent(in), optional :: tolerance
            !! Optional nonnegative relative decrease tolerance; default `sqrt(epsilon(rk))`.
        real(rk), intent(in), optional :: regularization
            !! Optional nonnegative diagonal regularization for controls.
        real(rk), intent(in), optional :: damping
            !! Optional nonnegative initial damping of the log-weight update.
        real(rk), intent(in), optional :: weight_regularization
            !! Optional nonnegative additional log-weight diagonal regularization.
        real(rk), parameter :: damping_max = sqrt(huge(1.0_rk))
        real(rk), parameter :: log_weight_max = log(huge(1.0_rk)) - 1.0_rk
        real(rk), parameter :: log_weight_min = log(tiny(1.0_rk)) + 1.0_rk
        real(rk), allocatable :: ttt(:, :), ttx(:, :), v(:), xsol(:, :)
        real(rk), allocatable :: jband(:, :), jrhs(:, :), delta_u(:, :)
        real(rk) :: n(0:self%polynomial_degree)
        real(rk) :: cg(size(points, 2))
        real(rk) :: cost_prev, cost_now, cost_sum, cost_reduction, damp, data_scale, denom, epss, ha, hb, resid, ta, tb
        real(rk) :: fit_tolerance, control_penalty, mu, weight_penalty
        integer :: dimension_count, it, iteration_limit, i, k, a, b, ia, ib, first
        logical :: converged, trial_pending
        logical :: ready

        call check_derivative_state(self, "fit_nurbs", ready)
        if (.not. ready) return
        call check_fit_data(self%err, "fit_nurbs", [counts], [self%control_size], points, vector=parameters)
        if (.not. self%err%ok) return

        if (self%control_size < 2) then
            call fit_size_error(self%err)
            return
        end if

        dimension_count = size(points, 2)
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

        if (allocated(self%weights)) then
            if (size(self%weights) /= self%control_size) deallocate(self%weights)
        end if
        if (.not. allocated(self%weights)) allocate(self%weights(self%control_size), source = 1.0_rk)

        v = log(max(self%weights, epss))
        v = v - sum(v) / real(self%control_size, rk)
        self%weights = exp(v)
        self%rational = nonuniform_weights(self%weights)

        allocate(ttt(0:self%polynomial_degree, self%control_size), ttx(self%control_size, dimension_count))
        allocate(jband(0:self%polynomial_degree, self%control_size), jrhs(self%control_size, 1))

        data_scale = 0.0_rk
        do i = 1, counts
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
            do i = 1, counts
                call basis_bspline_der(map_parameter(parameters(i), self%knots_u, self%control_size, &
                    self%polynomial_degree, self%wrap_parameters), self%knots_u, self%control_size, &
                    self%polynomial_degree, 0, first, n)
                denom = 0.0_rk
                do a = 0, self%polynomial_degree
                    ia = first + a
                    if (ia < 1 .or. ia > self%control_size) cycle
                    denom = denom + n(a) * self%weights(ia)
                end do
                if (abs(denom) < epss) denom = sign(epss, denom)
                do a = 0, self%polynomial_degree
                    ia = first + a
                    if (ia < 1 .or. ia > self%control_size) cycle
                    ta = n(a) * self%weights(ia) / denom
                    do k = 1, dimension_count
                        ttx(ia, k) = ttx(ia, k) + ta * points(i, k)
                    end do
                    do b = 0, self%polynomial_degree
                        ib = first + b
                        if (ib < 1 .or. ib > self%control_size) cycle
                        if (ia >= ib) then
                            tb = n(b) * self%weights(ib) / denom
                            ttt(ia - ib, ib) = ttt(ia - ib, ib) + ta * tb
                        end if
                    end do
                end do
            end do
            if (control_penalty > 0.0_rk) then
                do concurrent (integer :: j = 1:self%control_size)
                    ttt(0, j) = ttt(0, j) + control_penalty
                end do
            end if
            xsol = solve_spd_banded(ttt, ttx)
            if (size(xsol, 1) /= self%control_size .or. size(xsol, 2) /= dimension_count .or. &
                any(.not. ieee_is_finite(xsol))) then
                if (trial_pending) then
                    do concurrent (integer :: j = 1:self%control_size)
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
            do i = 1, counts
                call basis_bspline_der(map_parameter(parameters(i), self%knots_u, self%control_size, &
                    self%polynomial_degree, self%wrap_parameters), self%knots_u, self%control_size, &
                    self%polynomial_degree, 0, first, n)
                denom = 0.0_rk
                do a = 0, self%polynomial_degree
                    ia = first + a
                    if (ia < 1 .or. ia > self%control_size) cycle
                    denom = denom + n(a) * self%weights(ia)
                end do
                if (abs(denom) < epss) denom = sign(epss, denom)
                cg = 0.0_rk
                do a = 0, self%polynomial_degree
                    ia = first + a
                    if (ia < 1 .or. ia > self%control_size) cycle
                    ta = n(a) * self%weights(ia) / denom
                    do k = 1, dimension_count
                        cg(k) = cg(k) + ta * xsol(ia, k)
                    end do
                end do
                do k = 1, dimension_count
                    resid = cg(k) - points(i, k)
                    cost_sum = cost_sum + resid * resid
                    do a = 0, self%polynomial_degree
                        ia = first + a
                        if (ia < 1 .or. ia > self%control_size) cycle
                        ha = n(a) * self%weights(ia) * (xsol(ia, k) - cg(k)) / denom
                        jrhs(ia, 1) = jrhs(ia, 1) + ha * resid
                        do b = 0, self%polynomial_degree
                            ib = first + b
                            if (ib < 1 .or. ib > self%control_size) cycle
                            if (ia >= ib) then
                                hb = n(b) * self%weights(ib) * (xsol(ib, k) - cg(k)) / denom
                                jband(ia - ib, ib) = jband(ia - ib, ib) + ha * hb
                            end if
                        end do
                    end do
                end do
            end do
            cost_now = sqrt(cost_sum) / real(counts * dimension_count, rk)

            if (trial_pending) then
                if (.not. ieee_is_finite(cost_now) .or. cost_now > cost_prev) then
                    do concurrent (integer :: j = 1:self%control_size)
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
                v = v - sum(v) / real(self%control_size, rk)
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
            do concurrent (integer :: j = 1:self%control_size)
                jband(0, j) = jband(0, j) + damp
            end do

            delta_u = solve_spd_banded(jband, jrhs)
            if (size(delta_u, 1) /= self%control_size .or. size(delta_u, 2) /= 1 .or. &
                any(.not. ieee_is_finite(delta_u))) then
                call fit_weight_failure(self%err)
                return
            end if
            delta_u(:, 1) = v - delta_u(:, 1)
            delta_u(:, 1) = delta_u(:, 1) - sum(delta_u(:, 1)) / real(self%control_size, rk)
            if (any(.not. ieee_is_finite(delta_u(:, 1))) .or. maxval(delta_u(:, 1)) > log_weight_max .or. &
                minval(delta_u(:, 1)) < log_weight_min) then
                mu = min(damping_max, 10.0_rk * max(mu, sqrt(epsilon(1.0_rk))))
            else
                do concurrent (integer :: j = 1:self%control_size)
                    self%weights(j) = exp(delta_u(j, 1))
                end do
                trial_pending = .true.
            end if
        end do

        if (.not. converged) then
            if (trial_pending) then
                do concurrent (integer :: j = 1:self%control_size)
                    self%weights(j) = exp(v(j))
                end do
            end if
            self%rational = nonuniform_weights(self%weights)
            call fit_nonconvergence(self%err)
        end if
    end subroutine fit_nurbs
end module forcad_core_curve

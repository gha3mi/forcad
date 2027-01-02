! author: Seyed Ali Ghasemi
! license: BSD 3-Clause

!> Trivariate tensor-product B-spline and NURBS volumes.
!!
!! For degrees \(p\), \(q\), and \(r\), the rational volume mapping is
!!
!! \[\mathbf{V}(u,v,w)=
!!   \frac{\sum_{k=1}^{n_3}\sum_{j=1}^{n_2}\sum_{i=1}^{n_1}
!!   N_{i,p}(u)M_{j,q}(v)L_{k,r}(w)w_{ijk}\mathbf{P}_{ijk}}
!!   {\sum_{k=1}^{n_3}\sum_{j=1}^{n_2}\sum_{i=1}^{n_1}
!!   N_{i,p}(u)M_{j,q}(v)L_{k,r}(w)w_{ijk}}.\]
!!
!! Control subscripts in this module's formulas are one-based to match Fortran
!! storage. They are equivalent to conventional zero-based tensor indices after
!! subtracting one in each direction.
!!
!! Let \(B_{ijk}=N_{i,p}M_{j,q}L_{k,r}\) and
!! \(W=\sum_{ijk}B_{ijk}w_{ijk}\). The rational tensor basis
!! \(R_{ijk}=B_{ijk}w_{ijk}/W\) is nonnegative and forms a partition of unity on
!! the active domain because the weights are positive. Every positive-order
!! mixed derivative that exists therefore sums to zero over all basis functions.
!! Polynomial tensor-basis derivatives vanish when an order exceeds the degree
!! in its direction, but rational quotient derivatives generally need not.
!! Uniform positive weight scaling changes only the projective gauge. Rational
!! values scale nonzero weighted basis contributions; derivative recurrences
!! share a weight gauge. Homogeneous refinement selects a common representable
!! gauge for weights and weighted controls and restores the original weights
!! afterward. Geometric derivatives use nested division and never
!! explicitly form \(W^2\).
!!
!! Direction 1 varies fastest in every flattened tensor array:
!! `linear(i,j,k)=i+nc(1)*((j-1)+nc(2)*(k-1))`. Omitting weights, or using
!! equal weights, selects the polynomial tensor-product B-spline form.
!! Every nonconstant positive weight list uses rational normalization.
!!
!! Every direction accepts any finite, nondecreasing knot vector satisfying the
!! spline-space invariants, including uniform or nonuniform, clamped,
!! one-sided clamped, unclamped, and periodic-form vectors. A complete cyclic
!! knot extension together with repeated control and weight layers is verified
!! directionally by [[nurbs_volume:parameter_topology]]; malformed
!! periodic-form data remain valid bounded splines. The active interval
!! in direction `d` is `[knot_d(degree(d)+1),knot_d(nc(d)+1)]`. Parameter
!! wrapping is only an evaluation policy and does not create periodic geometry.
!! At an interior knot of multiplicity \(s_d\), the spline space has guaranteed
!! directional continuity \(C^{p_d-s_d}\), although special control data can be
!! smoother. Geometry and basis queries accept one trace selector per direction
!! (−1 left, 0 default, +1 right). The default takes the right trace internally.
!! At a closed endpoint both sides use the inward trace.
!!
!! Directional refinement applies an exact one-dimensional operator to every
!! homogeneous control line, preserving
!! \(\mathbf V_{\mathrm{old}}(u,v,w)=\mathbf V_{\mathrm{new}}(u,v,w)\) to
!! working precision on the active domain. Insertion and degree elevation
!! preserve a verified periodic direction. Other non-clamped directional
!! representations are converted by degree elevation to an equivalent
!! active-domain open-clamped form. Interior knot removal preserves periodic
!! directions by applying the bounded removal test to a guarded cyclic extension.
!! For the square physical Jacobian
!! \(\mathbf J=\partial\mathbf V/\partial(u,v,w)\),
!!
!! \[
!! \mathrm dV=|\det\mathbf J|\,\mathrm du\,\mathrm dv\,\mathrm dw,\qquad
!! \nabla_xR_A=\mathbf J^{-T}\nabla_{\boldsymbol{\xi}}R_A .
!! \]
!!
!! [[nurbs_volume]] supports evaluation, mixed basis derivatives, IGA element
!! and face data, directional refinement, volume quadrature, fitting, discrete
!! and local continuous nearest-point searches, transformations, and legacy VTK
!! export. IGES has no implemented trivariate export path in this API;
!! [[nurbs_volume:export_iges]] reports that condition through
!! [[nurbs_volume:err]].
!!
!! **Primary reference:** L. Piegl and W. Tiller, *The NURBS Book*, 2nd ed.,
!! Springer, 1997.
!! [doi:10.1007/978-3-642-59223-2](https://doi.org/10.1007/978-3-642-59223-2).
!! **Finite-range reference:** IEEE, *IEEE Standard for Floating-Point
!! Arithmetic*, IEEE Std 754-2019, 2019.
!! [IEEE 754-2019](https://standards.ieee.org/ieee/754/6210/).
module forcad_core_volume

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

    use fordebug, only: debug, debug_error, debug_warning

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
    use forcad_core_export, only: write_vtk
    use forcad_core_fill, only: fill_axis, fill_side, transfinite_controls
    use forcad_core_frames, only: coordinate_frame
    use forcad_core_grid, only: hex_face_perimeters, quad_perimeter, cells_c0, box_controls, ndgrid
    use forcad_core_integration, only: tensor_ansatz, tensor_ansatz_element, tensor_measure
    use forcad_core_kinds, only: rk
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
        spline_connectivity, spline_element, spline_span_plan, tensor_basis_derivative_at
    use forcad_core_surface, only: nurbs_surface
    use forcad_core_transforms, only: spatial_transform, place_frame_controls, affine_map, transform_geometry

    implicit none(type, external)

    private

    public :: fill_boundary
    public :: transform_volume_set
    public :: nurbs_volume, nurbs_control_lattice
    public :: basis_data_point, basis_data_batch
    public :: volume_geometry_derivative

    !> Mutable trivariate B-spline or NURBS volume mapping.
    !!
    !! Initialize the object with [[nurbs_volume:define]]. Directional arrays use
    !! entries 1, 2, and 3 for parameters \(u\), \(v\), and \(w\). Each
    !! `degree(d)` is a polynomial degree; order is `degree(d)+1`. Weights must
    !! be finite and strictly positive. Control coordinates are required to be
    !! finite and have at least one component; coordinate finiteness is a
    !! caller precondition in setter overloads that do not explicitly diagnose
    !! it.
    !!
    !! [[nurbs_volume:sample]] samples a Cartesian product grid. Refinement is
    !! applied as one-dimensional homogeneous operators along a selected tensor
    !! direction. Physical IGA gradients, Hessians, and volume integration
    !! require exactly three physical coordinates and a nonsingular Jacobian.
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
    type :: nurbs_volume
        real(rk), private :: sample_bound = -1.0_rk !! Conservative magnitude bound, unknown after resampling.
        real(rk), allocatable, private :: controls(:, :) !! Flattened control lattice `[product(nc),ncoord]`.
        real(rk), allocatable, private :: sample_points(:, :) !! Cached sampled points `[product(ng),ncoord]`.
        real(rk), allocatable, private :: weights(:) !! Positive flattened control weights `[product(nc)]`.
        real(rk), allocatable, private :: parameters_u(:) !! Cached parameters in direction 1 `[ng(1)]`.
        real(rk), allocatable, private :: parameters_v(:) !! Cached parameters in direction 2 `[ng(2)]`.
        real(rk), allocatable, private :: parameters_w(:) !! Cached parameters in direction 3 `[ng(3)]`.
        real(rk), allocatable, private :: parameter_grid(:, :) !! Flattened parameter grid `[product(ng),3]`.
        real(rk), allocatable, private :: knots_u(:) !! Knot vector in direction 1.
        real(rk), allocatable, private :: knots_v(:) !! Knot vector in direction 2.
        real(rk), allocatable, private :: knots_w(:) !! Knot vector in direction 3.
        integer, private :: polynomial_degree(3) = 0 !! Polynomial degrees \([p,q,r]\).
        integer, private :: control_counts(3) = 0 !! Control-point counts by direction.
        integer, private :: sample_counts(3) = 0 !! Retained parameter-grid counts by direction.
        logical, private :: rational = .false. !! True when nonuniform weights affect the basis.
        logical, private :: wrap_parameters(3) = .false. !! Modulo evaluation policy by direction.
        integer, allocatable, private :: mapped_cells(:, :) !! Explicit cells supplied to to_nurbs only.

        type(debug) :: err !! Recoverable diagnostic state for the most recent failed operation.
    contains

        ! Construction
        procedure, private :: define_knots !! Set explicit directional knot vectors, control points, and weights.
        procedure, private :: define_breakpoints !! Build knot vectors from breakpoints, degrees, and continuities.
        procedure, private :: define_bezier !! Construct a Bezier or rational Bezier volume.
        procedure, private :: define_uniform !! Construct an open uniform volume from degrees and sizes.
        !> Define geometry or initialize a spline space for fitting.
        generic :: define => define_knots, define_breakpoints, define_bezier, define_uniform
        procedure :: box !! Construct a trilinear hexahedral volume.
        procedure :: ring !! Construct an exact rational annular volume.
        procedure :: half_ring !! Construct an exact rational half-annular volume.
        procedure :: c_shape !! Construct the predefined C-shaped volume.
        procedure, non_overridable :: extrude => extrude_volume
        procedure, non_overridable :: revolve => revolve_volume
        procedure, non_overridable :: sweep => sweep_volume
        procedure, non_overridable :: loft => loft_volume
        procedure, non_overridable :: fill => fill_volume
        procedure, private :: adopt
        procedure :: clear !! Release all owned and derived volume data while preserving diagnostics.

        ! Geometry and parameter space
        procedure :: is_valid !! Report whether complete, internally consistent volume geometry is stored.
        procedure :: is_rational !! Report whether nonuniform weights affect the current basis.
        procedure :: outward_face_normal !! Outward unit normal at a regular planar exterior face.
        procedure :: coordinate_count !! Physical dimension, zero without controls.
        procedure, private :: all_control_counts !! Return control-point counts in all directions.
        procedure, private :: axis_control_count !! Return the control-point count in one direction.
        generic :: control_count => all_control_counts, axis_control_count !! Query directional control-point counts.
        procedure, private :: all_degrees !! Return all polynomial degrees.
        procedure, private :: axis_degree !! Return the degree in one direction.
        generic :: degree => all_degrees, axis_degree !! Query polynomial degrees.
        procedure, private :: knot_vector !! Return the knot vector selected by direction.
        procedure, private :: knot_value !! Return one knot value selected by direction and index.
        generic :: knots => knot_vector, knot_value !! Query directional knot-vector data.
        procedure :: multiplicity !! Return multiplicities of all distinct stored knots in one direction.
        procedure :: continuity !! Return \(p_d-s\) metadata for each distinct stored knot.
        procedure :: parameter_wrapping !! Report modulo parameter mapping in one direction.
        procedure :: parameter_topology !! Classify one stored parameter topology.

        ! Control data
        procedure, private :: all_control_points !! Return the flattened control lattice.
        procedure, private :: control_point !! Return one flattened control point.
        procedure, private :: control_coordinate !! Return one coordinate of one control point.
        generic :: control_points => all_control_points, control_point, control_coordinate !! Query control-point data.
        procedure :: weight => effective_weight !! Effective weight at a one-based control index.
        procedure :: stored_weights !! Owned copy, empty for implicit unit weights.
        procedure, private :: set_control_coordinate, replace_controls
        generic :: set_control_points => set_control_coordinate, replace_controls
            !! Edit one coordinate or the complete control array.
        procedure, private :: set_weight, replace_weights
        generic :: set_weights => set_weight, replace_weights !! Edit one weight or the complete weight vector.
        procedure :: set_knots !! Move interior knot groups without changing the controls or weights.
        procedure :: infer_degree !! Infer all degrees from knots and control-lattice dimensions.
        procedure :: infer_control_count !! Compute control-point counts implied by knots and degrees.

        ! Evaluation and sampling
        procedure, private :: evaluate_point, evaluate_points
        generic :: evaluate => evaluate_point, evaluate_points !! Evaluate one point or paired parameter rows.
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
        procedure, private :: transform_matrix, transform_object
        generic :: transform => transform_matrix, transform_object
        procedure :: insert_knots !! Insert knots while preserving active-domain geometry.
        procedure :: remove_knots !! Remove directional knots that pass an internal geometry test.
        procedure :: refine !! Subdivide active knot spans with an optional degree increase.
        procedure :: elevate_degree !! Elevate degree while preserving active-domain geometry in one direction.
        procedure :: reduce_degree !! Reduce degree under one physical geometry-error budget.
        procedure :: reverse !! Reverse one parameter direction without changing its active interval.
        procedure, private :: reparameterize_interval, reparameterize_axes
        generic :: reparameterize => reparameterize_interval, reparameterize_axes !! Rescale or reorder parameter axes.
        procedure :: slice !! Extract an exact unsampled surface at one fixed parameter.
        procedure :: restrict !! Extract an independent bounded patch on one parameter interval.
        procedure :: split => split_patch !! Split into two bounded patches at one interior parameter.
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
        procedure, private :: derivative2_batch !! Evaluate packed basis Hessians at many parameter triples.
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
        procedure :: element_faces !! Extract one face from an IGA element.
        procedure :: face_degree !! Return tensor degrees retained on one volume face.
        procedure :: dof_shape !! Independent control counts after identifying periodic layers.
        procedure :: dof_map !! Map stored periodic controls to independent cyclic degrees of freedom.
        procedure :: ansatz !! Evaluate element-local physical basis data and differential volume.
        procedure :: ansatz_element !! Evaluate all quadrature data for one analysis element.
        procedure :: volume => integrate_volume !! Integrate mapped volume with elementwise tensor Gauss quadrature.

        ! Display connectivity
        procedure :: control_cells !! Build hexahedral connectivity for the control lattice.
        procedure :: sample_cells !! Build hexahedral connectivity for cached samples.
        procedure :: parameter_cells !! Build hexahedral connectivity for the parameter grid.
        procedure :: control_faces !! Extract one face from a control-lattice visualization cell.
        procedure :: sample_faces !! Extract one face from a sampled-volume visualization cell.
        procedure :: map_parameters !! Build embedded active isoparametric grid surfaces.

        ! Exchange
        procedure :: export_controls !! Export the control lattice in legacy VTK format.
        procedure :: export_samples !! Export cached volume samples in legacy VTK format.
        procedure :: export_parameters !! Export the sampled parameter volume in legacy VTK format.
        procedure :: export_mapped_parameters !! Export parameter-grid cells embedded in physical space.
        procedure :: export_iges !! Report that trivariate IGES export is unsupported.
    end type nurbs_volume

    !> NURBS control lattice for free-form deformation of a shared set of physical control coordinates.
    type :: nurbs_control_lattice
        type(nurbs_volume) :: volume
        type(coordinate_frame), private :: fit_frame
        real(rk), private, allocatable :: source(:, :), parameters(:, :), rest(:, :)
        integer, private, allocatable :: indices(:)
    contains

        procedure :: fit => fit_lattice
        procedure :: evaluate => evaluate_lattice
        procedure :: rebase => rebase_lattice
        procedure :: frame => lattice_frame
        procedure :: handle_position
        procedure :: edit_handle
    end type nurbs_control_lattice

    !> Evaluate polynomial or rational volume points from explicit spline data.
    !! This implementation generic is private; user code should normally call
    !! [[nurbs_volume:evaluate]].
    interface evaluate_net
        module procedure evaluate_net_points
        module procedure evaluate_net_point
    end interface evaluate_net

    !> Compute requested dense or selected basis data from one local tensor jet.
    interface compute_basis_data
        module procedure basis_data_batch
        module procedure basis_data_point
    end interface compute_basis_data

    interface
        !> Construct an exact rational half-annular extrusion.
        !!
        !! Two quadratic quarter-arcs form each semicircular boundary, direction 2
        !! joins the boundaries, and direction 3 is a linear extrusion. The control
        !! net has shape `5 x 2 x 2`.
        !! For a regular half-annular volume, use nonzero radius scales of the same
        !! sign and unequal absolute values, together with a nonzero length. A
        !! negative common radius sign rotates the template by \(\pi\); opposite
        !! signs create crossing radial lines.
        pure module subroutine half_ring(self, center, radius1, radius2, length, frame)
            implicit none(type, external)
            class(nurbs_volume), intent(inout) :: self
            real(rk), contiguous, intent(in) :: center(:)
            real(rk), intent(in) :: radius1, radius2, length
                !! Signed radii set the orientation. The geometric radius is the absolute value of each input radius.
            type(coordinate_frame), optional, intent(in) :: frame
        end subroutine half_ring

        pure module subroutine extrude_volume(self, profile, vector)
            implicit none(type, external)
            class(nurbs_volume), intent(inout) :: self
            type(nurbs_surface), intent(in) :: profile
            real(rk), contiguous, intent(in) :: vector(:)
        end subroutine extrude_volume

        pure module subroutine revolve_volume(self, profile, pivot, axis, angle, single_turn)
            implicit none(type, external)
            class(nurbs_volume), intent(inout) :: self
            type(nurbs_surface), intent(in) :: profile
            real(rk), contiguous, intent(in) :: pivot(:), axis(:)
            real(rk), intent(in) :: angle
            logical, optional, intent(in) :: single_turn
        end subroutine revolve_volume

        pure module subroutine sweep_volume(self, profile, path, origin, transport, tolerance, reference, detail)
            implicit none(type, external)
            class(nurbs_volume), intent(inout) :: self
            type(nurbs_surface), intent(in) :: profile
            type(nurbs_curve), intent(in) :: path
            real(rk), optional, contiguous, intent(in) :: origin(:)
            integer, optional, intent(in) :: transport
            real(rk), optional, intent(in) :: tolerance, reference(:)
            character(:), allocatable, optional, intent(out) :: detail
        end subroutine sweep_volume

        pure module subroutine loft_volume(self, sections, parameters, degree, detail, match, axes)
            implicit none(type, external)
            class(nurbs_volume), intent(inout) :: self
            type(nurbs_surface), intent(in) :: sections(:)
            real(rk), optional, contiguous, intent(in) :: parameters(:)
            logical, optional, intent(in) :: match
            integer, optional, intent(in) :: degree, axes(:, :)
            character(:), allocatable, optional, intent(out) :: detail
        end subroutine loft_volume

        pure module subroutine fill_volume(self, boundaries, error, orient, anchor, side_sources, side_axes, match)
            implicit none(type, external)
            class(nurbs_volume), intent(inout) :: self
            type(nurbs_surface), intent(in) :: boundaries(:)
            character(:), allocatable, optional, intent(out) :: error
            logical, optional, intent(in) :: orient, match
            integer, optional, intent(in) :: anchor
            integer, optional, intent(out) :: side_sources(:), side_axes(:, :)
        end subroutine fill_volume
    end interface

contains

    !> Default IDs index stored controls. Use shared for compact periodic IDs.
    pure subroutine analysis(self, data, shared)
        class(nurbs_volume), intent(in) :: self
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
            active_span_count(self%knots_v, self%control_counts(2), self%polynomial_degree(2)) * &
            active_span_count(self%knots_w, self%control_counts(3), self%polynomial_degree(3))
        if (present(shared)) then
            if (shared) then
                if (any(self%dof_shape() < self%control_counts)) numbering = self%dof_map()
            end if
        end if
        call spline_analysis(data, 3, [0, product(self%control_counts)], [0, spans], numbering)
    end subroutine analysis

    pure subroutine evaluate_field(self, data, id, parameters, values, ok, patch)
        class(nurbs_volume), intent(in) :: self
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
            self%knots_u, self%knots_v, self%knots_w)
    end subroutine evaluate_field

    pure subroutine sample_field(self, data, id, samples, values, ok, patch, centers)
        class(nurbs_volume), intent(in) :: self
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
            self%knots_u, self%knots_v, self%knots_w, centers = centers)
    end subroutine sample_field

    pure subroutine transform_object(self, placement)
        use forcad_core_transforms, only: placement_map
        class(nurbs_volume), intent(inout) :: self
        type(spatial_transform), intent(in) :: placement

        type(affine_map) :: map
        type(debug) :: issue
        logical :: mirror

        if (.not. self%err%ok) return
        call placement_map(placement, map, mirror, issue)
        if (issue%ok) call place_volume(self, map, issue, mirror)
        if (.not. issue%ok) self%err = issue
    end subroutine transform_object

    pure subroutine adopt(self, candidate)
        class(nurbs_volume), intent(inout) :: self
        type(nurbs_volume), intent(inout) :: candidate
        self%err = candidate%err
        if (.not. self%err%ok) return
        self%sample_bound = candidate%sample_bound
        call move_alloc(candidate%controls, self%controls)
        call move_alloc(candidate%sample_points, self%sample_points)
        call move_alloc(candidate%weights, self%weights)
        call move_alloc(candidate%parameters_u, self%parameters_u)
        call move_alloc(candidate%parameters_v, self%parameters_v)
        call move_alloc(candidate%parameters_w, self%parameters_w)
        call move_alloc(candidate%parameter_grid, self%parameter_grid)
        call move_alloc(candidate%knots_u, self%knots_u)
        call move_alloc(candidate%knots_v, self%knots_v)
        call move_alloc(candidate%knots_w, self%knots_w)
        self%polynomial_degree = candidate%polynomial_degree
        self%control_counts = candidate%control_counts
        self%sample_counts = candidate%sample_counts
        self%rational = candidate%rational
        self%wrap_parameters = candidate%wrap_parameters
        call move_alloc(candidate%mapped_cells, self%mapped_cells)
    end subroutine adopt

    !> Fill oriented boundaries in U-min/max, V-min/max order followed by W-min/max.
    !! Opposing parameters need compatible clamped bases. All output parameter intervals are [0,1].
    pure subroutine fill_boundary(self, faces, detail)
        class(nurbs_volume), intent(inout) :: self
        type(nurbs_surface), intent(in) :: faces(:)
        character(:), allocatable, optional, intent(out) :: detail
        type(fill_side) :: sides(6)
        type(fill_axis) :: basis(3)
        real(rk), allocatable :: points(:, :), weights(:)
        integer :: i, degree(3), d

        if (present(detail)) detail = ""
        if (size(faces) /= 6) then
            call fill_count_error(self%err, "fill", detail)
            return
        end if
        do i = 1, 6
            if (.not. faces(i)%is_valid()) then
                call invalid_boundary(self%err, faces(i)%err, i, "fill", detail)
                return
            end if
            sides(i)%points = faces(i)%control_points()
            sides(i)%weights = faces(i)%stored_weights()
            do d = 1, 2
                if (faces(i)%parameter_wrapping(d)) then
                    call wrapped_boundary(self%err, detail)
                    return
                end if
                sides(i)%basis(d)%degree = faces(i)%degree(d)
                sides(i)%basis(d)%knots = faces(i)%knots(d)
            end do
        end do
        call transfinite_controls(sides, basis, points, weights, self%err, detail)
        if (.not. self%err%ok) return
        degree = basis%degree
        if (all(weights == 1.0_rk)) then
            call self%define(knots_u = basis(1)%knots, knots_v = basis(2)%knots, knots_w = basis(3)%knots, &
                points = points, degree = degree)
        else
            call self%define(knots_u = basis(1)%knots, knots_v = basis(2)%knots, knots_w = basis(3)%knots, &
                points = points, weights = weights, degree = degree)
        end if
    end subroutine fill_boundary

    !> Apply one affine transformation to the volume in place.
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
    !! the transformed control lattice represents the exact affine image of
    !! the original NURBS volume. Knots, weights, parameters, and connectivity
    !! are unchanged. A singular matrix remains an exact map but generally
    !! invalidates the volume as a regular IGA parameterization.
    pure subroutine transform_matrix(self, linear, offset, pivot, spatial, invertible, angles)
        class(nurbs_volume), intent(inout) :: self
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
    pure subroutine place_volume(patch, map, err, mirror)
        type(nurbs_volume), intent(inout) :: patch
        type(affine_map), intent(inout) :: map
        type(debug), intent(inout) :: err
        logical, intent(in) :: mirror
        type(nurbs_volume) :: reflected

        if (mirror) then
            ! Keep the original axes and control net intact if placement fails.
            call orient(patch, [-1, -2, -3], reflected)
            err = reflected%err
            if (.not. err%ok) return
            call map%place(reflected%controls, reflected%sample_points, reflected%sample_bound, err)
            if (err%ok) patch = reflected
        else
            call map%place(patch%controls, patch%sample_points, patch%sample_bound, err)
        end if
    end subroutine place_volume

    !> Validate all members before writing any controls or cached samples.
    pure subroutine transform_volume_set(patches, err, linear, translation, center, spatial, angles, invertible)
        type(nurbs_volume), intent(inout) :: patches(:)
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
    end subroutine transform_volume_set

    !> Optionally return the exact planar surface used to determine the
    !! outward orientation. Leave it unallocated when the face is invalid.
    pure subroutine outward_face_normal(self, side, normal, valid, surface)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: side
        real(rk), intent(out) :: normal(3)
        logical, intent(out) :: valid
        type(nurbs_surface), allocatable, optional, intent(out) :: surface
        real(rk) :: t(3), lo, hi
        real(rk), allocatable :: derivative(:)
        type(nurbs_surface), allocatable :: face
        integer :: i, axis, order(3)

        normal = 0.0_rk
        valid = .false.
        if (.not. self%is_valid() .or. side < 1 .or. side > 6) return
        axis = (side + 1) / 2
        if (self%parameter_wrapping(axis)) return
        do i = 1, 3
            lo = self%knots(i, self%polynomial_degree(i) + 1)
            hi = self%knots(i, self%control_counts(i) + 1)
            t(i) = 0.5_rk * lo + 0.5_rk * hi
            if (i == axis) t(i) = merge(lo, hi, mod(side, 2) == 1)
        end do
        face = self%slice(axis, t(axis))
        if (.not. face%err%ok) return
        call face%plane_normal(normal, valid)
        if (.not. valid) return
        order = 0
        order(axis) = 1
        derivative = self%evaluate(t, order)
        valid = size(derivative) == 3
        if (.not. valid) return
        lo = dot_product(normal, derivative)
        valid = abs(lo) > 64.0_rk * epsilon(lo) * norm2(derivative)
        if (valid) normal = sign(1.0_rk, lo) * merge(-1.0_rk, 1.0_rk, mod(side, 2) == 1) * normal
        if (valid .and. present(surface)) call move_alloc(face, surface)
    end subroutine outward_face_normal

    !> Report whether the defining volume geometry is complete and consistent.
    !!
    !! For directional degrees \(p_d\) and control counts \(n_d\), every knot
    !! vector must satisfy
    !! \(\operatorname{size}(U_d)=n_d+p_d+1\). The flattened control lattice
    !! must contain \(n_1n_2n_3\) finite points with at least one physical
    !! coordinate. Explicit weights, when stored, must comprise the same number
    !! of finite positive values and agree with the cached rational
    !! classification. Sample and connectivity caches are derived state and
    !! are not inspected.
    pure function is_valid(self) result(ok)
        class(nurbs_volume), intent(in) :: self
            !! Volume geometry to inspect.
        logical :: ok

        ok = .false.
        if (.not. self%err%ok) return
        if (.not. allocated(self%knots_u) .or. .not. allocated(self%knots_v) .or. .not. allocated(self%knots_w) .or. &
            .not. allocated(self%controls)) return
        if (.not. valid_knot_vector(self%knots_u, self%control_counts(1), self%polynomial_degree(1))) return
        if (.not. valid_knot_vector(self%knots_v, self%control_counts(2), self%polynomial_degree(2))) return
        if (.not. valid_knot_vector(self%knots_w, self%control_counts(3), self%polynomial_degree(3))) return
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

    !> Evaluate all quadrature points of one volume analysis element.
    !!
    !! This batched counterpart of [[nurbs_volume:ansatz]] locates the three
    !! active knot spans and constructs the tensor Gauss rule once. The
    !! local-basis index varies fastest in
    !! `Tgc(nlocal,nquadrature)` and
    !! `dTgc_dXg(nlocal,3,nquadrature)`. Differential volumes are returned in
    !! `dV(nquadrature)`. Optional outputs have shapes
    !! `Xg(3,nquadrature)` and
    !! `d2Tgc_dXg2(nlocal,3,3,nquadrature)`.
    !!
    !! Allocatable outputs have `intent(inout)` so repeated element calls reuse
    !! correctly shaped storage. The rational quotient, inverse-Jacobian
    !! gradient, Hessian chain rule, measure, and strict-orientation test are
    !! mathematically identical to [[nurbs_volume:ansatz]]. Any failure zeros
    !! the complete element result before setting `err`.
    pure subroutine ansatz_element(self, ie, tgc, dtgc_dxg, dv, quadrature_order, xg, d2tgc_dxg2, strict, diagnostic, &
        dxg_dxt, dmeasure_dxc, dmeasure_dlogwc, dgradient_dxc, dgradient_dlogwc, djacobian_dxc, djacobian_dlogwc)
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in) :: ie
            !! One-based direction-1-fastest active element index.
        real(rk), allocatable, intent(inout) :: tgc(:, :), dtgc_dxg(:, :, :), dv(:)
            !! Reusable basis `[nlocal,nq]`, physical gradients `[nlocal,3,nq]`, weighted measures `[nq]`.
        integer, intent(in), optional :: quadrature_order(3)
            !! Positive directional quadrature counts; defaults to `degree+1`.
        real(rk), allocatable, intent(inout), optional :: xg(:, :), d2tgc_dxg2(:, :, :, :)
            !! Optional physical points `[3,nq]` and physical Hessians `[nlocal,3,3,nq]`.
        logical, intent(in), optional :: strict
            !! Reject orientation reversal in addition to singularity.
        type(debug), intent(out), optional :: diagnostic
            !! Caller-owned diagnostic; bypasses and preserves the object diagnostic.
        real(rk), allocatable, intent(inout), optional :: dxg_dxt(:, :, :)
            !! Optional raw Jacobians `[3,3,nq]`, coordinate first, parameter direction second.
        real(rk), allocatable, intent(inout), optional :: dmeasure_dxc(:, :, :), dmeasure_dlogwc(:, :)
            !! Weighted measure derivatives for the active Euclidean controls and log weights.
        real(rk), allocatable, intent(inout), optional :: dgradient_dxc(:, :, :, :, :), dgradient_dlogwc(:, :, :, :)
            !! Physical basis gradient derivatives with respect to controls `(A,i,B,j,q)` and log weights `(A,i,B,q)`.
        real(rk), allocatable, intent(inout), optional :: djacobian_dxc(:, :, :), djacobian_dlogwc(:, :, :, :)
            !! Raw Jacobian derivatives for controls (A,alpha,q) and log weights (i,alpha,A,q).

        call tensor_ansatz_element(self%controls, self%weights, self%rational, self%polynomial_degree, &
            self%control_counts, self%knots_u, self%knots_v, self%err, diagnostic, ie, tgc, dtgc_dxg, dv, &
            quadrature_order, strict, xg, dxg_dxt, d2tgc_dxg2, dmeasure_dxc, dmeasure_dlogwc, dgradient_dxc, &
            dgradient_dlogwc, self%knots_w, djacobian_dxc = djacobian_dxc, djacobian_dlogwc = djacobian_dlogwc)
    end subroutine ansatz_element

    !> Replace the volume with explicit directional knots and control data.
    !!
    !! `points` follows direction-1-fastest ordering. If `degree` is absent, an open-clamped
    !! candidate inferred from the initial knot runs takes precedence. If that
    !! candidate is invalid, exhaustive degree/count search must find exactly
    !! one valid triple. Pass explicit degrees whenever this convention is
    !! ambiguous or should not determine the interpretation of non-open data.
    !! `points` must contain at least one flattened control row and one finite
    !! coordinate component. Coordinate, knot, and positive-weight invariants
    !! are validated before any core state is replaced.
    !!
    pure subroutine define_knots(self, knots_u, knots_v, knots_w, points, weights, degree, wrap_parameters)
        class(nurbs_volume), intent(inout) :: self
        real(rk), intent(in), contiguous :: knots_u(:)
            !! Complete knot vector in direction 1.
        real(rk), intent(in), contiguous :: knots_v(:)
            !! Complete knot vector in direction 2.
        real(rk), intent(in), contiguous :: knots_w(:)
            !! Complete knot vector in direction 3.
        real(rk), intent(in), contiguous :: points(:, :)
            !! Flattened control lattice `[product(nc),ncoord]`.
        real(rk), intent(in), contiguous, optional :: weights(:)
            !! Optional positive flattened weights `[product(nc)]`.
        integer, intent(in), contiguous, optional :: degree(:)
            !! Optional polynomial degrees `[3]`.
        logical, intent(in), contiguous, optional :: wrap_parameters(:)
            !! Optional modulo evaluation flags `[3]`.
        integer :: effective_degree(3), counts(3), ncp
        logical :: ok
        logical :: wrap(3)

        if (.not. self%err%ok) return

        call check_coordinates(points, "define", self%err)
        if (.not. self%err%ok) return

        call check_axis_arguments(3, self%err, degree, wrapping = wrap_parameters)
        if (.not. self%err%ok) return
        wrap = .false.
        if (present(wrap_parameters)) wrap = wrap_parameters(:3)
        ncp = size(points, 1)
        if (present(degree)) then
            effective_degree = degree(:3)
            counts = [size(knots_u), size(knots_v), size(knots_w)] - 1 - max(0, effective_degree)
            call check_knot_vector(knots_u, counts(1), effective_degree(1), ok, self%err)
            if (.not. ok) return
            call check_knot_vector(knots_v, counts(2), effective_degree(2), ok, self%err)
            if (.not. ok) return
            call check_knot_vector(knots_w, counts(3), effective_degree(3), ok, self%err)
            if (.not. ok) return
            call check_tensor_count(counts, ncp, self%err, points)
        else
            call infer_knot_shape(knots_u, knots_v, knots_w, ncp, effective_degree, counts, ok, self%err)
        end if
        if (.not. self%err%ok) return

        call initialize_weights(self%weights, weights, ncp, self%rational, self%err)
        if (.not. self%err%ok) return

        call invalidate_samples(self)
        self%knots_u = knots_u
        self%knots_v = knots_v
        self%knots_w = knots_w
        self%polynomial_degree = effective_degree
        self%control_counts = counts
        self%controls = points
        self%wrap_parameters = wrap
    end subroutine define_knots

    !> Construct all spline directions from breakpoints and continuities.
    !! Directional continuity arrays are converted to knot multiplicities by
    !! `compute_knot_vector`. Optional controls and weights must match the
    !! resulting tensor-product count. In direction \(d\), breakpoints must be
    !! finite and strictly increasing. Values in \([-1,p_d-1]\) retain a
    !! breakpoint with multiplicity \(p_d-c_i\); `-1` gives full multiplicity
    !! \(p_d+1\), while `c_i=p_d` omits that breakpoint. All generated knot
    !! vectors are validated before object state changes. If `points` is absent,
    !! any previous control lattice is released and the result is a
    !! tensor-product spline space for subsequent fitting, not complete volume
    !! geometry. Optional weights are retained only when explicitly supplied.
    pure subroutine define_breakpoints(self, breaks_u, breaks_v, breaks_w, degree, continuity_u, continuity_v, &
        continuity_w, points, weights)
        class(nurbs_volume), intent(inout) :: self
        real(rk), intent(in), contiguous :: breaks_u(:)
            !! Finite, strictly increasing breakpoints in direction 1.
        real(rk), intent(in), contiguous :: breaks_v(:)
            !! Finite, strictly increasing breakpoints in direction 2.
        real(rk), intent(in), contiguous :: breaks_w(:)
            !! Finite, strictly increasing breakpoints in direction 3.
        integer, intent(in), contiguous :: degree(:)
            !! Polynomial degrees `[3]`.
        integer, intent(in), contiguous :: continuity_u(:)
            !! One value per direction-1 breakpoint in `-1:degree(1)`; the upper value omits it.
        integer, intent(in), contiguous :: continuity_v(:)
            !! One value per direction-2 breakpoint in `-1:degree(2)`; the upper value omits it.
        integer, intent(in), contiguous :: continuity_w(:)
            !! One value per direction-3 breakpoint in `-1:degree(3)`; the upper value omits it.
        real(rk), intent(in), contiguous, optional :: points(:, :)
            !! Optional flattened control lattice `[product(computed_nc),ncoord]`.
        real(rk), intent(in), contiguous, optional :: weights(:)
            !! Optional positive weights `[product(computed_nc)]`.
        real(rk), allocatable :: u_knots(:), v_knots(:), w_knots(:)
        integer :: degrees(3), counts(3), ncp

        if (.not. self%err%ok) return
        call check_axis_arguments(3, self%err, degree)
        if (.not. self%err%ok) return
        degrees = degree(:3)
        call breakpoint_count(breaks_u, degrees(1), continuity_u, counts(1), self%err)
        if (.not. self%err%ok) return
        call breakpoint_count(breaks_v, degrees(2), continuity_v, counts(2), self%err)
        if (.not. self%err%ok) return
        call breakpoint_count(breaks_w, degrees(3), continuity_w, counts(3), self%err)
        if (.not. self%err%ok) return
        call check_tensor_count(counts, ncp, self%err, points)
        if (.not. self%err%ok) return
        if (present(points)) then
            call check_coordinates(points, "define", self%err)
            if (.not. self%err%ok) return
        end if
        call breakpoint_knots(breaks_u, degrees(1), continuity_u, counts(1) + degrees(1) + 1, u_knots)
        call breakpoint_knots(breaks_v, degrees(2), continuity_v, counts(2) + degrees(2) + 1, v_knots)
        call breakpoint_knots(breaks_w, degrees(3), continuity_w, counts(3) + degrees(3) + 1, w_knots)
        call install_space(self, u_knots, v_knots, w_knots, counts, degrees, ncp, points, weights)
    end subroutine define_breakpoints

    !> Construct a tensor-product Bezier or rational Bezier volume on \([0,1]^3\).
    !! Directional degrees are `nc(1:3)-1`; endpoint knots are fully clamped.
    pure subroutine define_bezier(self, counts, points, weights)
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in), contiguous :: counts(:)
            !! Control-point counts `[3]`.
        real(rk), intent(in), contiguous :: points(:, :)
            !! Direction-1-fastest control lattice `[product(counts),ncoord]`.
        real(rk), intent(in), contiguous, optional :: weights(:)
            !! Optional positive weights `[product(counts)]`.

        call initialize_uniform(self, counts, points, weights)
    end subroutine define_bezier

    !> Construct a clamped open-uniform volume on \([0,1]^3\).
    !! Interior knots are uniformly spaced and simple in each direction.
    pure subroutine define_uniform(self, degree, counts, points, weights)
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in), contiguous :: degree(:)
            !! Polynomial degrees `[3]`, each smaller than `counts`.
        integer, intent(in), contiguous :: counts(:)
            !! Directional control-point counts `[3]`.
        real(rk), intent(in), contiguous :: points(:, :)
            !! Direction-1-fastest control lattice `[product(counts),ncoord]`.
        real(rk), intent(in), contiguous, optional :: weights(:)
            !! Optional positive weights `[product(counts)]`.

        call initialize_uniform(self, counts, points, weights, degree)
    end subroutine define_uniform

    pure subroutine initialize_uniform(self, nc, xc, wc, degree)
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in) :: nc(:)
        real(rk), intent(in) :: xc(:, :)
        real(rk), optional, intent(in) :: wc(:)
        integer, optional, intent(in) :: degree(:)
        integer :: degrees(3)
        real(rk), allocatable :: u_knots(:), v_knots(:), w_knots(:)

        if (.not. self%err%ok) return
        call uniform_space(nc, xc, degrees, self%err, degree)
        if (.not. self%err%ok) return
        call uniform_knots(nc(1), degrees(1), u_knots)
        call uniform_knots(nc(2), degrees(2), v_knots)
        call uniform_knots(nc(3), degrees(3), w_knots)
        call install_space(self, u_knots, v_knots, w_knots, nc(:3), degrees, size(xc, 1), xc, wc)
    end subroutine initialize_uniform

    !> Adopt generated knots only after all inputs pass. An absent control net defines a spline space.
    pure subroutine install_space(self, u_knots, v_knots, w_knots, counts, degrees, ncp, xc, wc)
        class(nurbs_volume), intent(inout) :: self
        real(rk), allocatable, intent(inout) :: u_knots(:), v_knots(:), w_knots(:)
        integer, intent(in) :: counts(3), degrees(3), ncp
        real(rk), optional, intent(in) :: xc(:, :), wc(:)

        call initialize_weights(self%weights, wc, ncp, self%rational, self%err)
        if (.not. self%err%ok) return
        call invalidate_samples(self)
        call move_alloc(u_knots, self%knots_u)
        call move_alloc(v_knots, self%knots_v)
        call move_alloc(w_knots, self%knots_w)
        self%polynomial_degree = degrees
        self%control_counts = counts
        self%wrap_parameters = .false.
        if (present(xc)) then
            self%controls = xc
        else if (allocated(self%controls)) then
            deallocate(self%controls)
        end if
    end subroutine install_space

    !> Sample and cache volume geometry.
    !!
    !! Paired `parameters` rows take precedence over all directional arguments. Otherwise
    !! explicit directional values override resolutions, with omitted directions
    !! reusing their stored vectors. Calling without arguments reevaluates the
    !! retained parameter grid. Rejected input preserves every existing cache.
    pure subroutine sample(self, counts, u, v, w, parameters)
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in), optional :: counts(3)
            !! Positive directional grid sizes, overridden by explicit directional values.
        real(rk), intent(in), contiguous, optional :: u(:), v(:), w(:)
            !! Directional grid values; omitted directions reuse the stored vectors.
        real(rk), intent(in), contiguous, optional :: parameters(:, :)
            !! Paired rows with at least three columns; later columns are retained but ignored.
        real(rk), allocatable :: grid(:, :), points(:, :), axis1(:), axis2(:), axis3(:)
        integer :: grid_shape(3)
        logical :: valid, paired

        if (.not. self%err%ok) return
        if (.not. self%is_valid()) then
            call invalid_spline(self%err, "sample")
            return
        end if
        paired = present(parameters)
        if (present(parameters)) then
            valid = size(parameters, 1) > 0 .and. size(parameters, 2) >= 3
            if (valid) valid = all(ieee_is_finite(parameters(:, 1:3)))
            if (valid) then
                grid = parameters
                grid_shape = [size(parameters, 1), 1, 1]
            end if
        else
            call prepare_query_grid(self, "sample", grid, grid_shape, valid, counts, u, v, w, axis1, axis2, axis3)
        end if
        if (.not. valid) then
            if (self%err%ok) call invalid_query_grid(self%err, "sample")
            return
        end if
        if (allocated(axis1) .and. all(grid_shape > 1)) then
            if (self%rational) then
                call sample_tensor_grid(self, axis1, axis2, axis3, points, self%weights)
            else
                call sample_tensor_grid(self, axis1, axis2, axis3, points)
            end if
        else if (self%rational) then
            points = evaluate_net(grid, self%knots_u, self%knots_v, self%knots_w, self%polynomial_degree, &
                self%control_counts, grid_shape, self%controls, self%wrap_parameters, wc = self%weights)
        else
            points = evaluate_net(grid, self%knots_u, self%knots_v, self%knots_w, self%polynomial_degree, &
                self%control_counts, grid_shape, self%controls, self%wrap_parameters)
        end if
        if (.not. all(ieee_is_finite(points))) then
            call sample_overflow(self%err)
            return
        end if
        if (paired .or. allocated(axis1)) then
            if (allocated(self%mapped_cells)) deallocate(self%mapped_cells)
        end if
        if (paired) then
            if (allocated(self%parameters_u)) deallocate(self%parameters_u)
            if (allocated(self%parameters_v)) deallocate(self%parameters_v)
            if (allocated(self%parameters_w)) deallocate(self%parameters_w)
        else if (allocated(axis1)) then
            call move_alloc(axis1, self%parameters_u)
            call move_alloc(axis2, self%parameters_v)
            call move_alloc(axis3, self%parameters_w)
        end if
        call move_alloc(grid, self%parameter_grid)
        call move_alloc(points, self%sample_points)
        self%sample_bound = -1.0_rk
        self%sample_counts = grid_shape
    end subroutine sample

    !> Evaluate a point or mixed parametric derivative using the first three parameters.
    !! Later entries are ignored. Unset geometry, active diagnostics or invalid
    !! parameters return an allocated empty result without changing diagnostics.
    pure function evaluate_point(self, parameters, order, side) result(xg)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in), optional :: side(:) !! Trace per direction: -1 left, 0 default, +1 right.
        real(rk), intent(in) :: parameters(:)
        integer, intent(in), optional :: order(:) !! Nonnegative parametric derivative order; omitted means position.
        real(rk), allocatable :: xg(:), rows(:, :)

        rows = evaluate_points(self, reshape(parameters, [1, size(parameters)]), order, side)
        xg = reshape(rows, [size(rows)])
    end function evaluate_point

    !> Evaluate paired rows, returning `[npoint,ncoord]` without changing caches.
    !! The first three columns must be finite; later columns are ignored.
    !! Strided input is accepted. Valid empty input returns `[0,ncoord]`;
    !! invalid input or unset geometry returns `[0,0]` without changing diagnostics.
    pure function evaluate_points(self, parameters, order, side) result(xg)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in), optional :: side(:) !! Trace per direction: -1 left, 0 default, +1 right.
        real(rk), intent(in) :: parameters(:, :)
        integer, intent(in), optional :: order(:) !! Nonnegative order; omitted means position.
        real(rk), allocatable :: xg(:, :)

        call volume_geometry_derivative(self, parameters, order, xg, side)
    end function evaluate_points

    !> Evaluate patch geometry, optionally retaining a common binary exponent per derivative row.
    pure subroutine volume_geometry_derivative(patch, xt, order, xg, side, row_power)
        class(nurbs_volume), intent(in) :: patch
        real(rk), intent(in) :: xt(:, :)
        integer, optional, intent(in) :: order(:), side(:)
        real(rk), allocatable, intent(out) :: xg(:, :)
        integer, optional, allocatable, intent(out) :: row_power(:)
        integer :: selected(3)
        logical :: valid

        selected = 0
        if (present(order)) then
            selected = -1
            if (size(order) == 3) selected = order
        end if
        valid = all(selected >= 0) .and. patch%err%ok .and. allocated(patch%controls) .and. &
            allocated(patch%knots_u) .and. allocated(patch%knots_v) .and. allocated(patch%knots_w)
        if (valid) valid = size(xt, 2) >= 3 .and. valid_trace_side(side, 3)
        if (valid) valid = all(ieee_is_finite(xt(:, 1:3)))
        if (.not. valid) then
            allocate(xg(0, 0))
            if (present(row_power)) allocate(row_power(0))
            return
        end if
        if (any(selected > 0)) then
            call geometry_derivative(xt(:, 1), patch%control_counts, patch%polynomial_degree, patch%knots_u, &
                patch%controls, patch%weights, selected, patch%wrap_parameters, xg, knot2 = patch%knots_v, xt2 = xt(:, &
                2), knot3 = patch%knots_w, xt3 = xt(:, 3), side = side, row_power = row_power)
        else if (patch%rational) then
            xg = evaluate_net(xt, patch%knots_u, patch%knots_v, patch%knots_w, patch%polynomial_degree, &
                patch%control_counts, xc = patch%controls, wrap_parameters = patch%wrap_parameters, &
                wc = patch%weights, side = side)
        else
            xg = evaluate_net(xt, patch%knots_u, patch%knots_v, patch%knots_w, patch%polynomial_degree, &
                patch%control_counts, xc = patch%controls, wrap_parameters = patch%wrap_parameters, side = side)
        end if
        if (present(row_power) .and. all(selected == 0)) allocate(row_power(size(xg, 1)), source = 0)
    end subroutine volume_geometry_derivative

    !> Extract the exact isoparametric surface at fixed `Xt` in direction `dir`.
    !! Retained parameters keep their original order, knots, degrees and wrapping.
    !! Homogeneous control contraction supports interior and unclamped boundary
    !! traces without sampling. Polynomial sources produce polynomial surfaces.
    !! The source is unchanged; failures belong to the returned surface diagnostic.
    pure function slice(self, direction, parameter, wrap) result(surface)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: direction
            !! Fixed parameter direction, from one through three.
        real(rk), intent(in) :: parameter
            !! Finite parameter; the source direction's wrapping policy applies.
        logical, optional, intent(in) :: wrap
            !! Override wrapping in the fixed direction, e.g. false for a literal upper trace.
        logical :: apply_wrap
        type(nurbs_surface) :: surface
        real(rk), allocatable :: xc(:, :), wc(:), knot(:)
        integer :: retained(2)

        call check_extraction(self, direction, surface%err, "slice")
        if (.not. surface%err%ok) return
        apply_wrap = self%wrap_parameters(direction)
        if (present(wrap)) apply_wrap = wrap
        knot = self%knots(direction)
        call slice_control_net(self%controls, self%weights, self%control_counts, direction, knot, &
            self%polynomial_degree(direction), parameter, apply_wrap, xc, wc, surface%err)
        if (.not. surface%err%ok) return
        retained = pack([1, 2, 3], [1, 2, 3] /= direction)
        call surface%define(knots_u = self%knots(retained(1)), knots_v = self%knots(retained(2)), points = xc, &
            weights = wc, degree = self%polynomial_degree(retained), wrap_parameters = self%wrap_parameters(retained))
    end function slice

    !> Validate geometry-only extraction without changing the source diagnostic.
    pure subroutine check_extraction(self, dir, err, location)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: dir
        type(debug), intent(out) :: err
        character(*), intent(in) :: location
        err = self%err
        if (.not. err%ok) return
        if (dir < 1 .or. dir > 3) then
            call invalid_knot_direction(err, location)
        else if (.not. self%is_valid()) then
            call invalid_spline(err, location)
        end if
    end subroutine check_extraction

    !> Reconstruct one tensor direction; unchanged knot arrays are supplied independently.
    pure subroutine set_direction(self, dir, knots, other1, other2, xc, wc, degree, wrapping)
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in) :: dir, degree(3)
        real(rk), intent(in), contiguous :: knots(:), other1(:), other2(:), xc(:, :)
        real(rk), intent(in), contiguous, optional :: wc(:)
        logical, intent(in) :: wrapping(3)
        select case (dir)
        case (1)
            call self%define(knots, other1, other2, xc, wc, degree = degree, wrap_parameters = wrapping)
        case (2)
            call self%define(other1, knots, other2, xc, wc, degree = degree, wrap_parameters = wrapping)
        case default
            call self%define(other1, other2, knots, xc, wc, degree = degree, wrap_parameters = wrapping)
        end select
    end subroutine set_direction

    !> Reverse a parameter direction, including exterior knots and control layers.
    !! On continuous spans V_rev(u)=V(lo+hi-u). At a discontinuity the new
    !! right trace is the original left trace. Wrapping and explicit weights remain.
    pure function reverse(self, direction) result(patch)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: direction
        type(nurbs_volume) :: patch
        integer :: axes(3)

        call check_extraction(self, direction, patch%err, "reverse")
        if (.not. patch%err%ok) return
        axes = [1, 2, 3]
        axes(direction) = -direction
        call orient(self, axes, patch)
    end function reverse

    !> New axis d takes source axis abs(axes(d)); a negative entry reverses its original interval.
    pure function reparameterize_axes(self, axes) result(patch)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: axes(:)
        type(nurbs_volume) :: patch

        call check_extraction(self, 1, patch%err, "reparameterize")
        if (patch%err%ok) call orient(self, axes, patch)
    end function reparameterize_axes

    pure subroutine orient(self, axes, patch)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: axes(:)
        type(nurbs_volume), intent(inout) :: patch
        integer :: source(3)

        call reorient_patch(self%control_counts, self%polynomial_degree, axes, self%knots_u, self%controls, &
            self%weights, patch%knots_u, patch%controls, patch%weights, patch%err, self%knots_v, patch%knots_v, &
            self%knots_w, patch%knots_w)
        if (.not. patch%err%ok) return
        source = abs(axes)
        patch%polynomial_degree = self%polynomial_degree(source)
        patch%control_counts = self%control_counts(source)
        patch%wrap_parameters = self%wrap_parameters(source)
        patch%rational = self%rational
    end subroutine orient

    !> Rescale the complete selected knot vector to the finite interval `[a,b]`.
    !! The geometry is unchanged under affine parameter correspondence; each
    !! derivative in this direction gains the inverse domain-scale factor.
    pure function reparameterize_interval(self, direction, a, b) result(patch)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: direction
        real(rk), intent(in) :: a, b
        type(nurbs_volume) :: patch
        real(rk), allocatable :: knot(:), knots(:)
        integer :: retained(2)

        call check_extraction(self, direction, patch%err, "reparameterize")
        if (.not. patch%err%ok) return
        knot = self%knots(direction)
        call reparameterize_knots(knot, self%control_counts(direction), self%polynomial_degree(direction), a, b, &
            knots, patch%err, category = "forcad_volume")
        if (.not. patch%err%ok) return
        retained = pack([1, 2, 3], [1, 2, 3] /= direction)
        call set_direction(patch, direction, knots, self%knots(retained(1)), self%knots(retained(2)), self%controls, &
            self%weights, self%polynomial_degree, self%wrap_parameters)
    end function reparameterize_interval

    !> Extract one exact element; optional polynomial extraction satisfies N=C*B.
    !! Element and support IDs use direction-1-fastest stored-control ordering.
    !! Bounds have shape [2,3]. The piece retains literal span coordinates,
    !! with clamped knots, right/left endpoint traces and disabled wrapping.
    !! An optional `diagnostic` leaves source diagnostics, geometry and caches untouched.
    pure subroutine bezier_element(self, ie, piece, c, ids, bounds, diagnostic)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: ie
        type(nurbs_volume), intent(out), optional :: piece
        real(rk), allocatable, intent(out), optional :: c(:, :), bounds(:, :)
        integer, allocatable, intent(out), optional :: ids(:)
        type(debug), intent(out), optional :: diagnostic

        call bezier_extract(self, ie, piece, c, ids, bounds, diagnostic)
    end subroutine bezier_element

    !> Share extraction between direct queries and a decomposition's precomputed span plan.
    pure subroutine bezier_extract(self, ie, piece, c, ids, bounds, err, spans)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: ie
        integer, intent(in), optional :: spans(:)
        type(nurbs_volume), intent(out), optional :: piece
        real(rk), allocatable, intent(out), optional :: c(:, :), bounds(:, :)
        integer, allocatable, intent(out), optional :: ids(:)
        type(debug), intent(out), optional :: err
        real(rk), allocatable :: xc(:, :), wc(:)
        integer, allocatable :: nodes(:)
        real(rk) :: limits(2, 3)
        integer :: p(3)
        type(debug) :: status

        call bezier_check(self, status, present(err))
        if (status%ok) then
            p = self%polynomial_degree
            call bezier_element_data(self%knots_u, self%control_counts, p, ie, self%controls, self%weights, &
                present(piece), xc, wc, nodes, limits, status, c = c, knot2 = self%knots_v, knot3 = self%knots_w, &
                rational = self%rational, spans = spans)
            if (status%ok .and. present(piece)) then
                call piece%define(knots_u = repelem(limits(:, 1), [p(1) + 1, p(1) + 1]), knots_v = repelem(limits(:, &
                    2), [p(2) + 1, p(2) + 1]), knots_w = repelem(limits(:, 3), [p(3) + 1, p(3) + 1]), points = xc, &
                    weights = wc, degree = p)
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
        class(nurbs_volume), intent(in) :: self
        type(nurbs_volume), allocatable, intent(out) :: pieces(:)
        type(debug), intent(out), optional :: diagnostic
        type(debug) :: status
        integer, allocatable :: plan(:, :)
        integer :: ie, d, element, ne(3), selected(3)

        call bezier_check(self, status, present(diagnostic))
        if (status%ok) then
            plan = spline_span_plan(self%control_counts, self%polynomial_degree, self%knots_u, knot2 = self%knots_v, &
                knot3 = self%knots_w)
            ne = count(plan > 0, dim = 1)
            allocate(pieces(product(ne)))
            do ie = 1, size(pieces)
                element = ie - 1
                do d = 1, 3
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
        class(nurbs_volume), intent(in) :: self
        type(debug), intent(out) :: err
        logical, intent(in) :: bypass

        err = self%err
        if (bypass) call err%reset()
        if (.not. err%ok) return
        if (.not. allocated(self%controls) .or. .not. allocated(self%knots_u) .or. .not. allocated(self%knots_v) .or. &
            .not. allocated(self%knots_w)) call invalid_spline(err, "bezier")
    end subroutine bezier_check

    !> Extract the exact bounded patch on the literal interval `[a,b]`.
    !! Parameters and degrees are unchanged; only the selected direction is
    !! clamped and stops wrapping. At discontinuous cuts the patch keeps the
    !! interior one-sided traces. Geometry is independently owned and unsampled.
    pure function restrict(self, direction, a, b) result(patch)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: direction
        real(rk), intent(in) :: a, b
            !! Finite ordered bounds inside the original active interval; no modulo mapping.
        type(nurbs_volume) :: patch
        real(rk), allocatable :: knot(:), knots(:), xc(:, :), wc(:)
        logical :: wrapping(3)
        integer :: retained(2)

        call check_extraction(self, direction, patch%err, "restrict")
        if (.not. patch%err%ok) return
        knot = self%knots(direction)
        call restrict_control_net(self%controls, self%weights, self%control_counts, direction, knot, &
            self%polynomial_degree(direction), a, b, knots, xc, wc, patch%err)
        if (.not. patch%err%ok) return
        wrapping = self%wrap_parameters
        wrapping(direction) = .false.
        retained = pack([1, 2, 3], [1, 2, 3] /= direction)
        call set_direction(patch, direction, knots, self%knots(retained(1)), self%knots(retained(2)), xc, wc, &
            self%polynomial_degree, wrapping)
    end function restrict

    !> Split at a strictly interior literal parameter; a failure empties both outputs.
    !! The left patch keeps the trace from below and the right patch from above.
    pure subroutine split_patch(self, direction, parameter, left, right)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: direction
        real(rk), intent(in) :: parameter
        type(nurbs_volume), intent(out) :: left, right
        type(debug) :: err
        real(rk), allocatable :: knot(:)

        call check_extraction(self, direction, err, "split")
        if (err%ok) then
            knot = self%knots(direction)
            call check_interior_parameter(parameter, knot(self%polynomial_degree(direction) + 1), &
                knot(self%control_counts(direction) + 1), "split", err)
        end if
        if (err%ok) then
            left = self%restrict(direction, knot_start(knot, self%control_counts(direction), &
                self%polynomial_degree(direction)), parameter)
            right = self%restrict(direction, parameter, knot_end(knot, self%control_counts(direction), &
                self%polynomial_degree(direction)))
            if (.not. left%err%ok) err = left%err
            if (.not. right%err%ok .and. err%ok) err = right%err
        end if
        if (err%ok) return
        call left%clear()
        call right%clear()
        left%err = err
        right%err = err
    end subroutine split_patch

    !> Return an allocated copy of the flattened control lattice.
    !!
    !! The result has shape `[product(nc),ncoord]` and uses
    !! direction-1-fastest ordering. An active diagnostic or unset lattice
    !! produces an allocated `[0,0]` result.
    pure function all_control_points(self) result(xc)
        class(nurbs_volume), intent(in) :: self
        real(rk), allocatable :: xc(:, :)

        call get_array(self%controls, xc, self%err%ok)
    end function all_control_points

    !> Return one point from the flattened control lattice.
    !!
    !! `n` is the one-based direction-1-fastest control index. Invalid or
    !! unavailable data produces an allocated empty result.
    pure function control_point(self, index) result(xc)
        class(nurbs_volume), intent(in) :: self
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
    !! The elemental query returns zero for an invalid control or coordinate
    !! index and while the object has an active diagnostic.
    pure elemental function control_coordinate(self, index, coordinate) result(xc)
        class(nurbs_volume), intent(in) :: self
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
        class(nurbs_volume), intent(in) :: self
        real(rk), allocatable :: xg(:, :)

        call get_array(self%sample_points, xg, self%err%ok)
    end function all_sample_points

    !> Return one cached physical sample.
    !!
    !! `n` is the one-based flattened sample index. Invalid or unavailable
    !! data produces an allocated empty result.
    pure function sample_point(self, index) result(xg)
        class(nurbs_volume), intent(in) :: self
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
        class(nurbs_volume), intent(in) :: self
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
    !! The result has size `product(nc)`. Polynomial volumes, unset
    !! weights, and active diagnostics produce an allocated empty result.
    pure function stored_weights(self) result(wc)
        class(nurbs_volume), intent(in) :: self
        real(rk), allocatable :: wc(:)

        call get_array(self%weights, wc, self%err%ok)
    end function stored_weights

    !> Return one flattened control weight.
    !!
    !! Implicit weights are one. Invalid indices, missing controls and
    !! active diagnostics return zero.
    pure elemental function effective_weight(self, index) result(weight)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: index
        real(rk) :: weight

        weight = 0.0_rk
        if (.not. self%err%ok .or. .not. allocated(self%controls)) return
        if (index < 1 .or. index > size(self%controls, 1)) return
        weight = 1.0_rk
        if (allocated(self%weights)) weight = self%weights(index)
    end function effective_weight

    pure elemental integer function coordinate_count(self) result(ncoord)
        class(nurbs_volume), intent(in) :: self
        ncoord = 0
        if (allocated(self%controls)) ncoord = size(self%controls, 2)
    end function coordinate_count

    pure elemental logical function has_samples(self)
        class(nurbs_volume), intent(in) :: self
        has_samples = allocated(self%sample_points)
    end function has_samples

    !> Return cached parameter samples in direction `dir`.
    !!
    !! Valid directions are 1 through 3. For a Cartesian cache created from
    !! directional vectors, the result contains the corresponding vector.
    !! A row-wise cache created by `to_nurbs`, an invalid direction, absent
    !! directional data, or an active diagnostic produces an allocated empty
    !! result.
    pure function parameters(self, direction) result(parameter)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: direction
        real(rk), allocatable :: parameter(:)

        select case (direction)
        case (1)
            call get_array(self%parameters_u, parameter, self%err%ok)
        case (2)
            call get_array(self%parameters_v, parameter, self%err%ok)
        case (3)
            call get_array(self%parameters_w, parameter, self%err%ok)
        case default
            allocate(parameter(0))
        end select
    end function parameters

    !> Return the three directional sample counts.
    !!
    !! A Cartesian cache reports its three directional counts. A row-wise cache
    !! reports `[npoint,1,1]`. The result is zero before sampling and while a
    !! diagnostic is active or geometry samples were invalidated by an edit.
    pure function sample_count(self) result(ng)
        class(nurbs_volume), intent(in) :: self
        integer :: ng(3)

        ng = 0
        if (.not. self%err%ok .or. .not. allocated(self%sample_points)) return

        ng = self%sample_counts
    end function sample_count

    !> Inspect directional knot sizes without allocating getter copies.
    pure function knot_sizes(self) result(lengths)
        class(nurbs_volume), intent(in) :: self
        integer :: lengths(3)

        lengths = 0
        if (allocated(self%knots_u)) lengths(1) = size(self%knots_u)
        if (allocated(self%knots_v)) lengths(2) = size(self%knots_v)
        if (allocated(self%knots_w)) lengths(3) = size(self%knots_w)
    end function knot_sizes

    !> Infer one or all polynomial degrees from stored spline dimensions.
    !!
    !! When a control count is known, direction \(d\) uses
    !! \(p_d=m_d-n_d-1\), where \(m_d\) is the knot-vector size and \(n_d\)
    !! the control count. Otherwise the leading multiplicity is interpreted as
    !! \(p_d+1\). Optional `dir` restricts the update to one direction.
    pure subroutine infer_degree(self, direction)
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in), optional :: direction
        integer :: d, first, last, inferred(3), lengths(3)

        if (.not. self%err%ok) return
        first = 1
        last = 3
        if (present(direction)) then
            if (direction < 1 .or. direction > 3) then
                call invalid_knot_direction(self%err, "infer_degree")
                return
            end if
            first = direction
            last = direction
        end if
        lengths = knot_sizes(self)
        inferred = self%polynomial_degree
        do d = first, last
            if (lengths(d) == 0) then
                call missing_knots(self%err, "infer_degree")
                return
            end if
            if (self%control_counts(d) > 0) then
                inferred(d) = lengths(d) - self%control_counts(d) - 1
            else
                select case (d)
                case (1)
                    inferred(d) = compute_multiplicity(self%knots_u, self%knots_u(1)) - 1
                case (2)
                    inferred(d) = compute_multiplicity(self%knots_v, self%knots_v(1)) - 1
                case default
                    inferred(d) = compute_multiplicity(self%knots_w, self%knots_w(1)) - 1
                end select
            end if
        end do
        self%polynomial_degree = inferred
    end subroutine infer_degree

    !> Return all polynomial degrees \([p,q,r]\).
    !!
    !! An active diagnostic produces zeros.
    pure function all_degrees(self) result(degree)
        class(nurbs_volume), intent(in) :: self
        integer :: degree(3)

        degree = 0
        if (.not. self%err%ok) return

        degree(1) = self%polynomial_degree(1)
        degree(2) = self%polynomial_degree(2)
        degree(3) = self%polynomial_degree(3)
    end function all_degrees

    !> Return the polynomial degree in one parameter direction.
    !!
    !! Valid directions are 1 through 3. Invalid input or an active diagnostic
    !! returns zero.
    pure elemental function axis_degree(self, direction) result(degree)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: direction
        integer :: degree

        degree = 0
        if (self%err%ok .and. direction >= 1 .and. direction <= size(self%polynomial_degree)) degree = &
            self%polynomial_degree(direction)
    end function axis_degree

    !> Return an allocated copy of one directional knot vector.
    !!
    !! Valid directions are 1 through 3. Invalid input, unavailable knots, or
    !! an active diagnostic produces an allocated empty result.
    pure function knot_vector(self, direction) result(knot)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: direction
        real(rk), allocatable :: knot(:)

        select case (direction)
        case (1)
            call get_array(self%knots_u, knot, self%err%ok)
        case (2)
            call get_array(self%knots_v, knot, self%err%ok)
        case (3)
            call get_array(self%knots_w, knot, self%err%ok)
        case default
            allocate(knot(0))
        end select
    end function knot_vector

    !> Return one knot from a selected parameter direction.
    !!
    !! The elemental query returns zero for an invalid direction or index,
    !! unavailable knots, or an active diagnostic.
    pure elemental function knot_value(self, direction, index) result(knot)
        class(nurbs_volume), intent(in) :: self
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
        else if (direction == 3) then
            if (allocated(self%knots_w)) then
                if (index >= 1 .and. index <= size(self%knots_w)) knot = self%knots_w(index)
            end if
        end if
    end function knot_value

    !> Release all owned volume arrays and reset derived state.
    !!
    !! The diagnostic object is deliberately preserved so callers can inspect
    !! an error after cleanup.
    pure elemental subroutine clear(self)
        class(nurbs_volume), intent(inout) :: self
        if (allocated(self%controls)) deallocate(self%controls)
        if (allocated(self%sample_points)) deallocate(self%sample_points)
        if (allocated(self%weights)) deallocate(self%weights)
        if (allocated(self%parameters_u)) deallocate(self%parameters_u)
        if (allocated(self%parameters_v)) deallocate(self%parameters_v)
        if (allocated(self%parameters_w)) deallocate(self%parameters_w)
        if (allocated(self%parameter_grid)) deallocate(self%parameter_grid)
        if (allocated(self%knots_u)) deallocate(self%knots_u)
        if (allocated(self%knots_v)) deallocate(self%knots_v)
        if (allocated(self%knots_w)) deallocate(self%knots_w)
        if (allocated(self%mapped_cells)) deallocate(self%mapped_cells)
        self%control_counts = 0
        self%sample_counts = 0
        self%polynomial_degree = 0
        self%sample_bound = -1.0_rk
        self%rational = .false.
        self%wrap_parameters = .false.
    end subroutine clear

    !> Build structured hexahedral connectivity for the control lattice.
    !!
    !! Optional `order=[p_1,p_2,p_3]` selects visualization cell order;
    !! the default is trilinear. Numbering follows direction-1-fastest storage.
    pure function control_cells(self, order) result(elemconn)
        class(nurbs_volume), intent(in) :: self
        integer, allocatable :: elemconn(:, :)
        integer, intent(in), contiguous, optional :: order(:)

        if (.not. self%err%ok .or. .not. allocated(self%controls)) then
            allocate(elemconn(0, 0))
            return
        end if

        if (present(order)) then
            if (size(order) /= 3) then
                allocate(elemconn(0, 0))
                return
            end if
            elemconn = cells_c0(self%control_counts(1), self%control_counts(2), self%control_counts(3), order(1), order(2), &
                order(3))
        else
            elemconn = cells_c0(self%control_counts(1), self%control_counts(2), self%control_counts(3), 1, 1, 1)
        end if
    end function control_cells

    !> Build structured hexahedral connectivity for cached geometry samples.
    !!
    !! Optional `order=[p_1,p_2,p_3]` selects visualization cell order;
    !! the default is trilinear. Numbering follows direction-1-fastest storage.
    !! For to_nurbs, the supplied one-based cells take precedence over structured order.
    pure function sample_cells(self, order) result(elemconn)
        class(nurbs_volume), intent(in) :: self
        integer, allocatable :: elemconn(:, :)
        integer, intent(in), contiguous, optional :: order(:)

        if (.not. self%err%ok .or. .not. allocated(self%sample_points)) then
            allocate(elemconn(0, 0))
            return
        end if

        if (allocated(self%mapped_cells)) then
            elemconn = self%mapped_cells
        else if (present(order)) then
            if (size(order) /= 3) then
                allocate(elemconn(0, 0))
                return
            end if
            elemconn = cells_c0(self%sample_counts(1), self%sample_counts(2), self%sample_counts(3), order(1), order(2), order(3))
        else
            elemconn = cells_c0(self%sample_counts(1), self%sample_counts(2), self%sample_counts(3), 1, 1, 1)
        end if
    end function sample_cells

    !> Build hexahedral connectivity for the active parameter-span grid.
    !!
    !! Vertices are triples of distinct active knots. Optional `order` selects
    !! cell order and defaults to `[1,1,1]`.
    pure function parameter_cells(self, order) result(elemconn)
        class(nurbs_volume), intent(in) :: self
        integer, allocatable :: elemconn(:, :)
        integer, intent(in), contiguous, optional :: order(:)

        if (.not. self%err%ok .or. .not. allocated(self%knots_u)) then
            allocate(elemconn(0, 0))
            return
        end if

        if (present(order)) then
            if (size(order) /= 3) then
                allocate(elemconn(0, 0))
                return
            end if
            elemconn = cells_c0(active_span_count(self%knots_u, self%control_counts(1), self%polynomial_degree(1)) + &
                1, active_span_count(self%knots_v, self%control_counts(2), self%polynomial_degree(2)) + 1, &
                active_span_count(self%knots_w, self%control_counts(3), self%polynomial_degree(3)) + 1, order(1), order(2), &
                order(3))
        else
            elemconn = cells_c0(active_span_count(self%knots_u, self%control_counts(1), self%polynomial_degree(1)) + &
                1, active_span_count(self%knots_v, self%control_counts(2), self%polynomial_degree(2)) + 1, &
                active_span_count(self%knots_w, self%control_counts(3), self%polynomial_degree(3)) + 1, 1, 1, 1)
        end if
    end function parameter_cells

    !> Export the control lattice as legacy VTK hexahedral cells.
    !!
    !! The control grid uses trilinear connectivity. Optional `point_data` is
    !! point-associated data with matching `field_names`.
    impure subroutine export_controls(self, filename, point_data, field_names, encoding)
        class(nurbs_volume), intent(inout) :: self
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

        call write_vtk(filename = filename, points = self%controls, elemconn = elemconn, vtkcelltype = 12, &
            point_data = point_data, field_names = field_names, encoding = encoding, err = self%err)
    end subroutine export_controls

    !> Export cached physical samples as legacy VTK hexahedral cells.
    !!
    !! Call [[nurbs_volume:sample]] before this operation. Stored visualization
    !! connectivity is used when available; otherwise trilinear connectivity is
    !! generated.
    impure subroutine export_samples(self, filename, point_data, field_names, encoding)
        class(nurbs_volume), intent(inout) :: self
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

        call write_vtk(filename = filename, points = self%sample_points, elemconn = elemconn, &
            vtkcelltype = 12, point_data = point_data, field_names = field_names, encoding = encoding, err = self%err)
    end subroutine export_samples

    !> Export the active tensor-product parameter grid in parameter space.
    !!
    !! Vertices are triples of distinct active knots and cells span adjacent
    !! values. The written coordinates are \((u,v,w)\), not physical points.
    impure subroutine export_parameters(self, filename, point_data, field_names, encoding, err)
        type(debug), optional, intent(out) :: err
        class(nurbs_volume), intent(in) :: self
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
        if (.not. allocated(self%knots_u) .or. .not. allocated(self%knots_v) .or. .not. allocated(self%knots_w)) then
            if (present(err)) call missing_knots(err, "export_parameters")
            return
        end if

        elemconn = self%parameter_cells()
        xth1 = active_knots(self%knots_u, self%control_counts(1), self%polynomial_degree(1))
        xth2 = active_knots(self%knots_v, self%control_counts(2), self%polynomial_degree(2))
        xth3 = active_knots(self%knots_w, self%control_counts(3), self%polynomial_degree(3))
        call ndgrid(xth1, xth2, xth3, xth)

        call write_vtk(filename = filename, points = xth, elemconn = elemconn, vtkcelltype = 12, &
            point_data = point_data, field_names = field_names, encoding = encoding, err = err)
    end subroutine export_parameters

    !> Export active isoparametric grid surfaces embedded in physical space.
    !!
    !! Every distinct active knot in one direction defines a surface sampled
    !! over all active spans in the other directions. Optional `res` sets
    !! the minimum directional sampling density and defaults to 10.
    impure subroutine export_mapped_parameters(self, filename, res, encoding)
        class(nurbs_volume), intent(inout) :: self
        character(len = *), intent(in) :: filename
        integer, intent(in), optional :: res ! min points per span (>=2)
        character(len = *), intent(in), optional :: encoding

        real(rk), allocatable :: xg_all(:, :)
        integer, allocatable :: elemconn(:, :)

        call self%map_parameters(xg = xg_all, elemconn = elemconn, res = res)
        if (.not. self%err%ok) return

        call write_vtk(filename = filename, points = xg_all, elemconn = elemconn, vtkcelltype = 4, &
            encoding = encoding, err = self%err)
    end subroutine export_mapped_parameters

    !> Build active isoparametric grid surfaces embedded in physical space.
    !!
    !! The returned rows of `elemConn` are VTK polyline connectivities into
    !! `Xg`. No file is written.
    impure subroutine map_parameters(self, xg, elemconn, res)
        class(nurbs_volume), intent(inout) :: self
        real(rk), allocatable, intent(out) :: xg(:, :)
        integer, allocatable, intent(out) :: elemconn(:, :)
        integer, intent(in), optional :: res
        real(rk), allocatable :: xt_all(:, :)

        if (.not. self%err%ok) return
        if (.not. allocated(self%controls)) then
            call missing_controls(self%err, "map_parameters")
            return
        end if
        if (.not. allocated(self%knots_u) .or. .not. allocated(self%knots_v) .or. .not. allocated(self%knots_w)) then
            call missing_knots(self%err, "map_parameters")
            return
        end if
        if (size(self%controls, 2) < 2 .or. size(self%controls, 2) > 3) then
            call invalid_grid_embedding(self%err, "map_parameters")
            return
        end if
        if (.not. valid_knot_vector(self%knots_u, self%control_counts(1), self%polynomial_degree(1)) .or. &
            .not. valid_knot_vector(self%knots_v, self%control_counts(2), self%polynomial_degree(2)) .or. &
            .not. valid_knot_vector(self%knots_w, self%control_counts(3), self%polynomial_degree(3))) then
            call invalid_spline(self%err, "map_parameters")
            return
        end if
        call isoparametric_grid(self%knots_u, self%knots_v, self%control_counts, self%polynomial_degree, xt_all, &
            elemconn, res, knot3 = self%knots_w)
        xg = self%evaluate(xt_all)
    end subroutine map_parameters

    !> Report that direct IGES export of a trivariate NURBS is unsupported.
    !!
    !! IGES entities 126 and 128 represent parametric curves and surfaces; this
    !! API does not approximate a volume or silently replace it by its boundary.
    !! A valid initialized volume and nonempty filename therefore produce
    !! diagnostic code 110 and no file. Use [[nurbs_volume:export_samples]] for a VTK
    !! representation.
    !!
    !! **Format reference:** U.S. National Bureau of Standards, *Initial
    !! Graphics Exchange Specification (IGES), Version 4.0*, NBSIR 88-3813
    !! (1988), entities 126 and 128.
    !! [NIST publication](https://nvlpubs.nist.gov/nistpubs/Legacy/IR/nbsir88-3813.pdf).
    impure subroutine export_iges(self, filename)
        class(nurbs_volume), intent(inout) :: self
            !! Volume whose diagnostic state receives the recoverable error.
        character(len = *), intent(in) :: filename
            !! Prospective output path; it must be nonempty.

        if (.not. self%err%ok) return

        if (.not. allocated(self%controls)) then
            call missing_controls(self%err, "export_iges")
            return
        end if

        if (len_trim(filename) == 0) then
            call missing_filename(self%err, "export_iges")
            return
        end if

        call self%err%set(code = 110, category = "exchange", location = "export_iges", &
            message = "IGES cannot represent a trivariate NURBS volume.", &
            suggestion = "Export the boundary surfaces to IGES or the sampled volume to VTK.", severity = debug_error)
    end subroutine export_iges

    !> Edit one finite coordinate without scanning or copying the control lattice.
    !! A changed coordinate clears physical samples and retains their parameters
    !! for a subsequent `sample()` call.
    pure subroutine set_control_coordinate(self, value, index, coordinate, changed)
        class(nurbs_volume), intent(inout) :: self
        real(rk), intent(in) :: value
        integer, intent(in) :: index, coordinate
        logical, optional, intent(out) :: changed !! True only if the stored values changed.
        logical :: edited

        call edit_coordinate(self%controls, value, index, coordinate, edited, self%err)
        if (edited) call invalidate_samples(self)
        if (present(changed)) changed = edited
    end subroutine set_control_coordinate

    !> Replace all finite control coordinates atomically at the current shape.
    !! Set spatial=.true. to replace one- or two-coordinate controls with XYZ.
    pure subroutine replace_controls(self, points, spatial, changed)
        class(nurbs_volume), intent(inout) :: self
        real(rk), intent(in) :: points(:, :)
        logical, optional, intent(in) :: spatial
        logical, optional, intent(out) :: changed !! True only if the stored values changed.
        logical :: edited

        call edit_coordinates(self%controls, points, spatial, edited, self%err)
        if (edited) call invalidate_samples(self)
        if (present(changed)) changed = edited
    end subroutine replace_controls

    !> Replace one positive weight; polynomial volumes begin with implicit unit weights.
    pure subroutine set_weight(self, value, index, changed)
        class(nurbs_volume), intent(inout) :: self
        real(rk), intent(in) :: value
        integer, intent(in) :: index
        logical, optional, intent(out) :: changed !! True only if the stored values changed.
        logical :: edited

        call edit_weight(self%weights, product(self%control_counts), value, index, self%rational, edited, self%err)
        if (edited) call invalidate_samples(self)
        if (present(changed)) changed = edited
    end subroutine set_weight

    !> Replace all weights atomically without changing the control lattice or knots.
    pure subroutine replace_weights(self, weights, changed)
        class(nurbs_volume), intent(inout) :: self
        real(rk), intent(in) :: weights(:)
        logical, optional, intent(out) :: changed !! True only if the stored values changed.
        logical :: edited

        call edit_weights(self%weights, product(self%control_counts), weights, self%rational, edited, self%err)
        if (edited) call invalidate_samples(self)
        if (present(changed)) changed = edited
    end subroutine replace_weights

    !> Replace the interior knot values, keeping repeated groups and the active domain intact.
    pure subroutine set_knots(self, direction, knots, changed)
        class(nurbs_volume), intent(inout) :: self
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
        case (3)
            call update_knot_values(self%knots_w, self%control_counts(direction), self%polynomial_degree(direction), &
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
        class(nurbs_volume), intent(inout) :: self

        if (allocated(self%sample_points)) deallocate(self%sample_points)
        self%sample_bound = -1.0_rk
    end subroutine invalidate_samples

    !> Return multiplicities of the distinct knots in one direction.
    !!
    !! Result entries correspond, in nondecreasing order, to the unique values
    !! in the complete selected knot vector. Invalid input or unavailable state
    !! produces an allocated empty result.
    pure function multiplicity(self, direction) result(m)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: direction
        integer, allocatable :: m(:)

        if (self%err%ok) then
            if (direction == 1 .and. allocated(self%knots_u)) m = compute_multiplicity(self%knots_u)
            if (direction == 2 .and. allocated(self%knots_v)) m = compute_multiplicity(self%knots_v)
            if (direction == 3 .and. allocated(self%knots_w)) m = compute_multiplicity(self%knots_w)
        end if
        if (.not. allocated(m)) allocate(m(0))
    end function multiplicity

    !> Return \(p_d-s_i\) at every distinct stored directional knot.
    !!
    !! For degree \(p_d\) and knot multiplicity \(s_i\), entry \(i\) is
    !! \(c_i=p_d-s_i\). At interior active knots this is guaranteed spline-space
    !! continuity; a particular volume mapping can be smoother. Endpoint entries
    !! and entries outside the active interval describe representation
    !! multiplicity, not continuity between two active spans.
    pure function continuity(self, direction) result(c)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: direction
        integer, allocatable :: c(:)

        c = self%multiplicity(direction)
        c = self%degree(direction) - c
    end function continuity

    !> Infer one or all directional control counts from knots and degree.
    !!
    !! Each selected direction uses \(n_d=m_d-p_d-1\), where \(m_d\) is the
    !! knot-vector size. Optional `dir` must be in 1 through 3.
    pure subroutine infer_control_count(self, direction)
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in), optional :: direction
        integer :: d, first, last, inferred(3), lengths(3)

        if (.not. self%err%ok) return
        first = 1
        last = 3
        if (present(direction)) then
            if (direction < 1 .or. direction > 3) then
                call invalid_knot_direction(self%err, "infer_control_count")
                return
            end if
            first = direction
            last = direction
        end if
        lengths = knot_sizes(self)
        inferred = self%control_counts
        do d = first, last
            if (lengths(d) == 0) then
                call missing_knots(self%err, "infer_control_count")
                return
            end if
            inferred(d) = lengths(d) - self%polynomial_degree(d) - 1
        end do
        self%control_counts = inferred
    end subroutine infer_control_count

    !> Return control-point counts \([n_1,n_2,n_3]\).
    !!
    !! An active diagnostic produces zeros.
    pure function all_control_counts(self) result(nc)
        class(nurbs_volume), intent(in) :: self
        integer :: nc(3)

        nc = 0
        if (.not. self%err%ok) return

        nc = self%control_counts
    end function all_control_counts

    !> Return the control-point count in one direction.
    !!
    !! Invalid input, unavailable knots, or an active diagnostic returns zero.
    pure elemental function axis_control_count(self, direction) result(nc)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: direction
        integer :: nc

        nc = 0
        if (.not. self%err%ok) return

        if (direction == 1) then

            if (allocated(self%knots_u)) nc = self%control_counts(1)

        else if (direction == 2) then

            if (allocated(self%knots_v)) nc = self%control_counts(2)

        else if (direction == 3) then

            if (allocated(self%knots_w)) nc = self%control_counts(3)
        end if
    end function axis_control_count

    !> Validate the state required by all volume derivative evaluators.
    pure subroutine check_derivative_state(self, location, valid, side)
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in), optional :: side(:)
        character(len = *), intent(in) :: location
        logical, intent(out) :: valid

        valid = .false.
        if (.not. self%err%ok) return
        if (.not. valid_trace_side(side, 3)) then
            call invalid_trace(self%err, location)
            return
        end if
        if (.not. allocated(self%knots_u) .or. .not. allocated(self%knots_v) .or. .not. allocated(self%knots_w)) then
            call missing_knots(self%err, location)
            return
        end if
        valid = all(self%polynomial_degree >= 0) .and. all(self%control_counts > self%polynomial_degree) .and. &
            size(self%knots_u) == self%control_counts(1) + self%polynomial_degree(1) + 1 .and. &
            size(self%knots_v) == self%control_counts(2) + self%polynomial_degree(2) + 1 .and. &
            size(self%knots_w) == self%control_counts(3) + self%polynomial_degree(3) + 1
        if (valid .and. allocated(self%weights)) then
            valid = size(self%weights) == product(self%control_counts)
        end if
        if (.not. valid) then
            call invalid_spline(self%err, location)
        end if
    end subroutine check_derivative_state

    !> Validate scalar query coordinates after the shared spline-state checks.
    pure subroutine check_query_point(self, xt, location, valid, side)
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in), optional :: side(:)
        real(rk), intent(in) :: xt(:)
        character(len = *), intent(in) :: location
        logical, intent(out) :: valid

        call check_derivative_state(self, location, valid, side)
        if (.not. valid) return
        if (size(xt) < 3) then
            valid = .false.
            call query_dimension_error(self%err, location)
        else if (.not. all(ieee_is_finite(xt(1:3)))) then
            valid = .false.
            call nonfinite_query(self%err, location)
        end if
    end subroutine check_query_point

    !> Select retained paired rows or build one directional tensor grid locally.
    pure subroutine prepare_query_grid(self, location, xt, ng, valid, counts, xt1, xt2, xt3, axis1, axis2, axis3, side)
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in), optional :: side(:)
        character(len = *), intent(in) :: location
        real(rk), allocatable, intent(out) :: xt(:, :)
        integer, intent(out) :: ng(3)
        logical, intent(out) :: valid
        integer, intent(in), optional :: counts(3)
        real(rk), intent(in), optional :: xt1(:), xt2(:), xt3(:)
        real(rk), allocatable, intent(out), optional :: axis1(:), axis2(:), axis3(:)
        real(rk), allocatable :: params1(:), params2(:), params3(:)
        logical :: grid_requested

        ng = 0
        call check_derivative_state(self, location, valid, side)
        if (.not. valid) return
        grid_requested = present(counts) .or. present(xt1) .or. present(xt2) .or. present(xt3)
        if (.not. grid_requested .and. allocated(self%parameter_grid)) then
            xt = self%parameter_grid
            ng = self%sample_counts
            return
        end if
        if (present(counts)) then
            call query_parameter_axis(self%knots_u, self%control_counts(1), self%polynomial_degree(1), &
                self%parameters_u, params1, valid, counts(1), xt1)
            if (valid) call query_parameter_axis(self%knots_v, self%control_counts(2), self%polynomial_degree(2), &
                self%parameters_v, params2, valid, counts(2), xt2)
            if (valid) call query_parameter_axis(self%knots_w, self%control_counts(3), self%polynomial_degree(3), &
                self%parameters_w, params3, valid, counts(3), xt3)
        else
            call query_parameter_axis(self%knots_u, self%control_counts(1), self%polynomial_degree(1), &
                self%parameters_u, params1, valid, explicit = xt1)
            if (valid) call query_parameter_axis(self%knots_v, self%control_counts(2), self%polynomial_degree(2), &
                self%parameters_v, params2, valid, explicit = xt2)
            if (valid) call query_parameter_axis(self%knots_w, self%control_counts(3), self%polynomial_degree(3), &
                self%parameters_w, params3, valid, explicit = xt3)
        end if
        if (.not. valid) then
            call invalid_query_grid(self%err, location)
            return
        end if
        ng = [size(params1), size(params2), size(params3)]
        call ndgrid(params1, params2, params3, xt)
        if (present(axis1)) call move_alloc(params1, axis1)
        if (present(axis2)) call move_alloc(params2, axis2)
        if (present(axis3)) call move_alloc(params3, axis3)
    end subroutine prepare_query_grid

    !> Evaluate one arbitrary mixed volume basis derivative on its local support.
    pure subroutine evaluate_basis_order(self, xt, order, values, side, first_active, elem)
        class(nurbs_volume), intent(in) :: self
        real(rk), intent(in) :: xt(:)
        integer, intent(in) :: order(:)
        real(rk), intent(out) :: values(:)
        integer, intent(in), optional :: side(:)
        integer, intent(out), optional :: first_active(:)
        integer, contiguous, intent(in), optional :: elem(:)

        call tensor_basis_derivative_at(xt, self%control_counts, self%polynomial_degree, self%knots_u, order, &
            self%wrap_parameters, values, first_active, elem, self%weights, knot2 = self%knots_v, &
            knot3 = self%knots_w, side = side, rational = self%rational)
    end subroutine evaluate_basis_order

    !> Compute active mixed derivatives on an explicit volume parameter grid.
    !! Grid points use
    !! \(g=i_1+n_{g,1}[(i_2-1)+n_{g,2}(i_3-1)]\). For local offsets
    !! \(a_d=0,\ldots,p_d\), define
    !!
    !! \[
    !! \ell=1+a_1+(p_1+1)[a_2+(p_2+1)a_3],
    !! \quad
    !! A=f_1+a_1+n_{c,1}[(f_2+a_2-1)+n_{c,2}(f_3+a_3-1)],
    !! \]
    !!
    !! where \(f_d=\mathtt{first\_active(d,g)}\). Then `Dgc(ell,g)` is
    !! \(\partial^{|\mathbf k|}R_A/
    !! (\partial u^{k_1}\partial v^{k_2}\partial w^{k_3})\) for
    !! `order=[k1,k2,k3]`. Wrapping is applied directionally. If an unwrapped
    !! coordinate is outside its active interval, the derivative column is zero
    !! and the corresponding first-active index is 1.
    pure subroutine derivative_order_active_batch(self, u, v, w, order, first_active, dgc, side)
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in), optional :: side(:) !! Trace per direction: -1 left, 0 default, +1 right.
        real(rk), intent(in), contiguous :: u(:), v(:), w(:)
            !! Finite directional parameter vectors defining a Cartesian grid.
        integer, intent(in) :: order(3)
            !! Nonnegative mixed-derivative orders `[du,dv,dw]`.
        integer, allocatable, intent(out) :: first_active(:, :)
            !! First active control-point indices `[3,npoint]`.
        real(rk), allocatable, intent(out) :: dgc(:, :)
            !! Local derivatives `[product(degree+1),product(grid sizes)]`.
#if defined(__NVCOMPILER_STDPAR_GPU)
        integer :: point3, point2, point1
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
        else if (.not. all(ieee_is_finite(u)) .or. .not. all(ieee_is_finite(v)) .or. .not. all(ieee_is_finite(w))) then
            call nonfinite_query(self%err, "derivative_order_active")
        end if
        if (.not. self%err%ok) then
            allocate(first_active(0, 0))
            allocate(dgc(0, 0))
            return
        end if

        allocate(dgc(product(self%polynomial_degree + 1), size(u) * size(v) * size(w)), source = 0.0_rk)
        allocate(first_active(3, size(u) * size(v) * size(w)), source = 0)
#if defined(__NVCOMPILER_STDPAR_GPU)
        do point3 = 1, size(w)
            do point2 = 1, size(v)
                do point1 = 1, size(u)
                    call evaluate_basis_order(self, [u(point1), v(point2), w(point3)], order, dgc(:, &
                        point1 + size(u) * ((point2 - 1) + size(v) * (point3 - 1))), side, &
                        first_active = first_active(:, point1 + size(u) * ((point2 - 1) + size(v) * (point3 - 1))))
                end do
            end do
        end do
#else
        do concurrent (integer :: point3 = 1:size(w), point2 = 1:size(v), point1 = 1:size(u))
            call evaluate_basis_order(self, [u(point1), v(point2), w(point3)], order, dgc(:, &
                point1 + size(u) * ((point2 - 1) + size(v) * (point3 - 1))), side, first_active = first_active(:, &
                point1 + size(u) * ((point2 - 1) + size(v) * (point3 - 1))))
        end do
#endif
    end subroutine derivative_order_active_batch

    !> Compute one active mixed volume derivative.
    !! Local and global control indices use the same direction-1-fastest
    !! formulas as the vector overload, with one parameter triple.
    pure subroutine derivative_order_active_point(self, parameters, order, first_active, dgc, side)
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in), optional :: side(:) !! Trace per direction: -1 left, 0 default, +1 right.
        real(rk), intent(in), contiguous :: parameters(:)
            !! Finite parameter triple `[u,v,w]`.
        integer, intent(in) :: order(3)
            !! Nonnegative mixed-derivative orders `[du,dv,dw]`.
        integer, intent(out) :: first_active(3)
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
        else if (size(parameters) /= 3) then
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

    !> Compute one requested mixed derivative on a tensor grid of volume parameters.
    !! For `order=[k1,k2,k3]`, the dense matrix stores
    !!
    !! \[
    !! \mathtt{Dgc(g,A)}=
    !! \frac{\partial^{k_1+k_2+k_3}R_A}
    !!      {\partial u^{k_1}\partial v^{k_2}\partial w^{k_3}},
    !! \quad
    !! g=i_1+n_{g,1}[(i_2-1)+n_{g,2}(i_3-1)].
    !! \]
    !!
    !! Explicit directional vectors take precedence over positive resolutions;
    !! omitted directions reuse sampled parameter vectors. With no directional
    !! arguments, retained paired rows are evaluated directly. Queries never change
    !! sampled parameters, sample counts, or cached geometry. Empty or nonfinite
    !! parameter vectors and unavailable directions produce an empty result
    !! and a recoverable diagnostic.
    pure subroutine derivative_order_batch(self, order, dgc, counts, u, v, w, side)
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in), optional :: side(:) !! Trace per direction: -1 left, 0 default, +1 right.
        integer, intent(in) :: order(3)
            !! Nonnegative mixed-derivative orders `[du,dv,dw]`.
        real(rk), allocatable, intent(out) :: dgc(:, :)
            !! Dense derivative matrix `[product(ng),product(nc)]`.
        integer, intent(in), optional :: counts(3)
            !! Optional positive generated counts by direction.
        real(rk), intent(in), contiguous, optional :: u(:), v(:), w(:)
            !! Optional explicit directional parameter vectors.
        integer :: ng(3)
#if defined(__NVCOMPILER_STDPAR_GPU)
        integer :: point
#endif
        real(rk), allocatable :: xt(:, :)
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

        call prepare_query_grid(self, "derivative_order", xt, ng, valid, counts, u, v, w, side = side)
        if (.not. valid) then
            allocate(dgc(0, 0))
            return
        end if
        allocate(dgc(product(ng), product(self%control_counts)), source = 0.0_rk)
#if defined(__NVCOMPILER_STDPAR_GPU)
        do point = 1, size(xt, 1)
            call evaluate_basis_order(self, xt(point, :), order, dgc(point, :), side)
        end do
#else
        do concurrent (integer :: point = 1:size(xt, 1))
            call evaluate_basis_order(self, xt(point, :), order, dgc(point, :), side)
        end do
#endif
    end subroutine derivative_order_batch

    !> Compute one requested mixed derivative at one volume parameter triple.
    !! Without `elem`, the result follows direction-1-fastest global control
    !! order. With `elem`, entries follow the supplied one-based flattened
    !! indices and an out-of-range index returns zero. A finite triple in `parameters`
    !! and nonnegative derivative orders are required.
    pure subroutine derivative_order_point(self, parameters, order, dgc, elem, side)
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in), optional :: side(:) !! Trace per direction: -1 left, 0 default, +1 right.
        real(rk), intent(in), contiguous :: parameters(:)
            !! Parameter triple `[u,v,w]`.
        integer, intent(in) :: order(3)
            !! Nonnegative mixed-derivative orders `[du,dv,dw]`.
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
        else if (size(parameters) /= 3) then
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
    !! omitted directions reuse their caches. Flattened rows follow
    !! direction-1-fastest `ndgrid` ordering; no arguments reuse retained paired
    !! rows directly. Parameters and counts are local
    !! to the query; sampled metadata and geometry are unchanged. Missing,
    !! empty, or nonfinite directional parameters and nonpositive resolutions
    !! produce an empty result and a recoverable diagnostic.
    pure subroutine derivative_batch(self, counts, u, v, w, dtgc, tgc, side)
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in), optional :: side(:)
        integer, intent(in), optional :: counts(3)
            !! Optional positive uniform-grid sizes in directions 1--3.
        real(rk), intent(in), contiguous, optional :: u(:), v(:), w(:)
            !! Optional directional parameter vectors.
        real(rk), allocatable, intent(out) :: dtgc(:, :, :)
            !! Parametric gradients `[ng_total,nc_total,3]`, ordered as \((u,v,w)\).
        real(rk), allocatable, intent(out), optional :: tgc(:, :)
            !! Optional basis matrix `[ng_total,nc_total]`.
        call query_basis_grid(self, "derivative", counts, u, v, w, side, tgc = tgc, dtgc = dtgc)
    end subroutine derivative_batch

    !> Evaluate the parametric basis gradient at one parameter triple.
    !! Optional `elem` selects and orders a local control subset. `parameters` must have
    !! at least three finite entries; later entries are ignored. Invalid state
    !! or parameters return empty requested arrays and a recoverable diagnostic.
    pure subroutine derivative_point(self, parameters, dtgc, tgc, elem, side)
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in), optional :: side(:)
        real(rk), intent(in), contiguous :: parameters(:)
            !! Parameter triple \([u,v,w]\).
        integer, intent(in), optional :: elem(:)
            !! Optional one-based flattened control indices.
        real(rk), allocatable, intent(out) :: dtgc(:, :)
            !! Selected parametric gradients `[nselected,3]`.
        real(rk), allocatable, intent(out), optional :: tgc(:)
            !! Optional selected basis values `[nselected]`.
        call query_basis_point(self, "derivative", parameters, elem, side, tgc = tgc, dtgc = dtgc)
    end subroutine derivative_point

    !> Evaluate complete parametric basis Hessians on a tensor-product grid.
    !!
    !! Let `ncp=product(nc)`. The packed output has shape
    !! `[ng_total,3*ncp,3]`, with
    !! `d2Tgc(g,(a-1)*ncp+A,b)` equal to
    !! \(\partial^2R_A/(\partial\xi_a\partial\xi_b)\). Pure and mixed
    !! derivatives are all available, with symmetry represented explicitly.
    !! Parameter selection and validation are the same as for the vector
    !! [[nurbs_volume:derivative]] overload. Sample caches remain unchanged.
    pure subroutine derivative2_batch(self, counts, u, v, w, d2tgc, dtgc, tgc, side)
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in), optional :: side(:)
        integer, intent(in), optional :: counts(3)
        real(rk), intent(in), contiguous, optional :: u(:), v(:), w(:)
        real(rk), allocatable, intent(out) :: d2tgc(:, :, :)
            !! Packed Hessians `[ng_total,3*nc_total,3]`.
        real(rk), allocatable, intent(out), optional :: dtgc(:, :, :)
            !! Optional first derivatives `[ng_total,nc_total,3]`.
        real(rk), allocatable, intent(out), optional :: tgc(:, :)
            !! Optional basis matrix `[ng_total,nc_total]`.
        call query_basis_grid(self, "derivative2", counts, u, v, w, side, tgc = tgc, dtgc = dtgc, &
            d2tgc = d2tgc)
    end subroutine derivative2_batch

    !> Evaluate a complete parametric basis Hessian at one parameter triple.
    !!
    !! For `ncp=product(nc)`, `d2Tgc((a-1)*ncp+A,b)` stores
    !! \(\partial^2R_A/(\partial\xi_a\partial\xi_b)\). The output shape is
    !! `[3*ncp,3]`; all mixed entries are populated. With `elem`, replace
    !! `ncp` by `size(elem)` and `A` by the position in that list. Rational
    !! normalization always includes the full active support. `parameters` must have
    !! at least three finite entries; later entries are ignored. Invalid state
    !! or parameters return empty requested arrays and a recoverable diagnostic.
    pure subroutine derivative2_point(self, parameters, d2tgc, dtgc, tgc, elem, side)
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in), optional :: side(:)
        real(rk), intent(in), contiguous :: parameters(:)
            !! Parameter triple \([u,v,w]\).
        real(rk), allocatable, intent(out) :: d2tgc(:, :)
            !! Packed Hessian `[3*nselected,3]`, in selected control order.
        real(rk), allocatable, intent(out), optional :: dtgc(:, :)
            !! Optional selected first derivatives `[nselected,3]`.
        real(rk), allocatable, intent(out), optional :: tgc(:)
            !! Optional selected basis values `[nselected]`.
        integer, intent(in), optional :: elem(:)
            !! Optional global control IDs; preserves order/repeats and zeros invalid or inactive IDs.
        call query_basis_point(self, "derivative2", parameters, elem, side, tgc = tgc, dtgc = dtgc, &
            d2tgc = d2tgc)
    end subroutine derivative2_point

    !> Evaluate the dense volume basis on a tensor-product parameter grid.
    !! Explicit directional vectors take precedence over resolutions; every
    !! in-domain output row sums to one. No arguments reuse retained paired
    !! rows; omitted directions in a requested grid reuse sampled vectors. Parameters and counts are local to the query;
    !! sample
    !! caches remain unchanged. Invalid or unavailable directional parameters
    !! produce an empty result and a recoverable diagnostic.
    pure subroutine basis_batch(self, counts, u, v, w, tgc, side)
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in), optional :: side(:)
        integer, intent(in), optional :: counts(3)
            !! Optional positive uniform-grid sizes in directions 1--3.
        real(rk), intent(in), contiguous, optional :: u(:), v(:), w(:)
            !! Optional directional parameter vectors.
        real(rk), allocatable, intent(out) :: tgc(:, :)
            !! Basis matrix `[ng_total,nc_total]`.
        call query_basis_grid(self, "basis", counts, u, v, w, side, tgc = tgc)
    end subroutine basis_batch

    !> Evaluate the requested basis values, gradients, and Hessians on a grid.
    pure subroutine query_basis_grid(self, location, counts, xt1, xt2, xt3, side, tgc, dtgc, d2tgc)
        class(nurbs_volume), intent(inout) :: self
        character(*), intent(in) :: location
        integer, intent(in), optional :: counts(3)
        real(rk), intent(in), contiguous, optional :: xt1(:), xt2(:), xt3(:)
        integer, intent(in), optional :: side(:)
        real(rk), allocatable, intent(out), optional :: tgc(:, :), dtgc(:, :, :), d2tgc(:, :, :)
        real(rk), allocatable :: xt(:, :)
        integer :: ng(3)
        logical :: valid

        call prepare_query_grid(self, location, xt, ng, valid, counts, xt1, xt2, xt3, side = side)
        if (.not. valid) then
            if (present(d2tgc)) allocate(d2tgc(0, 0, 0))
            if (present(tgc)) allocate(tgc(0, 0))
            if (present(dtgc)) allocate(dtgc(0, 0, 0))
            return
        end if

        if (self%is_rational()) then
            call compute_basis_data(xt, self%knots_u, self%knots_v, self%knots_w, self%polynomial_degree, &
                self%control_counts, tgc = tgc, dtgc = dtgc, d2tgc = d2tgc, ng = ng, wrap_parameters = &
                self%wrap_parameters, wc = self%weights, side = side)
        else
            call compute_basis_data(xt, self%knots_u, self%knots_v, self%knots_w, self%polynomial_degree, &
                self%control_counts, tgc = tgc, dtgc = dtgc, d2tgc = d2tgc, ng = ng, wrap_parameters = &
                self%wrap_parameters, side = side)
        end if
    end subroutine query_basis_grid

    !> Evaluate the volume basis at one parameter triple.
    !! Optional `elem` selects and orders a local control subset. `parameters` must have
    !! at least three finite entries; later entries are ignored. Invalid state
    !! or parameters return empty requested arrays and a recoverable diagnostic.
    pure subroutine basis_point(self, parameters, tgc, elem, side)
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in), optional :: side(:)
        real(rk), intent(in), contiguous :: parameters(:)
            !! Parameter triple \([u,v,w]\).
        integer, intent(in), optional :: elem(:)
            !! Optional one-based flattened control indices.
        real(rk), allocatable, intent(out) :: tgc(:)
            !! Dense or selected basis vector.
        call query_basis_point(self, "basis", parameters, elem, side, tgc = tgc)
    end subroutine basis_point

    !> Evaluate the requested basis values, gradients, and Hessians at one point.
    pure subroutine query_basis_point(self, location, xt, elem, side, tgc, dtgc, d2tgc)
        class(nurbs_volume), intent(inout) :: self
        character(*), intent(in) :: location
        real(rk), intent(in) :: xt(:)
        integer, intent(in), optional :: elem(:)
        integer, intent(in), optional :: side(:)
        real(rk), allocatable, intent(out), optional :: tgc(:), dtgc(:, :), d2tgc(:, :)
        logical :: valid

        call check_query_point(self, xt, location, valid, side = side)
        if (.not. valid) then
            if (present(d2tgc)) allocate(d2tgc(0, 0))
            if (present(tgc)) allocate(tgc(0))
            if (present(dtgc)) allocate(dtgc(0, 0))
            return
        end if

        if (self%is_rational()) then
            call compute_basis_data(xt, self%knots_u, self%knots_v, self%knots_w, self%polynomial_degree, &
                self%control_counts, tgc = tgc, dtgc = dtgc, d2tgc = d2tgc, elem = elem, wrap_parameters = &
                self%wrap_parameters, wc = self%weights, side = side)
        else
            call compute_basis_data(xt, self%knots_u, self%knots_v, self%knots_w, self%polynomial_degree, &
                self%control_counts, tgc = tgc, dtgc = dtgc, d2tgc = d2tgc, elem = elem, wrap_parameters = &
                self%wrap_parameters, side = side)
        end if
    end subroutine query_basis_point

    !> Insert knots in one tensor direction without changing the volume.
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
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in) :: direction
            !! Refined parameter direction, 1, 2, or 3.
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
        integer :: retained(2)

        if (.not. self%err%ok) return
        call check_refinement_source(self%is_valid(), direction, 3, "insert_knots", self%err)
        if (.not. self%err%ok) return
        call refine_control_net(self%knots(direction), self%degree(direction), self%controls, self%weights, &
            self%control_counts, direction, updated_knots, xc, wc, self%err, coordinate_map, scalar_map, &
            xth = knots, r = multiplicity)
        if (.not. self%err%ok .or. .not. allocated(xc)) return
        retained = pack([1, 2, 3], [1, 2, 3] /= direction)
        call set_direction(self, direction, updated_knots, self%knots(retained(1)), self%knots(retained(2)), xc, wc, &
            [self%polynomial_degree], [self%wrap_parameters])
    end subroutine insert_knots

    !> Raise the degree in one tensor direction while preserving active-domain geometry.
    !! Optional `scalar_map` and `coordinate_map` are the full scalar and coordinate-expanded maps
    !! from old to elevated Euclidean flattened control values after fixing the
    !! output weights. For rational data they depend on the old and new weights
    !! and are not homogeneous elevation operators.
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
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in) :: direction
            !! Elevated parameter direction, 1, 2, or 3.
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
        class(nurbs_volume), intent(inout) :: self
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
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in) :: dir
        integer, intent(in) :: degree_steps
        real(rk), allocatable, optional, intent(out) :: coordinate_map(:, :), scalar_map(:, :)
        integer, optional, intent(in) :: divisions
        real(rk), allocatable :: knots(:), xc(:, :), wc(:)
        integer :: degree(3)
        integer :: retained(2)

        if (.not. self%err%ok) return
        call check_refinement_source(self%is_valid(), dir, 3, trim(merge("refine        ", "elevate_degree", &
            present(divisions))), self%err)
        if (.not. self%err%ok) return
        call refine_control_net(self%knots(dir), self%degree(dir), self%controls, self%weights, self%control_counts, &
            dir, knots, xc, wc, self%err, coordinate_map, scalar_map, &
            t = degree_steps, divisions = divisions)
        if (.not. self%err%ok .or. .not. allocated(xc)) return
        degree = self%polynomial_degree
        degree(dir) = degree(dir) + degree_steps
        retained = pack([1, 2, 3], [1, 2, 3] /= dir)
        call set_direction(self, dir, knots, self%knots(retained(1)), self%knots(retained(2)), xc, wc, degree, &
            [self%wrap_parameters])
    end subroutine refine_direction

    !> Reduce degree under one Euclidean error budget for the complete call.
    !! Each candidate is compared with the call-entry geometry. Return the longest
    !! accepted prefix in reduced; over-budget proposals are normal rejections.
    !! Commit once, clearing derived caches only when at least one step succeeds.
    pure subroutine reduce_degree(self, direction, degree_steps, tolerance, reduced, error_bound, diagnostic)
        class(nurbs_volume), intent(inout) :: self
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
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in) :: dir
        integer, intent(in) :: t
        real(rk), intent(in) :: tol
        integer, optional, intent(out) :: reduced
        real(rk), optional, intent(out) :: error_bound
        type(debug), optional, intent(out) :: notice
        real(rk), allocatable :: knots(:), controls(:, :)
        real(rk) :: bound
        integer :: accepted, weight_exponent
        integer :: nc(3), degree(3)
        real(rk), allocatable :: xc(:, :), wc(:)
        integer :: retained(2), d

        if (present(reduced)) reduced = 0
        if (present(error_bound)) error_bound = 0.0_rk
        if (.not. self%err%ok) return
        call check_refinement_source(self%is_valid(), dir, 3, "reduce_degree", self%err)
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
        retained = pack([1, 2, 3], [1, 2, 3] /= dir)
        call set_direction(self, dir, knots, self%knots(retained(1)), self%knots(retained(2)), xc, wc, degree, &
            [(self%parameter_wrapping(d), d = 1, 3)])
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
        class(nurbs_volume), intent(in) :: self
        logical :: r

        r = .false.
        if (.not. self%err%ok) return
        r = self%rational .and. allocated(self%weights)
    end function is_rational

    !> Report modulo parameter mapping in one volume direction.
    !! Invalid directions or an active diagnostic return `.false.`.
    pure elemental function parameter_wrapping(self, direction) result(wrap_parameters)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: direction
        logical :: wrap_parameters

        wrap_parameters = .false.
        if (.not. self%err%ok .or. direction < 1 .or. direction > 3) return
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
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: direction
        character(len = 8) :: topology

        topology = "invalid"
        if (.not. self%is_valid() .or. direction < 1 .or. direction > 3) return

        topology = "bounded"
        if (periodic_axis(self, direction)) topology = "periodic"
    end function parameter_topology

    !> The caller has already checked the complete patch and direction.
    pure logical function periodic_axis(self, dir) result(periodic)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: dir

        select case (dir)
        case (1)
            periodic = periodic_topology(self%knots_u, self%polynomial_degree(dir), self%controls, self%weights, &
                self%control_counts, dir)
        case (2)
            periodic = periodic_topology(self%knots_v, self%polynomial_degree(dir), self%controls, self%weights, &
                self%control_counts, dir)
        case (3)
            periodic = periodic_topology(self%knots_w, self%polynomial_degree(dir), self%controls, self%weights, &
                self%control_counts, dir)
        case default
            periodic = .false.
        end select
    end function periodic_axis

    !> Construct an axis-aligned hexahedral tensor-product volume.
    !!
    !! The control net is uniformly distributed on
    !! `[0,L(1)] x [0,L(2)] x [0,L(3)]`; direction 1 varies fastest. Generated
    !! knot vectors follow the standard `define(degree=...,counts=...,points=...)` policy.
    !!
    pure subroutine box(self, lengths, counts, weights, frame)
        class(nurbs_volume), intent(inout) :: self
            !! Volume replaced by the generated hexahedron.
        real(rk), intent(in), contiguous :: lengths(:)
            !! Finite side lengths `[Lx,Ly,Lz]`.
        integer, intent(in), contiguous :: counts(:)
            !! Directional control counts `[nu,nv,nw]`, all greater than one.
        real(rk), intent(in), contiguous, optional :: weights(:)
            !! Optional finite positive weights `[product(counts)]`.

        real(rk), allocatable :: xc(:, :)
        type(coordinate_frame), optional, intent(in) :: frame
            !! Express the defining coordinates in this frame. Defaults to World.

        if (.not. self%err%ok) return

        xc = box_controls(lengths, counts)
        if (present(frame)) call place_frame_controls(xc, frame, self%err)
        call self%define(counts = counts, points = xc, weights = weights)
    end subroutine box

    !> Parameterize rows by three coordinates and cache the mapped volume.
    !!
    !! Columns 1--3 of `points` are independently mapped from their data ranges
    !! to the three active knot intervals. For direction \(d\),
    !!
    !! \[
    !! \xi_{id}=\xi_{a,d}
    !! +\frac{X_{id}-X_{\min,d}}{X_{\max,d}-X_{\min,d}}
    !!  (\xi_{b,d}-\xi_{a,d}).
    !! \]
    !!
    !! Remaining columns do not affect the parameterization. The routine
    !! atomically replaces the flattened parameter-point pairs
    !! \(((\xi_{i1},\xi_{i2},\xi_{i3}),\mathbf V(\boldsymbol\xi_i))\) and
    !! stores their count as `ng=[size(points,1),1,1]`. Because arbitrary input rows
    !! need not form a Cartesian product, directional parameter vectors are
    !! cleared. When `cells` is absent, sampled visualization connectivity is
    !! reset to an empty hexahedral topology.
    pure subroutine to_nurbs(self, points, cells)
        class(nurbs_volume), intent(inout) :: self
            !! Initialized volume whose sampled geometry cache is replaced.
        real(rk), intent(in), contiguous :: points(:, :)
            !! Ordering data `[npoint,ncolumn]`; columns 1--3 need nonzero ranges.
        integer, intent(in), contiguous, optional :: cells(:, :)
            !! One-based line, quadrilateral or hexahedral cells for the supplied point rows.
        real(rk), allocatable :: xt(:, :), xg_new(:, :), axis(:), knot(:)
        real(rk) :: lo, hi
        integer :: d

        if (.not. self%err%ok) return

        if (.not. allocated(self%controls)) then
            call missing_controls(self%err, "to_nurbs")
            return
        end if
        if (.not. allocated(self%knots_u) .or. .not. allocated(self%knots_v) .or. .not. allocated(self%knots_w)) then
            call missing_knots(self%err, "to_nurbs")
            return
        end if
        if (size(points, 1) < 1 .or. size(points, 2) < 3) then
            call mapping_dimension_error(self%err)
            return
        end if
        call check_mapped_cells(self%err, cells, size(points, 1), 8)
        if (.not. self%err%ok) return

        allocate(xt(size(points, 1), 3))
        do d = 1, 3
            lo = minval(points(:, d))
            hi = maxval(points(:, d))
            if (hi <= lo) then
                call mapping_extent_error(self%err)
                return
            end if
            knot = self%knots(d)
            call map_parameter_values(points(:, d), lo, hi, knot_start(knot, self%control_counts(d), &
                self%polynomial_degree(d)), knot_end(knot, self%control_counts(d), self%polynomial_degree(d)), axis, &
                self%err)
            if (.not. self%err%ok) return
            xt(:, d) = axis
        end do
        xg_new = self%evaluate(xt)
        if (size(xg_new, 1) /= size(points, 1) .or. .not. all(ieee_is_finite(xg_new))) then
            call mapping_range_error(self%err)
            return
        end if
        call move_alloc(xt, self%parameter_grid)
        call move_alloc(xg_new, self%sample_points)
        self%sample_bound = -1.0_rk
        self%sample_counts = [size(points, 1), 1, 1]
        if (allocated(self%parameters_u)) deallocate(self%parameters_u)
        if (allocated(self%parameters_v)) deallocate(self%parameters_v)
        if (allocated(self%parameters_w)) deallocate(self%parameters_w)

        if (allocated(self%mapped_cells)) deallocate(self%mapped_cells)
        if (present(cells)) self%mapped_cells = cells
    end subroutine to_nurbs

    pure subroutine forward_lattice_issue(issue, error, diagnostic)
        type(debug), intent(in) :: issue
        character(:), allocatable, intent(out) :: error
        type(debug), optional, intent(out) :: diagnostic
        error = trim(issue%get_message())
        if (present(diagnostic)) diagnostic = issue
    end subroutine forward_lattice_issue

    pure subroutine lattice_error(location, code, message, suggestion, error, diagnostic)
        character(*), intent(in) :: location, message, suggestion
        integer, intent(in) :: code
        character(:), allocatable, intent(out) :: error
        type(debug), optional, intent(out) :: diagnostic
        type(debug) :: issue

        call issue%set(code = code, category = "geometry", location = location, message = message, &
            suggestion = suggestion, severity = debug_error)
        call forward_lattice_issue(issue, error, diagnostic)
    end subroutine lattice_error

    !> Bind physical control coordinates to an initially affine box. Rows with
    !! movable=.false. retain their coordinates exactly. A flat axis binds at
    !! its midpoint. Set spatial=.true. to fill missing world coordinates with
    !! zeros and return XYZ. Otherwise retain the original coordinate dimension.
    !! An optional frame orients the box enclosing the world XYZ controls.
    pure subroutine fit_lattice(self, points, error, nc, movable, frame, spatial, diagnostic)
        use forcad_core_diagnostics, only: invalid_embedding, invalid_frame
        type(debug), optional, intent(out) :: diagnostic
        character(*), parameter :: op = "fit_lattice"
        class(nurbs_control_lattice), intent(inout) :: self
        real(rk), intent(in) :: points(:, :)
        character(:), allocatable, intent(out) :: error
        integer, optional, intent(in) :: nc(3)
        logical, optional, intent(in) :: movable(:)
        type(coordinate_frame), optional, intent(in) :: frame
        logical, optional, intent(in) :: spatial
        type(nurbs_volume) :: box
        type(coordinate_frame) :: placement
        integer :: counts(3), degree(3), d, i, j, stride, n, dimension, ncp
        integer, allocatable :: ids(:)
        real(rk) :: lo(3), hi(3), width(3), pad, roundoff(3), separation(3), span(3)
        real(rk), allocatable :: source(:, :), local(:, :), xyz(:, :), parameters(:, :), axis(:), knots(:), rest(:, &
            :), coord(:)

        n = size(points, 1)
        dimension = size(points, 2)
        if (dimension > 3) then
            call lattice_error(op, 1040, "The lattice accepts at most three physical coordinates.", &
                "Provide one, two or three columns of control coordinates.", error, diagnostic)
            return
        end if
        if (present(movable)) then
            if (size(movable) /= n) then
                call lattice_error(op, 1041, "The movable mask does not match the source controls.", &
                    "Supply one movable flag per source control.", error, diagnostic)
                return
            end if
            if (.not. any(movable)) then
                call lattice_error(op, 1042, "No controls are movable.", &
                    "Select at least one source control to deform.", error, diagnostic)
                return
            end if
        end if
        counts = 3
        if (present(nc)) counts = nc
        if (any(counts < 2)) then
            call lattice_error(op, 1043, "A lattice direction has fewer than two controls.", &
                "Supply at least two controls along each of U, V and W.", error, diagnostic)
            return
        end if
        call check_tensor_count(counts, ncp, box%err)
        if (box%err%ok) call check_coordinates(points, op, box%err)
        if (.not. box%err%ok) then
            call forward_lattice_issue(box%err, error, diagnostic)
            return
        end if
        if (present(spatial)) then
            if (spatial) dimension = 3
        end if
        if (present(frame)) then
            if (dimension /= 3) then
                call invalid_embedding(box%err, op)
                call forward_lattice_issue(box%err, error, diagnostic)
                return
            end if
            if (.not. frame%is_valid()) then
                call invalid_frame(box%err, op)
                call forward_lattice_issue(box%err, error, diagnostic)
                return
            end if
        end if
        if (present(movable)) then
            ids = pack([(i, i = 1, n)], movable)
        else
            ids = [(i, i = 1, n)]
        end if
        allocate(source(n, dimension), source = 0.0_rk)
        source(:, :size(points, 2)) = points
        roundoff = 0.0_rk
        if (present(frame)) then
            placement = frame
            ! Use a nearby origin for bounds and binding, even when the working frame is remote.
            placement%origin = source(ids(1), :)
            span = 0.0_rk
            allocate(local(size(ids), 3))
            do i = 1, size(ids)
                separation = source(ids(i), :) - placement%origin
                local(i, :) = placement%vector_to_local(separation)
                span = max(span, abs(separation))
            end do
            roundoff = matmul(span * epsilon(1.0_rk), abs(placement%axes))
        else
            local = source(ids, :)
        end if
        lo = 0.0_rk
        hi = 0.0_rk
        do d = 1, dimension
            lo(d) = minval(local(:, d))
            hi(d) = maxval(local(:, d))
        end do
        width = hi - lo
        if (.not. all(ieee_is_finite(width))) then
            call bounds_error(error, diagnostic)
            return
        end if
        pad = maxval(width) * 0.125_rk
        if (pad == 0.0_rk) pad = 1.0_rk
        allocate(parameters(size(ids), 3))
        do d = 1, 3
            if (width(d) <= 4 * roundoff(d)) then
                pad = max(pad, spacing(lo(d)))
                lo(d) = lo(d) - pad
                hi(d) = hi(d) + pad
                width(d) = hi(d) - lo(d)
                parameters(:, d) = 0.5_rk
            else
                call map_parameter_values(local(:, d), lo(d), hi(d), 0.0_rk, 1.0_rk, axis, box%err)
                if (.not. box%err%ok) then
                    call forward_lattice_issue(box%err, error, diagnostic)
                    return
                end if
                parameters(:, d) = axis
            end if
        end do
        if (.not. all(ieee_is_finite(width)) .or. any(width <= 0.0_rk)) then
            call bounds_error(error, diagnostic)
            return
        end if
        degree = min(2, counts - 1)
        ! The Greville coordinates below replace every element of this temporary net.
        allocate(xyz(ncp, 3), source = 0.0_rk)
        call box%define(degree = degree, counts = counts, points = xyz)
        if (.not. box%err%ok) then
            call forward_lattice_issue(box%err, error, diagnostic)
            return
        end if
        stride = 1
        do d = 1, 3
            knots = box%knots(d)
            coord = [(sum(knots(i + 1:i + degree(d))) / degree(d), i = 1, counts(d))]
            do j = 1, size(xyz, 1)
                i = 1 + mod((j - 1) / stride, counts(d))
                xyz(j, d) = lo(d) + width(d) * coord(i)
            end do
            stride = stride * counts(d)
        end do
        if (present(frame)) call place_frame_controls(xyz, placement, box%err)
        call box%set_control_points(xyz)
        if (.not. box%err%ok) then
            call forward_lattice_issue(box%err, error, diagnostic)
            return
        end if
        rest = box%evaluate(parameters)
        if (any(shape(rest) /= [size(ids), 3]) .or. .not. all(ieee_is_finite(rest))) then
            call bounds_error(error, diagnostic)
            return
        end if
        self%volume = box
        if (present(frame)) placement%origin = frame%origin
        self%fit_frame = placement
        call move_alloc(source, self%source)
        call move_alloc(parameters, self%parameters)
        call move_alloc(rest, self%rest)
        call move_alloc(ids, self%indices)
        error = ""

    contains

        pure subroutine bounds_error(error, diagnostic)
            character(:), allocatable, intent(out) :: error
            type(debug), optional, intent(out) :: diagnostic
            call lattice_error(op, 1045, "The lattice bounds exceed the coordinate range.", &
                "Reduce the coordinate span or move the source closer to the origin.", error, diagnostic)
        end subroutine bounds_error
    end subroutine fit_lattice

    !> Return the working frame captured at the last successful fit, or World.
    pure function lattice_frame(self) result(frame)
        class(nurbs_control_lattice), intent(in) :: self
        type(coordinate_frame) :: frame

        frame = self%fit_frame
    end function lattice_frame

    !> Query a one-based handle in World or a supplied frame. Invalid queries return size zero.
    pure function handle_position(self, id, frame) result(position)
        class(nurbs_control_lattice), intent(in) :: self
        integer, intent(in) :: id
        type(coordinate_frame), optional, intent(in) :: frame
        real(rk), allocatable :: position(:)

        position = self%volume%control_points(id)
        if (size(position) == 3) then
            if (.not. present(frame)) return
            if (frame%is_valid()) then
                position = frame%point_to_local(position)
                if (all(ieee_is_finite(position))) return
            end if
        end if
        deallocate(position)
        allocate(position(0))
    end function handle_position

    !> Move one handle or its U, V or W row, optionally setting its weight.
    !! Position is a point, offset is a vector, both in World unless a frame
    !! is supplied. For a row, position targets the selected handle and the
    !! other row members receive the same displacement. Validate the entire
    !! edit before writing any coordinates or weights.
    pure subroutine edit_handle(self, id, error, row, position, offset, weight, frame, diagnostic)
        use forcad_core_controls, only: valid_weight
        use forcad_core_diagnostics, only: invalid_frame, invalid_weight
        type(debug), optional, intent(out) :: diagnostic
        type(debug) :: issue
        character(*), parameter :: op = "edit_handle"
        class(nurbs_control_lattice), intent(inout) :: self
        integer, intent(in) :: id
        character(:), allocatable, intent(out) :: error
        integer, optional, intent(in) :: row
        real(rk), optional, intent(in) :: position(:), offset(:), weight
        type(coordinate_frame), optional, intent(in) :: frame
        type(coordinate_frame) :: coordinates
        logical :: ok, changed, weight_changed
        real(rk), parameter :: zero(3) = 0.0_rk
        real(rk), allocatable :: trial(:, :)
        real(rk) :: delta(3), target(3), current(3)
        integer :: axis, first, last, stride, i, selected

        if (.not. self%volume%err%ok) then
            call forward_lattice_issue(self%volume%err, error, diagnostic)
            return
        end if
        if (.not. allocated(self%volume%controls)) then
            call unbound_lattice(op, error, diagnostic)
            return
        end if
        if (id < 1 .or. id > size(self%volume%controls, 1) .or. size(self%volume%controls, 2) /= 3) then
            call lattice_error(op, 1046, "The selected XYZ lattice handle is unavailable.", &
                "Select a handle in the current XYZ lattice, starting at index 1.", error, diagnostic)
            return
        end if
        current = self%volume%controls(id, :)
        axis = 0
        if (present(row)) axis = row
        if (axis < 0 .or. axis > 3) then
            call invalid_knot_direction(issue, op)
            call forward_lattice_issue(issue, error, diagnostic)
            return
        end if
        first = id
        last = id
        stride = 1
        if (axis > 0) then
            stride = product(self%volume%control_counts(:axis - 1))
            first = id - mod((id - 1) / stride, self%volume%control_counts(axis)) * stride
            last = first + (self%volume%control_counts(axis) - 1) * stride
        end if
        if ((present(position) .and. present(offset)) .or. .not. (present(position) .or. present(offset) .or. &
            present(weight))) then
            call lattice_error(op, 1047, "The handle edit is missing a value or combines a position and offset.", &
                "Provide a position or an offset, a weight, or a weight with one coordinate edit.", error, diagnostic)
            return
        end if
        if (present(frame)) then
            if (.not. frame%is_valid()) then
                call invalid_frame(issue, op)
                call forward_lattice_issue(issue, error, diagnostic)
                return
            end if
            coordinates = frame
        end if
        changed = .false.
        if (present(weight)) then
            if (.not. valid_weight(weight)) then
                call invalid_weight(issue, op)
                call forward_lattice_issue(issue, error, diagnostic)
                return
            end if
        end if
        if (present(position) .or. present(offset)) then
            selected = 1 + (id - first) / stride
            if (present(position)) then
                call coordinates%resolve_edit(current, target, ok, position = position)
                delta = 0.0_rk
                if (first /= last) delta = target - current
            else
                call coordinates%resolve_edit(zero, delta, ok, offset = offset)
            end if
            if (.not. ok) then
                call lattice_error(op, 1048, "The handle coordinates cannot be resolved in this frame.", &
                    "Provide three finite coordinates within the representable range.", error, diagnostic)
                return
            end if
            trial = self%volume%controls(first:last:stride, :)
            do i = 1, size(trial, 1)
                if (present(position) .and. i == selected) then
                    trial(i, :) = target
                else if (any(delta /= 0.0_rk)) then
                    trial(i, :) = trial(i, :) + delta
                end if
            end do
            call check_coordinates(trial, op, issue)
            if (.not. issue%ok) then
                call forward_lattice_issue(issue, error, diagnostic)
                return
            end if
            changed = any(self%volume%controls(first:last:stride, :) /= trial)
            if (changed) self%volume%controls(first:last:stride, :) = trial
        end if
        if (present(weight)) then
            weight_changed = weight /= 1.0_rk
            if (allocated(self%volume%weights)) weight_changed = any(self%volume%weights(first:last:stride) /= weight)
            if (weight_changed) then
                if (.not. allocated(self%volume%weights)) allocate(self%volume%weights(size(self%volume%controls, 1)), &
                    source = 1.0_rk)
                self%volume%weights(first:last:stride) = weight
                self%volume%rational = nonuniform_weights(self%volume%weights, first)
                changed = .true.
            end if
        end if
        if (changed) call invalidate_samples(self%volume)
        error = ""
    end subroutine edit_handle

    pure subroutine unbound_lattice(location, error, diagnostic)
        character(*), intent(in) :: location
        character(:), allocatable, intent(out) :: error
        type(debug), optional, intent(out) :: diagnostic
        call lattice_error(location, 1049, "The control lattice has no source binding.", &
            "Fit the lattice to the source controls first.", error, diagnostic)
    end subroutine unbound_lattice

    ! Sample just the requested binding rows. The private binding is already finite.
    pure subroutine sample_lattice_positions(self, moved, error, diagnostic, rows)
        class(nurbs_control_lattice), intent(in) :: self
        real(rk), allocatable, intent(out) :: moved(:, :)
        character(:), allocatable, intent(out) :: error
        type(debug), optional, intent(out) :: diagnostic
        integer, optional, intent(in) :: rows(:)
        real(rk), allocatable :: parameters(:, :), axis(:)
        real(rk) :: a, b
        integer :: d, n
        type(debug) :: status
        character(*), parameter :: op = "evaluate_lattice"

        if (.not. self%volume%err%ok) then
            call forward_lattice_issue(self%volume%err, error, diagnostic)
            return
        end if
        if (.not. self%volume%is_valid()) then
            call lattice_error(op, 1050, "The lattice volume is invalid.", &
                "Fit a new lattice or restore the last valid volume.", error, diagnostic)
            return
        end if
        n = size(self%indices)
        if (present(rows)) then
            n = size(rows)
            parameters = self%parameters(rows, :)
        end if
        do d = 1, 3
            a = self%volume%knots(d, self%volume%degree(d) + 1)
            b = self%volume%knots(d, self%volume%control_count(d) + 1)
            if (a == 0.0_rk .and. b == 1.0_rk) cycle
            if (.not. allocated(parameters)) parameters = self%parameters
            call map_parameter_values(parameters(:, d), 0.0_rk, 1.0_rk, a, b, axis, status)
            if (.not. status%ok) then
                call forward_lattice_issue(status, error, diagnostic)
                return
            end if
            parameters(:, d) = axis
        end do
        if (allocated(parameters)) then
            call volume_geometry_derivative(self%volume, parameters, xg = moved)
        else
            call volume_geometry_derivative(self%volume, self%parameters, xg = moved)
        end if
        if (any(shape(moved) /= [n, 3]) .or. .not. all(ieee_is_finite(moved))) then
            call lattice_error(op, 1051, "The lattice did not return finite XYZ positions.", &
                "Check the volume dimension and reduce the handle displacement or weight range.", error, diagnostic)
            return
        end if
        error = ""
    end subroutine sample_lattice_positions

    !> Keep the fitted lattice and start the next deformation at the accepted positions.
    pure subroutine rebase_lattice(self, points, error, diagnostic)
        class(nurbs_control_lattice), intent(inout) :: self
        real(rk), intent(in) :: points(:, :)
        character(:), allocatable, intent(out) :: error
        type(debug), optional, intent(out) :: diagnostic
        type(debug) :: issue
        real(rk), allocatable :: rest(:, :)
        if (.not. allocated(self%source)) then
            call unbound_lattice("rebase_lattice", error, diagnostic)
            return
        end if
        if (any(shape(points) /= shape(self%source))) then
            call lattice_error("rebase_lattice", 1052, "The accepted controls do not match the fitted lattice.", &
                "Provide the original control count and coordinate dimension, or fit again.", error, diagnostic)
            return
        end if
        call check_coordinates(points, "rebase_lattice", issue)
        if (.not. issue%ok) then
            call forward_lattice_issue(issue, error, diagnostic)
            return
        end if
        call sample_lattice_positions(self, rest, error, diagnostic)
        if (len(error) > 0) return
        self%source = points
        call move_alloc(rest, self%rest)
    end subroutine rebase_lattice

    !> Evaluate the edited lattice at the original binding. Repeated previews
    !! always use the source geometry and never accumulate displacements.
    pure subroutine evaluate_lattice(self, points, error, pinned, diagnostic)
        class(nurbs_control_lattice), intent(in) :: self
        real(rk), allocatable, intent(out) :: points(:, :)
        character(:), allocatable, intent(out) :: error
        logical, optional, intent(in) :: pinned(:)
        type(debug), optional, intent(out) :: diagnostic
        real(rk), allocatable :: moved(:, :)
        integer, allocatable :: rows(:)
        integer :: i, j, k, d, n
        character(*), parameter :: op = "evaluate_lattice"

        if (.not. allocated(self%source)) then
            call unbound_lattice(op, error, diagnostic)
            return
        end if
        n = size(self%indices)
        if (present(pinned)) then
            if (size(pinned) /= size(self%source, 1)) then
                call lattice_error(op, 1053, "The pin mask does not match the fitted controls.", &
                    "Supply one pin flag per original control point.", error, diagnostic)
                return
            end if
            if (any(pinned)) rows = pack([(i, i = 1, n)], .not. pinned(self%indices))
        end if
        call sample_lattice_positions(self, moved, error, diagnostic, rows)
        if (len(error) > 0) return
        points = self%source
        do d = 1, size(points, 2)
            do i = 1, size(moved, 1)
                j = i
                if (allocated(rows)) j = rows(i)
                k = self%indices(j)
                points(k, d) = points(k, d) + (moved(i, d) - self%rest(j, d))
                if (.not. ieee_is_finite(points(k, d))) then
                    call lattice_error(op, 1054, "A deformed control exceeds the coordinate range.", &
                        "Reduce the lattice displacement or move the source closer to the origin.", error, diagnostic)
                    deallocate(points)
                    return
                end if
            end do
        end do
    end subroutine evaluate_lattice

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
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in) :: direction
            !! Modified parameter direction, 1 through 3.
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
        integer :: nc(3), weight_exponent
        integer :: retained(2)

        if (present(removed)) allocate(removed(size(multiplicity)), source = 0)
        if (present(error_bound)) error_bound = 0.0_rk
        if (.not. self%err%ok) return
        if (.not. self%is_valid()) then
            call invalid_spline(self%err, "remove_knots")
            return
        end if
        if (direction < 1 .or. direction > 3) then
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
        retained = pack([1, 2, 3], [1, 2, 3] /= direction)
        call set_direction(self, direction, updated_knots, self%knots(retained(1)), self%knots(retained(2)), xc, wc, &
            [self%polynomial_degree], [self%wrap_parameters])
        if (.not. self%err%ok) then
            if (present(error_bound)) error_bound = 0.0_rk
            return
        end if
        if (present(removed)) removed = counts
    end subroutine remove_knots

    !> Build IGA connectivity over all nonzero tensor-product knot spans.
    !!
    !! Each row contains \((p+1)(q+1)(r+1)\) flattened control indices in
    !! direction-1-fastest order. Knot multiplicities determine overlap
    !! between adjacent rows. For verified periodic directions, apply
    !! [[nurbs_volume:dof_map]] before assembling independent cyclic
    !! degrees of freedom.
    pure function elements(self) result(elemconn)
        class(nurbs_volume), intent(in) :: self
        integer, allocatable :: elemconn(:, :)

        if (.not. self%err%ok .or. .not. allocated(self%knots_u) .or. .not. allocated(self%knots_v) .or. &
            .not. allocated(self%knots_w)) then
            allocate(elemconn(0, 0))
        else
            elemconn = spline_connectivity(self%control_counts, self%polynomial_degree, self%knots_u, &
                knot2 = self%knots_v, knot3 = self%knots_w)
        end if
    end function elements

    !> Number of independent controls per axis, or zero for an invalid patch.
    pure function dof_shape(self) result(counts)
        class(nurbs_volume), intent(in) :: self
        integer :: counts(3)
        integer :: dir

        counts = 0
        if (.not. self%is_valid()) return
        counts = self%control_counts
        do dir = 1, 3
            if (periodic_axis(self, dir)) counts(dir) = self%control_counts(dir) - self%polynomial_degree(dir)
        end do
    end function dof_shape

    !> Map stored controls to independent cyclic IGA degrees of freedom.
    !!
    !! The returned one-based array follows direction-1-fastest storage.
    !! A bounded direction keeps every stored layer; a verified periodic
    !! degree-\(p_d\) direction identifies its final \(p_d\) layers with its
    !! first layers. Apply this map to [[nurbs_volume:elements]] connectivity.
    pure function dof_map(self) result(map)
        class(nurbs_volume), intent(in) :: self
        integer, allocatable :: map(:)
        integer :: independent_count(3)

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
            map(i + 1) = modulo(modulo(i, self%control_counts(1)), independent_count(1)) + 1 + modulo(modulo(i / &
                self%control_counts(1), self%control_counts(2)), independent_count(2)) * independent_count(1) + &
                modulo(i / (self%control_counts(1) * self%control_counts(2)), independent_count(3)) * &
                independent_count(1) * independent_count(2)
        end do
    end function dof_map

    !> Construct an exact rational annular extrusion.
    !!
    !! The first direction contains a three-arc exact circle, the second joins
    !! two circular boundaries linearly, and the third extrudes from
    !! `center(3)` to `center(3)+length`. The control net has shape `7 x 2 x 2`.
    !! Boundary radii are `abs(radius1)` and `abs(radius2)`. For a regular
    !! annular volume, use nonzero radius scales of the same sign and unequal
    !! magnitudes, and a nonzero length. Opposite radius signs make corresponding
    !! radial lines cross the axis. Zero length collapses the third direction.
    !!
    pure subroutine ring(self, center, radius1, radius2, length, frame)
        class(nurbs_volume), intent(inout) :: self
            !! Volume replaced by the annular extrusion.
        real(rk), intent(in), contiguous :: center(:)
            !! Base center; at least three finite components are required.
        real(rk), intent(in) :: radius1
            !! Finite signed scale of the first cylindrical boundary.
        real(rk), intent(in) :: radius2
            !! Finite signed scale of the second cylindrical boundary.
        real(rk), intent(in) :: length
            !! Finite signed extrusion length; use a nonzero value for a nondegenerate volume.
        real(rk), allocatable :: xc(:, :), wc(:), knot1(:), knot2(:), knot3(:)

        type(coordinate_frame), optional, intent(in) :: frame
            !! Express the defining coordinates in this frame. Defaults to World.

        if (.not. self%err%ok) return

        ! Define control points for ring
        allocate(xc(28, 3))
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

        xc(15, :) = [1.0_rk, 0.0_rk, length]
        xc(16, :) = [1.0_rk, sqrt(3.0_rk), length]
        xc(17, :) = [-0.5_rk, sqrt(3.0_rk) / 2.0_rk, length]
        xc(18, :) = [-2.0_rk, 0.0_rk, length]
        xc(19, :) = [-0.5_rk, -sqrt(3.0_rk) / 2.0_rk, length]
        xc(20, :) = [1.0_rk, -sqrt(3.0_rk), length]
        xc(21, :) = [1.0_rk, 0.0_rk, length]

        xc(15:21, 1:2) = xc(15:21, 1:2) * radius1

        xc(22, :) = [1.0_rk, 0.0_rk, length]
        xc(23, :) = [1.0_rk, sqrt(3.0_rk), length]
        xc(24, :) = [-0.5_rk, sqrt(3.0_rk) / 2.0_rk, length]
        xc(25, :) = [-2.0_rk, 0.0_rk, length]
        xc(26, :) = [-0.5_rk, -sqrt(3.0_rk) / 2.0_rk, length]
        xc(27, :) = [1.0_rk, -sqrt(3.0_rk), length]
        xc(28, :) = [1.0_rk, 0.0_rk, length]

        xc(22:28, 1:2) = xc(22:28, 1:2) * radius2

        ! Translate the control points
        do concurrent (integer :: i = 1:size(xc, 1), d = 1:size(xc, 2))
            xc(i, d) = center(d) + xc(i, d)
        end do

        ! Define weights for the control points
        wc = [1.0_rk, 0.5_rk, 1.0_rk, 0.5_rk, 1.0_rk, 0.5_rk, 1.0_rk, 1.0_rk, 0.5_rk, 1.0_rk, 0.5_rk, 1.0_rk, 0.5_rk, &
            1.0_rk, 1.0_rk, 0.5_rk, 1.0_rk, 0.5_rk, 1.0_rk, 0.5_rk, 1.0_rk, 1.0_rk, 0.5_rk, 1.0_rk, 0.5_rk, 1.0_rk, &
            0.5_rk, 1.0_rk]

        ! Define knot vector
        knot1 = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk / 3.0_rk, 1.0_rk / 3.0_rk, 2.0_rk / 3.0_rk, 2.0_rk / 3.0_rk, 1.0_rk, &
            1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot3 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        ! Set knot vector, control points, and weights
        if (present(frame)) call place_frame_controls(xc, frame, self%err)
        call self%define(knot1, knot2, knot3, xc, wc)
    end subroutine ring

    !> Construct an exact rational C-shaped annular extrusion.
    !!
    !! Two quadratic rational arcs span 240 degrees in direction 1, direction 2
    !! joins the circular boundaries, and direction 3 is a linear extrusion.
    !! The control net has shape `5 x 2 x 2`.
    !! For a regular C-shaped annular volume, use nonzero radius scales of the
    !! same sign and unequal magnitudes, together with a nonzero length. A common
    !! negative radius sign rotates the template by \(\pi\); opposite signs make
    !! radial lines cross the axis.
    !!
    pure subroutine c_shape(self, center, radius1, radius2, length, frame)
        class(nurbs_volume), intent(inout) :: self
            !! Volume replaced by the C-shaped extrusion.
        real(rk), intent(in), contiguous :: center(:)
            !! Base center; at least three finite components are required.
        real(rk), intent(in) :: radius1
            !! Finite signed scale of the first cylindrical boundary.
        real(rk), intent(in) :: radius2
            !! Finite signed scale of the second cylindrical boundary.
        real(rk), intent(in) :: length
            !! Finite signed extrusion length; use a nonzero value for a nondegenerate volume.
        real(rk), allocatable :: xc(:, :), wc(:), knot1(:), knot2(:), knot3(:)

        type(coordinate_frame), optional, intent(in) :: frame
            !! Express the defining coordinates in this frame. Defaults to World.

        if (.not. self%err%ok) return

        ! Define control points for C-shape
        allocate(xc(20, 3))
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

        xc(11, :) = [1.0_rk, 0.0_rk, length]
        xc(12, :) = [1.0_rk, sqrt(3.0_rk), length]
        xc(13, :) = [-0.5_rk, sqrt(3.0_rk) / 2.0_rk, length]
        xc(14, :) = [-2.0_rk, 0.0_rk, length]
        xc(15, :) = [-0.5_rk, -sqrt(3.0_rk) / 2.0_rk, length]

        xc(11:15, 1:2) = xc(11:15, 1:2) * radius1

        xc(16, :) = [1.0_rk, 0.0_rk, length]
        xc(17, :) = [1.0_rk, sqrt(3.0_rk), length]
        xc(18, :) = [-0.5_rk, sqrt(3.0_rk) / 2.0_rk, length]
        xc(19, :) = [-2.0_rk, 0.0_rk, length]
        xc(20, :) = [-0.5_rk, -sqrt(3.0_rk) / 2.0_rk, length]

        xc(16:20, 1:2) = xc(16:20, 1:2) * radius2

        ! Translate the control points
        do concurrent (integer :: i = 1:size(xc, 1), d = 1:size(xc, 2))
            xc(i, d) = center(d) + xc(i, d)
        end do

        ! Define weights for the control points
        wc = [1.0_rk, 0.5_rk, 1.0_rk, 0.5_rk, 1.0_rk, 1.0_rk, 0.5_rk, 1.0_rk, 0.5_rk, 1.0_rk, 1.0_rk, 0.5_rk, 1.0_rk, &
            0.5_rk, 1.0_rk, 1.0_rk, 0.5_rk, 1.0_rk, 0.5_rk, 1.0_rk]

        ! Define knot vector
        knot1 = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk / 2.0_rk, 1.0_rk / 2.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
        knot2 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
        knot3 = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

        ! Set knot vector, control points, and weights
        if (present(frame)) call place_frame_controls(xc, frame, self%err)
        call self%define(knot1, knot2, knot3, xc, wc)
    end subroutine c_shape

    !> Find the closest cached sample using a scale-safe Euclidean distance.
    !! Only min(query size,physical dimension) coordinates participate; extra
    !! returned coordinates are zero-padded. Ties retain the first sample.
    !! Missing caches, active diagnostics, empty queries or nonfinite participating
    !! coordinates return zero outputs and id=0. Sampling limits search accuracy.
    pure subroutine nearest_sample(self, point, position, parameters, id)
        class(nurbs_volume), intent(in) :: self
        real(rk), intent(in), contiguous :: point(:)
        real(rk), intent(out), optional :: position(size(point)), parameters(3)
        integer, intent(out), optional :: id
        integer :: selected, npoint, ncopy

        if (present(position)) position = 0.0_rk
        if (present(parameters)) parameters = 0.0_rk
        if (present(id)) id = 0
        if (.not. self%err%ok .or. .not. allocated(self%sample_points) .or. .not. allocated(self%parameter_grid)) return
        npoint = min(size(self%sample_points, 1), size(self%parameter_grid, 1))
        selected = nearest_sample_index(self%sample_points(:npoint, :), point)
        if (selected == 0) return
        if (present(id)) id = selected
        if (present(position)) then
            ncopy = min(size(point), size(self%sample_points, 2))
            position(:ncopy) = self%sample_points(selected, :ncopy)
        end if
        if (present(parameters)) parameters = self%parameter_grid(selected, 1:3)
    end subroutine nearest_sample

    !> Compute a bounded continuous nearest-point candidate without sampling caches.
    !! Span-aware seeds initialize a safeguarded Newton/Gauss-Newton search;
    !! a finite in-domain `initial_parameters` bypasses that search. Parameters are scaled
    !! internally to [0,1]. A successful result is a local stationary candidate,
    !! not a certificate of the global nearest point or a zero-distance inverse.
    !! At discontinuities, a left trace uses the representable parameter below
    !! the knot so `position` agrees with `evaluate(parameters)`.
    !! Invalid inputs return zero outputs; numerical or convergence failures
    !! retain a valid candidate when available. `max_iterations=0` retains the seed and
    !! reports code 1316. The optional `diagnostic` preserves `self%err`.
    pure subroutine closest_point(self, point, tolerance, max_iterations, parameters, position, initial_parameters, &
        diagnostic)
        class(nurbs_volume), intent(inout) :: self
        real(rk), intent(in), contiguous :: point(:)
            !! Finite query with at least every stored physical coordinate; extras are ignored.
        real(rk), intent(in) :: tolerance
            !! Finite nonnegative parameter tolerance.
        integer, intent(in) :: max_iterations
            !! Nonnegative iteration limit.
        real(rk), intent(out) :: parameters(3)
        real(rk), intent(out), optional :: position(:)
            !! Must match the stored physical dimension when present.
        real(rk), intent(in), optional :: initial_parameters(:)
            !! Optional finite three-entry initial parameter inside the literal active domain.
        type(debug), intent(out), optional :: diagnostic
        type(debug) :: status

        parameters = 0.0_rk
        if (present(position)) position = 0.0_rk
        if (present(diagnostic)) then
            call diagnostic%reset()
        else if (.not. self%err%ok) then
            return
        end if
        call status%reset()
        if (.not. allocated(self%controls) .or. .not. allocated(self%knots_u) .or. .not. allocated(self%knots_v) .or. &
            .not. allocated(self%knots_w)) then
            call invalid_spline(status, "closest_point")
        else
            call nearest_spline_point(self%controls, self%weights, self%control_counts, self%polynomial_degree, &
                self%knots_u, point, tolerance, max_iterations, parameters, position, status, knot2 = self%knots_v, &
                knot3 = self%knots_w, initial_xt = initial_parameters, wrap = self%wrap_parameters)
        end if
        if (present(diagnostic)) then
            diagnostic = status
        else
            self%err = status
        end if
    end subroutine closest_point

    !> Extract global control indices for one face of one IGA element.
    !!
    !! `elem` is a one-based row of current IGA connectivity, computed from
    !! the current knots without requiring sampling or a stored connectivity
    !! cache. Face numbers
    !! are 1 `w_min`, 2 `w_max`, 3 `v_min`, 4 `v_max`,
    !! 5 `u_min`, and 6 `u_max`. The result contains the two
    !! tangential tensor directions with direction 1 varying fastest where it
    !! is tangential. Invalid input or unavailable connectivity returns an
    !! allocated empty vector.
    !> Active controls for one current element, without a global connectivity table.
    pure function element_nodes(self, ie) result(nodes)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: ie
        integer, allocatable :: nodes(:)
        real(rk) :: bounds(2, 3)
        type(debug) :: status

        if (.not. allocated(self%knots_u) .or. .not. allocated(self%knots_v) .or. .not. allocated(self%knots_w)) then
            allocate(nodes(0))
            return
        end if
        call spline_element(self%control_counts, self%polynomial_degree, self%knots_u, ie, nodes, bounds, status, &
            knot2 = self%knots_v, knot3 = self%knots_w)
    end function element_nodes

    !> Eight tensor-ordered vertices for one structured trilinear cell.
    pure function cell_nodes(counts, ie) result(nodes)
        integer, intent(in) :: counts(3), ie
        integer, allocatable :: nodes(:)
        integer :: ne(3), e(3)

        ne = counts - 1
        if (any(ne < 1) .or. ie < 1 .or. ie > product(ne)) then
            allocate(nodes(0))
            return
        end if
        e = [mod(ie - 1, ne(1)) + 1, mod((ie - 1) / ne(1), ne(2)) + 1, (ie - 1) / (ne(1) * ne(2)) + 1]
        allocate(nodes(8))
        do concurrent (integer :: k = 0:1, j = 0:1, i = 0:1)
            nodes(1 + i + 2 * (j + 2 * k)) = e(1) + i + counts(1) * (e(2) + j - 1 + counts(2) * (e(3) + k - 1))
        end do
    end function cell_nodes

    !> Restrict tensor-ordered controls or vertices to one parametric face.
    pure function face_nodes(nodes, n, face) result(selected)
        integer, intent(in) :: nodes(:), n(3), face
        integer, allocatable :: selected(:)
        integer, parameter :: axis_side(6) = [5, 6, 3, 4, 1, 2]
        integer :: k
        if (size(nodes) /= product(n) .or. any(n < 1)) then
            allocate(selected(0))
            return
        end if
        if (all(n == 2) .and. face >= 1 .and. face <= 6) then
            selected = nodes(hex_face_perimeters(quad_perimeter, axis_side(face)))
            return
        end if
        select case (face)
        case (1)
            selected = nodes(1:n(1) * n(2))
        case (2)
            selected = nodes(size(nodes) - n(1) * n(2) + 1:)
        case (3, 4)
            allocate(selected(n(1) * n(3)))
            do k = 0, n(3) - 1
                if (face == 3) then
                    selected(k * n(1) + 1:(k + 1) * n(1)) = nodes(k * n(1) * n(2) + 1:k * n(1) * n(2) + n(1))
                else
                    selected(k * n(1) + 1:(k + 1) * n(1)) = nodes((k + 1) * n(1) * n(2) - n(1) + 1:(k + 1) * n(1) * &
                        n(2))
                end if
            end do
        case (5)
            selected = nodes(1 :: n(1))
        case (6)
            selected = nodes(n(1) :: n(1))
        case default
            allocate(selected(0))
        end select
    end function face_nodes

    pure function element_faces(self, elem, face) result(elemconn)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: elem, face
        integer, allocatable :: elemconn(:)
        if (.not. self%err%ok) then
            allocate(elemconn(0))
            return
        end if
        elemconn = face_nodes(element_nodes(self, elem), self%polynomial_degree + 1, face)
    end function element_faces

    !> Extract one quadrilateral face from a control-lattice VTK cell.
    !!
    !! `elem` selects a cell in the current default trilinear visualization
    !! connectivity.
    !! Face numbering is
    !! `[w_min,w_max,v_min,v_max,u_min,u_max]`. The result has four
    !! global point indices, or is empty for invalid or unavailable state.
    pure function control_faces(self, elem, face) result(elemconn)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: elem, face
        integer, allocatable :: elemconn(:)
        if (.not. self%err%ok) then
            allocate(elemconn(0))
            return
        end if
        elemconn = face_nodes(cell_nodes(self%control_counts, elem), [2, 2, 2], face)
    end function control_faces

    !> Extract one quadrilateral face from a sampled-volume VTK cell.
    !!
    !! Use the current sampled grid or the explicit cells supplied to to_nurbs.
    !! Face numbering is
    !! `[w_min,w_max,v_min,v_max,u_min,u_max]`. The result has four
    !! global point indices, or is empty for invalid or unavailable state.
    pure function sample_faces(self, elem, face) result(elemconn)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: elem, face
        integer, allocatable :: elemconn(:)
        if (.not. self%err%ok .or. .not. allocated(self%sample_points)) then
            allocate(elemconn(0))
            return
        end if
        if (allocated(self%mapped_cells)) then
            if (elem < 1 .or. elem > size(self%mapped_cells, 1)) then
                allocate(elemconn(0))
                return
            end if
            elemconn = face_nodes(self%mapped_cells(elem, :), [2, 2, 2], face)
        else
            elemconn = face_nodes(cell_nodes(self%sample_counts, elem), [2, 2, 2], face)
        end if
    end function sample_faces

    !> Return the tensor degree retained on one face.
    !!
    !! Face numbering is `[w_min,w_max,v_min,v_max,u_min,u_max]`. The
    !! normal-direction entry is zero; for example a `w`-face returns
    !! \([p,q,0]\). Invalid input or an active diagnostic returns zeros.
    pure function face_degree(self, face) result(degree)
        class(nurbs_volume), intent(in) :: self
        integer, intent(in) :: face
        integer :: degree(3)

        degree = 0
        if (.not. self%err%ok) return

        select case (face)
        case (1)
            degree = [self%polynomial_degree(1), self%polynomial_degree(2), 0]
        case (2)
            degree = [self%polynomial_degree(1), self%polynomial_degree(2), 0]
        case (3)
            degree = [self%polynomial_degree(1), 0, self%polynomial_degree(3)]
        case (4)
            degree = [self%polynomial_degree(1), 0, self%polynomial_degree(3)]
        case (5)
            degree = [0, self%polynomial_degree(2), self%polynomial_degree(3)]
        case (6)
            degree = [0, self%polynomial_degree(2), self%polynomial_degree(3)]
        case default
            degree = 0
        end select
    end function face_degree

    !> Compute element-local IGA basis data at one quadrature point.
    !!
    !! The volume must have exactly three physical coordinates. Element and
    !! local basis order agree with `elements`. `dV` includes tensor quadrature
    !! weight, all span maps, and the absolute physical Jacobian determinant.
    !! Gradients and optional Hessians are transformed to Cartesian coordinates;
    !! a singular Jacobian sets diagnostic code 108. With `strict=.true.`, the
    !! Jacobian determinant must also be positive, so an orientation-reversing
    !! integration point is rejected instead of contributing positive measure.
    !! The check is local to the requested quadrature point and does not prove
    !! global injectivity between quadrature points.
    !!
    !! With \(\mathbf J=\partial\mathbf V/\partial(u,v,w)\),
    !!
    !! \[
    !! \nabla_xR_a=\mathbf J^{-T}\nabla_{\boldsymbol{\xi}}R_a,\qquad
    !! dV=\omega_g\,\Delta u_e\,\Delta v_e\,\Delta w_e
    !!     |\det\mathbf J|.
    !! \]
    !!
    !! For Cartesian indices \(d,e\), the optional physical Hessian applies the
    !! inverse-map chain rule,
    !!
    !! \[
    !! \frac{\partial^2R_a}{\partial x_d\,\partial x_e}
    !!   =\sum_{\alpha,\beta=1}^{3}
    !!      \left(R_{a,\alpha\beta}
    !!       -\nabla_xR_a\mathbin{\cdot}\mathbf V_{,\alpha\beta}\right)
    !!      (\mathbf J^{-1})_{\alpha d}
    !!      (\mathbf J^{-1})_{\beta e}.
    !! \]
    !!
    !! IGA formulation reference: T. J. R. Hughes, J. A. Cottrell, and
    !! Y. Bazilevs, *CMAME* 194 (2005), 4135--4195.
    !! [doi:10.1016/j.cma.2004.10.008](https://doi.org/10.1016/j.cma.2004.10.008).
    !!
    !! Elementwise analysis assumes an invertible geometry map with a smooth
    !! inverse: Y. Bazilevs et al., *MMMAS* 16 (2006), 1031--1090.
    !! [doi:10.1142/S0218202506001455](https://doi.org/10.1142/S0218202506001455).
    pure subroutine ansatz(self, ie, ig, tgc, dtgc_dxg, dv, quadrature_order, d2tgc_dxg2, strict, diagnostic, xg, &
        dxg_dxt, dmeasure_dxc, dmeasure_dlogwc, dgradient_dxc, dgradient_dlogwc, djacobian_dxc, djacobian_dlogwc)
        class(nurbs_volume), intent(inout) :: self
        integer, intent(in) :: ie, ig
            !! Active element and flattened tensor quadrature-point indices, both one-based.
        real(rk), allocatable, intent(out) :: tgc(:), dtgc_dxg(:, :)
            !! Local basis values `[nlocal]` and physical gradients `[nlocal,3]`.
        real(rk), intent(out) :: dv
            !! Weighted differential volume contribution.
        integer, intent(in), optional :: quadrature_order(3)
            !! Positive directional quadrature counts; defaults to `degree+1`.
        real(rk), allocatable, intent(out), optional :: d2tgc_dxg2(:, :, :)
            !! Optional physical Hessians `[nlocal,3,3]`.
        logical, intent(in), optional :: strict
            !! Reject orientation reversal in addition to singularity.
        type(debug), intent(out), optional :: diagnostic
            !! Caller-owned diagnostic; bypasses and preserves the object diagnostic.
        real(rk), allocatable, intent(out), optional :: xg(:), dxg_dxt(:, :)
            !! Optional physical point `[3]` and raw Jacobian `[3,3]`, coordinate first.
        real(rk), allocatable, intent(out), optional :: dmeasure_dxc(:, :), dmeasure_dlogwc(:)
            !! Weighted measure derivatives for the active Euclidean controls and log weights.
        real(rk), allocatable, intent(out), optional :: dgradient_dxc(:, :, :, :), dgradient_dlogwc(:, :, :)
            !! Physical basis gradient derivatives with respect to controls `(A,i,B,j)` and log weights `(A,i,B)`.
        real(rk), allocatable, intent(out), optional :: djacobian_dxc(:, :), djacobian_dlogwc(:, :, :)
            !! Raw Jacobian derivatives for controls (A,alpha) and log weights (i,alpha,A).

        call tensor_ansatz(self%controls, self%weights, self%rational, self%polynomial_degree, self%control_counts, &
            self%knots_u, self%knots_v, self%err, diagnostic, ie, ig, tgc, dtgc_dxg, dv, quadrature_order, strict, xg, &
            dxg_dxt, d2tgc_dxg2, dmeasure_dxc, dmeasure_dlogwc, dgradient_dxc, dgradient_dlogwc, self%knots_w, &
            djacobian_dxc = djacobian_dxc, djacobian_dlogwc = djacobian_dlogwc)
    end subroutine ansatz

    !> Integrate physical volume over all nonzero knot-span cells.
    !! Each cell uses degree+1 points per direction by default, with at
    !! least 12 where the weights vary. Nonpolynomial maps remain approximate.
    !! The local rational basis and scaled Jacobian frame are shared with IGA.
    !! Invalid quadrature points or Jacobians are omitted from the partial
    !! result and reported through the diagnostic. Reversed maps contribute
    !! positively unless `strict` is true. This does not certify injectivity.
    !! Caller-owned `diagnostic` is reset and leaves the object diagnostic untouched;
    !! without it an active object diagnostic returns zero. Caches are unchanged.
    pure subroutine integrate_volume(self, volume, quadrature_order, strict, diagnostic, warn_reversed)
        class(nurbs_volume), intent(inout) :: self
        real(rk), intent(out) :: volume
            !! Accumulated nonnegative physical volume; partial on quadrature failure.
        integer, intent(in), optional :: quadrature_order(3)
            !! Optional positive point counts per direction override the default.
        logical, intent(in), optional :: strict
            !! Omit and diagnose orientation-reversed quadrature points.
        type(debug), intent(out), optional :: diagnostic
            !! Caller-owned diagnostic for shared-geometry integration.
        logical, optional, intent(in) :: warn_reversed
            !! Report reversed quadrature points as a warning (1301) in caller-owned `diagnostic`.
            !! The unsigned result remains usable. Strict errors always take precedence.
        logical :: reversed

        call tensor_measure(self%controls, self%polynomial_degree, self%control_counts, self%knots_u, self%knots_v, &
            self%weights, self%rational, volume, self%err, diagnostic, quadrature_order, strict, self%knots_w, reversed)
        if (.not. reversed .or. .not. present(diagnostic) .or. .not. present(warn_reversed)) return
        if (warn_reversed .and. diagnostic%ok) then
            call diagnostic%set(code = 1301, category = "analysis", location = "volume", &
                message = "Reversed orientation at volume quadrature points. The volume is unsigned.", &
                suggestion = "Check the volume orientation and control points.", severity = debug_warning)
        end if
    end subroutine integrate_volume

    !> Evaluate requested dense basis data with support-sized working arrays.
    !! Packed Hessian component `(a,b)` is at `(point,(a-1)*ncp+global,b)`.
    !! Dense output rows are scattered directly, avoiding strided helper temporaries.
    pure subroutine basis_data_batch(xt, knot1, knot2, knot3, degree, nc, tgc, dtgc, d2tgc, ng, &
        wrap_parameters, wc, side)
        real(rk), intent(in) :: xt(:, :)
        integer, intent(in), optional :: side(:)
        real(rk), intent(in), contiguous :: knot1(:), knot2(:), knot3(:)
        integer, intent(in) :: degree(3), nc(3)
        real(rk), allocatable, intent(out), optional :: tgc(:, :), dtgc(:, :, :), d2tgc(:, :, :)
        integer, intent(in), optional :: ng(3)
        logical, intent(in), optional :: wrap_parameters(:)
        real(rk), intent(in), contiguous, optional :: wc(:)
        integer :: order
        logical :: wrap(3)
        integer :: npoint, ncp
#if defined(__NVCOMPILER_STDPAR_GPU) || defined(__GFORTRAN__)
        integer :: point
#endif

        order = 0
        if (present(dtgc)) order = 1
        if (present(d2tgc)) order = 2
        block
            real(rk) :: basis(0:product(degree + 1) - 1)
            real(rk) :: ders1(0:order, 0:degree(1)), ders2(0:order, 0:degree(2)), ders3(0:order, 0:degree(3))
            real(rk) :: gradient(0:merge(product(degree + 1), 0, order > 0) - 1, 3)
            real(rk) :: hessian(0:merge(product(degree + 1), 0, order > 1) - 1, 3, 3)

            npoint = size(xt, 1)
            if (present(ng)) npoint = product(ng)
            ncp = product(nc)
            if (present(tgc)) allocate(tgc(npoint, ncp), source = 0.0_rk)
            if (present(dtgc)) allocate(dtgc(npoint, ncp, 3), source = 0.0_rk)
            if (present(d2tgc)) allocate(d2tgc(npoint, 3 * ncp, 3), source = 0.0_rk)
            wrap = .false.
            if (present(wrap_parameters)) wrap(1:min(3, size(wrap_parameters))) = wrap_parameters(1:min(3, &
                size(wrap_parameters)))
#if defined(__NVCOMPILER_STDPAR_GPU) || defined(__GFORTRAN__)
            do point = 1, npoint
                call store_basis_row(point, tgc, dtgc, d2tgc, basis, gradient, hessian, ders1, ders2, ders3)
            end do
#else
            do concurrent (integer :: point = 1:npoint) local(basis, gradient, hessian, ders1, ders2, ders3)
                call store_basis_row(point, tgc, dtgc, d2tgc, basis, gradient, hessian, ders1, ders2, ders3)
            end do
#endif
        end block

    contains

        pure subroutine store_basis_row(point, tgc, dtgc, d2tgc, basis, gradient, hessian, ders1, ders2, ders3)
            integer, intent(in) :: point
            real(rk), allocatable, optional, intent(inout) :: tgc(:, :), dtgc(:, :, :), d2tgc(:, :, :)
            real(rk), contiguous, intent(out) :: basis(0:), gradient(0:, :), hessian(0:, :, :)
            real(rk), contiguous, intent(out) :: ders1(0:, 0:), ders2(0:, 0:), ders3(0:, 0:)
            integer :: first(3), local, global, l1, l2, l3, plane, a, b

            call tensor_basis_jet(xt(point, :), knot1, knot2, knot3, degree, nc, order, wrap, first, basis, gradient, &
                hessian, ders1, ders2, ders3, wc, side = side)
            do local = 0, product(degree + 1) - 1
                l1 = mod(local, degree(1) + 1)
                plane = local / (degree(1) + 1)
                l2 = mod(plane, degree(2) + 1)
                l3 = plane / (degree(2) + 1)
                global = first(1) + l1 + nc(1) * ((first(2) + l2 - 1) + nc(2) * (first(3) + l3 - 1))
                if (global < 1 .or. global > ncp) cycle
                if (present(tgc)) tgc(point, global) = basis(local)
                if (present(dtgc)) dtgc(point, global, :) = gradient(local, :)
                if (present(d2tgc)) then
                    do b = 1, 3
                        do a = 1, b
                            d2tgc(point, (a - 1) * ncp + global, b) = hessian(local, a, b)
                            d2tgc(point, (b - 1) * ncp + global, a) = hessian(local, a, b)
                        end do
                    end do
                end if
            end do
        end subroutine store_basis_row
    end subroutine basis_data_batch

    !> Evaluate requested dense or selected basis data from a single local jet.
    !! Selected IDs preserve ordering/repeats; inactive and invalid entries are zero.
    !! Packed component `(a,b)` is at `((a-1)*nselected+i,b)`.
    pure recursive subroutine basis_data_point(xt, knot1, knot2, knot3, degree, nc, tgc, dtgc, d2tgc, elem, &
        wrap_parameters, wc, side)
        real(rk), intent(in) :: xt(:)
        integer, intent(in), optional :: side(:)
        real(rk), intent(in), contiguous :: knot1(:), knot2(:), knot3(:)
        integer, intent(in) :: degree(3), nc(3)
        real(rk), allocatable, intent(out), optional :: tgc(:), dtgc(:, :), d2tgc(:, :)
        integer, intent(in), optional :: elem(:)
        logical, intent(in), optional :: wrap_parameters(:)
        real(rk), intent(in), contiguous, optional :: wc(:)
        integer :: order
        logical :: wrap(3)
        integer :: ncp, nselected, nwork, first(3), i, local, global, target, l1, l2, l3, plane, a, b

        ! For local weights, select the polynomial controls before applying the quotient rule.
        if (present(wc) .and. present(elem)) then
            if (size(wc) == size(elem) .and. size(wc) /= product(nc)) then
                block
                    real(rk), allocatable :: values(:), gradients(:, :)

                    if (present(dtgc) .or. present(d2tgc)) then
                        call basis_data_point(xt, knot1, knot2, knot3, degree, nc, values, gradients, &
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
                        block
                            real(rk) :: du(0:0, 0:degree(1)), dv(0:0, 0:degree(2)), dw(0:0, 0:degree(3))

                            call tensor_basis_jet(xt, knot1, knot2, knot3, degree, nc, 0, wrap_parameters, &
                                first, values, ders1 = du, ders2 = dv, ders3 = dw, wc = wc, elem = elem, side = side)
                        end block
                    end if
                    if (present(tgc)) call move_alloc(values, tgc)
                end block
                return
            end if
        end if

        order = 0
        if (present(dtgc)) order = 1
        if (present(d2tgc)) order = 2
        block
            real(rk) :: basis(0:product(degree + 1) - 1)
            real(rk) :: ders1(0:order, 0:degree(1)), ders2(0:order, 0:degree(2)), ders3(0:order, 0:degree(3))
            real(rk) :: gradient(0:merge(product(degree + 1), 0, order > 0) - 1, 3)
            real(rk) :: hessian(0:merge(product(degree + 1), 0, order > 1) - 1, 3, 3)

            ncp = product(nc)
            nselected = ncp
            nwork = product(degree + 1)
            if (present(elem)) then
                nselected = size(elem)
                nwork = nselected
            end if
            if (present(tgc)) allocate(tgc(nselected), source = 0.0_rk)
            if (present(dtgc)) allocate(dtgc(nselected, 3), source = 0.0_rk)
            if (present(d2tgc)) allocate(d2tgc(3 * nselected, 3), source = 0.0_rk)
            wrap = .false.
            if (present(wrap_parameters)) wrap(1:min(3, size(wrap_parameters))) = wrap_parameters(1:min(3, &
                size(wrap_parameters)))
            call tensor_basis_jet(xt, knot1, knot2, knot3, degree, nc, order, wrap, first, basis, gradient, hessian, &
                ders1, ders2, ders3, wc, side = side)
            do i = 1, nwork
                if (present(elem)) then
                    global = elem(i)
                    if (global < 1 .or. global > ncp) cycle
                    l1 = mod(global - 1, nc(1)) + 1 - first(1)
                    l2 = mod((global - 1) / nc(1), nc(2)) + 1 - first(2)
                    l3 = (global - 1) / (nc(1) * nc(2)) + 1 - first(3)
                    if (l1 < 0 .or. l1 > degree(1) .or. l2 < 0 .or. l2 > degree(2) .or. l3 < 0 .or. l3 > degree(3)) cycle
                    local = l1 + (degree(1) + 1) * (l2 + (degree(2) + 1) * l3)
                    target = i
                else
                    local = i - 1
                    l1 = mod(local, degree(1) + 1)
                    plane = local / (degree(1) + 1)
                    l2 = mod(plane, degree(2) + 1)
                    l3 = plane / (degree(2) + 1)
                    target = first(1) + l1 + nc(1) * ((first(2) + l2 - 1) + nc(2) * (first(3) + l3 - 1))
                    if (target < 1 .or. target > ncp) cycle
                end if
                if (present(tgc)) tgc(target) = basis(local)
                if (present(dtgc)) dtgc(target, :) = gradient(local, :)
                if (present(d2tgc)) then
                    do b = 1, 3
                        do a = 1, b
                            d2tgc((a - 1) * nselected + target, b) = hessian(local, a, b)
                            d2tgc((b - 1) * nselected + target, a) = hessian(local, a, b)
                        end do
                    end do
                end if
            end do
        end block
    end subroutine basis_data_point

    pure subroutine sample_tensor_grid(self, u, v, w, points, weights)
        class(nurbs_volume), intent(in) :: self
        real(rk), intent(in) :: u(:), v(:), w(:)
        real(rk), allocatable, intent(out) :: points(:, :)
        real(rk), contiguous, optional, intent(in) :: weights(:)
        real(rk), allocatable :: basis_u(:, :, :), basis_v(:, :, :)
        integer, allocatable :: first_u(:), first_v(:)
        real(rk) :: basis_w(1, self%polynomial_degree(3) + 1), basis(product(self%polynomial_degree + 1))
        integer :: i, j, k, first_w, row

        allocate(first_u(size(u)), basis_u(1, self%polynomial_degree(1) + 1, size(u)))
        do i = 1, size(u)
            call basis_bspline_der_all_active(u(i), self%knots_u, self%control_counts(1), self%polynomial_degree(1), &
                0, first_u(i), basis_u(:, :, i), 0, self%wrap_parameters(1))
        end do
        allocate(first_v(size(v)), basis_v(1, self%polynomial_degree(2) + 1, size(v)))
        do j = 1, size(v)
            call basis_bspline_der_all_active(v(j), self%knots_v, self%control_counts(2), self%polynomial_degree(2), &
                0, first_v(j), basis_v(:, :, j), 0, self%wrap_parameters(2))
        end do
        allocate(points(size(u) * size(v) * size(w), size(self%controls, 2)))
        row = 0
        do k = 1, size(w)
            call basis_bspline_der_all_active(w(k), self%knots_w, self%control_counts(3), self%polynomial_degree(3), &
                0, first_w, basis_w, 0, self%wrap_parameters(3))
            do j = 1, size(v)
                do i = 1, size(u)
                    call tensor_basis_derivative_local(first_u(i), self%control_counts(1), basis_u(:, :, i), &
                        first_v(j), self%control_counts(2), basis_v(:, :, j), first_w, self%control_counts(3), &
                        basis_w, basis, weights)
                    row = row + 1
                    points(row, :) = point_from_basis([first_u(i), first_v(j), first_w], self%polynomial_degree, &
                        self%control_counts, basis, self%controls)
                end do
            end do
        end do
    end subroutine sample_tensor_grid

    !> Contract the local basis directly with controls for paired parameter rows.
    pure function evaluate_net_points(xt, knot1, knot2, knot3, degree, nc, ng, xc, wrap_parameters, wc, side) result(xg)
        real(rk), intent(in) :: xt(:, :)
        integer, intent(in), optional :: side(:)
        real(rk), intent(in), contiguous :: knot1(:), knot2(:), knot3(:), xc(:, :)
        integer, intent(in) :: degree(3), nc(3)
        integer, intent(in), optional :: ng(3)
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
            xg(point, :) = evaluate_net_point(xt(point, :), knot1, knot2, knot3, degree, nc, xc, wrap_parameters, wc, &
                side)
        end do
#else
        do concurrent (integer :: point = 1:npoint)
            xg(point, :) = evaluate_net_point(xt(point, :), knot1, knot2, knot3, degree, nc, xc, wrap_parameters, wc, &
                side)
        end do
#endif
    end function evaluate_net_points

    !> Contract one local basis with the control coordinates.
    pure function evaluate_net_point(xt, knot1, knot2, knot3, degree, nc, xc, wrap_parameters, wc, side) result(xg)
        real(rk), intent(in) :: xt(:)
        integer, intent(in), optional :: side(:)
        real(rk), intent(in), contiguous :: knot1(:), knot2(:), knot3(:), xc(:, :)
        integer, intent(in) :: degree(3), nc(3)
        logical, intent(in), optional :: wrap_parameters(:)
        real(rk), intent(in), contiguous, optional :: wc(:)
        real(rk) :: xg(size(xc, 2)), basis(0:product(degree + 1) - 1), unused_gradient(0, 3), unused_hessian(0, 3, 3)
        real(rk) :: ders1(0:0, 0:degree(1)), ders2(0:0, 0:degree(2)), ders3(0:0, 0:degree(3))
        logical :: wrap(3)
        integer :: first(3)

        wrap = .false.
        if (present(wrap_parameters)) wrap(1:min(3, size(wrap_parameters))) = wrap_parameters(1:min(3, &
            size(wrap_parameters)))
        call tensor_basis_jet(xt, knot1, knot2, knot3, degree, nc, 0, wrap, first, basis, unused_gradient, &
            unused_hessian, ders1, ders2, ders3, wc, side = side)
        xg = point_from_basis(first, degree, nc, basis, xc)
    end function evaluate_net_point

    pure function point_from_basis(first, degree, nc, basis, xc) result(point)
        integer, intent(in) :: first(3), degree(3), nc(3)
        real(rk), intent(in), contiguous :: basis(:), xc(:, :)
        real(rk) :: point(size(xc, 2))
        integer :: local, global, l1, l2, l3, d

        point = 0.0_rk
        if (any(first < 1) .or. any(first + degree > nc)) return
        local = 0
        do l3 = 0, degree(3)
            do l2 = 0, degree(2)
                global = first(1) + nc(1) * ((first(2) + l2 - 1) + nc(2) * (first(3) + l3 - 1))
                do l1 = 0, degree(1)
                    local = local + 1
                    do d = 1, size(xc, 2)
                        point(d) = point(d) + basis(local) * xc(global + l1, d)
                    end do
                end do
            end do
        end do
    end function point_from_basis

    !> Fit polynomial tensor-product B-spline controls to parameterized volume data.
    !!
    !! `counts=[n1,n2,n3]` defines the rows used. A recognized Cartesian grid is
    !! solved by three directional banded normal-equation factorizations. If a
    !! directional factorization fails, three directional Householder QR solves
    !! preserve Kronecker structure without forming the dense tensor design.
    !! The grid test requires exactly `product(counts)` parameter and data rows.
    !! Repeated coordinates are compared componentwise against 32 times the
    !! larger of their ULPs and `epsilon(rk)` times that direction's sampled
    !! span. No absolute unit floor is used. Otherwise the first
    !! `product(counts)` rows use one banded tensor-product normal system, with a
    !! dense pivoted-QR fallback allocated only after Cholesky failure.
    !!
    !! The routine fits a polynomial tensor-product B-spline model. A volume
    !! with nonuniform weights is rejected without changing its controls; use
    !! [[nurbs_volume:fit_nurbs]] for a rational model. Uniform weights
    !! produce the same polynomial basis. `parameters` and `points` must provide enough finite rows,
    !! `parameters` must have at least three columns, `points` at least one, and each
    !! directional parameter set must give full-rank active-domain coverage.
    !! A successful fit invalidates cached sample points.
    !!
    !! All paths require numerical full column rank. The QR fallback diagnoses
    !! rank deficiency with code 1322 instead of returning nonunique controls.
    pure subroutine fit_bspline(self, parameters, points, counts)
        use forcad_core_algebra, only: solve_least_squares_qr, solve_spd_banded
        class(nurbs_volume), intent(inout) :: self
        real(rk), intent(in), contiguous :: parameters(:, :)
            !! Parameter triples `[at least product(counts),3]`.
        real(rk), intent(in), contiguous :: points(:, :)
            !! Data coordinates `[at least product(counts),ncoord]`.
        integer, intent(in) :: counts(3)
            !! Directional data counts `[3]`, each at least the corresponding `nc`.
        real(rk), allocatable :: ttt(:, :), ttx(:, :), xsol(:, :), design(:, :)
        real(rk), allocatable :: g1band(:, :), g2band(:, :), g3band(:, :), rhs(:, :)
        real(rk), allocatable :: rhs1(:, :), rhs2(:, :), rhs3(:, :), sol1(:, :), sol2(:, :), sol3(:, :)
        real(rk), allocatable :: phi1(:, :), phi2(:, :), phi3(:, :)
        real(rk), allocatable :: design1(:, :), design2(:, :), design3(:, :)
        real(rk), allocatable :: qr_rhs1(:, :), qr_rhs2(:, :), qr_rhs3(:, :)
        real(rk) :: n1(0:self%polynomial_degree(1)), n2(0:self%polynomial_degree(2)), n3(0:self%polynomial_degree(3))
        real(rk) :: ba, bb, n32a, n32b
        integer, allocatable :: f1(:), f2(:), f3(:)
        real(rk) :: grid_tol, grid_scale(3), grid_value, reference_value
        integer :: i, n, ncp, dimension_count, row, col, i1, i2, i3, bandwidth
        integer :: a1, a2, a3, b1, b2, b3, k, ia, ib, first1, first2, first3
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

        n = counts(1) * counts(2) * counts(3)
        ncp = self%control_counts(1) * self%control_counts(2) * self%control_counts(3)
        dimension_count = size(points, 2)

        tensor_grid = size(parameters, 1) == n .and. size(points, 1) == n
        if (tensor_grid) then
            grid_scale(1) = maxval(parameters(:, 1)) - minval(parameters(:, 1))
            grid_scale(2) = maxval(parameters(:, 2)) - minval(parameters(:, 2))
            grid_scale(3) = maxval(parameters(:, 3)) - minval(parameters(:, 3))
            do i3 = 1, counts(3)
                do i2 = 1, counts(2)
                    do i1 = 1, counts(1)
                        row = ((i3 - 1) * counts(2) + i2 - 1) * counts(1) + i1
                        grid_value = parameters(row, 1)
                        reference_value = parameters(i1, 1)
                        grid_tol = 32.0_rk * max(epsilon(1.0_rk) * grid_scale(1), abs(grid_value - nearest(grid_value, &
                            merge(-1.0_rk, 1.0_rk, grid_value > 0.0_rk))), abs(reference_value - &
                            nearest(reference_value, merge(-1.0_rk, 1.0_rk, reference_value > 0.0_rk))))
                        if (abs(grid_value - reference_value) > grid_tol) then
                            tensor_grid = .false.
                            exit
                        end if
                        grid_value = parameters(row, 2)
                        reference_value = parameters((i2 - 1) * counts(1) + 1, 2)
                        grid_tol = 32.0_rk * max(epsilon(1.0_rk) * grid_scale(2), abs(grid_value - nearest(grid_value, &
                            merge(-1.0_rk, 1.0_rk, grid_value > 0.0_rk))), abs(reference_value - &
                            nearest(reference_value, merge(-1.0_rk, 1.0_rk, reference_value > 0.0_rk))))
                        if (abs(grid_value - reference_value) > grid_tol) then
                            tensor_grid = .false.
                            exit
                        end if
                        grid_value = parameters(row, 3)
                        reference_value = parameters(((i3 - 1) * counts(2)) * counts(1) + 1, 3)
                        grid_tol = 32.0_rk * max(epsilon(1.0_rk) * grid_scale(3), abs(grid_value - nearest(grid_value, &
                            merge(-1.0_rk, 1.0_rk, grid_value > 0.0_rk))), abs(reference_value - &
                            nearest(reference_value, merge(-1.0_rk, 1.0_rk, reference_value > 0.0_rk))))
                        if (abs(grid_value - reference_value) > grid_tol) then
                            tensor_grid = .false.
                            exit
                        end if
                    end do
                    if (.not. tensor_grid) exit
                end do
                if (.not. tensor_grid) exit
            end do
        end if

        if (tensor_grid) then
            allocate(phi1(0:self%polynomial_degree(1), counts(1)), phi2(0:self%polynomial_degree(2), counts(2)), &
                phi3(0:self%polynomial_degree(3), counts(3)))
            allocate(f1(counts(1)), f2(counts(2)), f3(counts(3)))
            allocate(g1band(0:self%polynomial_degree(1), self%control_counts(1)), g2band(0:self%polynomial_degree(2), &
                self%control_counts(2)), g3band(0:self%polynomial_degree(3), self%control_counts(3)), rhs(ncp, &
                dimension_count), source = 0.0_rk)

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

            do i3 = 1, counts(3)
                row = ((i3 - 1) * counts(2)) * counts(1) + 1
                call basis_bspline_der(map_parameter(parameters(row, 3), self%knots_w, self%control_counts(3), &
                    self%polynomial_degree(3), self%wrap_parameters(3)), self%knots_w, self%control_counts(3), &
                    self%polynomial_degree(3), 0, f3(i3), phi3(:, i3))
                do a3 = 0, self%polynomial_degree(3)
                    ia = f3(i3) + a3
                    if (ia < 1 .or. ia > self%control_counts(3)) cycle
                    ba = phi3(a3, i3)
                    do b3 = 0, self%polynomial_degree(3)
                        ib = f3(i3) + b3
                        if (ib < 1 .or. ib > self%control_counts(3)) cycle
                        if (ia >= ib) g3band(ia - ib, ib) = g3band(ia - ib, ib) + ba * phi3(b3, i3)
                    end do
                end do
            end do

            do i3 = 1, counts(3)
                do i2 = 1, counts(2)
                    do i1 = 1, counts(1)
                        row = ((i3 - 1) * counts(2) + i2 - 1) * counts(1) + i1
                        do a3 = 0, self%polynomial_degree(3)
                            if (f3(i3) + a3 < 1 .or. f3(i3) + a3 > self%control_counts(3)) cycle
                            do a2 = 0, self%polynomial_degree(2)
                                if (f2(i2) + a2 < 1 .or. f2(i2) + a2 > self%control_counts(2)) cycle
                                n32a = phi3(a3, i3) * phi2(a2, i2)
                                do a1 = 0, self%polynomial_degree(1)
                                    if (f1(i1) + a1 < 1 .or. f1(i1) + a1 > self%control_counts(1)) cycle
                                    ia = ((f3(i3) + a3 - 1) * self%control_counts(2) + f2(i2) + a2 - 1) * &
                                        self%control_counts(1) + f1(i1) + a1
                                    ba = n32a * phi1(a1, i1)
                                    do k = 1, dimension_count
                                        rhs(ia, k) = rhs(ia, k) + ba * points(row, k)
                                    end do
                                end do
                            end do
                        end do
                    end do
                end do
            end do

            allocate(xsol(ncp, dimension_count))
            allocate(rhs1(self%control_counts(1), self%control_counts(2) * self%control_counts(3)))
            allocate(rhs2(self%control_counts(2), self%control_counts(1) * self%control_counts(3)))
            allocate(rhs3(self%control_counts(3), self%control_counts(1) * self%control_counts(2)))

            normal_ok = .true.
            do k = 1, dimension_count
                do i3 = 1, self%control_counts(3)
                    do i2 = 1, self%control_counts(2)
                        col = (i3 - 1) * self%control_counts(2) + i2
                        do i1 = 1, self%control_counts(1)
                            rhs1(i1, col) = rhs(((i3 - 1) * self%control_counts(2) + i2 - 1) * &
                                self%control_counts(1) + i1, k)
                        end do
                    end do
                end do

                sol1 = solve_spd_banded(g1band, rhs1)
                if (size(sol1, 1) /= self%control_counts(1) .or. size(sol1, 2) /= self%control_counts(2) * &
                    self%control_counts(3)) then
                    normal_ok = .false.
                    exit
                end if
                do i3 = 1, self%control_counts(3)
                    do i1 = 1, self%control_counts(1)
                        col = (i3 - 1) * self%control_counts(1) + i1
                        do i2 = 1, self%control_counts(2)
                            rhs2(i2, col) = sol1(i1, (i3 - 1) * self%control_counts(2) + i2)
                        end do
                    end do
                end do

                sol2 = solve_spd_banded(g2band, rhs2)
                if (size(sol2, 1) /= self%control_counts(2) .or. size(sol2, 2) /= self%control_counts(1) * &
                    self%control_counts(3)) then
                    normal_ok = .false.
                    exit
                end if
                do i2 = 1, self%control_counts(2)
                    do i1 = 1, self%control_counts(1)
                        col = (i2 - 1) * self%control_counts(1) + i1
                        do i3 = 1, self%control_counts(3)
                            rhs3(i3, col) = sol2(i2, (i3 - 1) * self%control_counts(1) + i1)
                        end do
                    end do
                end do

                sol3 = solve_spd_banded(g3band, rhs3)
                if (size(sol3, 1) /= self%control_counts(3) .or. size(sol3, 2) /= self%control_counts(1) * &
                    self%control_counts(2)) then
                    normal_ok = .false.
                    exit
                end if
                do i3 = 1, self%control_counts(3)
                    do i2 = 1, self%control_counts(2)
                        do i1 = 1, self%control_counts(1)
                            xsol(((i3 - 1) * self%control_counts(2) + i2 - 1) * self%control_counts(1) + i1, &
                                k) = sol3(i3, (i2 - 1) * self%control_counts(1) + i1)
                        end do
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
            allocate(design3(counts(3), self%control_counts(3)), source = 0.0_rk)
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
            do i3 = 1, counts(3)
                do a3 = 0, self%polynomial_degree(3)
                    ia = f3(i3) + a3
                    if (ia < 1 .or. ia > self%control_counts(3)) cycle
                    design3(i3, ia) = phi3(a3, i3)
                end do
            end do

            allocate(qr_rhs1(counts(1), counts(2) * counts(3) * dimension_count))
            do k = 1, dimension_count
                do i3 = 1, counts(3)
                    do i2 = 1, counts(2)
                        col = ((k - 1) * counts(3) + i3 - 1) * counts(2) + i2
                        do i1 = 1, counts(1)
                            row = ((i3 - 1) * counts(2) + i2 - 1) * counts(1) + i1
                            qr_rhs1(i1, col) = points(row, k)
                        end do
                    end do
                end do
            end do
            sol1 = solve_least_squares_qr(design1, qr_rhs1)
            if (size(sol1, 1) /= self%control_counts(1) .or. size(sol1, 2) /= counts(2) * counts(3) * &
                dimension_count) then
                call fit_rank_error(self%err)
                return
            end if

            allocate(qr_rhs2(counts(2), self%control_counts(1) * counts(3) * dimension_count))
            do k = 1, dimension_count
                do i3 = 1, counts(3)
                    do i1 = 1, self%control_counts(1)
                        col = ((k - 1) * counts(3) + i3 - 1) * self%control_counts(1) + i1
                        do i2 = 1, counts(2)
                            qr_rhs2(i2, col) = sol1(i1, ((k - 1) * counts(3) + i3 - 1) * counts(2) + i2)
                        end do
                    end do
                end do
            end do
            sol2 = solve_least_squares_qr(design2, qr_rhs2)
            if (size(sol2, 1) /= self%control_counts(2) .or. size(sol2, 2) /= self%control_counts(1) * counts(3) * &
                dimension_count) then
                call fit_rank_error(self%err)
                return
            end if

            allocate(qr_rhs3(counts(3), self%control_counts(1) * self%control_counts(2) * dimension_count))
            do k = 1, dimension_count
                do i2 = 1, self%control_counts(2)
                    do i1 = 1, self%control_counts(1)
                        col = ((k - 1) * self%control_counts(2) + i2 - 1) * self%control_counts(1) + i1
                        do i3 = 1, counts(3)
                            qr_rhs3(i3, col) = sol2(i2, ((k - 1) * counts(3) + i3 - 1) * self%control_counts(1) + i1)
                        end do
                    end do
                end do
            end do
            sol3 = solve_least_squares_qr(design3, qr_rhs3)
            if (size(sol3, 1) /= self%control_counts(3) .or. size(sol3, 2) /= self%control_counts(1) * &
                self%control_counts(2) * dimension_count) then
                call fit_rank_error(self%err)
                return
            end if
            do k = 1, dimension_count
                do i3 = 1, self%control_counts(3)
                    do i2 = 1, self%control_counts(2)
                        do i1 = 1, self%control_counts(1)
                            xsol(((i3 - 1) * self%control_counts(2) + i2 - 1) * self%control_counts(1) + i1, &
                                k) = sol3(i3, ((k - 1) * self%control_counts(2) + i2 - 1) * self%control_counts(1) + i1)
                        end do
                    end do
                end do
            end do
            call move_alloc(xsol, self%controls)
            call invalidate_samples(self)
            return
        end if

        bandwidth = self%polynomial_degree(3) * self%control_counts(1) * self%control_counts(2) + &
            self%polynomial_degree(2) * self%control_counts(1) + self%polynomial_degree(1)
        allocate(ttt(0:bandwidth, ncp), ttx(ncp, dimension_count), source = 0.0_rk)
        do i = 1, n
            call basis_bspline_der(map_parameter(parameters(i, 1), self%knots_u, self%control_counts(1), &
                self%polynomial_degree(1), self%wrap_parameters(1)), self%knots_u, self%control_counts(1), &
                self%polynomial_degree(1), 0, first1, n1)
            call basis_bspline_der(map_parameter(parameters(i, 2), self%knots_v, self%control_counts(2), &
                self%polynomial_degree(2), self%wrap_parameters(2)), self%knots_v, self%control_counts(2), &
                self%polynomial_degree(2), 0, first2, n2)
            call basis_bspline_der(map_parameter(parameters(i, 3), self%knots_w, self%control_counts(3), &
                self%polynomial_degree(3), self%wrap_parameters(3)), self%knots_w, self%control_counts(3), &
                self%polynomial_degree(3), 0, first3, n3)
            do a3 = 0, self%polynomial_degree(3)
                if (first3 + a3 < 1 .or. first3 + a3 > self%control_counts(3)) cycle
                do a2 = 0, self%polynomial_degree(2)
                    if (first2 + a2 < 1 .or. first2 + a2 > self%control_counts(2)) cycle
                    n32a = n3(a3) * n2(a2)
                    do a1 = 0, self%polynomial_degree(1)
                        if (first1 + a1 < 1 .or. first1 + a1 > self%control_counts(1)) cycle
                        ia = ((first3 + a3 - 1) * self%control_counts(2) + first2 + a2 - 1) * self%control_counts(1) + &
                            first1 + a1
                        ba = n32a * n1(a1)
                        do k = 1, dimension_count
                            ttx(ia, k) = ttx(ia, k) + ba * points(i, k)
                        end do
                        do b3 = 0, self%polynomial_degree(3)
                            if (first3 + b3 < 1 .or. first3 + b3 > self%control_counts(3)) cycle
                            do b2 = 0, self%polynomial_degree(2)
                                if (first2 + b2 < 1 .or. first2 + b2 > self%control_counts(2)) cycle
                                n32b = n3(b3) * n2(b2)
                                do b1 = 0, self%polynomial_degree(1)
                                    if (first1 + b1 < 1 .or. first1 + b1 > self%control_counts(1)) cycle
                                    ib = ((first3 + b3 - 1) * self%control_counts(2) + first2 + b2 - 1) * &
                                        self%control_counts(1) + first1 + b1
                                    bb = n32b * n1(b1)
                                    if (ia >= ib) ttt(ia - ib, ib) = ttt(ia - ib, ib) + ba * bb
                                end do
                            end do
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
                call basis_bspline_der(map_parameter(parameters(i, 3), self%knots_w, self%control_counts(3), &
                    self%polynomial_degree(3), self%wrap_parameters(3)), self%knots_w, self%control_counts(3), &
                    self%polynomial_degree(3), 0, first3, n3)
                do a3 = 0, self%polynomial_degree(3)
                    if (first3 + a3 < 1 .or. first3 + a3 > self%control_counts(3)) cycle
                    do a2 = 0, self%polynomial_degree(2)
                        if (first2 + a2 < 1 .or. first2 + a2 > self%control_counts(2)) cycle
                        n32a = n3(a3) * n2(a2)
                        do a1 = 0, self%polynomial_degree(1)
                            if (first1 + a1 < 1 .or. first1 + a1 > self%control_counts(1)) cycle
                            ia = ((first3 + a3 - 1) * self%control_counts(2) + first2 + a2 - 1) * &
                                self%control_counts(1) + first1 + a1
                            design(i, ia) = n32a * n1(a1)
                        end do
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

    !> Alternately fit volume control points and positive rational weights.
    !!
    !! Banded normal equations update controls and log-weights. Mean log-weight
    !! removal fixes projective scale at geometric mean weight one. Each trial
    !! weight vector is used to recompute its least-squares controls before the
    !! residual is tested. A trial is accepted only when its residual norm does
    !! not increase; otherwise controls and weights remain at the last accepted
    !! iterate and the damping is increased. Accepted trials reduce the
    !! damping. Log-weight steps outside the finite exponential range are
    !! rejected before exponentiation.
    !!
    !! With \(n=\mathtt{product(counts)}\) and residuals
    !! \(r_{ik}=V_k(u_i,v_i,w_i)-X_{ik}\), the monitored quantity is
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
    !! Inputs must provide enough finite rows and at least three parameter
    !! columns and one coordinate column, with `counts>=nc` componentwise,
    !! `max_iterations>0`, `tolerance>=0`, and finite, nonnegative
    !! regularization/damping values. The objective is nonconvex.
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
        class(nurbs_volume), intent(inout) :: self
        real(rk), intent(in), contiguous :: parameters(:, :)
            !! Parameter triples `[at least product(counts),3]`.
        real(rk), intent(in), contiguous :: points(:, :)
            !! Data coordinates `[at least product(counts),ncoord]`.
        integer, intent(in) :: counts(3)
            !! Directional data counts `[3]`.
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
        real(rk) :: weighted_basis(product(self%polynomial_degree + 1)), &
            weight_derivative(product(self%polynomial_degree + 1))
        integer :: control(product(self%polynomial_degree + 1))
        real(rk) :: cg(size(points, 2))
        real(rk) :: cost_prev, cost_now, cost_sum, cost_reduction, damp, data_scale, denom
        real(rk) :: epss, resid, ta, fit_tolerance, control_penalty, mu, weight_penalty
        integer :: dimension_count, it, iteration_limit, n, ncp, i, k, a, b, nactive
        integer :: ia, ib, bandwidth, n12
        logical :: converged, trial_pending
        logical :: ready

        call check_derivative_state(self, "fit_nurbs", ready)
        if (.not. ready) return
        call check_fit_data(self%err, "fit_nurbs", counts, self%control_counts, points, grid=parameters)
        if (.not. self%err%ok) return

        dimension_count = size(points, 2)
        n = counts(1) * counts(2) * counts(3)
        n12 = self%control_counts(1) * self%control_counts(2)
        ncp = n12 * self%control_counts(3)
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

        bandwidth = self%polynomial_degree(3) * n12 + self%polynomial_degree(2) * self%control_counts(1) + &
            self%polynomial_degree(1)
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
                call sample_basis(i, control, weighted_basis, nactive, denom)
                weighted_basis(:nactive) = weighted_basis(:nactive) / denom
                do a = 1, nactive
                    ia = control(a)
                    ta = weighted_basis(a)
                    do k = 1, dimension_count
                        ttx(ia, k) = ttx(ia, k) + ta * points(i, k)
                    end do
                    do b = 1, a
                        ib = control(b)
                        ttt(ia - ib, ib) = ttt(ia - ib, ib) + ta * weighted_basis(b)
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
                call sample_basis(i, control, weighted_basis, nactive, denom)
                cg = 0.0_rk
                do a = 1, nactive
                    ia = control(a)
                    ta = weighted_basis(a) / denom
                    do k = 1, dimension_count
                        cg(k) = cg(k) + ta * xsol(ia, k)
                    end do
                end do
                do k = 1, dimension_count
                    resid = cg(k) - points(i, k)
                    cost_sum = cost_sum + resid * resid
                    do a = 1, nactive
                        ia = control(a)
                        weight_derivative(a) = weighted_basis(a) * (xsol(ia, k) - cg(k)) / denom
                        jrhs(ia, 1) = jrhs(ia, 1) + weight_derivative(a) * resid
                        do b = 1, a
                            ib = control(b)
                            jband(ia - ib, ib) = jband(ia - ib, ib) + weight_derivative(a) * weight_derivative(b)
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

    contains

        pure subroutine sample_basis(sample, ids, weighted, nactive, denominator)
            integer, intent(in) :: sample
            integer, intent(out) :: ids(:), nactive
            real(rk), intent(out) :: weighted(:), denominator
            real(rk) :: n1(0:self%polynomial_degree(1)), n2(0:self%polynomial_degree(2)), &
                n3(0:self%polynomial_degree(3))
            real(rk) :: n32
            integer :: first1, first2, first3, a1, a2, a3, id

            call basis_bspline_der(map_parameter(parameters(sample, 1), self%knots_u, self%control_counts(1), &
                self%polynomial_degree(1), self%wrap_parameters(1)), self%knots_u, self%control_counts(1), &
                self%polynomial_degree(1), 0, first1, n1)
            call basis_bspline_der(map_parameter(parameters(sample, 2), self%knots_v, self%control_counts(2), &
                self%polynomial_degree(2), self%wrap_parameters(2)), self%knots_v, self%control_counts(2), &
                self%polynomial_degree(2), 0, first2, n2)
            call basis_bspline_der(map_parameter(parameters(sample, 3), self%knots_w, self%control_counts(3), &
                self%polynomial_degree(3), self%wrap_parameters(3)), self%knots_w, self%control_counts(3), &
                self%polynomial_degree(3), 0, first3, n3)
            nactive = 0
            denominator = 0.0_rk
            do a3 = max(0, 1 - first3), min(self%polynomial_degree(3), self%control_counts(3) - first3)
                do a2 = max(0, 1 - first2), min(self%polynomial_degree(2), self%control_counts(2) - first2)
                    n32 = n3(a3) * n2(a2)
                    do a1 = max(0, 1 - first1), min(self%polynomial_degree(1), self%control_counts(1) - first1)
                        id = ((first3 + a3 - 1) * self%control_counts(2) + first2 + a2 - 1) * self%control_counts(1) + &
                            first1 + a1
                        nactive = nactive + 1
                        ids(nactive) = id
                        weighted(nactive) = n32 * n1(a1) * self%weights(id)
                        denominator = denominator + weighted(nactive)
                    end do
                end do
            end do
            if (abs(denominator) < epss) denominator = sign(epss, denominator)
        end subroutine sample_basis
    end subroutine fit_nurbs
end module forcad_core_volume

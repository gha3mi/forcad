!> Stateless spline and topology operations on explicit data.
!! Scalar and batched overloads share the same kernels as the geometry types.
module forcad_core_numerics

    use forcad_core_connections, only: apply_control_correction, continuity_control_correction, &
        multipatch_compatible_trace_space, multipatch_composition_coefficients, multipatch_growth_capacity, &
        multipatch_projective_weight_scale, opposite_side, scale_control_weight, check_mesh_conformity, &
        axis_cell_limit, check_mesh_samples, resolve_mesh_cells
    use forcad_core_controls, only: check_weight, valid_weight, valid_weights
    use forcad_core_curve, only: curve_basis_point => basis_data_point, &
        curve_basis_batch => basis_data_batch
    use forcad_core_export, only: write_vtk
    use forcad_core_frames, only: plane_edge_fraction
    use forcad_core_knots, only: active_knot_multiplicity, active_knots, active_span, active_span_count, &
        check_interior_parameter, check_knot_vector, check_parameter_range, compute_knot_vector, knot_multiplicities, &
        knot_multiplicity, find_span, infer_knot_shape_2d, infer_knot_shape_3d, knot_end, knot_start, knot_tolerance, &
        map_parameter, periodic_topology, reparameterize_knots, valid_knot_vector
    use forcad_core_multipatch_volume, only: check_structured_joins, mesh_connectivity_matches
    use forcad_core_refinement, only: check_refinement, elevate_degree, insert_knot, pack_refinement_controls, &
        refinement_growth, refinement_limits, refinement_operators, remove_knots, unpack_refinement_controls
    use forcad_core_splines, only: basis_bernstein, basis_bspline, basis_through_second, basis_first_and_second, &
        basis_second, active_basis_table, basis_first_with_values, basis_bspline_der_all_active, basis_first, &
        basis_bspline_der_order, bernstein_pair, interval_ratio, tensor_basis_derivative_local, &
        tensor_basis_derivatives2_local, tensor_basis_jet
    use forcad_core_surface, only: surface_basis_point => basis_data_point, &
        surface_basis_batch => basis_data_batch
    use forcad_core_topology, only: boundary_axes, boundary_index_1d, boundary_index_2d, boundary_index_3d, &
        boundary_layer_index_1d, boundary_layer_index_2d, boundary_layer_index_3d, disjoint_set_map, &
        disjoint_set_union, exclude_interface, exterior_faces, mesh_cell_quality
    use forcad_core_volume, only: volume_basis_point => basis_data_point, &
        volume_basis_batch => basis_data_batch

    implicit none(type, external)
    private

    type :: spline_kernels
    contains

        procedure, nopass :: active_knot_multiplicity
        procedure, nopass :: active_knots
        procedure, nopass :: active_span
        procedure, nopass :: active_span_count
        procedure, nopass :: bernstein => basis_bernstein
        procedure, nopass :: bspline => basis_bspline
        procedure, private, nopass :: basis_through_second
        procedure, private, nopass :: basis_first_and_second
        procedure, private, nopass :: basis_second
        !> Evaluate B-spline basis derivatives through second order.
        !!
        !! Optional overloads return the lower derivative orders in the same call.
        generic :: second_derivatives => basis_through_second, basis_first_and_second, basis_second
        procedure, private, nopass :: active_basis_table
        procedure, private, nopass :: basis_first_with_values
        procedure, private, nopass :: basis_first
        generic :: derivatives => active_basis_table, basis_first_with_values, basis_first
        procedure, nopass :: active_derivatives => basis_bspline_der_all_active
        procedure, nopass :: derivative => basis_bspline_der_order
        procedure, nopass :: check_interior_parameter
        procedure, nopass :: check_knot_vector
        procedure, nopass :: check_parameter_range
        procedure, nopass :: knot_vector => compute_knot_vector
        procedure, private, nopass :: knot_multiplicities
        procedure, private, nopass :: knot_multiplicity
        generic :: multiplicity => knot_multiplicities, knot_multiplicity
        procedure, nopass :: elevate_degree
        procedure, nopass :: bernstein_pair
        procedure, nopass :: find_span
        procedure, private, nopass :: infer_knot_shape_2d
        procedure, private, nopass :: infer_knot_shape_3d
        generic :: infer_knot_shape => infer_knot_shape_2d, infer_knot_shape_3d
        procedure, nopass :: insert_knot
        procedure, nopass :: interval_ratio
        procedure, nopass :: check_weight
        procedure, nopass :: knot_end
        procedure, nopass :: knot_start
        procedure, nopass :: knot_tolerance
        procedure, nopass :: map_parameter
        procedure, nopass :: pack_refinement_controls
        procedure, nopass :: periodic_topology
        procedure, nopass :: check_refinement
        procedure, nopass :: refinement_growth
        procedure, nopass :: refinement_operators
        procedure, nopass :: refinement_limits
        procedure, nopass :: remove_knots
        procedure, nopass :: reparameterize_knots
        procedure, nopass :: tensor_basis_derivative_local
        procedure, nopass :: tensor_basis_derivatives2_local
        procedure, nopass :: tensor_basis_jet
        procedure, nopass :: unpack_refinement_controls
        procedure, nopass :: valid_knot_vector
        procedure, nopass :: valid_weight
        procedure, nopass :: valid_weights

        procedure, private, nopass :: curve_basis_point, curve_basis_batch
        !> Evaluate curve basis values (tgc), gradients (dtgc) or packed Hessians (d2tgc) in one pass.
        !! Each batch row is a point. At a single point, elem selects controls in the supplied order.
        !! Supply wc for rational bases. A shorter wc matching elem normalizes only the selected controls.
        generic :: curve_basis => curve_basis_point, curve_basis_batch

        procedure, private, nopass :: surface_basis_point, surface_basis_batch
        !> Evaluate surface basis values (tgc), gradients (dtgc) or packed Hessians (d2tgc) in one pass.
        !! Each batch row is a point. At a single point, elem selects controls in the supplied order.
        !! Supply wc for rational bases. A shorter wc matching elem normalizes only the selected controls.
        generic :: surface_basis => surface_basis_point, surface_basis_batch

        procedure, private, nopass :: volume_basis_point, volume_basis_batch
        !> Evaluate volume basis values (tgc), gradients (dtgc) or packed Hessians (d2tgc) in one pass.
        !! Each batch row is a point. At a single point, elem selects controls in the supplied order.
        !! Supply wc for rational bases. A shorter wc matching elem normalizes only the selected controls.
        generic :: volume_basis => volume_basis_point, volume_basis_batch
    end type spline_kernels

    type(spline_kernels), parameter, public :: splines = spline_kernels()

    type :: topology_kernels
    contains

        procedure, nopass :: exterior_faces
        procedure, nopass :: exclude_interface
        procedure, nopass :: plane_edge_fraction
        procedure, nopass :: boundary_axes
        procedure, private, nopass :: boundary_index_1d
        procedure, private, nopass :: boundary_index_2d
        procedure, private, nopass :: boundary_index_3d
        generic :: boundary_index => boundary_index_1d, boundary_index_2d, boundary_index_3d
        procedure, private, nopass :: boundary_layer_index_1d
        procedure, private, nopass :: boundary_layer_index_2d
        procedure, private, nopass :: boundary_layer_index_3d
        generic :: boundary_layer_index => boundary_layer_index_1d, boundary_layer_index_2d, boundary_layer_index_3d
        procedure, nopass :: disjoint_set_map
        procedure, nopass :: disjoint_set_union
        procedure, nopass :: export_vtk => write_vtk
        procedure, nopass :: cell_quality => mesh_cell_quality

        procedure, nopass :: check_joins => check_structured_joins
        procedure, nopass :: matches_connectivity => mesh_connectivity_matches
        procedure, nopass :: apply_control_correction
        procedure, nopass :: control_correction => continuity_control_correction
        procedure, nopass :: compatible_trace_space => multipatch_compatible_trace_space
        procedure, nopass :: composition_coefficients => multipatch_composition_coefficients
        procedure, nopass :: growth_capacity => multipatch_growth_capacity
        procedure, nopass :: projective_weight_scale => multipatch_projective_weight_scale
        procedure, nopass :: opposite_side
        procedure, nopass :: scale_control_weight
        procedure, nopass :: check_conformity => check_mesh_conformity
        procedure, nopass :: axis_cell_limit
        procedure, nopass :: resolve_cells => resolve_mesh_cells
        procedure, nopass :: check_samples => check_mesh_samples
    end type topology_kernels

    type(topology_kernels), parameter, public :: topology = topology_kernels()
end module forcad_core_numerics

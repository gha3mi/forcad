!> Core modeling API. Geometry operations are type-bound.
!! Geometry coordinates are stored as `X(i,d)`, where the first subscript is
!! the flattened control-, sample-, or element-local index and the second is
!! the physical coordinate. Tensor-product indices are flattened with the
!! first parametric direction varying fastest. Public real data use `rk`.
!!
!! **Mathematical conventions**
!!
!! A rank-\(r\) geometry maps a parameter vector
!! \(\boldsymbol{\xi}=(\xi_1,\ldots,\xi_r)\) to physical coordinates by
!!
!! \[
!! \mathbf{x}(\boldsymbol{\xi})
!!   =\sum_A R_A(\boldsymbol{\xi})\mathbf{P}_A,\qquad
!! R_A=\frac{N_Aw_A}{\sum_B N_Bw_B}.
!! \]
!!
!! Here \(N_A\) is a tensor-product B-spline basis, \(\mathbf{P}_A\) is a
!! control point, and \(w_A>0\) is its weight. Equal weights reduce \(R_A\) to
!! the polynomial B-spline basis. Curve, surface, and volume ranks are one,
!! two, and three respectively. Degrees are polynomial degrees, not orders;
!! spline order in direction \(d\) is `degree(d)+1`.
!!
!! Knot vectors are nondecreasing and use the complete NURBS representation,
!! including repeated end knots and any knots outside the active interval.
!! Parameter wrapping is an evaluation policy and is distinct from geometric
!! periodicity of the control data.
!!
!! Use %define for a custom control net, %evaluate for independent queries
!! and %sample to refresh a display grid. Check %err after fallible operations.
!! Use caller-owned diagnostics and outputs for concurrent element assembly.
module forcad_core

    use fordebug, only: diagnostic => debug

    use forcad_core_algebra, only: algebra
    use forcad_core_analysis, only: analysis_data
    use forcad_core_connections, only: connection => multipatch_connection, mesh_conflict => mesh_axis_conflict
    use forcad_core_construction, only: circular_pattern, linear_pattern, mirror_copy, pattern => geometry_pattern, &
        pattern_extent, pattern_full, pattern_step
    use forcad_core_curve, only: curve => nurbs_curve, fixed_orientation, minimum_twist
    use forcad_core_exchange, only: iges_reader
    use forcad_core_expressions, only: expression, field_input, quantity, scalar_field
    use forcad_core_frames, only: frame => coordinate_frame, plane_axes, plane_xy, plane_xz, plane_yz, world_frame
    use forcad_core_grid, only: grid, hex_face_perimeters, quad_perimeter
    use forcad_core_integration, only: integration
    use forcad_core_kinds, only: rk
    use forcad_core_model, only: feature => design_definition, response => design_response, model => parametric_model
    use forcad_core_model_sketch, only: sketch_constraint
    use forcad_core_multipatch_curve, only: multipatch_curve => nurbs_multipatch_curve
    use forcad_core_multipatch_surface, only: multipatch_surface => nurbs_multipatch_surface
    use forcad_core_multipatch_volume, only: mesh => structured_mesh_part, multipatch_volume => &
        nurbs_multipatch_volume, radial_core_count, radial_sector_count, radial_station => radial_volume_station
    use forcad_core_numerics, only: splines, topology
    use forcad_core_rays, only: surface_hit, surface_query, surface_workspace, ray_coincident, ray_found, ray_invalid, &
        ray_miss, ray_unresolved
    use forcad_core_simulation, only: simulation
    use forcad_core_surface, only: surface => nurbs_surface
    use forcad_core_transforms, only: transform => spatial_transform
    use forcad_core_volume, only: lattice => nurbs_control_lattice, volume => nurbs_volume

    implicit none(type, external)
    private

    public :: rk, iges_reader, analysis_data, simulation
    public :: feature, response, model, sketch_constraint
    public :: connection, mesh_conflict
    public :: multipatch_curve
    public :: multipatch_surface
    public :: mesh, multipatch_volume, radial_core_count, radial_sector_count, radial_station
    public :: circular_pattern, linear_pattern, mirror_copy, pattern, pattern_extent, pattern_full, pattern_step
    public :: curve, fixed_orientation, minimum_twist
    public :: surface, surface_query, surface_workspace, surface_hit
    public :: ray_coincident, ray_found, ray_invalid, ray_miss, ray_unresolved
    public :: lattice, volume
    public :: expression, field_input, quantity, scalar_field
    public :: algebra, frame, grid, hex_face_perimeters, integration, plane_axes, plane_xy, plane_xz, plane_yz, &
        quad_perimeter, splines, topology, world_frame
    public :: diagnostic, transform
end module forcad_core

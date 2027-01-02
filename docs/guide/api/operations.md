title: Operations by task

Import the names your program uses from the [public modules](index.html). Use `real(rk)` for model data and the `_rk` suffix for real literals.

```fortran
use forcad_core, only: rk, curve
```

## Geometry and construction

Import the types you need from `forcad_core`. All modeling operations are type-bound.
Use `forcad_render` for images, lights, cameras and native picking. Both modules
are independent of Qt. Studio, benchmarks and tests use these same modules.

| Module | Purpose | Guide |
| --- | --- | --- |
| `forcad_core` | NURBS geometry, multipatches, meshes, parametric models and analysis | [Fortran tasks](../core/index.html) |
| `forcad_render` | Native cells, direct queries, cameras, material data, lights and images | [Rendering from Fortran](../render/camera.html) |
| `forcad_studio` | `document` for projects, `target` and `selection` for identity, `application` and `viewport` for native Qt | [Edit a Studio project](document.html) and [control its viewport](viewport.html) |

| Object | Typical operations |
| --- | --- |
| `curve` | `%define`, `%circle`, `%arc`, `%fillet`, `%chamfer`, `%length` |
| `surface` | `%rectangle`, `%extrude`, `%revolve`, `%sweep`, `%loft`, `%fill`, `%area` |
| `volume` | `%box`, the same profile operations with surfaces, `%volume` |
| `multipatch_curve`, `multipatch_surface`, `multipatch_volume` | `%add_patch`, `%remove_patch`, `%connect`, `%disconnect`, `%check_interfaces`, `%patch`, `%dof_map` |
| `frame`, `transform` | `%define`, `%point_to_world` on a frame. `%align`, `%resolve_frame`, `%then` on a transform |
| `lattice`, `pattern` | `%fit` and `%edit_handle` on a lattice. `%placement` on a pattern and `%transform` on each copy |
| `model` | `%set_parameter`, `%parameter`, `%box`, `%volume`, `%feature`, `%design_sweep`, `%sensitivity` |
| `feature` | `%operation`, `%sources`, `%input_count`, `%input_value`, `%input_expression` |
| `expression`, `scalar_field` | Bind and compile a formula or prepare a field, then evaluate it repeatedly. |
| `mesh` | `%generate` samples a patch. `%from_samples` reads an existing grid. Use `%quality`, `%boundary`, `%section` and `%export` with native cells. |
| `analysis_data` | [Prepare sets and fields](../core/analysis-fields.html) with `%add_set` and `%add_field`. [Record steps](../core/time-series.html) with `%append_step`. |
| `simulation` | [Call a host solver](../core/simulation.html) with `%connect`, `%update`, `%poll`, `%cancel` and `%disconnect`. |
| `iges_reader` | `%open`, `%count`, `%entity_type`, `%import` |
| `camera` | `%look_at`, `%perspective`, `%orthographic`, `%fit`, `%orbit_about`, `%pan`, `%zoom` |
| `render_settings`, `render_context` | Store sampling and display values in settings. Borrow scene, lights and materials through a context during each draw. |
| `scene`, `renderer`, `image` | `scene%build`, `scene%pick`, `renderer%render` and `image%save` for HDR and PNG output |

A constructor operates on the destination. For example, `call wall%extrude(edge,vector)`
builds a surface from a curve. Check the destination's `%err` before using its
data. Use `%evaluate` for independent points or batches. Use `%sample` for a
cached grid and `%samples` to retrieve a copy.

- <a id="parametric-models-and-feature-inspection"></a>[Parametric models and feature inspection](../core/parametric-models.html#parametric-models-and-feature-inspection)
- <a id="standalone-expressions"></a>[Standalone expressions](../core/parametric-models.html#standalone-expressions)

## Built-in shapes

Choose a constructor on the type of geometry you want. The constructors below accept an optional `frame=`. Circle and ring centers use three coordinates in that frame. Their base lies in its XY plane at the given local Z. Omit the frame for World coordinates. [Construct an inclined rectangle](../studio/working-frame.html) to see how to set the axes.

| Geometry | Public constructors | Example |
| --- | --- | --- |
| Circular curve | `circle`, `half_circle`, `c_shape` | [Build a circle and extract one arc](../core/extract-bezier-element.html) |
| Rectangular or annular surface | `rectangle`, `ring`, `half_ring`, `c_shape` | [Extrude a rectangular surface](../core/extrude-a-surface.html) |
| Rectangular or annular volume | `box`, `ring`, `half_ring`, `c_shape` | [Build a tube and cut a section](../core/slice-a-volume.html) |

For a custom control lattice, use `define` with the coordinates and weights described below. To position the result, [apply a transform about a pivot](../core/transform-a-patch.html).

Semicircles and half-rings take geometric radii in model units. A radius of 3 gives
a semicircle of diameter 6.

For explicit knot data use `splines%curve_basis`, `splines%surface_basis` or
`splines%volume_basis`. Supply one point or a batch, and request any combination
of `tgc` (basis values), `dtgc` (first derivatives) and `d2tgc` (second derivatives).
An optional `wc` supplies rational weights. A single point also accepts `elem`
to select controls with either global or element-local weights.

<span id="multipatch-volumes-and-meshes"></span>

## Multipatch geometry and meshes

| Task | Public interface |
| --- | --- |
| Split touching blocks into matching patches | [`%block`](../../type/nurbs_multipatch_volume.html) returns an assembly and optional source block IDs. [Build a stepped solid](../core/build-block-volume.html). |
| Construct a solid around an axis | [`%radial`](../../type/nurbs_multipatch_volume.html) takes an array of [`radial_station`](../../type/radial_volume_station.html) values. [Set the radius profile](../core/build-radial-volume.html). |
| Mesh curves, surfaces or volumes | [Call `sample` and `mesh%from_samples`](../core/sample-a-multipatch.html) for a patch or assembly. Joined interfaces share global node IDs. |
| Join existing grids of segments, quads or hexes | `topology%check_joins` checks mapped interface counts. [`mesh%join`](../../type/structured_mesh_part.html) checks the sampled positions and assigns common node IDs. |
| Inspect exterior hex faces | `mesh%exterior(owners, sides, ok)` returns one owner cell and one local face number for each exterior face using connectivity. |
| Intersect a hex cell with a plane | [`frame%section`](../../type/coordinate_frame.html) returns edge endpoints and interpolation fractions in polygon order. |

## Grids and numerical utilities

| Name | Result |
| --- | --- |
| [`grid%ndgrid`](../../interface/ndgrid.html) | Tensor grid coordinates from two or three coordinate vectors |
| [`grid%box`](../../proc/box_controls.html) | Control coordinates for an axis-aligned rectangular volume |
| [`transform%set_euler_rotation`](../../type/spatial_transform.html) | A three-dimensional rotation matrix from three angles in radians |
| [`algebra%solve`](../../proc/solve.html) | Solution of a dense square system \(AX=B\) with one or more right-hand sides |
| [`rk`](../../module/forcad_core_kinds.html#variable-rk) | Working real kind for coordinates, weights, and parameters |

## Patch data and evaluation

Let \(N\) be the total number of control points and \(d\) the number of physical coordinates per point. For a surface with \(n_u\) controls along U and \(n_v\) along V, \(N=n_u n_v\). For a volume, \(N=n_u n_v n_w\).

| Input to `define` | Shape and convention |
| --- | --- |
| Control points, `points` | A `real(rk)` array of shape `(N, d)`. Each row is a point. U varies fastest, followed by V, then W. |
| Weights, `weights` | An optional `real(rk)` vector of length \(N\) in the same order as `points`. Each weight must be finite and positive. Omit `weights` for unit weights. |
| Explicit knots | For \(n\) control points and degree \(p\) in one direction, supply \(n+p+1\) nondecreasing knots. With one-based indexing, the active interval is \([\xi_{p+1},\,\xi_{n+1}]\). |

For a volume control with one-based indices \(i_u,i_v,i_w\), the corresponding row of `points` and `weights` is

\[
i=i_u+n_u(i_v-1)+n_u n_v(i_w-1).
\]

For a surface, omit the last term. For example, the volume control \((2,2,2)\) is row 8 when each direction has two controls. [Move this control in Fortran](../core/move-volume-control.html).

To validate a proposed weight before editing, use `call splines%check_weight(value, issue)`. For a valid control, `weight(index)` returns its effective weight, including one for implicit unit weights. `stored_weights()` returns a copy of the explicitly stored weights, or an empty array when weights are implicit. Use `coordinate_count()` to inspect the physical dimension and `has_samples()` to check the cache without copying data.

Use `evaluate` to evaluate positions at specified parameters. Use `sample` to retain a sampled grid for `export_samples`. Both `set_control_points` and `set_weights` accept the optional logical output `changed=` for a single value or a complete array. Call `sample()` to refresh an existing grid only when `changed` is true. Rejected and identical edits keep the previous samples. Check `patch%err%has_error()` to distinguish a rejection from an unchanged value.

Use `elements()` for analysis connectivity. Each row lists the active control indices on one nonzero span. Use `control_cells()`, `sample_cells()` and `parameter_cells()` for visualization. Each query uses the current grid. For mapped meshes, `sample_cells()` returns the explicit connectivity passed to [to_nurbs](../core/map-mesh-nodes.html).

See [Evaluate a surface point and its tangents](../core/evaluate-a-surface.html) for physical derivatives and [Evaluate the rational basis](../core/evaluate-rational-basis.html) for the contribution of each control point.

## Point queries, fitting, and analysis

| Public call | What it returns | Worked example |
| --- | --- | --- |
| `nearest_sample` / `closest_point` | A cached sample index and position / a location on the continuous patch with its parameters | [Compare the two surface queries](../core/project-a-point.html), [locate a point in a volume](../core/locate-a-point-in-a-volume.html) |
| `fit_bspline` | Updated controls fitted to physical observations at supplied parameters | [Fit a profile](../core/fit-a-curve.html), [fit panel heights on a grid](../core/fit-a-surface.html) |
| `fit_nurbs` | Fitted control positions and weights on the chosen spline space | [Fit a quarter-ring volume and check an independent point](../core/fit-a-volume.html) |
| `ansatz_element` | Local basis values, physical gradients and quadrature weights, with optional geometry derivatives | [Integrate a field](../core/integrate-a-surface-field.html), [differentiate arc length](../core/curve-length-sensitivity.html) |
| `assemble_sensitivities` | Patch-local derivatives combined for independent multipatch controls and log weights | [Length gradient at a shared control](../core/shared-control-sensitivity.html), [volume gradients at a shared face](../core/shared-face-volume-sensitivity.html) |
| `elements(shared=.true.)` / `interface_quadrature` | Global element connectivity / paired interface parameters and integration weights | [Solve across two volumes and verify face flux](../core/solve-two-volumes-poisson.html) |

## Rendering from Fortran

Choose [a camera or direct surface query](../render/camera.html), [define the material](../render/materials.html), [map textures](../render/textures.html) or [set up lights](../render/lighting.html). See [image output](../render/output.html) for tracing, exposure and export.

## Diagnostics

[Look up a diagnostic code](diagnostics.html) by operation. To handle a rejected edit, see [Recover from an error](../core/handle-errors.html).

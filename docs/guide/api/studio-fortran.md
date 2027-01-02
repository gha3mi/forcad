title: Studio and Fortran equivalents

Find a Studio command and a worked example using the public ForCAD API. In the examples, `project` is a [Studio document](document.html) and `design` is a [Core model](../core/parametric-models.html). A [curve](../../type/nurbs_curve.html) has one parameter direction. On a [surface](../../type/nurbs_surface.html), U and V correspond to `dir=1` and `dir=2`. A [volume](../../type/nurbs_volume.html) adds W at `dir=3`.

## Evaluate a patch

In [**Model → Measure**](../studio/measure-geometry.html#find-a-closest-point), enter a point in the displayed frame. For a volume, search one face, the exterior or the entire solid. The Assistant accepts the same search choices. Specify the frame for physical positions and derivatives. U, V and W are always patch parameters.

| ForCAD Studio | Public Fortran API |
| --- | --- |
| **Inspector → Selection → Probe** · surface position and tangents | [Use `surface%evaluate` at a parameter pair](../core/evaluate-a-surface.html). The optional derivative orders select the U or V tangent. |
| **Patch → Domain plots** · basis plot | [Evaluate a curve’s rational basis](../core/evaluate-rational-basis.html) with `basis`. |
| **Snap → Closest point** · while dragging a control point | [Project a physical point onto a surface](../core/project-a-point.html) with `closest_point`. For a solid, Studio snaps to an exterior face. A [Fortran volume query](../core/locate-a-point-in-a-volume.html) also searches its interior. |

## Construct geometry

| ForCAD Studio | Public Fortran API |
| --- | --- |
| [**Working frame → New coordinate frame**](../studio/working-frame.html) | Define a [`frame`](../../type/coordinate_frame.html) with `%define` and pass it to the constructor with `frame=`. [Build in a tilted frame](../core/build-block-volume.html). |
| [**Create → Box**](../studio/create-a-box.html) | Create a volume with `call solid%box(lengths, counts)`. [Sample the box into hexahedra](../core/sample-volume-mesh.html). |
| [**Create → From data → Sketch / Segment**](../studio/sketch-a-profile.html) | Use `project%sketch`, `project%sketch_data` and `project%sketch_edge` to create a constrained profile, inspect the solution and link a segment. |
| [**Create → From data → NURBS / Radial**](../studio/build-from-data.html) | Define control points and knots with `%define` or [build a radial multipatch](../core/build-radial-volume.html) with `%radial`. |
| [**Create → Extrude**](../studio/extrude-a-profile.html) | [`%extrude`](../../type/nurbs_surface.html) constructs a surface from a curve or a volume from a surface. [Run a volume extrusion](../core/extrude-a-surface.html). |
| [**Create → Revolve**](../studio/revolve-a-profile.html) | [`%revolve`](../../type/nurbs_surface.html) revolves a profile about an axis. [Build a quarter-cylinder wall](../core/revolve-a-profile.html). |
| [**Create → Sweep**](../studio/sweep-a-profile.html) | [`%sweep`](../../type/nurbs_surface.html) translates a profile along a path. The optional moving frame follows the path tangent to a requested tolerance. [Sweep a tilted line along a circle](../core/sweep-a-profile.html). |
| [**Create → Loft**](../studio/loft-sections.html) | [`%loft`](../../type/nurbs_surface.html) builds geometry through ordered sections. Section matching and signed parameter axes align differently parameterized inputs. [Loft between two circles](../core/loft-sections.html). |
| [**Create → Boundary fill → Surface / Volume**](../studio/fill-boundaries.html) | [Fill a block](../core/fill-from-boundaries.html) from four edges or six faces with `%fill`. |
| [**Create → Fillet / Chamfer**](../studio/round-profile-corner.html) | [Round or bevel profile corners](../core/round-a-profile-corner.html) with `%fillet` or `%chamfer`. |
| [**Model → Copies → Mirror / Linear / Circular**](../studio/pattern-geometry.html) | [Use `pattern%placement` and call `%transform` on each copy](../core/transform-a-patch.html#mirror-and-pattern-copies). |
| [**Model → Deform**](../studio/free-form-deformation.html) | [Fit and edit a NURBS control lattice](../core/free-form-deformation.html) with `lattice%fit` and `%evaluate`, then update the patch with `set_control_points`. For a linked copy, call `design%deform` on a `model` with `counts=` for the lattice dimensions. |
| [**Model → Align frames**](../studio/working-frame.html) | [Use `transform%align` with source and target frames](../core/transform-a-patch.html#align-two-frames) to map the source origin and axes onto the target. |
| [**Model → Move, Rotate, Scale**](../studio/transform-a-patch.html) | [Apply a matrix and translation with `transform`](../core/transform-a-patch.html). |

## Edit a patch

| ForCAD Studio | Public Fortran API |
| --- | --- |
| **Patch → Points + weights** · [Move a control point](../studio/change-control-point.html) | `set_control_points` replaces one coordinate by control index and physical direction, or accepts the whole control array. [Move the Z coordinate of a volume corner](../core/move-volume-control.html). |
| **Patch → Points + weights** · [Change a weight](../studio/change-weight.html) | `call curve%set_weights(value=2.0_rk, index=3)`. [Run the same edit in Fortran](../core/change-curve-weight.html). |
| **Patch → Insert knot** · [Set value and copies](../studio/insert-knot.html) | `call curve%insert_knots(knots=[0.5_rk], multiplicity=[1])`. [Check the midpoint after insertion](../core/insert-a-knot.html). |
| [**Patch → Remove knot**](../studio/remove-knot.html) | [Read the accepted count](../core/remove-a-knot.html) from `remove_knots` when only one copy can be removed. |
| [**Patch → Elevate degree**](../studio/elevate-degree.html) | [Raise the U degree of an annulus](../core/elevate-degree.html) with `elevate_degree`. |
| [**Patch → Reduce degree**](../studio/reduce-degree.html) | [Read the accepted reduction and error bound](../core/reduce-degree.html) from `reduce_degree`. |
| [**Patch → Refine**](../studio/refine-patch.html) | [Subdivide each knot span](../core/refine-a-patch.html) with `insert_knots`. For a degree increase in the same edit, call `elevate_degree` first. |
| [**Patch → Set domain**](../studio/set-domain.html) | [Map a volume's U interval to new bounds](../core/set-domain.html) with `reparameterize`. |
| **Patch → Split** · [Divide a patch](../studio/split-a-patch.html) | `call curve%split(u, lower, upper)` produces two patches. Surface and volume splits also take a parameter direction. [Check both halves of a unit cube](../core/split-a-volume.html). |
| [**Patch → Extract → Range**](../studio/extract-range.html) | [Restrict a patch to an interval](../core/extract-a-subpatch.html) and retain its geometry over that interval. |
| [**Patch → Extract → Face**](../studio/extract-face.html) or [**Section**](../studio/extract-section.html) | [Use `slice` on a volume](../core/slice-a-volume.html) to obtain a surface at a boundary or interior parameter. |
| [**Patch → Fit samples**](../studio/build-from-data.html#fit-a-sample-grid) | Create a separate fit with `project%fit_bspline` or `project%fit_nurbs`. The optional residual reports the maximum point error. |
| **Patch → Extract → Bézier** | Extract all pieces with `project%bezier` or pass `element=` to extract [one element](../core/extract-bezier-element.html). |
| **Patch → Reverse** | [Reverse a parameter direction](../core/reverse-a-patch.html) while preserving the physical patch. |
| **Model → Measure** · [Measure the selection](../studio/measure-geometry.html) | `length`, `area`, or `volume` integrates a patch of the corresponding rank. [Measurement examples](../core/measure-a-patch.html). |

## Join and mesh patches

| ForCAD Studio | Public Fortran API |
| --- | --- |
| [**Multipatch → New…**](../studio/join-volume-patches.html) | For a volume assembly, use [`multipatch_volume`](../../type/nurbs_multipatch_volume.html). [Register two members and connect their U faces](../core/join-volume-patches.html). |
| **Multipatch → Check** | The assembly's `is_valid` checks the registered connections. |
| [**Multipatch → Insert knot** or **Elevate degree**](../studio/refine-a-multipatch.html) | Studio follows the mapped interface directions and applies [`insert_knots`](../core/insert-a-knot.html) or [`elevate_degree`](../core/elevate-degree.html) to the affected members. |
| **Mesh → Generate mesh** · [one patch](../studio/mesh-a-volume.html) | `sample` samples the patch. `samples` returns nodes and `sample_cells` returns cell connectivity. [Generate 24 hex cells in Fortran](../core/sample-volume-mesh.html). |
| **Mesh → Generate mesh** · [conforming multipatch](../studio/mesh-a-multipatch.html) | [Sample the assembly with `sample`](../core/sample-a-multipatch.html) using per-patch counts or a target size. For **Match counts**, synchronize counts along joined edges or faces. For **Share nodes**, pass `conforming=.true.` to `document%generate_mesh` or call `mesh%from_samples` on the sampled assembly. [Export the complete reconstruction](../studio/export-fortran.html). |
| [**Mesh → Cut X, Cut Y or Cut Z**](../studio/inspect-mesh-interior.html#cut-the-mesh-with-a-plane) | [`frame%section`](../../type/coordinate_frame.html) computes the section polygon of one linear hex. |
| [**Mesh → Named sets**](../studio/named-sets.html) | Use `project%add_set` with one-based IDs. [Read the owner in place](document.html#read-solver-inputs) before attaching a result. |
| [**Mesh → Display fields**](../studio/display-fields.html) | [Select a component and range](viewport.html#display-and-probe-a-result) with `view%set_field_view`. |
| [**Mesh → Probe field**](../studio/display-fields.html#display-and-probe) | `project%probe_field` reads an entity by ID. `view%probe_field` samples the field at a canvas pixel. |
| [**Mesh → Simulation**](../studio/simulation.html) | [Register a host solver](document.html#register-a-simulation). Use `app%simulation("run")`, `"stop"` or `"accept"` to control it. |
| [**Mesh → Display fields → Playback**](../studio/playback.html) | Select the existing mesh with `view%set_field_view`, seek with `view%set_time` or `view%set_step` and use `view%play` and `view%pause`. |

## Appearance and lighting

| ForCAD Studio | Public Fortran API |
| --- | --- |
| [**View → Material**](../studio/appearance.html#edit-a-material) | [Read an effective finish](document.html#inspect-materials-and-lighting) with `project%material(item, paint)`. For a shared definition use its name in place of the target. |
| [**View → Material → Texture**](../studio/appearance.html#map-a-texture) | Use `project%texture` to inspect mapping and source metadata. Use `project%set_texture` for image or field edits. |
| [**View → Lighting**](../studio/appearance.html#adjust-project-lighting) | Use `project%light` to compare local and evaluated lights, `project%environment` for the sky and `project%lighting` for exposure and output settings. |

## Exchange and project operations

| ForCAD Studio | Public Fortran API |
| --- | --- |
| **Project → Export IGES** · [curve or surface](../studio/export-iges.html) | [Write a circle with `export_iges`](../core/export-curve-iges.html). |
| **Project → Export VTK** · [sampled patch geometry](../studio/export-geometry-vtk.html) | [Write a single sampled patch with `sample` and `export_samples`](../core/export-volume-vtk.html). |
| **Mesh → Export VTK** · [generated mesh](../studio/export-mesh-vtk.html) | `call project%export(grid, 'grid.vtk')` with a current mesh target. |
| **Save** (Ctrl+S) · [editable FCAD project](../studio/save-project.html) | [Save a Studio document](document.html) with `call project%save('plate.fcad')`. |
| **Project → Export Fortran** · [generate a standalone program](../studio/export-fortran.html) | `call project%export_fortran('rebuild.f90')` exports the active project. |
| **Undo** a project edit | `call project%undo()` when `project%can_undo()` is true. |

## Direct NURBS

Find **Direct NURBS** in command search, choose it in the view options for Trace and picking, or use
`call app%view%set_nurbs(.true.)`. This is a view setting. It leaves project
geometry, undo history, mesh visibility and Auto FPS unchanged. Wait for
`app%view%settled()` before querying. Use
`selection = app%view%pick(x,y,details)` with a `target` and a Render
`ray_hit` for direct face parameters. Check `details%unresolved` first.
The Assistant uses `set_workspace` with `{"view_options":{"direct_nurbs":1}}`
and `inspect_view` with `{"pick":[x,y]}` for the same operation.

Trace and secondary rays can use direct surfaces. Interactive drawing,
curves, edge and control selection, and section overlays keep their
existing display paths. Mesh cell picks retain the original cell IDs.
A precise face pick can differ from a coarse display silhouette.

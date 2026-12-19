title: Public Fortran API

Import the names your program uses from the [`forcad` module](../../module/forcad.html). Use `real(rk)` for model data and the `_rk` suffix for real literals.

```fortran
use forcad, only: rk, nurbs_curve
```

[TOC]

## Geometry and construction

| Task | Public interface |
| --- | --- |
| Define, evaluate, edit, or measure a patch | [`nurbs_curve`](../../type/nurbs_curve.html), [`nurbs_surface`](../../type/nurbs_surface.html), [`nurbs_volume`](../../type/nurbs_volume.html) |
| Define and align local axes | [`coordinate_frame`](../../type/coordinate_frame.html), [`make_coordinate_frame`](../../proc/make_coordinate_frame.html), [`frame_from_points`](../../proc/frame_from_points.html), [`frame_from_normal`](../../proc/frame_from_normal.html), [`align_frames`](../../proc/align_frames.html) |
| Mirror or repeat geometry | [`geometry_pattern`](../../type/geometry_pattern.html) and [`apply_pattern_placement`](../../proc/apply_pattern_placement.html). [Place copies around a tilted axis](../fortran/transform-a-patch.html#mirror-and-pattern-copies). |
| Construct geometry from existing profiles | [`extrude`](../../interface/extrude.html), [`revolve`](../../interface/revolve.html), [`sweep`](../../interface/sweep.html), [`loft`](../../interface/loft.html) |
| Follow a path or match section orientations | [`sweep_follow_checked`](../../interface/sweep_follow_checked.html), [`loft_matched_checked`](../../interface/loft_matched_checked.html) |
| Round or bevel several corners | [`fillet_corners_checked`](../../proc/fillet_corners_checked.html), [`chamfer_corners_checked`](../../proc/chamfer_corners_checked.html) |
| Match and fill boundary curves or faces | [`fill_matched_checked`](../../interface/fill_matched_checked.html) |
| Group patches and register their interfaces | [`nurbs_multipatch_curve`](../../type/nurbs_multipatch_curve.html), [`nurbs_multipatch_surface`](../../type/nurbs_multipatch_surface.html), [`nurbs_multipatch_volume`](../../type/nurbs_multipatch_volume.html), [`multipatch_connection`](../../type/multipatch_connection.html) |
| Integrate a physical quantity | [Curve length](../../type/nurbs_curve.html#boundprocedure-cmp_length), [surface area](../../type/nurbs_surface.html#boundprocedure-cmp_area), [volume](../../type/nurbs_volume.html#boundprocedure-cmp_volume) |

Call a generic such as `extrude` by its public name. Its reference page lists the argument types for each supported overload.

## Built-in shapes

Choose a constructor on the type of geometry you want. The constructors below accept an optional `frame=`. Circle and ring centers use three coordinates in that frame. Their base lies in its XY plane at the given local Z. Omit the frame for World coordinates. [Construct an inclined rectangle](../how-to/working-frame.html) to see how to set the axes.

| Geometry | Public constructors | Example |
| --- | --- | --- |
| Circular curve | `set_circle`, `set_half_circle`, `set_C` | [Build a circle and extract one arc](../fortran/extract-bezier-element.html) |
| Rectangular or annular surface | `set_tetragon`, `set_ring`, `set_half_ring`, `set_C` | [Extrude a rectangular surface](../fortran/extrude-a-surface.html) |
| Rectangular or annular volume | `set_hexahedron`, `set_ring`, `set_half_ring`, `set_C` | [Build a tube and cut a section](../fortran/slice-a-volume.html) |

For a custom control lattice, use `set` with the coordinates and weights described below. To position the result, [apply a transform about a pivot](../fortran/transform-a-patch.html).

## Multipatch volumes and meshes

| Task | Public interface |
| --- | --- |
| Split touching blocks into matching patches | [`build_block_volume`](../../proc/build_block_volume.html) returns an assembly and optional source block IDs. [Build a stepped solid](../fortran/build-block-volume.html). |
| Construct a solid around an axis | [`build_radial_volume`](../../proc/build_radial_volume.html) takes an array of [`radial_volume_station`](../../type/radial_volume_station.html) values. [Set the radius profile](../fortran/build-radial-volume.html). |
| Mesh a volume assembly | [Call `create` and `get_conforming_mesh`](../fortran/sample-a-multipatch.html) to obtain nodes and hexes with common interface IDs. |
| Join existing structured grids | [`check_volume_mesh_joins`](../../proc/check_volume_mesh_joins.html) checks the interfaces. [`join_volume_mesh`](../../proc/join_volume_mesh.html) assembles the connected mesh. |
| Intersect a hex cell with a plane | [`hex_plane_section`](../../proc/hex_plane_section.html) returns edge endpoints and interpolation fractions in polygon order. |

## Grids and numerical utilities

| Name | Result |
| --- | --- |
| [`ndgrid`](../../interface/ndgrid.html) | Tensor grid coordinates from two or three coordinate vectors |
| [`hexahedron_Xc`](../../proc/hexahedron_xc.html) | Control coordinates for an axis-aligned rectangular volume |
| [`rotation`](../../proc/rotation.html) | A three-dimensional rotation matrix from three angles in degrees |
| [`solve`](../../proc/solve.html) | Solution of a dense square system \(AX=B\) with one or more right-hand sides |
| [`rk`](../../module/forcad_kinds.html#variable-rk) | Working real kind for coordinates, weights, and parameters |

## Patch data and evaluation

Let \(N\) be the total number of control points and \(d\) the number of physical coordinates per point. For a surface with \(n_u\) controls along U and \(n_v\) along V, \(N=n_u n_v\). For a volume, \(N=n_u n_v n_w\).

| Input to `set` | Shape and convention |
| --- | --- |
| Control points, `Xc` | A `real(rk)` array of shape `(N, d)`. Each row is a point. U varies fastest, followed by V, then W. |
| Weights, `Wc` | An optional `real(rk)` vector of length \(N\) in the same order as `Xc`. Each weight must be finite and positive. Omit `Wc` for unit weights. |
| Explicit knots | For \(n\) control points and degree \(p\) in one direction, supply \(n+p+1\) nondecreasing knots. With one-based indexing, the active interval is \([\xi_{p+1},\,\xi_{n+1}]\). |

For a volume control with one-based indices \(i_u,i_v,i_w\), the corresponding row of `Xc` and `Wc` is

\[
i=i_u+n_u(i_v-1)+n_u n_v(i_w-1).
\]

For a surface, omit the last term. For example, the volume control \((2,2,2)\) is row 8 when each direction has two controls. [Move this control in Fortran](../fortran/move-volume-control.html).

A polynomial patch can store its unit weights implicitly. For a valid patch with no stored weights, `get_Wc()` returns an empty array. Studio shows their effective value of one in the control editor.

Use `cmp_Xg` to evaluate positions at specified parameters. Use `create` to retain a sampled grid for `export_Xg`. Both `modify_Xc` and `modify_Wc` accept the optional logical output `changed=` for a single value or a complete array. Call `create()` to refresh an existing grid only when `changed` is true. Rejected and identical edits keep the previous samples. Check `patch%err%has_error()` to distinguish a rejection from an unchanged value.

See [Evaluate a surface point and its tangents](../fortran/evaluate-a-surface.html) for physical derivatives and [Evaluate the rational basis](../fortran/evaluate-rational-basis.html) for the contribution of each control point.

## Point queries, fitting, and analysis

| Public call | What it returns | Worked example |
| --- | --- | --- |
| `nearest_point` / `nearest_point2` | A cached sample index and position / a location on the continuous patch with its parameters | [Compare the two surface queries](../fortran/project-a-point.html), [locate a point in a volume](../fortran/locate-a-point-in-a-volume.html) |
| `lsq_fit_bspline` | Updated controls fitted to physical observations at supplied parameters | [Fit a profile](../fortran/fit-a-curve.html), [fit panel heights on a grid](../fortran/fit-a-surface.html) |
| `lsq_fit_nurbs` | Fitted control positions and weights on the chosen spline space | [Fit a quarter-ring volume and check an independent point](../fortran/fit-a-volume.html) |
| `ansatz_element` | Local basis values, physical gradients and quadrature weights, with optional geometry derivatives | [Integrate a field](../fortran/integrate-a-surface-field.html), [differentiate arc length](../fortran/curve-length-sensitivity.html) |
| `assemble_sensitivities` | Patch-local derivatives combined for independent multipatch controls and log weights | [Length gradient at a shared control](../fortran/shared-control-sensitivity.html), [volume gradients at a shared face](../fortran/shared-face-volume-sensitivity.html) |
| `cmp_elem(shared=.true.)` / `interface_quadrature` | Global element connectivity / paired interface parameters and integration weights | [Solve across two volumes and verify face flux](../iga/solve-two-volumes-poisson.html) |

## Diagnostics

Check `patch%err%has_error()` before using a result. A warning can accompany a usable result. The ForDebug flag `%ok` is true only when the diagnostic is empty. Use `%has_warning()` or `%has_info()` to distinguish nonfatal notices. [Recover from a rejected edit](../fortran/handle-errors.html) shows how to reset an object before retrying.

Read the cause with `%get_code()`, `%get_category()`, `%get_location()`, `%get_message()`, `%get_suggestion()` and `%get_severity()`. Use `%format()` for plain text. A parametric model's `%message()` also includes the affected sample and feature when available.

### Constructor dimensions

With full knot vectors and `Xc`, `set` can infer the degrees. For a curve, subtract the number of point rows plus one from the knot count. For a surface or volume, ForCAD first tries each leading knot multiplicity minus one. If those degrees do not fit, exactly one valid combination must match the row count. The first parameter direction varies fastest.

For example, two knot vectors of length six with distinct knots and twelve points can define either a \(4 \times 3\) or a \(3 \times 4\) net. Use `call surface%set(u,v,Xc,degree=[1,2])` for the first layout or `degree=[2,1]` for the second. In an Assistant `nurbs` step, the corresponding field is `degrees`.

| Code | Cause | Correction |
| --- | --- | --- |
| 1009–1010 | Missing or nonpositive control counts | Supply a positive count per direction. |
| 1011–1012 | The product of control counts overflows or differs from the point count | Split an oversized net or supply one row per control point. |
| 1138 | Several degree combinations fit | Give the degree in each direction. |
| 1139 | No degree combination fits | Check the knot lengths and the number of point rows. |
| 1140–1141 | Incomplete degree or wrapping array | Supply one value per direction. |
| 1142 | Knot count exceeds the index range | Reduce the number of controls or repeated knots. |
| 1143–1145 | Inconsistent breakpoints or continuities | Supply strictly increasing breakpoints and a continuity from \(-1\) to \(p\) for each one. The value \(p\) omits that breakpoint. |
| 1146 | Precision cannot distinguish the uniform spans | Reduce the span count or increase the real precision. |

The breakpoint constructor also accepts a spline space without `Xc` for fitting. If weights are supplied, their count must still match the control count.

### Profile construction

Extrude or revolve a curve to create a surface, or a surface to create a volume. The displacement vector sets the extrusion direction and distance. `revolve` takes a signed angle in radians. Pass `single_turn=.true.` to limit the angle to one turn, as Studio and named features do.

Check the result's `%err` before using the geometry. A rejected input keeps its original diagnostic. For a strict loft, retry with section matching only when the spline spaces differ.

```fortran
! sections contains NURBS curves in their intended order.
type(nurbs_surface) :: skin

skin = loft(sections)
if (skin%err%get_code() == 1237) skin = loft_matched(sections)
if (.not. skin%err%ok) call skin%err%print()
```

Matching adjusts copies of the input sections. It does not choose their order or orientation. Supply signed axis maps when the parameter directions differ.

| Code | What to check | How to proceed |
| --- | --- | --- |
| 1147 | Signed parameter axes | Use each direction once. A negative sign reverses it. |
| 1201–1202 | Profile placement or coordinates | Place an XY profile in the working frame. Use one to three coordinates per control point. |
| 1203–1204 | Control count or memory | Reduce the number of controls or split the construction. |
| 1205–1206 | Extrusion displacement | Give a finite, nonzero vector with at least as many components as the profile. |
| 1207–1211 | Revolution axis, angle or arc count | Supply a 3D point, a nonzero axis and a nonzero signed angle within the requested limit. |
| 1212–1214 | Sweep origin, path or tolerance | Check the path and origin. For a following sweep, give a positive absolute tolerance in model units. |
| 1215–1218 | Tangent, reference or attachment | Avoid stationary points and parallel references. Supply a 3D attachment or omit it to use the start of the path. |
| 1219–1221 | Path join or closed seam | Smooth the join or split the path. For a rotational seam, use a fixed reference. |
| 1222–1224 | Sweep resolution | Increase the tolerance or use a shorter path. |
| 1230–1233 | Loft sections, degree or parameters | Use at least two sections, a positive degree below their count and strictly increasing parameters. |
| 1234–1236 | Section axes and control nets | Supply one signed axis per curve or two per surface. Use the same coordinate dimension throughout. |
| 1237 | Incompatible spline spaces | Match the wrapping, then use `loft_matched` to align degrees and knots. |
| 1238–1240 | Loft size, interpolation or weights | Simplify oversized sections. For interpolation failures, improve parameter spacing or try degree one. |
| 1241 | Exterior knots or end multiplicities | Clamp the inputs or match the exterior knots and multiplicities before lofting or filling. |

### Corners and boundary fills

Use [corner candidates](../fortran/round-a-profile-corner.html) to select interior control indices. For two adjacent corners, the outgoing setback of the first and the incoming setback of the second must add up to less than the length of their shared span. On success, `trim_points(:,:,i)` belongs to the **i**th requested corner, even if the indices are out of order.

For a [boundary fill](../fortran/fill-from-boundaries.html), inspect the result's `%err` and the returned `error` text. A rejected input keeps its original diagnostic. The text includes its one-based section number. After arrangement, `side_sources` maps U min, U max, V min, V max and, for volumes, W min and W max back to the inputs. If a shared edge fails, check both sides of that edge.

| Code | What to check | How to proceed |
| --- | --- | --- |
| 1242–1248 | Corner selection, size or profile | Select distinct turns between straight spans of an open, clamped Bézier chain. Use positive sizes. |
| 1249–1251 | Radius or setback | Keep each trim point strictly inside its span and distinct from both ends at the working precision. |
| 1252 | Overlapping trims | Reduce the two setbacks on the indicated span. |
| 1254–1258 | Boundaries | Supply four open curves or six open surfaces with compatible coordinate dimensions and clamped knots. |
| 1259–1261 | Anchor and output arrays | Use a valid input position for U min. Reserve one source index and one or two signed axes per side. |
| 1262–1270 | Gaps, duplicate sides or ambiguous orientation | Check that every corner meets two curves or three faces. Check the order of corners on each face. |
| 1271–1278 | Boundary data or basis | Check the controls, weights and knots. Use `fill_matched_checked` to align different degrees or knot vectors. |
| 1279, 1281 | Weight scaling or interior blend | Rescale boundary weights by a common factor per side or adjust boundary geometry to keep interior weights positive. |
| 1280, 1282 | Shared edge or corner | Compare the oriented control points (1280) and relative weights (1282) along the entire shared edge. |

### Mirror and patterns

Pass `diagnostic=issue` to `pattern_placement` or `apply_pattern_placement`, with `type(debug) :: issue` from ForDebug. A failed copy reports the original source or [affine transform](#affine-transforms) error when available. When a specific copy fails, the Assistant returns its one-based `copy_index` separately from the diagnostic.

| Code | What to check | How to proceed |
| --- | --- | --- |
| 1283–1285 | Copy index or mirror plane | Count additional copies from one. Mirror produces one copy and needs a nonzero, finite normal. |
| 1286–1289 | Linear spacing | Use a nonzero step or total displacement. Check the first step and the final displacement against the coordinate range. |
| 1290–1291 | Circular spacing | Use `pattern_full` for a complete ring. A step or extent that lands on the source repeats it. |
| 1292–1295 | Operation, placement, source or frame | Select a supported mode, check the source patch and frame, and prepare the placement again. |

See [mirror and pattern copies](../fortran/transform-a-patch.html#mirror-and-pattern-copies) for the single-patch and assembly calls.

### Affine transforms

Use `transform` to move control points and cached samples together. For a multipatch, call it once on the assembly. A failed operation leaves every member unchanged. Read `assembly%err` and reset it before retrying.

```fortran
real(rk), parameter :: identity(3,3) = reshape([1,0,0, 0,1,0, 0,0,1], [3,3])

! Move the assembly by five model units along the frame's local Z axis.
call assembly%transform(identity, translation=5.0_rk*frame%axes(:,3), &
                        spatial=.true., invertible=.true.)
```

`spatial=.true.` accepts a 3D map on planar geometry and adds the missing coordinates only when needed. `invertible=.true.` requires a full-rank 3D map, as in Studio. Reflections are valid. Omit this option for intentional projections.

| Code | Cause | Correction |
| --- | --- | --- |
| 1013–1015 | Wrong matrix, translation or pivot size | Match the coordinate dimension or supply a 3D spatial map. |
| 1016–1019 | Nonfinite matrix entry, displacement, pivot or angle | Supply finite values. Rotation angles are in degrees. |
| 1020–1021 | The offset or a transformed point exceeds the numerical range | Reduce the displacement or scale, or move the pivot closer. |
| 1022–1023 | Cached samples or assembly members use inconsistent dimensions | Rebuild the samples or embed the members in the same space. |
| 1024 | A spatial direction would collapse | Use nonzero factors and independent matrix columns. |
| 1025 | Invalid rotation axis | Supply a finite, nonzero direction. |

### Control edits

Curves, surfaces and volumes use the same `geometry` diagnostics. The location identifies `set`, `modify_xc` or `modify_wc`. Control indices start at one.

| Code | Cause | Correction |
| --- | --- | --- |
| 1001 | Weight index out of bounds | Select an existing control point. |
| 1002 | Weight count mismatch | Supply one weight per control point. |
| 1003 | Invalid weight | Use a finite value greater than zero. |
| 1004 | Point index out of bounds | Check the row in the control array. |
| 1005 | Coordinate direction out of bounds | Choose an existing coordinate column. |
| 1006 | Missing coordinates | Initialize the control array with at least one point and one coordinate. |
| 1007 | Nonfinite coordinate | Replace NaN or infinity with a finite coordinate. |
| 1008 | Replacement shape mismatch | Keep the array shape or pass `spatial=.true.` when promoting coordinates to XYZ. |

A shared control edit can also fail while solving for continuity. The optional `diagnostic=` output of `continuity_control_correction` distinguishes incompatible array dimensions or an invalid control map (1409), numerical range (1410), workspace limits (1411), conflicting constraints (1412), nonpositive dependent weights (1413) and malformed equations (1414).

### Knot values and parameter intervals

Use `modify_knots` to move whole interior knot groups. The curve form takes the complete vector. For a surface or volume, pass the direction first (1 for U, 2 for V, 3 for W). Moving knots can change the shape. The control points, weights and active endpoints stay fixed.

```fortran
! Move an existing group at V = 0.5 to 0.4 on a volume.
knots = volume%get_knot(2)
where (knots == 0.5_rk) knots = 0.4_rk
call volume%modify_knots(2, knots, changed)
if (volume%err%has_error()) error stop volume%err%get_message()
if (changed) call volume%create()
```

Declare `knots` as `real(rk), allocatable :: knots(:)` and `changed` as `logical`. An identical vector keeps the current samples. To change the bounds, use `reparameterize`. To change multiplicity, use `insert_knots` or [remove knots](../fortran/remove-a-knot.html). A valid removal can accept fewer copies than requested, including zero. Check `removed` before updating dependent data.

| Code | Cause | Correction |
| --- | --- | --- |
| 1101–1102 | Invalid degree or knot count | Use a degree below the control count and provide control count + degree + 1 knots. |
| 1103–1106 | Nonfinite, decreasing or over-repeated knots, or a zero-length active domain | Use finite nondecreasing groups with at most degree + 1 copies and distinct active endpoints. |
| 1107–1108 | Missing patch data or a changed knot count | Initialize the patch and start from its complete knot vector. |
| 1109–1110 | A fixed knot moved or a group split, crossed or merged | Keep the endpoints and exterior knots fixed. Move repeated values together between adjacent groups. |
| 1111–1112 | Mismatched request lengths or negative counts | Provide one nonnegative count per value. |
| 1113 | Split or linked insertion outside the open interval | Choose a value strictly between the active endpoints. |
| 1114–1116 | Invalid bounds, out-of-domain extraction or loss of distinct knots | Use finite increasing bounds. Keep extractions within the active domain and allow enough precision for each span. |
| 1117–1118 | Insertion outside the domain or above the multiplicity limit | Check the domain and existing copies. Periodic knots allow at most degree copies. |
| 1119–1120 | Unavailable removal or invalid tolerance | Use exact stored interior values, available counts and a finite nonnegative tolerance. |
| 1121 | Invalid knot direction | Choose an axis present on the patch. |

### Degree changes and refinement

Use `refine` to combine exact degree elevation and [span subdivision](../fortran/refine-a-patch.html). For example, `call surface%refine(dir=2, divisions=3, degree_steps=1)` raises the V degree by one and divides each nonempty V span into thirds. Omit `dir` on a curve. The degree increase defaults to zero. A failed operation leaves the original geometry intact.

For [degree reduction](../fortran/reduce-degree.html), check `patch%err` first. Read `reduced` and `error_bound` for the steps accepted within the tolerance. Pass `diagnostic=` with a `type(debug)` variable from `fordebug` to distinguish a warning about the next step from an error. A warning leaves the accepted geometry usable.

| Code | Cause | How to correct it |
| --- | --- | --- |
| 1121–1122 | Unknown direction or invalid source | Check the patch and select one of its parameter directions. |
| 1123–1125 | Index overflow, insufficient workspace or indistinguishable interior knots | Reduce the subdivision count or degree increase. Rescale very narrow intervals. |
| 1126 | Invalid refinement request | Set at least one division and a nonnegative degree increase. |
| 1127–1128 | Invalid elevation or refinement result | Check the degree, active knot interval and control data. |
| 1129–1130 | Error bound or homogeneous coordinates outside the numerical range | Rescale coordinates or reduce the relative weight range. |
| 1131 | Incompatible insertion topology | Check the knot values and multiplicities against the active interval. |
| 1132–1133 | Invalid reduction request | Use a decrement from zero to the current degree and a finite, nonnegative tolerance. |
| 1134 | Periodic degree limit reached | Keep at least degree one in a periodic direction. |
| 1135 | Reduced control net could not be constructed | Check the knots and control net before retrying. |
| 1136–1137 | Another step would exceed the error budget or make weights nonpositive | Keep the accepted steps or adjust the tolerance or weights as appropriate. |

### Multipatch interfaces

Use `check_connection` on a curve, surface or volume assembly to test one join in isolation. A gap elsewhere does not invalidate this result. The call leaves the connections and `group%err` unchanged.

For example, after adding two patches to `group`, test the U maximum of the first against the U minimum of the second. Declare `proposed` as `type(multipatch_connection)` from `forcad` and `issue` as `type(debug)` from `fordebug`.

```fortran
call proposed%set(1, 2, 2, 1, 0)  ! Patch, side, patch, side, continuity order
call group%check_connection(proposed, issue)
if (issue%has_error()) print *, issue%format()
```

To check an existing join, pass its one-based index instead of `proposed`. Use `call group%check_interfaces(issue)` to check the whole assembly. With `selected=[1, 3]` only those two joins are checked, using the assembly’s common origin and weight convention. Both methods accept optional nonnegative `rtol` and `atol`.

| Code | Cause | How to correct it |
| --- | --- | --- |
| 1417–1419 | Invalid patch, side or continuity order | Use the IDs returned by `add_patch` and an order supported by both normal degrees. |
| 1420–1421 | Invalid reparameterization or incompatible trace spaces | Check the derivative mapping and match tangential degrees and knots. Order zero also allows clamped nested traces. |
| 1422–1424 | Interface scaling, weight or coefficient error | Check knot scaling and boundary weights. Read the diagnostic for the failing constraint. |
| 1425–1426 | Invalid connection index or tolerance | Select an existing join and use finite, nonnegative tolerances. |
| 1427–1428 | Inconsistent coordinate dimensions or invalid assembly data | Check each member and its dimension before connecting it. |
| 1429 | Geometry fails continuity | Match the oriented boundary controls and weights, then check derivatives for higher orders. |
| 1430 | Orientation does not apply to this patch kind | Reverse surface edges or swap and flip volume face axes. |

### Mesh sizing

[Check cell counts before sampling](../fortran/sample-a-multipatch.html) with `resolve_mesh_cells`. Each entry in `conflicts` identifies the interface, both members and the corresponding axes. With synchronization off, unequal counts are allowed for separate grids.

| Code | Cause | Correction |
| --- | --- | --- |
| 1415 | Connection count outside the supplied array | Pass the number of active connections. |
| 1416 | Invalid connection metadata | Check patch IDs, sides and orientation. |
| 1501 | Node or cell indices would overflow | Reduce the counts or increase the target size. |
| 1502 | Unequal face counts on a conforming mesh | Enable synchronization or match the mapped directions. |
| 1503 | Invalid array shape or nonpositive counts | Supply a positive count for each direction and patch. |

### Volume orientation

Pass a caller-owned diagnostic to keep a warning separate from the volume's own state. The default integral uses the magnitude of the Jacobian. With `warn_reversed=.true.`, code `1301` means at least one sampled Jacobian had negative orientation. Use `strict=.true.` to reject reversed contributions instead. A quadrature check cannot establish that the map is one-to-one.

```fortran
program check_orientation
    use forcad, only: rk, nurbs_volume
    use fordebug, only: debug
    implicit none
    type(nurbs_volume) :: box, reversed
    type(debug) :: issue
    real(rk) :: volume

    call box%set_hexahedron([2._rk, 3._rk, 4._rk], [2, 2, 2])
    reversed = box%reverse(1)
    call reversed%cmp_volume(volume, err=issue, warn_reversed=.true.)
    if (issue%has_error()) error stop issue%format()
    if (issue%has_warning()) print '(a)', issue%format()
    print '(f6.2)', volume  ! 24.00
end program
```

### Face extension

`extend_face` and `prepare_face_extension` report the same cause. These codes apply to the `extend_face` location in the `multipatch` category.

| Code | Cause | Correction |
| --- | --- | --- |
| 1401 | Periodic seam | Select a face in an open direction. |
| 1402 | Existing connection | Select an unconnected exterior face. |
| 1403 | Missing member | Check the assembly member index. |
| 1404 | Invalid side | Choose a side from 1 to 6. |
| 1405 | Invalid displacement | Supply three finite components. |
| 1406 | Unsupported embedding | Use a volume with three physical coordinates. |
| 1407 | Singular face centre | Repair the mapping or choose a regular face. |
| 1408 | Zero, tangent or inward displacement | Direct the vector out of the volume. |

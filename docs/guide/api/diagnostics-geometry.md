title: Geometry and construction diagnostics

Check the input geometry and coordinate frame before changing a dimension. See also [ForCAD diagnostic codes](diagnostics.html).

## Constructor dimensions

With full knot vectors and `points`, `define` can infer the degrees. For a curve, subtract the number of point rows plus one from the knot count. For a surface or volume, ForCAD first tries each leading knot multiplicity minus one. If those degrees do not fit, exactly one valid combination must match the row count. The first parameter direction varies fastest.

For example, two knot vectors of length six with distinct knots and twelve points can define either a \(4 \times 3\) or a \(3 \times 4\) net. Use `call surface%define(u,v,Xc,degree=[1,2])` for the first layout or `degree=[2,1]` for the second. In an Assistant `nurbs` step, the corresponding field is `degrees`.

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

The breakpoint constructor also accepts a spline space without `points` for fitting. If weights are supplied, their count must still match the control count.

## Evaluation and sections

A surface or volume `slice` returns the diagnostic on the extracted patch. The fixed direction follows the source wrapping policy by default. Use `patch%slice(axis, upper, wrap=.false.)` to take the literal upper trace of a wrapped direction. Retained directions keep their original wrapping.

| Code | Cause | Correction |
| --- | --- | --- |
| 1026–1027 | Invalid frame or embedding | Supply an orthonormal frame and three coordinates per point. |
| 1028–1029 | Incomplete spline or unrepresentable sample | Check the controls, knots and weights. Rescale large coordinates. |
| 1030–1032 | Input or output of `to_nurbs` | Supply finite points spanning every parameter direction. |
| 1033–1035 | Grid dimension or extracted controls | Use two or three grid coordinates. Rescale extreme controls and weights before extraction. |
| 1036 | Invalid mapped cells | Provide one-based point indices in rows of width 2 for curves, 4 for surfaces or 8 for volumes. |
| 1150 | Invalid normalized position | Use a value from zero to one. |
| 1160–1162 | Missing knots, invalid element or unstable Bernstein extraction | Select an active span and check its knot spacing. |
| 1163–1167 | Parameter mapping or slice | Use finite, nonzero intervals and a parameter within the domain for an unwrapped slice. |
| 1168–1172 | Trace, sample grid, parameter or derivative order | Use a trace of −1, 0 or 1. Supply finite coordinates and nonnegative orders for each direction. |
| 1173–1174 | Wrapping or local derivatives exceed precision | Rescale the knot domain. |

## Profile construction

Extrude or revolve a curve to create a surface, or a surface to create a volume. The displacement vector sets the extrusion direction and distance. `%revolve` takes a signed angle in radians. Pass `single_turn=.true.` to limit the angle to one turn, as Studio and named features do.

Check the result's `%err` before using the geometry. A rejected input keeps its original diagnostic. For a strict loft, retry with section matching only when the spline spaces differ.

```fortran
! sections contains NURBS curves in their intended order.
type(surface) :: skin

skin = loft(sections)
if (skin%err%get_code() == 1237) call skin%loft(sections,match=.true.)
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
| 1237 | Incompatible spline spaces | Match the wrapping, then use `%loft` with `match=.true.` to align degrees and knots. |
| 1238–1240 | Loft size, interpolation or weights | Simplify oversized sections. For interpolation failures, improve parameter spacing or try degree one. |
| 1241 | Exterior knots or end multiplicities | Clamp the inputs or match the exterior knots and multiplicities before lofting or filling. |

## Corners and boundary fills

Use [corner candidates](../core/round-a-profile-corner.html) to select interior control indices. For two adjacent corners, the outgoing setback of the first and the incoming setback of the second must add up to less than the length of their shared span. On success, `trim_points(:,:,i)` belongs to the **i**th requested corner, even if the indices are out of order.

For a [boundary fill](../core/fill-from-boundaries.html), inspect the result's `%err` and the returned `error` text. A rejected input keeps its original diagnostic. The text includes its one-based section number. After arrangement, `side_sources` maps U min, U max, V min, V max and, for volumes, W min and W max back to the inputs. If a shared edge fails, check both sides of that edge.

| Code | What to check | How to proceed |
| --- | --- | --- |
| 1242–1248 | Corner selection, size or profile | Select distinct turns between straight spans of an open, clamped Bézier chain. Use positive sizes. |
| 1249–1251 | Radius or setback | Keep each trim point strictly inside its span and distinct from both ends at the working precision. |
| 1252 | Overlapping trims | Reduce the two setbacks on the indicated span. |
| 1254–1258 | Boundaries | Supply four open curves or six open surfaces with compatible coordinate dimensions and clamped knots. |
| 1259–1261 | Anchor and output arrays | Use a valid input position for U min. Reserve one source index and one or two signed axes per side. |
| 1262–1270 | Gaps, duplicate sides or ambiguous orientation | Check that every corner meets two curves or three faces. Check the order of corners on each face. |
| 1271–1278 | Boundary data or basis | Check the controls, weights and knots. Use `%fill` to align different degrees or knot vectors. |
| 1279, 1281 | Weight scaling or interior blend | Rescale boundary weights by a common factor per side or adjust boundary geometry to keep interior weights positive. |
| 1280, 1282 | Shared edge or corner | Compare the oriented control points (1280) and relative weights (1282) along the entire shared edge. |

## Mirror and patterns

Pass `diagnostic=issue` to `%placement`, with `type(diagnostic) :: issue` from ForCAD. A failed copy reports the original source or [affine transform](#affine-transforms) error when available. When a specific copy fails, the Assistant returns its one-based `copy_index` separately from the diagnostic.

| Code | What to check | How to proceed |
| --- | --- | --- |
| 1283–1285 | Copy index or mirror plane | Count additional copies from one. Mirror produces one copy and needs a nonzero, finite normal. |
| 1286–1289 | Linear spacing | Use a nonzero step or total displacement. Check the first step and the final displacement against the coordinate range. |
| 1290–1291 | Circular spacing | Use `pattern_full` for a complete ring. A step or extent that lands on the source repeats it. |
| 1292–1295 | Operation, placement, source or frame | Select a supported mode, check the source patch and frame, and prepare the placement again. |
| 1296 | Circular arc | Use a valid frame, positive radius and a finite nonzero sweep of at most one turn in radians. |

See [mirror and pattern copies](../core/transform-a-patch.html#mirror-and-pattern-copies) for the single-patch and assembly calls.

## Affine transforms

Use `transform` to move control points and cached samples together. For a multipatch, call it once on the assembly. A failed operation leaves every member unchanged. Read `assembly%err` and reset it before retrying.

```fortran
real(rk), parameter :: identity(3,3) = reshape([1,0,0, 0,1,0, 0,0,1], [3,3])

! Move the assembly by five model units along the frame's local Z axis.
call assembly%transform(identity, offset=5.0_rk*frame%axes(:,3), &
                        spatial=.true., invertible=.true.)
```

`spatial=.true.` accepts a 3D map on planar geometry and adds the missing coordinates only when needed. `invertible=.true.` requires a full-rank 3D map, as in Studio. Reflections are valid. Omit this option for intentional projections.

| Code | Cause | Correction |
| --- | --- | --- |
| 1013–1015 | Wrong matrix, translation or pivot size | Match the coordinate dimension or supply a 3D spatial map. |
| 1016–1019 | Nonfinite matrix entry, displacement, pivot or angle | Supply finite values. Rotation angles are in radians. |
| 1020–1021 | The offset or a transformed point exceeds the numerical range | Reduce the displacement or scale, or move the pivot closer. |
| 1022–1023 | Cached samples or assembly members use inconsistent dimensions | Rebuild the samples or embed the members in the same space. |
| 1024 | A spatial direction would collapse | Use nonzero factors and independent matrix columns. |
| 1025 | Invalid rotation axis | Supply a finite, nonzero direction. |

## Free-form deformation

Pass `diagnostic=issue` to the control lattice's `fit`, `edit_handle`, `evaluate` or `rebase` method to get the cause alongside the error text.

| Code | Cause | Correction |
| --- | --- | --- |
| 1040–1043, 1045 | Source controls, mask or lattice bounds | Include at least one movable point and at least two handles per direction. |
| 1046–1048 | Invalid handle or displacement | Select an existing handle and provide a position or an offset in the chosen frame. |
| 1049–1054 | Stale binding, pin mask or coordinate range | Match the original controls and pins. Refit after a topology change. |

## Control edits

Curves, surfaces and volumes use the same `geometry` diagnostics. The location identifies `define`, `set_control_points` or `set_weights`. Control indices start at one.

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

A shared control edit can also fail while solving for continuity. The optional `diagnostic=` output of `topology%control_correction` distinguishes incompatible array dimensions or an invalid control map (1409), numerical range (1410), workspace limits (1411), conflicting constraints (1412), nonpositive dependent weights (1413) and malformed equations (1414).

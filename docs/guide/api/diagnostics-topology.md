title: Topology, mesh and analysis diagnostics

Locate the affected member, parameter direction or cell before changing the model. See also [ForCAD diagnostic codes](diagnostics.html).

## Multipatch interfaces

Use `check_connection` on a curve, surface or volume assembly to test one join in isolation. A gap elsewhere does not invalidate this result. The call leaves the connections and `group%err` unchanged.

For example, after adding two patches to `group`, test the U maximum of the first against the U minimum of the second. Declare `proposed` as `type(connection)` from `forcad_core` and `issue` as `type(debug)` from `fordebug`.

```fortran
call proposed%define(1, 2, 2, 1, 0)  ! Patch, side, patch, side, continuity order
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
| 1431–1435 | Incompatible member split | Choose an active direction and a cut that preserves joins and wrapped seams. |
| 1436–1440 | Interface quadrature or solver rows | Check the paired rules and the shared field numbering. |
| 1441–1449 | Geometry sensitivities | Match local partials to the control layout and check nested dependencies. |
| 1450–1458 | Block layout | Use finite, positive extents with connected faces and disjoint interiors. |
| 1459–1466 | Radial layout | Check station order, radii and connected sector selections. |
| 1467–1476 | Assembly membership, topology or shared edit | Use distinct members of the same rank. Verify orientations and boundary ownership before editing shared controls. |

## Mesh sizing

Use `topology%axis_cell_limit(dimension, patch_count)` for a single-axis upper bound. For a complete grid, `call topology%check_samples(samples, issue)` checks the index budget for points and cells. Each column gives sample counts for one patch. Use `dimension=` when arrays contain extra inactive directions.

[Check cell counts before sampling](../core/sample-a-multipatch.html) with `topology%resolve_cells`. Each entry in `conflicts` identifies the interface, both members and the corresponding axes. With synchronization off, unequal counts are allowed for separate grids.

| Code | Cause | Correction |
| --- | --- | --- |
| 1415 | Connection count outside the supplied array | Pass the number of active connections. |
| 1416 | Invalid connection metadata | Check patch IDs, sides and orientation. |
| 1501 | Node or cell indices would overflow | Reduce the counts or increase the target size. |
| 1502 | Unequal face counts on a conforming mesh | Enable synchronization or match the mapped directions. |
| 1503 | Invalid array shape or nonpositive counts | Supply a positive count for each direction and patch. |
| 1504–1506 | Invalid sizing | Set a positive target size and consistent limits in each direction. |
| 1507–1511 | Mesh dimension, cells or join coordinates | Check the sampled grids, cell nodes and coincident interface points. |

Use `diagnostic=issue` on `mesh%from_samples`, `topology%check_joins` or `mesh%join` to inspect a failed join.

## Projection, fitting and integration

For `closest_point`, `ansatz`, `ansatz_element` and the measure routines, `err=issue` directs diagnostics to the caller and leaves the patch diagnostic unchanged. A failed integral may include valid contributions from other points. Check the diagnostic before using the total.

| Code | Cause | Correction |
| --- | --- | --- |
| 1302–1303 | Measure overflow or missing geometry | Check the target and the scale of the combined measure. |
| 1304–1312 | Closest-point inputs | Match the physical and parameter dimensions. Use a finite query, a valid seed and nonnegative solver limits. |
| 1313–1318 | Projection failed | Try a closer seed. For 1316 increase the iteration limit. For extreme coordinates rescale the patch. |
| 1320–1323 | Incompatible fitting data or rank deficiency | Provide enough independent samples and check the control count and weights. |
| 1324–1326 | Rational fit failed | Check the initial weights and rescale the samples. |
| 1327–1329 | Solver settings | Use a positive iteration limit and finite, nonnegative tolerances and damping. |
| 1330 | A Gauss point rounds to the span boundary | Increase the knot spacing or use higher precision. |
| 1331–1333 | Invalid Gauss rule or point | Use positive counts and a one-based point index within the rule. |

## Volume orientation

Pass a caller-owned diagnostic to keep a warning separate from the volume's own state. The default integral uses the magnitude of the Jacobian. With `warn_reversed=.true.`, code `1301` means at least one sampled Jacobian had negative orientation. Use `strict=.true.` to reject reversed contributions instead. A quadrature check cannot establish that the map is one-to-one.

```fortran
program check_orientation
    use forcad_core, only: rk, volume_t => volume
    use fordebug, only: debug
    implicit none(type, external)
    type(volume_t) :: box, reversed
    type(debug) :: issue
    real(rk) :: volume

    call box%box([2.0_rk, 3.0_rk, 4.0_rk], [2, 2, 2])
    reversed = box%reverse(1)
    call reversed%volume(volume, diagnostic=issue, warn_reversed=.true.)
    if (issue%has_error()) error stop issue%format()
    if (issue%has_warning()) print "(a)", issue%format()
    print "(f6.2)", volume  ! 24.00
end program check_orientation
```

## Face extension

`extend_face` and `prepare_face_extension` report the same cause. These codes apply to the `extend_face` location in the `multipatch` category. At this location, 201 became 1403–1405, 202 became 1401–1402, 205 became 1406 and 207 became 1407–1408.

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

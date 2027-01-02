title: Knot and degree diagnostics

Check the active knot interval, multiplicity and control counts in the affected direction. See also [ForCAD diagnostic codes](diagnostics.html).

## Knot values and parameter intervals

Use `set_knots` to move whole interior knot groups. The curve form takes the complete vector. For a surface or volume, pass the direction first (1 for U, 2 for V, 3 for W). Moving knots can change the shape. The control points, weights and active endpoints stay fixed.

```fortran
! Move an existing group at V = 0.5 to 0.4 on a volume.
knots = volume%knots(2)
where (knots == 0.5_rk) knots = 0.4_rk
call volume%set_knots(2, knots, changed)
if (volume%err%has_error()) error stop volume%err%get_message()
if (changed) call volume%sample()
```

Declare `knots` as `real(rk), allocatable :: knots(:)` and `changed` as `logical`. An identical vector keeps the current samples. To change the bounds, use `reparameterize`. To change multiplicity, use `insert_knots` or [remove knots](../core/remove-a-knot.html). A valid removal can accept fewer copies than requested, including zero. Check `removed` before updating dependent data.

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

## Degree changes and refinement

For `insert_knots`, `elevate_degree` and `refine`, request `scalar_map=` to transform one value per control or `coordinate_map=` for all coordinates packed by control. For rational geometry both maps act on Euclidean controls at the specified weights. Omit these outputs to avoid building dense maps.

Use `refine` to combine exact degree elevation and [span subdivision](../core/refine-a-patch.html). For example, `call surface%refine(direction=2, divisions=3, degree_steps=1)` raises the V degree by one and divides each nonempty V span into thirds. Omit `direction` on a curve. The degree increase defaults to zero. A failed operation leaves the original geometry intact.

For simultaneous refinement, assemble a two-row `growth` matrix. Use `splines%refinement_growth(knots, count, degree)` for each selected axis and zero columns elsewhere. The independent bounds from `splines%refinement_limits(counts, degree, growth, max_divisions, max_steps)` each assume the other operation is inactive. Check the combined request with `call splines%check_refinement(counts, degree, growth, divisions, degree_steps, issue)` before allocating intermediate grids.

For [degree reduction](../core/reduce-degree.html), check `patch%err` first. Read `reduced` and `error_bound` for the steps accepted within the tolerance. Pass `diagnostic=` with a `type(debug)` variable from `fordebug` to distinguish a warning about the next step from an error. A warning leaves the accepted geometry usable.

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

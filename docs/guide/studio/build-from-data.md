title: Create and fit geometry from data
category: Create

Paste each JSON object into the bar below the ribbon and choose **Create** or **Fit**. To use a saved object, choose **Open JSON** instead. Choose **World** as the [working frame](working-frame.html) and use model units. The ribbon supplies the operation and current selection.

## Create a basis

Choose **Create → From data → NURBS** and paste the following object.

```json
{
  "name": "Basis",
  "degrees": [1, 1],
  "knots": [[0, 0, 1, 1], [0, 0, 1, 1]],
  "points": [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]]
}
```

This defines a bilinear unit square. Supply one full knot vector per axis, in U, V, W order. Use one axis for a curve, two for a surface and three for a volume. List control points with U varying fastest. Optional positive `weights` follow the same order.

## Fit a sample grid

Select **Basis** and choose **Patch → Fit samples → B-spline**. Paste this sample grid.

```json
{
  "counts": [2, 2],
  "parameters": [[0, 0], [1, 0], [0, 1], [1, 1]],
  "points": [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 1]]
}
```

For a spreadsheet, paste a table directly into the same field. Put the counts on the first line. Each subsequent row begins with the active parameters in U, V, W order, followed by the world coordinates. Separate numbers with spaces or tabs. Semicolons also work as row breaks. The table equivalent to the JSON above is

```text
2 2
0 0  0 0 0
1 0  1 0 0
0 1  0 1 0
1 1  1 1 1
```

The status bar reports convergence, sample count and maximum residual in model units. On invalid input, correct the data in place and retry.

The last measurement raises one corner by one unit. The fitted surface has height Z = U × V, so a probe at (0.5, 0.5) gives **Z = 0.25**. The original square remains available.

- `counts` gives the number of samples along each parameter axis. Its product must equal the number of rows in each array.
- Pair every parameter row with one measured point in world coordinates. Match the coordinate count of the selected basis. Vary U fastest, then V, then W.
- **B-spline** fits control points on a nonrational basis. **NURBS** also fits weights. Optional solver inputs are `max_iterations`, `tolerance`, `regularization`, `damping` and `weight_regularization`. Tolerance controls the relative decrease in cost. The maximum point residual is a distance in model units. An unconverged rational fit adds no patch.

Choose **Patch → Extract → Bézier**. Enter the one-based element index and choose **Extract**, or choose **All** to create separate pieces for all nonempty knot spans. U varies fastest, followed by V and W. One **Undo** removes the entire set and preserves the source.

## Build a radial solid

Choose **Create → From data → Radial** and enter these two stations.

```json
{
  "name": "Hub",
  "levels": [{"z": 0, "radius": 2}, {"z": 2, "radius": 2, "control_radius": 4}]
}
```

The radius is **3** halfway up the solid. The second station gives the middle control radius for the quadratic profile between the stations. Omitting `control_radius` gives a linear change in radius.

Use positive radii and strictly increasing local Z coordinates. Each station after the first can specify `sectors` for the preceding span. Sectors 1 through 8 cover 45° each, counterclockwise from local +X. Omit the list for a full disk. Partial spans must share complete faces. To build a conforming hexahedral mesh in the same edit, include `"mesh_cells": [2, 2, 4]` alongside `levels`.

**Fortran.** See the worked fits for a [curve](../core/fit-a-curve.html), [surface](../core/fit-a-surface.html) and [volume](../core/fit-a-volume.html), [Bézier extraction](../core/extract-bezier-element.html) and the [radial solid](../core/build-radial-volume.html).

**Assistant.** Use `model.nurbs`, `model.fit-bspline`, `model.fit-nurbs`, `model.bezier` or `model.radial` with structured arguments. To extract one Bézier element, supply its one-based `element` index in U-fastest order.

For a volume with face materials, a Bézier piece keeps the original finish only on faces that touch the original exterior.
New interior faces inherit the volume material. [Extract an element in Fortran](../core/extract-bezier-element.html).

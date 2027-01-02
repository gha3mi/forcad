title: Notation and units
category: Geometry fundamentals

Read a binding in terms of **where** it acts and **what** it returns. For example, changing the third physical coordinate of a surface control point moves it in Z. The surface still has just two parameter directions.

| Quantity | Symbol | Fortran and Studio |
| --- | --- | --- |
| Parameter | \(u,v,w\) | U, V, W have direction indices 1, 2, 3. Use only the directions present on the patch. |
| Point in space | \(\mathbf x\) | X, Y, Z are components in the specified frame. State the origin and axis directions when working locally. |
| Control point | \(\mathbf P_i\) | Row \(i\) in the flattened control array. In `X(i,d)`, the second index selects the physical component. U varies fastest, then V, then W. Indices start at one. |
| Weight | \(w_i\) | Dimensionless scalar attached to one control. A unit weight is 1. |
| Degree, control count | \(p,n\) | Per direction. Order is \(p+1\). The knot vector contains \(n+p+1\) entries including repetitions. |
| Mesh size | \(h\) | A physical length. Verify whether an input counts nodes, intervals or elements. |

For a 3 × 2 control net, the control at U index 2 and V index 2 occupies row 5. See [the general indexing formula](spline-geometry.html#what-a-control-point-changes) and [edit one coordinate](move-volume-control.html).

## Physical units

Choose one length unit throughout a Core model. A length of 2 mm on each side of a cube gives an area of 4 mm² per face and a volume of 8 mm³. In Studio, [check the model and display units](../studio/choose-units.html) before comparing a result with an example. Check the stated angle unit on each binding before copying a value from a control in degrees.

## Numerical precision

Use `rk` for geometry and `dp` for Render where specified by the binding. Use kind suffixes on literals. Compare computed results with a tolerance that accounts for their scale and units. See [accuracy and error bounds](accuracy.html) and [the geometry reference](../api/operations.html#patch-data-and-evaluation).

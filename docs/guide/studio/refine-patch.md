title: Subdivide the knot spans of a patch
category: Patch

Use **Refine patch** to divide every span along a direction by the same amount.

1. Select one patch and open **Patch → Refine**.
2. In the bar below the ribbon, choose **U**, **V**, **W** or **All**. Only the directions available on the patch appear.
3. Set **Divisions** to the number of equal parts per span. Use **1** to keep existing spans or **2** to halve each span.
4. Set **Degree** to the increase. Use **+0** to preserve the degree.
5. Choose **Refine** or press **Enter**. ForCAD elevates the degree before inserting knots. When a direction runs along a shared edge or face, Studio refines the matching direction on connected members, including reversed edges and swapped face axes. One **Undo** restores all affected patches.

For the [example box](create-a-box.html), start with one span in each direction and choose **All**, **Divisions** 2 and **Degree** +0. The domain now has 2 × 2 × 2 spans. The volume remains 8 cubic units. To change cell counts, use [Mesh → Generate mesh](mesh-a-volume.html).

To add one knot at a specific parameter, [insert a knot on one patch](insert-knot.html) or [propagate it across a multipatch join](refine-a-multipatch.html).

**In Fortran**

[Subdivide the knot spans of a patch](../core/refine-a-patch.html).

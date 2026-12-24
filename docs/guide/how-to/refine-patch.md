title: Subdivide the knot spans of a patch
category: Patch editing

Use **Refine patch** to divide every span along a direction by the same amount.

1. Select one patch and open **Patch → Refine**.
2. In the bar below the ribbon, choose **U**, **V**, **W** or **All**. Only the directions available on the patch appear.
3. Set **Divisions** to the number of equal parts per span. Use **1** to keep existing spans or **2** to halve each span.
4. Set **Degree** to the increase. Use **+0** to preserve the degree.
5. Choose **Refine** or press **Enter**. ForCAD elevates the degree before inserting knots. When a direction runs along a shared edge or face, Studio refines the matching direction on connected members, including reversed edges and swapped face axes. One **Undo** restores all affected patches.

<figure class="doc-figure">
  <a href="../../media/refine-patch.webp"><img src="../../media/refine-patch.webp" width="678" height="40" alt="Refine bar set to two divisions per span and one additional degree in all directions."></a>
</figure>

To add one knot at a specific parameter, [insert a knot on one patch](insert-knot.html) or [propagate it across a multipatch join](refine-a-multipatch.html).

**Fortran equivalent.** [Subdivide the knot spans of a patch](../fortran/refine-a-patch.html).

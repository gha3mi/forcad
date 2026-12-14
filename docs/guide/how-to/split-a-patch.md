title: Split a patch
category: Patch editing

Divide a curve, surface, or volume at an interior parameter. For an assembly member, the split follows connected interfaces. To split visually, choose the split tool in **Parameter Space** and click the active ruler. The cut snaps to a nearby knot. For an exact parameter, use the ribbon command.

1. Select the patch under **Scene → Geometry**. For a multipatch, select the member to cut.
2. Choose **Patch → Split patch**. Select a parameter direction and enter an interior value in **Split at**. For example, for U in `[0, 1]`, enter `0.5` to divide the interval in half.
3. Choose **Split**. In **Scene**, the lower piece keeps the original name and the upper piece is a separate object. For an assembly, Studio also splits any neighbors crossed by the cut, including reversed or exchanged interface directions. One **Undo** restores the affected members and joins.

An existing assembly mesh becomes out of date after a split. Generate the mesh again to replace it with a conforming mesh of the new members. Undoing the split before remeshing restores the previous mesh.

<figure class="doc-figure" markdown="1">

[![Split patch dialog for Block. U is selected, its current range is 0 to 1, and Split at is 0.5.](../../media/split-volume.webp)](../../media/split-volume.webp)

<figcaption>For this unit cube, the two volumes retain U ranges [0, 0.5] and [0.5, 1].</figcaption>
</figure>

**Fortran equivalent.** [Split the unit cube](../fortran/split-a-volume.html) and check both volumes at their shared face. To add an interior span boundary while keeping one patch, [insert a knot](insert-knot.html).

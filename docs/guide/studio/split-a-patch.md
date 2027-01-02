title: Split a patch
category: Patch

Divide a curve, surface or volume into two patches. For a multipatch, the split follows connected interfaces.

1. Select the patch or assembly member in **Scene** and choose **Patch → Split**.
2. Choose **U**, **V** or **W** in **Parameter Space**.
3. Click the ruler to split at that position, snapping to a nearby knot. For an exact cut, enter an interior parameter and press **Enter** or choose **Split**.

For example, a cut at \(u=0.5\) divides a unit interval into \([0,0.5]\) and \([0.5,1]\). The lower piece keeps the original name. The upper piece appears separately in **Scene**. On the [4 × 2 × 1 box](create-a-box.html), each volume measures 4 cubic units. [Join the pieces](join-volume-patches.html) to use them as a multipatch.

ForCAD also splits neighbors crossed by the cut, including reversed or exchanged interface directions. One **Undo** restores all affected members and joins.

An existing assembly mesh becomes out of date after a split. Generate the mesh again to replace it with a conforming mesh of the new members. Undoing the split before remeshing restores the previous mesh.

**In Fortran**

[Split the unit cube](../core/split-a-volume.html) and check both volumes at their shared face. To add an interior span boundary while keeping one patch, [insert a knot](insert-knot.html).

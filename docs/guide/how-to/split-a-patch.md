title: Split a patch
category: Patch editing

Divide a curve, surface or volume into two patches. For a multipatch, the split follows connected interfaces.

1. Select the patch or assembly member in **Scene** and choose **Patch → Split**.
2. Choose **U**, **V** or **W** in **Parameter Space**.
3. Click the ruler to split at that position, snapping to a nearby knot. For an exact cut, enter an interior parameter and press **Enter** or choose **Split**.

For example, a cut at \(u=0.5\) divides a unit interval into \([0,0.5]\) and \([0.5,1]\). The lower piece keeps the original name. The upper piece appears separately in **Scene**.

<figure class="doc-figure">
  <a href="../../media/split-volume.webp"><img src="../../media/split-volume.webp" width="339" height="416" alt="The U ruler and exact split value of 0.5 in Parameter Space."></a>
</figure>

ForCAD also splits neighbors crossed by the cut, including reversed or exchanged interface directions. One **Undo** restores all affected members and joins.

An existing assembly mesh becomes out of date after a split. Generate the mesh again to replace it with a conforming mesh of the new members. Undoing the split before remeshing restores the previous mesh.

**Fortran equivalent.** [Split the unit cube](../fortran/split-a-volume.html) and check both volumes at their shared face. To add an interior span boundary while keeping one patch, [insert a knot](insert-knot.html).

title: Apply free-form deformation
category: Patch editing

1. Select a curve, surface, volume, or multipatch in **Scene**, then choose **Model → Deform** to start free-form deformation (FFD). The gold control lattice appears over the model in the main 3D view. The cyan wire previews the result. When the viewport is narrow, Studio temporarily enters Canvas Only and restores the layout when you finish. To affect only part of a patch, select its geometry controls before starting.
2. In **Handles**, drag a gold point or enter its coordinates. Use the handle number to select a point behind another one. **U row**, **V row** and **W row** move a whole row. **Weight** changes its influence. To hold geometry controls in place, turn on **Pin geometry controls** and click them in the viewer. Click a red control again to release it.
3. Choose **Apply** to commit. ForCAD checks affected joins and records one Undo for the geometry edit. **Cancel** discards the preview. You can orbit, pan and zoom throughout the edit.

### Change the control lattice

The starting lattice has three controls and degree two on each axis. Open the property selector in the viewport panel to change it.

| Property | How to edit it |
| --- | --- |
| Degree | In **Knots and degree**, choose U, V or W. **Elevate degree** or **Reduce degree** changes that axis by one. |
| Knot insertion | Enter an interior parameter and choose **Insert knot**. Repeat to increase its multiplicity. |
| Knot removal | Choose an interior value from **Stored knots** and select **Remove knot**. The list shows each value and its multiplicity. |
| Knot position | Choose a stored interior knot, enter a new value between its neighbors and select **Move stored knot**. This moves the complete knot group. |
| Tolerance | **Tol.** is the allowed geometric error for one removal or reduction, in display length units. A rejected operation keeps the current lattice. |
| Parameter interval | In **Parameter domain**, choose an axis, enter increasing **From** and **To** values, and choose **Set domain**. The geometry keeps its place inside the lattice. |

Insertion and elevation preserve the current deformation and give you more handles to work with. Moving a knot, changing a weight or dragging a handle can change the shape. Only the resulting geometry is saved. The original patch degrees, knots and weights are preserved. A two-control line therefore stays straight. [Refine the patch](refine-patch.html) first if you need more freedom to bend it. Regenerate its mesh after applying a deformation.

The Assistant can work on the same viewport preview. For example, ask it to “Preview moving the middle U row up by 2 model units and keep the bottom geometry controls pinned.” You can inspect the preview, adjust it yourself, or ask the Assistant to apply or cancel it. For a large lattice, ask for a range of handle IDs and their coordinates or weights. Geometry controls and pins can be inspected separately. Applying the deformation records one Undo.

See also [Deform a patch control net with the Fortran API](../fortran/free-form-deformation.html).

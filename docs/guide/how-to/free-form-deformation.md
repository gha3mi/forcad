title: Apply free-form deformation
category: Patch editing

1. Select a curve, surface, volume, or multipatch in **Scene**, then choose **Model → Deform** to start free-form deformation (FFD). The gold control lattice appears over the model in the main 3D view. The shaded geometry follows the handles. When the viewport is narrow, Studio temporarily enters Canvas Only and restores the layout when you finish. To affect only part of a patch, select its geometry controls before starting.
2. In **Handles**, **Coordinates** shows the working frame used to fit the lattice. Enter X, Y and Z in the displayed length unit, or select **World** to read and edit the same handle in world coordinates. Switching coordinates preserves the preview. The lattice keeps its fitted frame even if you change the project's working frame.
3. Use the handle number to select a gold point behind another one. Leave **Free drag** selected to move the point in the screen plane. Choose **Drag along X**, **Drag along Y** or **Drag along Z** to constrain the motion to one axis of the selected coordinates. The colored axis appears at the active handle. Orbit the view if the axis points toward you.
4. Choose **U row**, **V row** or **W row** to move every handle in that lattice row together. **Weight** changes a handle's influence. To hold geometry controls in place, turn on **Pin controls** and click them in the viewer. Click a red control again to release it.
5. Release a handle to commit that drag. The lattice stays open with the same handles and pins for the next edit. For exact coordinates or weights, press **Enter** in the field. Each committed edit has its own **Undo**. **Esc** cancels the current drag. Choose **Done** to close the lattice.

For example, to raise a U row by 5 mm on a tilted flange, activate the flange's working frame before choosing **Deform**. With millimeters displayed, select a handle on the row, choose **U row**, and add 5 to its current **Z** value. A handle at Z = 30 mm should read 35 mm. Select **World** to see how that move changed its world coordinates.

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

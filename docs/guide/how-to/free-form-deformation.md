title: Apply free-form deformation
category: Patch editing

1. Select a curve, surface, volume, or multipatch in **Scene**, then choose **Model → Deform** to start free-form deformation (FFD). The gold control lattice appears over the model in the main 3D view. The shaded geometry follows the handles. The lattice controls appear in the same row as other modeling tools. To affect only part of a patch, select its geometry controls before starting.
2. In **Handles**, the frame selector shows the working frame used to fit the lattice. In narrow windows it reads **Local** or disappears when only **World** is available. Enter X, Y and Z in the displayed length unit, or select **World** to read and edit the same handle in world coordinates. Switching frames changes the coordinates shown for the same point. The lattice keeps its fitted frame even if you change the project's working frame.
3. Use the handle number to select a gold point behind another one. Leave **Free** selected to move the point in the screen plane. Choose **Lock X**, **Lock Y** or **Lock Z** to constrain the motion to one axis of the selected coordinates. The colored axis appears at the active handle. Orbit the view if the axis points toward you.
4. Choose **U row**, **V row** or **W row** to move every handle in that lattice row together. **Weight** changes a handle's influence. To hold geometry controls in place, turn on **Pin** and click them in the viewer. Click a red control again to release it.
5. Release a handle to commit that drag. The lattice stays open with the same handles and pins for the next edit. For exact coordinates or weights, press **Enter** in the field. Each committed edit has its own **Undo**. **Esc** cancels the current drag. Choose **Deform** again or use **×** to close the lattice.

For example, to raise a U row by 5 mm on a tilted flange, activate the flange's working frame before choosing **Deform**. With millimeters displayed, select a handle on the row, choose **U row**, and add 5 to its current **Z** value. A handle at Z = 30 mm should read 35 mm. Select **World** to see how that move changed its world coordinates.

### Keep a linked copy

Select one linked curve, surface or volume, then choose **Model → Deform → Linked offsets**. Start with a fresh lattice, without pins or selected geometry controls.

1. Pick a handle and optionally choose a **U row**, **V row** or **W row**.
2. Enter offsets along the working frame's X, Y and Z axes and a positive, unitless **Weight**. For example, enter `0`, `0`, `Lift = 5 mm` and `Tension = 1.2`.
3. Choose **Create copy**. The source stays in place. Edit **Lift** or **Tension** in **Model → Parameters** to regenerate the copy. One **Undo** removes the copy and the parameters created with it.

The Assistant can use the same operation. For example, with the linked patch selected, pass this to `deform_selection`.

```json
{"linked_copy":{"handle":1,"row":"u","offset":[0,0,"Lift = 5 mm"],"weight":"Tension = 1.2"}}
```

For multipatches, pins, custom knots or multiple handle edits, use **Handles** to deform the selection directly.

### Change the control lattice

The starting lattice has three controls and degree two on each axis. Use the selector at the start of the bar to switch between **Handles**, **Knots** and **Domain**.

| Property | How to edit it |
| --- | --- |
| Degree | In **Knots**, choose U, V or W. **Elevate degree** or **Reduce degree** changes that axis by one. |
| Knot insertion | Enter an interior parameter and choose **Insert knot**. Repeat to increase its multiplicity. |
| Knot removal | Choose an interior value from **Stored knots** and select **Remove knot**. The list shows each value and its multiplicity. |
| Knot position | Choose a stored interior knot, enter a new value between its neighbors and select **Move knot**. This moves the complete knot group. |
| Tolerance | **Tol.** is the allowed geometric error for one removal or reduction, in display length units. A rejected operation keeps the current lattice. |
| Parameter interval | In **Domain**, choose an axis, enter increasing **From** and **To** values, and choose **Set domain**. The geometry keeps its place inside the lattice. |

Insertion and elevation preserve the current deformation and give you more handles to work with. Moving a knot, changing a weight or dragging a handle can change the shape. Direct edits save only the resulting geometry. The original patch degrees, knots and weights are preserved. A two-control line therefore stays straight. [Refine the patch](refine-patch.html) first if you need more freedom to bend it. Regenerate its mesh after applying a deformation.

The Assistant can move handles and edit lattice properties. For example, ask it to “Move the middle U row up by 2 model units and keep the bottom geometry controls pinned.” For a large lattice, ask for a range of handle IDs and their coordinates or weights.

See also [Deform a patch control net with the Fortran API](../fortran/free-form-deformation.html).

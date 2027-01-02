title: Move a control point
category: Patch

Choose **View → Controls**, select a point, and drag it in the viewport. The shape follows the point. Release to keep the move or press **Esc** to cancel. For an exact move, enter X, Y and Z in the bar below the ribbon and press **Enter**. Close the bar with **×** to keep the selection. Click the point again to reopen the fields.

To edit several controls in a table, follow these steps.

1. Select one patch under **Scene → Geometry** and open **Patch → Points + weights** (**Ctrl+E**).
2. Locate the point by its one-based index. A curve shows U, a surface shows U and V, and a volume shows U, V, and W.
3. Double-click the **X**, **Y**, or **Z** cell you want to change. Enter the new coordinate in the displayed frame and length unit. On a tilted part, increasing Z by 5 with millimeters displayed moves the control 5 mm along that frame’s Z axis. Weight is dimensionless.
4. Choose **Update points** and inspect the changed shape. **Undo** restores the previous coordinates.

**In Fortran**

[Move the same corner by its control index](../core/move-volume-control.html). For a point shared across joined patches, use the [multipatch control editor](edit-shared-control.html).

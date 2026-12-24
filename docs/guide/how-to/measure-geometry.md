title: Measure selected geometry
category: Selection and inspection

Choose **Model → Measure** when you want a numeric result. Your selection determines what appears in the **Measurements** dialog.

| To measure | Select |
| --- | --- |
| Distance and signed ΔX, ΔY, ΔZ | Two vertices, picked in order with the viewport’s vertex selection mode |
| Length | A curve in **Scene → Geometry**, or an edge in the viewport |
| Area | A surface in the tree, or a face in the viewport |
| Volume | A whole volume in the tree, or a volume assembly under **Scene → Multipatches** |

For two vertices the displacement runs from the first pick to the second, along the active working frame’s axes. Reversing the picks reverses the signs. The straight-line distance is the same in every frame.

Select a length, area, or volume result field to copy its value. A line, rectangle, or box created in Studio can be measured immediately. For example, a 2 × 3 rectangle in millimeters has area **6 mm²**. If the dialog shows area when you wanted volume, close it, select the whole solid in the tree, and measure again.

When **Show on model** is available, enable it to keep the measurement visible in the viewport after closing the dialog.

To change the displayed units, [set the display unit](choose-units.html) and repeat the measurement. **Same as model** uses the stored model unit.

### Find a closest point

Select a single patch, open **Model → Measure**, and enter the query X, Y, Z in the frame and unit shown. Choose **Find closest point** to see the physical hit, displacement from the query, distance and native parameters. On a volume:

- **Exterior** searches the six boundary faces. Picking an individual face in the list restricts the search to that face.
- **Include interior** searches the whole volume. A query inside a regular block can return the query itself, with distance zero to numerical precision.

On curved or folded geometry the result is a numerical candidate. The viewport’s closest-point snap continues to use the exterior.

<figure class="doc-figure">
  <a href="../../media/measure-plate.webp"><img src="../../media/measure-plate.webp" width="511" height="267" alt="Measurement dialog for Plate showing an area of 6 mm²."></a>
  <figcaption>This rectangular plate measures 2 mm by 3 mm. Switching the display unit to centimeters gives an area of 0.06 cm².</figcaption>
</figure>

**Fortran equivalent.** [Measure a patch](../fortran/measure-a-patch.html) gives the length, area and volume calls with runnable examples.

title: Measure selected geometry
category: Selection and inspection

Choose **Model → Measure** when you want a numeric result. Your selection determines what appears in the **Measurements** dialog.

| To measure | Select |
| --- | --- |
| Length | A curve in **Scene → Geometry**, or an edge in the viewport |
| Area | A surface in the tree, or a face in the viewport |
| Volume | A whole volume in the tree, or a volume assembly under **Scene → Multipatches** |

Select the result field to copy its value. A line, rectangle, or box created in Studio can be measured immediately. For example, a 2 × 3 rectangle in millimeters has area **6 mm²**. If the dialog shows area when you wanted volume, close it, select the whole solid in the tree, and measure again.

To change the displayed units, [set the display unit](choose-units.html) and repeat the measurement. **Same as model** uses the stored model unit.

<figure class="doc-figure">
  <a href="../../media/measure-plate.webp"><img src="../../media/measure-plate.webp" width="336" height="146" alt="Measurement dialog for Plate showing an area of 6 mm²."></a>
  <figcaption>This rectangular plate measures 2 mm by 3 mm. Switching the display unit to centimeters gives an area of 0.06 cm².</figcaption>
</figure>

**Fortran equivalent.** [Measure a patch](../fortran/measure-a-patch.html) gives the length, area and volume calls with runnable examples.

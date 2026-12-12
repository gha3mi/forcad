title: Create a box
category: Construction

Make a solid block four units wide, two deep and one high. It will appear in **Scene** as a single editable NURBS volume.

1. On Home, choose **New project** and select a working folder. In an open project, use **Project → New** to start another tab.
2. Choose **Create → Box** and click the first corner on the working plane. The width, depth and height fields appear beside it.
3. Enter **Width** `4`, **Depth** `2` and **Height** `1` in the display unit. Use **Tab** to move between fields and **Enter** to create the block. With the mouse, click a second corner and then set the height.
4. Select the new volume in **Scene**. **Model → Measure** reports 8 cubic units when the model and display units match. [Save the project](save-project.html) to keep it.

Under **Options…**, the **Placement** control sets the construction plane. To use an inclined plane, select a planar face, straight edge, or two vertices before opening **Create** and choose **Use selection**. The face normal or edge direction sets local +Z. Two vertices define an axis from the first to the second. The dialog fills the origin from the selection and allows an exact coordinate override. Circles, arcs, rectangles, cylinders and tubes use the same control. To reuse an origin and orientation across operations, [define a working frame](working-frame.html).

<figure class="doc-figure">
  <a href="../../media/create-box.webp"><img src="../../media/create-box.webp" width="577" height="286" alt="Create Box dialog for Block with origin zero and dimensions 4, 2 and 1."></a>
  <figcaption>With the default placement, the three dimensions follow the world axes. Choose project units before entering physical dimensions.</figcaption>
</figure>

The same **Create** tab has points, lines, circles and arcs under **Points & curves**, rectangles and cylindrical surfaces under **Surfaces**, and tubes next to **Box** under **Volumes**. To build from an existing profile, [extrude it](extrude-a-profile.html).

**Fortran equivalent.** For a block with its minimum corner at the origin, call `block%set_hexahedron(L=[4._rk,2._rk,1._rk], nc=[2,2,2])` on a `nurbs_volume`. [Run a complete volume measurement](../fortran/measure-a-patch.html).

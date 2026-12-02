title: Create a box
category: Construction

Make a solid block four units wide, two deep and one high. It will appear in **Scene** as a single editable NURBS volume.

1. On Home, choose **New project** and select a working folder. In an open project, use **Project → New** to start another tab.
2. Choose **Create → Box**. Name the object **Block** and leave **Origin** at `(0, 0, 0)`. The origin is the corner with the smallest X, Y and Z.
3. Enter **Width (X)** `4`, **Depth (Y)** `2` and **Height (Z)** `1`. Choose **Create**.
4. Select **Scene → Geometry → Volumes → Block**. **Model → Measure** reports a volume of 8 in cubic model units. [Save the project](save-project.html) to keep it.

<figure class="doc-figure">
  <a href="../../media/create-box.webp"><img src="../../media/create-box.webp" width="577" height="286" alt="Create Box dialog for Block with origin zero and dimensions 4, 2 and 1."></a>
  <figcaption>The three dimensions follow the world axes. Choose project units before entering physical dimensions.</figcaption>
</figure>

The same **Create** tab has points, lines, circles and arcs under **Points & curves**, rectangles and cylindrical surfaces under **Surfaces**, and tubes next to **Box** under **Volumes**. To build from an existing profile, [extrude it](extrude-a-profile.html).

**Fortran equivalent.** For a block with its minimum corner at the origin, call `block%set_hexahedron(L=[4._rk,2._rk,1._rk], nc=[2,2,2])` on a `nurbs_volume`. [Run a complete volume measurement](../fortran/measure-a-patch.html).

title: Insert a knot
category: Patch editing

Insert a knot to refine a patch while preserving its shape. At a joined face, ForCAD propagates the refinement to its neighbors.

1. Select a patch and choose **Patch → Insert knot**.
2. In **Parameter Space**, choose **U**, **V** or **W**. Set **×** to the number of copies to insert.
3. Click a gap on the ruler. For an exact position, enter a parameter strictly inside the displayed range and press **Enter** or choose **Insert**.

For example, enter \(0.5\) and set **×** to **2** to insert two copies at the midpoint of a unit interval. The available count depends on the degree and existing multiplicity. Press **Esc** to return to knot selection.

<figure class="doc-figure">
  <a href="../../media/insert-knot.webp"><img src="../../media/insert-knot.webp" width="339" height="416" alt="Parameter Space with V selected and two knot copies ready to insert at 0.5."></a>
</figure>

To start from an assembly and inspect affected members, use [Multipatch → Insert knot](refine-a-multipatch.html).

**Fortran equivalent.** [Insert a knot in a curve and check its midpoint](../fortran/insert-a-knot.html).

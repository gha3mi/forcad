title: Explore Chess in Studio

Follow a point from a patch’s parameter domain to the board, then change one dimension across four pieces. Start from [Studio Home](install.html#launch-studio).

## Open Chess

<figure class="doc-figure">
<a href="../../media/studio/home.png"><img src="../../media/studio/home.png" alt="Studio Home with the six sample projects in two rows"></a>
<figcaption>Chess is the first tile under Samples.</figcaption>
</figure>

1. Under **Samples**, choose **Chess**. Studio opens an editable copy in a project tab.
2. Drag with the right mouse button to orbit. Scroll to zoom.
3. Press **F** to fit the visible board and pieces.

To inspect the board, turn on **Meshes** in the viewport toolbar. Its 64 squares share a grid of 1,600 hexahedra. Turn **Meshes** off before selecting a volume.

## Inspect a volume patch

<figure class="doc-figure">
<a href="../../media/studio/chess-parameters.png"><img src="../../media/studio/chess-parameters.png" alt="Chess in Studio with the selected patch and its parameter space"></a>
<figcaption>Square a1 with the U basis functions and the parameter cube. Move the probe to the center to check its position.</figcaption>
</figure>

1. Expand **Scene → Geometry → Volumes**. Select **Square a1**. Press **Shift+F** for a close-up.
2. Choose **Patch → Domain plots**. Open **Inspector**.
3. In **Parameter Space**, select **Probe**. Drag inside the cube, then set U, V and W to `0.5`.
4. Compare the evaluated position with **(−175, −175, −4) mm**. The square starts at (−200, −200, −8) mm and measures 50 × 50 × 8 mm. Halfway along each parameter direction is the physical center of this rectangular patch.
5. Choose **W** in **Parameter Space**. Compare **Basis functions** and **First derivative** at the same probe position.

## Change all four rooks

Press **F** in the viewport. Open **Model → Parameters** and change `RookHeight` from 55 to 62 mm. Check the four corners of the board. The rooks share one height parameter while the other five families keep their own heights. Choose **Undo** to restore the original height.

Next, [measure a face](../studio/measure-geometry.html), [build a conforming mesh](first-mesh.html) or [try another model](../examples/index.html#studio-projects).

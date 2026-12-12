title: Inspect a layer of volume mesh cells
category: Meshing

1. Select a volume mesh under **Scene → Meshes**. If its eye is crossed out, click the eye to show it.
2. On the **Mesh** tab, enable **Meshes only** and choose **Cell layer**. Select **U**, **V**, or **W** and step through the layer numbers.
3. Enable **Pick mesh cells** and click a cell. The status bar identifies its cell, patch, and face.

<figure class="doc-figure" markdown="1">

[![A cell on the exposed middle ring of the White Rook hexahedral mesh is highlighted in magenta](../../media/mesh-cell-layer.webp)](../../media/mesh-cell-layer.webp)

<figcaption>White Rook at W layer 3 of 6. Each patch contributes a layer along its own W direction. The magenta cell is on the middle ring.</figcaption>
</figure>

Choose **Exterior** to restore the outside faces or **Full lattice** to see interior edges. Turn off **Meshes only** to show the geometry again.

## Cut the mesh with a plane

1. On the **Mesh** tab, exit sizing with **Esc** or **×** if it is open. In the **Section** row below the ribbon, choose **Cut X**, **Cut Y** or **Cut Z** to use an axis of the [working frame](working-frame.html). **Grid plane** follows the current XY, XZ or YZ grid. For a fixed cut, select a planar surface or volume face, then choose **From face…**. The cut starts at the face midpoint.
2. Drag the slider across the visible volume meshes, or enter a signed **Offset** in display units and press Enter. For example, with millimetres displayed, enter **5** for a plane 5 mm along the chosen normal from its origin. In the working frame the XY grid normal is +Z, XZ is −Y, and YZ is +X.
3. Click **Flip** to inspect the opposite half at the same position. Rotate to face the exposed surface and use **Pick mesh cells** to identify the original patch and cell. Box and lasso selection use the visible portion of each mesh.
4. Choose **No cut** to restore the full view. Section controls affect only the view in the current project tab.

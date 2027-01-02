title: Inspect a layer of volume mesh cells
category: Mesh

1. Select a volume mesh under **Scene → Meshes**. If its eye is crossed out, click the eye to show it.
2. On the **Mesh** tab, close the sizing controls with **Esc** if they are open. Choose **Cell layer**. In the viewport toolbar, turn **Meshes** on and **Geometry** off to see just the mesh.
3. Beside **Layer** below the ribbon, choose **U**, **V** or **W**. Enter a layer number. In wider windows you can also drag the slider.
4. Enable **Pick cells** and click a cell. The status bar identifies its cell, patch, and face.

On the [two-block mesh](mesh-a-multipatch.html#replace-an-existing-mesh) with four cells in each direction per block, select W layer 3. Each block contributes its own third layer of 16 cells. The local W direction follows the member, even if it is rotated relative to the world axes.

Choose **Exterior** to restore the outside faces or **Full lattice** to see interior edges. Turn on **Geometry** to show the geometry again.

## Cut the mesh with a plane

1. On the **Mesh** tab, exit sizing with **Esc** or **×** if it is open. In the bar below the ribbon, open **No cut** and choose **Cut X**, **Cut Y** or **Cut Z** to use an axis of the [working frame](working-frame.html). **Grid plane** follows the current XY, XZ or YZ grid. For a fixed cut, select a planar surface or volume face, then choose **From face…**. The cut starts at the face midpoint.
2. Drag the cut slider to position the plane by percentage, or type a signed distance in **Offset** and press **Enter**. **Exact** replaces the percentage. For example, with **mm** beside the field, enter **5** for a plane 5 mm along the chosen normal from its origin. In the working frame the XY grid normal is +Z, XZ is −Y, and YZ is +X.
3. Click **Flip** (the opposing arrows) to inspect the opposite half at the same position. Rotate to face the exposed surface and use **Pick cells** to identify the original patch and cell. Box and lasso selection use the visible portion of each mesh.
4. Choose **No cut** to restore the full view. Section controls affect only the view in the current project tab.

**Pick cells** keeps the original cell even on a section. A hit on a hex face can also identify its local face, from 1 to 6. A section cap has no original face number. For a multipatch, the cell index within a member and the global cell number can differ. The Assistant can report both and the source patch. After remeshing, pick again before using a previous result.

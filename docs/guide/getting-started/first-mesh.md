title: Build your first conforming mesh

Split one block into two patches. Join their common face and check that the mesh uses each interface node once. You need [ForCAD Studio](install.html) and a writable project folder.

## Make the two halves

1. On Home, choose **New project** and select a working folder.
2. Open **Create → Box**. Name it **Block**. Keep the origin at zero and set width, depth and height to **2**, **1** and **1**. Press **Enter**.
3. Select **Block** in **Scene → Geometry → Volumes**. Open **Patch → Split**, choose **U**, set **Split at** to **0.5** and choose **Split**.

The outer shape stays the same. In **Scene**, check that two volumes now appear. The first retains the name **Block**. Its **U max** face meets the other volume’s **U min** face.

## Join the common face

1. Choose **Multipatch → New…** and set **Patch type** to **Volume**. Name the assembly **Block assembly** and select both volumes under **Members**.
2. Under **Interfaces**, choose **Add**. Select **Block / U max** for patch A and the second volume’s **U min** for patch B.
3. Keep **Parametric**, **Order 0** and the default orientation. Both pieces inherited the same V and W directions.
4. Choose **Check interface**, then **Add interface**. Choose **Check interfaces**. Once the interface passes, choose **Create**.

If the check fails, compare the selected faces with the [interface guide](../studio/join-volume-patches.html).

## Generate and refine the mesh

1. Select **Block assembly** under **Scene → Multipatches** and choose **Mesh → Generate mesh**.
2. In **Cells**, choose **All patches**. Set U, V and W to **2** and enable **Share nodes**.
3. Select the generated mesh in **Scene → Meshes** and read the counts in the status bar.
4. Choose **Mesh → Remesh** and click **Finer** once. Check the same mesh entry again.

| Cells per patch | Total hexes | Nodes on the shared face | Distinct nodes |
| --- | ---: | ---: | ---: |
| 2 × 2 × 2 | 16 | 9 | 45 |
| 4 × 4 × 4 | 128 | 25 | 225 |

Each coarse patch contains 27 nodes. The nine nodes on the common face appear in both patches, so the mesh has 2 × 27 − 9 = 45 distinct nodes. A count of 54 means the two grids still have separate node IDs.

Press **Ctrl+S** to save the model, connections and mesh in one `.fcad` file. Next, [inspect an interior cell](../studio/inspect-mesh-interior.html) or [export the mesh to VTK](../studio/export-mesh-vtk.html).

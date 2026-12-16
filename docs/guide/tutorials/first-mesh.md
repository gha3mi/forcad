title: Build your first conforming mesh

Start with an empty project and build a solid from two volume patches. You will generate a coarse hexahedral mesh, double its resolution, and use the node count to check that the patches share their interface. You need [ForCAD Studio](../how-to/install.html) and a writable project folder.

## Make the two halves

1. On Home, choose **New project** and select a working folder.
2. Choose **Create → Box**. Name it **Block**, leave the origin at zero, and set width, depth, and height to **2**, **1**, and **1**. Press **Enter**.
3. Select **Block** under **Scene → Geometry → Volumes**. Choose **Patch → Split**, select **U**, and set **Split at** to **0.5**. Choose **Split**.

The model still looks like one block. The Scene tree now lists two volumes. The lower half keeps the original name. Its **U max** face meets the new half’s **U min** face.

## Join the common face

1. Choose **Multipatch → New…**, set **Patch type** to **Volume**, name the assembly **Block assembly**, and check both volumes under **Members**.
2. Under **Interfaces**, choose **Add**. Use **Block / U max** for patch A and the other volume’s **U min** for patch B. Keep **Parametric**, **Order 0**, and the default orientation. The V and W directions already agree because both halves came from the same box.
3. Choose **Check this interface**, then **Add to draft**. Choose **Check interfaces**. Once the interface passes, choose **Create multipatch**.

For a close-up of the [interface editor](../how-to/join-volume-patches.html), follow the two face labels in its table.

## Generate and refine the mesh

1. Select **Block assembly** under **Scene → Multipatches**. Choose **Mesh → Generate mesh**.
2. In **Cells**, choose **All patches** and enter **2** for U, V, and W. Enable **Share nodes** so the two halves use the same node IDs on the common face. The mesh updates automatically.
3. Select the new row under **Scene → Meshes** and read the counts in the status bar. Each half has eight cells. Its 27 nodes include nine on the common face, so the complete mesh has **16 cells and 45 distinct nodes**.
4. With the mesh selected, choose **Mesh → Remesh**. Choose **Finer** once to double all three counts to **4**. The same Scene entry now has **128 cells and 225 distinct nodes**. Both halves use the same 25 nodes on their common face.

<div class="doc-gallery">
  <figure class="doc-figure"><a href="../../media/first-mesh-coarse.webp"><img src="../../media/first-mesh-coarse.webp" alt="Coarse block mesh with four cells along its full length and two through its height."></a><figcaption>Two cells per direction on each half. Follow one row across the middle of the block.</figcaption></figure>
  <figure class="doc-figure"><a href="../../media/first-mesh-fine.webp"><img src="../../media/first-mesh-fine.webp" alt="The same block and camera angle with eight cells along its length and four through its height."></a><figcaption>Four cells per direction on each half. The solid keeps its dimensions.</figcaption></figure>
</div>

Press **Ctrl+S** to keep the geometry, assembly, and mesh in one `.fcad` file. Next, [pick a cell inside the volume](../how-to/inspect-mesh-interior.html) or [export the mesh to VTK](../how-to/export-mesh-vtk.html).

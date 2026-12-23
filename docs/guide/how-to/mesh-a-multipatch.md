title: Mesh a multipatch volume
category: Meshing

Generate a hexahedral mesh on a volume assembly with [joined faces](join-volume-patches.html). A conforming mesh gives cells on opposite sides of each joined face common node IDs.

For a first assembly with known counts, [build a two-patch block and refine its mesh](../tutorials/first-mesh.html).

## Set the sizing

1. Select the assembly under **Scene → Multipatches**. Choose **Multipatch → Check** and read the result in the status bar.
2. Choose **Mesh → Generate mesh**. If the assembly already has a mesh, the button reads **Remesh**.
3. In the bar below the ribbon, set **Cells** for U, V and W or choose **Size**. Enable **Match counts** and **Share nodes** for a conforming mesh. The mesh updates after a short pause. Press **Enter** to run it immediately. Each completed change takes one **Undo**.
4. Select the entry under **Scene → Meshes**. The main status bar gives its total cell and node counts. Click the eye beside the mesh to show it if hidden.

<figure class="doc-figure">
  <a href="../../media/mesh-counts.webp"><img src="../../media/mesh-counts.webp" width="1156" height="40" alt="The Bracket mesh bar shows Mixed for U, V and W, with Match counts and Share nodes checked."></a>
</figure>

| Control | When to use it |
| --- | --- |
| **Cells** | Enter a count along each direction. **Mixed** keeps the individual counts. The model shows their range. |
| **ƒx** | [Use parameter expressions](mesh-a-volume.html#drive-sizing-with-parameters) for counts across the assembly. Individual patch overrides use fixed counts. |
| **All patches** | Choose **All patches** to edit the assembly together or select one member to edit its counts. |
| **Size** | Enter a positive target length in the unit shown beside the field. **Size** applies to the whole assembly. |
| **Coarser** and **Finer** | Use the grid buttons beside the inputs to adjust the selected member or all patches. **Finer** doubles each count. **Coarser** halves each count and rounds up. In **Size** mode they halve or double the length instead. |
| **Match counts** | Adjust cell counts automatically along the mapped directions of joined faces. In narrow windows this option reads **Sync**. Hover over **Cells** for the total. A swap in face orientation can pair U on one member with V on the other. |
| **Share nodes** | Give coincident nodes on joined faces a common ID. If **Match counts** is off, the face grids must already match. |

## Replace an existing mesh

In the bundled **Chess** project, filter Scene for **White Rook** and select the **a1** assembly. Remesh at a **Size** of **1.5** with **Match counts** and **Share nodes** enabled. Then select its mesh under **Meshes**, open **Remesh** again, and set **Cells** to **3 × 3 × 3**. Keep the mesh’s eye open in Scene. In the viewport toolbar, turn **Meshes** on and **Geometry** off to inspect the grid.

<div class="doc-gallery">
  <figure class="doc-figure">
    <a href="../../media/rook-mesh-target.webp"><img src="../../media/rook-mesh-target.webp" width="348" height="480" alt="White Rook with the finer, target-size mesh visible across the crown, stem and foot."></a>
    <figcaption>Target size 1.5. The 108 members produce 22,912 cells and 25,023 nodes.</figcaption>
  </figure>
  <figure class="doc-figure">
    <a href="../../media/rook-mesh-shared.webp"><img src="../../media/rook-mesh-shared.webp" width="348" height="480" alt="The same rook after remeshing, with wider grid cells on the stem and base."></a>
    <figcaption>Shared counts of 3 × 3 × 3 give 27 cells per member, or 2,916 cells and 3,505 nodes in total.</figcaption>
  </figure>
</div>

Remeshing updates the same Scene entry and keeps its name and visibility. A selected assembly or mesh stays selected. If you started from a picked cell, the updated mesh becomes the selection. Pick a cell again to inspect its new index. **Undo** restores the previous mesh in one step.

After editing geometry, the [mesh update mode](mesh-a-volume.html#update-meshes-after-geometry-edits) also applies to assemblies. Studio reuses the saved interface settings. If a new member has no individual cell counts, open **Remesh** and assign them.

[Inspect an interior layer](inspect-mesh-interior.html) or [export the finished mesh as VTK](export-mesh-vtk.html).

**Fortran equivalent.** [Size grids on connected volumes](../fortran/sample-a-multipatch.html) shows per-patch counts and target-size sampling. [How multipatch meshes share nodes](../explanation/multipatch.html) explains interface orientation and the distinction between synchronized grids and shared node IDs.

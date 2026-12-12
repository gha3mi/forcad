title: Mesh a multipatch volume
category: Meshing

Generate a hexahedral mesh on a volume assembly with [joined faces](join-volume-patches.html). A conforming mesh gives cells on opposite sides of each joined face common node IDs.

For a first assembly with known counts, [build a two-patch block and refine its mesh](../tutorials/first-mesh.html).

## Set the sizing

1. Select the assembly under **Scene → Multipatches**. Choose **Multipatch → Check interfaces** and read the result in the status bar.
2. Choose **Mesh → Generate mesh…**. If the assembly already has a mesh, the button reads **Remesh…**.
3. In the viewport strip, set U, V and W counts or choose **Target size**. Enable **Conforming** and choose **Generate**. For an existing mesh, changing a value starts remeshing after a short pause. The previous mesh remains available until its replacement is ready. One Undo restores it.
4. Select the entry under **Scene → Meshes**. The main status bar gives its total cell and node counts. Click the eye beside the mesh to show it if hidden.

| Sizing method | When to use it |
| --- | --- |
| **Cells** | Type a count to set it for every member along that axis. **Mixed** keeps the individual counts. The model shows their range. |
| **Coarser** and **Finer** | Use the grid buttons beside the inputs to adjust every patch together. **Finer** doubles each count. **Coarser** halves each count and rounds up. In **Target size** mode they halve or double the length instead. |
| **Options… → Per patch** | Enter different counts for each member. On each joined face, match the counts along its two mapped directions. A swap in the face orientation can pair U on one member with V on the other. |
| **Target size** | Enter a positive **Target cell size** in the displayed length unit. Under **Options…**, **Synchronize joined directions** matches interface counts and the table updates as the target size changes. |

<figure class="doc-figure" markdown="1">

[![White Rook target size 1.5 with synchronized directions, estimated cells per member and Conforming hex mesh selected](../../media/mesh-counts.webp)](../../media/mesh-counts.webp)

<figcaption>The first core patch has 8 × 8 × 1 cells and the first sector has 7 × 8 × 1. Only the corresponding directions along a join must match.</figcaption>
</figure>

## Replace an existing mesh

In the bundled **Chess** project, filter Scene for **White Rook** and select the **a1** assembly. Remesh at a **Target size** of **1.5** with synchronized directions and conforming hexes. Then select its mesh under **Meshes**, open **Remesh…** again, and set **Cells** to **3 × 3 × 3**. Enable the mesh’s eye and **Mesh → Meshes only** to see the new grid.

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

[Inspect an interior layer](inspect-mesh-interior.html) or [export the finished mesh as VTK](export-mesh-vtk.html).

**Fortran equivalent.** [Size grids on connected volumes](../fortran/sample-a-multipatch.html) shows per-patch counts and target-size sampling. [How multipatch meshes share nodes](../explanation/multipatch.html) explains interface orientation and the distinction between synchronized grids and shared node IDs.

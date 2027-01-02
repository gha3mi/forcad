title: Mesh a multipatch
category: Mesh

Choose **Share nodes** on a checked assembly to give matching nodes a common ID across its explicit joins. Coincident but unconnected members retain separate IDs.

| Members | Cells | What must match at a join |
| --- | --- | --- |
| Curves | Segments | Endpoint position. Each member can have a different count. |
| Surfaces | Quads | Positions and the count along the edge, including reversed edges. |
| Volumes | Hexes | Positions and both tangential counts after any direction swap or reversal on [joined faces](join-volume-patches.html). |

For a first assembly with known counts, [build a two-patch block and refine its mesh](../getting-started/first-mesh.html).

## Set the sizing

1. Select the assembly under **Scene → Multipatches**. Choose **Multipatch → Check** and read the result in the status bar.
2. Choose **Mesh → Generate mesh**. If the assembly already has a mesh, the button reads **Remesh**.
3. In the bar below the ribbon, set **Cells** in the available directions, or choose **Size**. For joined surfaces or volumes, enable **Match counts** to synchronize the interface. Enable **Share nodes** to connect the grid. The mesh updates after a short pause. Press **Enter** to run it immediately. Each completed change takes one **Undo**.
4. Select the entry under **Scene → Meshes**. The main status bar gives its total cell and node counts. Click the eye beside the mesh to show it if hidden.

| Control | When to use it |
| --- | --- |
| **Cells** | Enter a count along each direction. **Mixed** keeps the individual counts. The model shows their range. |
| **ƒx** | [Use parameter expressions](mesh-a-volume.html#drive-sizing-with-parameters) for counts across the assembly. Individual patch overrides use fixed counts. |
| **All patches** | Choose **All patches** to edit the assembly together or select one member to edit its counts. |
| **Size** | Enter a positive target length in the unit shown beside the field. **Size** applies to the whole assembly. |
| **Coarser** and **Finer** | Use the grid buttons beside the inputs to adjust the selected member or all patches. **Finer** doubles each count. **Coarser** halves each count and rounds up. In **Size** mode they halve or double the length instead. |
| **Match counts** | Adjust cell counts automatically along matched edges or faces. In narrow windows this option reads **Sync**. Hover over **Cells** for the total. A swap in face orientation can pair U on one member with V on the other. |
| **Share nodes** | Assign a common ID at each joined node. If **Match counts** is off, the interface counts must already match. Sharing also checks positions. |

**Cells** starts with **Match counts** off. **Size** starts with it on. Reopening the same sizing method restores the saved choice.
When you inspect another member, the fields retain its requested counts. The total reflects the resolved mesh.

## Inspect cell quality

Select a current mesh and open **Inspector**. Set **Quality threshold** between 0 and 1, then choose **Check**. Use **Locate** to highlight successive findings on this page and **Next** to continue scanning. A negative scaled Jacobian indicates inversion. A low edge ratio can also flag a deliberately slender cell. The checks sample each cell and cannot rule out every interior fold.

Remeshing changes cell identities. Inspect the new mesh before acting on a previous finding. For the same checks from code or chat, [read the mesh quality page in Fortran](../api/document.html#share-nodes-and-check-cells) or [ask the Assistant to compare grid sizes and inspect cells](../assistant/preview-mesh-sizing.html).

## Check the node count

Use a pair of members with exactly one full join. Each cell direction with `n` cells contributes `n + 1` node positions. Add the two member totals, then subtract the nodes on the common boundary once when **Share nodes** is enabled.

| Members and requested counts | Cells | Separate nodes | Shared nodes |
| --- | ---: | ---: | ---: |
| Curves, 2 and 4 | 6 segments | 3 + 5 = 8 | 8 − 1 = 7 |
| Surfaces, 2 × 4 and 4 × 4, joined along the four-cell edges | 24 quads | 15 + 25 = 40 | 40 − 5 = 35 |
| Volumes, 2 × 2 × 2 on both | 16 hexes | 27 + 27 = 54 | 54 − 9 = 45 |

## Replace an existing mesh

1. Start with the [joined volumes](join-volume-patches.html). Give both volumes **2 × 2 × 2** cells and enable **Share nodes**. Check for **16 cells and 45 nodes**.
2. Select the mesh and choose **Remesh**. Choose **All patches** and **Finer**. Each block now has 4 × 4 × 4 cells and 5 × 5 × 5 node positions.
3. Check for **128 cells and 225 nodes**. The common face accounts for 25 shared positions. Turn **Meshes** on and **Geometry** off to see the grid alone.

Remeshing updates the same Scene entry and keeps its name and visibility. A selected assembly or mesh stays selected. If you started from a picked cell, the updated mesh becomes the selection. Pick a cell again to inspect its new index. **Undo** restores the previous mesh in one step.

After editing geometry, the [mesh update mode](mesh-a-volume.html#update-meshes-after-geometry-edits) also applies to assemblies. Studio reuses the saved interface settings. If a new member has no individual cell counts, open **Remesh** and assign them.

[Inspect an interior layer](inspect-mesh-interior.html) or [export the finished mesh as VTK](export-mesh-vtk.html).

**In Fortran**

[Size grids on connected volumes](../core/sample-a-multipatch.html) shows per-patch counts and target-size sampling. [How multipatch meshes share nodes](../core/multipatch.html) explains interface orientation and the distinction between synchronized grids and shared node IDs.

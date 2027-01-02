title: Preview mesh sizing on a multipatch
category: Design

Select a curve, surface or volume assembly in **Scene** and enable **Studio tools**. Choose a target cell size in project units, counts for the active directions, or individual counts per patch. Share nodes at joined endpoints, edges or faces. Counts along joined curves can differ.

For a [joined pair of volumes](../studio/join-volume-patches.html), ask for an estimate.

> Preview a conforming hex mesh for the selected assembly. Aim for 2 model units per cell. Show the total cells and which patch directions need different counts at a join. Wait before generating it.

1. Compare the requested counts with the synchronized counts. On a shared edge, one tangential count must match. On a shared face, both tangential counts must match after accounting for a swap or reversal. The normal counts can differ.
2. Check the final cell total. If the result is too large, ask for a larger target size or lower counts and preview again. If a conforming mesh is blocked by incompatible counts, ask the Assistant to synchronize the joined directions or specify compatible counts yourself.
3. Ask the Assistant to generate the reviewed mesh. A change to the project or sizing requires a fresh preview. Verify the element and node counts and the conforming flag in the result. One **Undo** restores the state before generation.

## Check a surface mesh

Join the full four-cell edges of grids with 2 × 4 and 4 × 4 quads. Ask for the mesh using the active assembly and the two member IDs.

> Use the existing counts and share the nodes on the common edge. Check that the mesh has 24 quads and 35 unique nodes. Report the first cell with a quality issue, if any.

To [link the mesh to project parameters](../studio/mesh-a-volume.html#drive-sizing-with-parameters), ask for a target size of `Width/10` or uniform counts such as `["2*Cuts", 4, 2]`. Use a Length parameter for `Width` and a Number for `Cuts`. The Assistant can preview and generate the same expression.

## Check cell quality

To investigate a particular cell, ask the Assistant to check mesh quality, then click a finding to highlight it. The check samples the scaled Jacobian and edge-length ratio at the corners and center. An inversion between sample points can go undetected.

To set the counts yourself, see [Mesh a multipatch assembly](../studio/mesh-a-multipatch.html).

For every affected cell, request `inspect_mesh_quality` with `stop_on_full=true`. Pass the returned `mesh_revision` and `next_offset` on each subsequent page. Restart after remeshing. [Compare the scan with Fortran](../api/document.html#share-nodes-and-check-cells).

Once the mesh is current, [check a named region or a result](simulation.html).

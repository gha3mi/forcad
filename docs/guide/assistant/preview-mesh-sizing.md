title: Preview mesh sizing on a volume assembly

Select a volume assembly in **Scene** and enable **Studio tools**. Choose a target cell size in project units, one set of U/V/W counts for all patches, or individual counts per patch.

> Preview a conforming hex mesh for the selected assembly. Aim for 2 model units per cell. Show the total cells and which patch directions need different counts at a join. Wait before generating it.

1. Compare the requested counts with the synchronized counts. On a shared face, the two tangential directions must agree after accounting for a swap or reversal. The normal counts can differ.
2. Check the final cell total. If the result is too large, ask for a larger target size or lower counts and preview again. If a conforming mesh is blocked by incompatible counts, ask the Assistant to synchronize the joined directions or specify compatible counts yourself.
3. Ask the Assistant to generate the reviewed mesh. A change to the project or sizing requires a fresh preview. Verify the element and node counts and the conforming flag in the result. One **Undo** restores the state before generation.

To [link the mesh to project parameters](../how-to/mesh-a-volume.html#drive-sizing-with-parameters), ask for a target size of `Width/10` or uniform counts such as `["2*Cuts", 4, 2]`. Use a Length parameter for `Width` and a Number for `Cuts`. The Assistant can preview and generate the same expression.

To investigate a particular cell, ask the Assistant to check mesh quality, then click a finding to highlight it. The check samples the scaled Jacobian and edge-length ratio at the corners and centre. An inversion between sample points can go undetected.

To set the counts yourself, see [Mesh a multipatch assembly](../how-to/mesh-a-multipatch.html).

title: Mesh a curve, surface, or volume
category: Meshing

Use cell counts to control the number of segments, quadrilaterals, or hexahedra on a single patch.

1. Select a curve, surface, or volume under **Scene → Geometry**. Choose **Mesh → Generate mesh**.
2. Choose **Cells** in the bar above the viewport. Enter a count for each available direction. The mesh updates automatically after a short pause. Press **Enter** to run it immediately.
3. Select the new entry under **Scene → Meshes** and check the cell and node counts in the status bar. To change the resolution, choose **Mesh → Remesh** with the mesh selected.

| Example patch | Cell counts | Generated cells | Nodes |
| --- | --- | ---: | ---: |
| Line | U = 4 | 4 segments | 5 |
| Rectangle | U = 4, V = 3 | 12 quadrilaterals | 20 |
| Box | U = 4, V = 3, W = 2 | 24 hexahedra | 60 |

## Drive sizing with parameters

Under **Model → Parameters**, define a Number such as `Cuts = 4` or a Length such as `Width = 20 mm`.

- In **Cells**, switch on **ƒx**. Enter `2*Cuts` for U, `Cuts` for V and `2` for W. This gives 64 hexes. Counts must evaluate to positive whole numbers.
- In **Size**, enter `=Width/10` to target 2 mm. Studio estimates counts from the geometry.

Changing a referenced parameter marks the mesh for regeneration. Use **Update stale** in manual mode. Switching off **ƒx** or replacing a size expression with a number returns to fixed sizing.

## Example

The screenshots show the box. Start with **Create → Box** to try the same counts.

<figure class="doc-figure">
    <a href="../../media/volume-mesh-counts.webp">
      <picture>
        <source media="(max-width: 32rem)" srcset="../../media/volume-mesh-counts-detail.webp" width="348" height="40">
        <img src="../../media/volume-mesh-counts.webp" width="1156" height="40" alt="The U, V and W cell counts are set to 4, 3 and 2.">
      </picture>
    </a>
    <figcaption>Enter counts along the patch’s parametric directions.</figcaption>
</figure>

<figure class="doc-figure">
    <a href="../../media/volume-mesh-grid.webp"><img src="../../media/volume-mesh-grid.webp" width="383" height="429" alt="Exterior of the generated block mesh. Its top face shows a four-by-three grid, and the side faces show two layers."></a>
    <figcaption>The top surface has 12 quadrilateral faces. Two layers fill the volume.</figcaption>
</figure>

## Update meshes after geometry edits

When a source changes, **Scene → Meshes** marks its mesh **Needs update**. Studio hides the old cells and excludes them from picking. Choose a policy under **Mesh → Updates**.

| Mode | When the mesh rebuilds |
| --- | --- |
| **Manual** (default) | Choose **Update stale** to rebuild all outdated meshes in one Undo step. |
| **Automatic** | After a geometry edit ends and the mouse is released. |
| **Deferred** | After half a second without another edit. Useful when changing several dimensions. |

Automatic and deferred updates share the geometry edit’s Undo step. Rebuilding keeps fixed cell counts or recalculates them from the saved target size. If a mesh still needs an update, check its source and choose **Remesh** to adjust the sizing.

[Export these nodes and cells as VTK](export-mesh-vtk.html). To export a fresh sampling of the geometry instead, use [Export sampled geometry as VTK](export-geometry-vtk.html).

**Fortran equivalent.** [Sample a volume into hexahedra](../fortran/sample-volume-mesh.html) uses \(5\times4\times3\) sample points for the same cell counts.

title: Mesh a curve, surface, or volume
category: Mesh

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

- In **Cells**, switch on **ƒx**. Enter `2*Cuts` for U, `Cuts` for V and `2` for W. On a volume the resolved counts are 8 × 4 × 2, giving **64 hexes and 135 nodes**. Counts must evaluate to positive whole numbers.
- In **Size**, enter `=Width/10` to target 2 mm. Studio estimates counts from the geometry.

Changing a referenced parameter marks the mesh for regeneration. Use **Update stale** in manual mode. Switching off **ƒx** or replacing a size expression with a number returns to fixed sizing.

## Check the box mesh

Choose **Create → Box** and mesh it with 4 × 3 × 2 cells. On the viewport toolbar, turn **Meshes** on and **Geometry** off. Use [Mesh → Cell layer](inspect-mesh-interior.html) to step through the two W layers. Each contains 12 hexahedra.

## Update meshes after geometry edits

When a source changes, **Scene → Meshes** marks its mesh **Needs update**. Studio hides the old cells and excludes them from picking. Choose a policy under **Mesh → Updates**.

| Mode | When the mesh rebuilds |
| --- | --- |
| **Manual** (default) | Choose **Update stale** to rebuild all outdated meshes in one **Undo** step. |
| **Automatic** | After a geometry edit ends and the mouse is released. |
| **Deferred** | After half a second without another edit. Useful when changing several dimensions. |

Automatic and deferred updates share the geometry edit’s Undo step. Rebuilding keeps fixed cell counts or recalculates them from the saved target size. If a mesh still needs an update, check its source and choose **Remesh** to adjust the sizing.

[Export these nodes and cells as VTK](export-mesh-vtk.html). To export a fresh sampling of the geometry instead, use [Export sampled geometry as VTK](export-geometry-vtk.html).

**In Fortran**

[Sample a volume into hexahedra](../core/sample-volume-mesh.html) uses \(5\times4\times3\) sample points for the same cell counts.

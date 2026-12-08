title: Mesh a curve, surface, or volume
category: Meshing

Use cell counts to control the number of segments, quadrilaterals, or hexahedra on a single patch.

1. Select a curve, surface, or volume under **Scene → Geometry**. Choose **Mesh → Generate mesh…**.
2. Choose **Cell counts**. Enter a count for each available direction, then choose **Generate**.
3. Select the new entry under **Scene → Meshes** and check the cell and node counts in the status bar. To change the resolution, choose **Mesh → Remesh…** with the mesh selected.

| Example patch | Cell counts | Generated cells | Nodes |
| --- | --- | ---: | ---: |
| Line | U = 4 | 4 segments | 5 |
| Rectangle | U = 4, V = 3 | 12 quadrilaterals | 20 |
| Box | U = 4, V = 3, W = 2 | 24 hexahedra | 60 |

The screenshots show the box. Start with **Create → Box** to try the same counts.

<div class="doc-gallery">
  <figure class="doc-figure">
    <a href="../../media/volume-mesh-counts.webp">
      <picture>
        <source media="(max-width: 32rem)" srcset="../../media/volume-mesh-counts-detail.webp" width="342" height="65">
        <img src="../../media/volume-mesh-counts.webp" width="448" height="244" alt="The U, V and W cell counts are set to 4, 3 and 2.">
      </picture>
    </a>
    <figcaption>Enter counts along the patch’s parametric directions.</figcaption>
  </figure>
  <figure class="doc-figure">
    <a href="../../media/volume-mesh-grid.webp"><img src="../../media/volume-mesh-grid.webp" width="383" height="429" alt="Exterior of the generated block mesh. Its top face shows a four-by-three grid, and the side faces show two layers."></a>
    <figcaption>The top surface has 12 quadrilateral faces. Two layers fill the volume.</figcaption>
  </figure>
</div>

[Export these nodes and cells as VTK](export-mesh-vtk.html). To export a fresh sampling of the geometry instead, use [Export sampled geometry as VTK](export-geometry-vtk.html).

**Fortran equivalent.** [Sample a volume into hexahedra](../fortran/sample-volume-mesh.html) uses \(5\times4\times3\) sample points for the same cell counts.

## Update nodes without changing the grid

If a volume mesh is marked **Geometry changed**, right-click the mesh and choose **Update nodes, keep grid**. Studio samples the edited volume at the existing grid size and checks the old connectivity, welded joins, and sampled element quality before replacing any nodes. A passing quality screen does not certify every point inside each cell. A successful update is one Undo step. If a check fails, the old mesh remains stale. For changed assembly members or interfaces, check the source and remesh instead.

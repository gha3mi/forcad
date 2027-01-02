title: Export a generated mesh as VTK
category: Mesh

Use this export to preserve the nodes and cell connectivity of a mesh you have already generated. A [shared multipatch grid](mesh-a-multipatch.html) keeps its unique point IDs. The writer converts the one-based Fortran indices to zero-based VTK connectivity.

| Patch | Cell | Nodes per cell | VTK type |
| --- | --- | ---: | ---: |
| Curve | Segment | 2 | 3 |
| Surface | Quad | 4 | 9 |
| Volume | Hex | 8 | 12 |

1. Select the mesh under **Scene → Meshes**. If its row shows **Needs update**, remesh its source first.
2. Choose **Mesh → Export VTK**, or right-click the mesh row and choose **Export mesh (VTK)**. Enter a `.vtk` filename and save.
3. Open the file in a VTK viewer. Compare its point and cell counts with the counts in the Studio status bar for the selected mesh.

[Generate the block mesh](mesh-a-volume.html) or [export the sampled shape of its source geometry](export-geometry-vtk.html).

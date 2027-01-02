title: Export sampled geometry as VTK
category: Project

Choose this export to view a NURBS patch or assembly in a VTK viewer. ForCAD Studio samples its geometry at export time.

1. Select a patch under **Scene → Geometry**, or an assembly under **Scene → Multipatches**.
2. Choose **Project → Export VTK**. Enter a filename ending in `.vtk` and save.
3. Open the file in a VTK viewer. The sampling resolution is independent of any mesh generated for that object.

[Export a generated mesh](export-mesh-vtk.html) to retain its nodes and cells. **In Fortran**

[Sample a volume and write it to VTK](../core/export-volume-vtk.html) with explicit resolution in each direction.

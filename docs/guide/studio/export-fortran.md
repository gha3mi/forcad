title: Export a project as Fortran
category: Project

Use **Project → Export Fortran** on the tab you want to rebuild. Choose an existing output folder and a filename ending in `.f90`. Check the destination before exporting. Studio checks the size of the completed source before replacing the destination. If the write is truncated, the original stays intact. Resolve invalid multipatch interfaces first.

The [document API](../api/document.html) runs the same exporter.

```fortran
call project%export_fortran("rebuild.f90")
if (.not. project%err%ok) error stop project%err%get_message()
```

## Run the program

The generated `rebuild_forcad_project` depends only on ForCAD Core. Follow [Add the dependency](../getting-started/first-curve.html#add-the-dependency) in a separate fpm project. Put the source in `app/main.f90` and run `fpm run --profile release` from that project. Use a fresh directory for outputs. Running the program writes a binary VTK file for each mesh, starting with `mesh_1.vtk`.

Try the [plate example](../api/document.html#create-and-save-a-plate). Compile `build/document.f90` as described above. Check that the program rebuilds two patches and one mesh. The VTK file contains 90 points and 32 hexahedra.

## Change a design

For linked geometry, open `build_design`. Find a driving parameter in `names` and edit the matching `formulas` entry, for example from `'20 mm'` to `'30 mm'`. Recompile to regenerate the dependent features. The program includes definitions reachable from live outputs. Independent patches and detached inputs use saved control points, knots and weights.

[Linked branches](../api/document.html#publish-a-linked-design) retain sketch constraints, named sketch edges, ordered sweep and loft inputs, boundary selections, transforms and refinement operations. The source also keeps parameters used only by current mesh sizing.

The program reconnects multipatches before rebuilding current meshes. It evaluates linked cell counts and target lengths, then asks Core to resolve interface counts. Literal per-member divisions retain their sampled counts. Conforming meshes retain shared node IDs across interfaces. A mesh without a current source uses a snapshot of its stored points and cells. Regenerate it before exporting if it should follow later edits.

Keep the [FCAD file](save-project.html) for the editable Studio project, including appearance and lighting. For just one object use [geometry or mesh export](exchange-files.html#choose-an-export) instead.

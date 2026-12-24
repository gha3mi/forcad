title: ForCAD Studio
ordered_subpage: install.md
ordered_subpage: create-a-box.md
ordered_subpage: working-frame.md
ordered_subpage: choose-units.md
ordered_subpage: project-parameters.md
ordered_subpage: select-objects.md
ordered_subpage: transform-a-patch.md
ordered_subpage: free-form-deformation.md
ordered_subpage: extrude-a-profile.md
ordered_subpage: revolve-a-profile.md
ordered_subpage: sweep-a-profile.md
ordered_subpage: loft-sections.md
ordered_subpage: fill-boundaries.md
ordered_subpage: round-profile-corner.md
ordered_subpage: pattern-geometry.md
ordered_subpage: change-control-point.md
ordered_subpage: change-weight.md
ordered_subpage: edit-shared-control.md
ordered_subpage: insert-knot.md
ordered_subpage: remove-knot.md
ordered_subpage: split-a-patch.md
ordered_subpage: extract-range.md
ordered_subpage: extract-section.md
ordered_subpage: extract-face.md
ordered_subpage: elevate-degree.md
ordered_subpage: reduce-degree.md
ordered_subpage: refine-patch.md
ordered_subpage: set-domain.md
ordered_subpage: edit-a-patch.md
ordered_subpage: measure-geometry.md
ordered_subpage: join-volume-patches.md
ordered_subpage: refine-a-multipatch.md
ordered_subpage: mesh-a-volume.md
ordered_subpage: mesh-a-multipatch.md
ordered_subpage: inspect-mesh-interior.md
ordered_subpage: save-project.md
ordered_subpage: copy-between-projects.md
ordered_subpage: import-fcad.md
ordered_subpage: import-iges.md
ordered_subpage: export-iges.md
ordered_subpage: export-geometry-vtk.md
ordered_subpage: export-mesh-vtk.md
ordered_subpage: export-fortran.md
ordered_subpage: exchange-files.md

[Launch ForCAD Studio](install.html) to open the workspace. For a guided introduction, [generate a conforming mesh](../tutorials/first-mesh.html) or [inspect the Chess sample](../tutorials/explore-studio.html).

For large projects, [tune viewport quality and navigation](../reference/studio.html#customize-viewport-quality) and read the frame time and cache usage in the status bar.

## Construct and inspect geometry

| Task | Guides |
| --- | --- |
| Reuse geometry | [Mirror and patterns](pattern-geometry.html) · [Fill from boundaries](fill-boundaries.html) · [Fillet or chamfer a profile](round-profile-corner.html) |
| Start a model | [Create a box](create-a-box.html) · [Set units](choose-units.html) · [Drive geometry with parameters](project-parameters.html) |
| Select and position | [Select objects and features](select-objects.html) · [Work in local coordinates](working-frame.html) · [Move a patch by an exact distance](transform-a-patch.html) |
| Build from profiles | [Extrude](extrude-a-profile.html) · [Revolve](revolve-a-profile.html) · [Sweep along a curve](sweep-a-profile.html) · [Loft between sections](loft-sections.html) |
| Change the shape | [Deform using a control lattice](free-form-deformation.html) · [Move a control point](change-control-point.html) · [Change a weight](change-weight.html) |
| Inspect geometry | [Measure distance, length, area or volume](measure-geometry.html) · [Find a closest point](measure-geometry.html#find-a-closest-point) · [Probe a patch and read its basis plot](../tutorials/explore-studio.html#inspect-a-volume-patch) |

## Edit a patch

Use the [Patch ribbon](edit-a-patch.html) to work on one curve, surface, or volume.

| Task | Guides |
| --- | --- |
| Change the spline basis | [Insert a knot](insert-knot.html) · [Remove a knot](remove-knot.html) · [Elevate degree](elevate-degree.html) · [Reduce degree](reduce-degree.html) · [Subdivide knot spans](refine-patch.html) |
| Change parameter bounds | [Set the domain](set-domain.html) |
| Divide or extract geometry | [Split a patch](split-a-patch.html) · [Extract a range](extract-range.html) · [Extract a section](extract-section.html) · [Extract a face](extract-face.html) |

## Work with connected patches

[Join volume patches](join-volume-patches.html), [inspect and edit interface continuity](../reference/studio.html#inspect-a-multipatch), [edit a shared control point or weight](edit-shared-control.html), or [insert a knot across a join](refine-a-multipatch.html).

## Generate and inspect meshes

- [Mesh a curve, surface, or volume](mesh-a-volume.html) using cell counts.
- [Mesh a multipatch volume](mesh-a-multipatch.html) using shared counts, per-patch counts, or a target size.
- [Inspect an interior layer](inspect-mesh-interior.html), [cut the mesh with a plane](inspect-mesh-interior.html#cut-the-mesh-with-a-plane) or [export mesh cells as VTK](export-mesh-vtk.html).

## Save, import, and export

| Task | Guides |
| --- | --- |
| Manage projects | [Save a project](save-project.html) · [Copy between project tabs](copy-between-projects.html) |
| Import | [FCAD project](import-fcad.html) · [IGES geometry](import-iges.html) |
| Export | [IGES geometry](export-iges.html) · [Sampled geometry as VTK](export-geometry-vtk.html) · [Generated mesh as VTK](export-mesh-vtk.html) · [Standalone Fortran program](export-fortran.html) |

See [file formats](../reference/file-formats.html) for a comparison of what each format stores.

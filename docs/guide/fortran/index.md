title: Fortran API
ordered_subpage: build-library.md
ordered_subpage: run-curve-example.md
ordered_subpage: handle-errors.md
ordered_subpage: periodic-curve.md
ordered_subpage: extrude-a-surface.md
ordered_subpage: revolve-a-profile.md
ordered_subpage: sweep-a-profile.md
ordered_subpage: loft-sections.md
ordered_subpage: fill-from-boundaries.md
ordered_subpage: round-a-profile-corner.md
ordered_subpage: fit-a-curve.md
ordered_subpage: fit-a-surface.md
ordered_subpage: fit-a-volume.md
ordered_subpage: evaluate-a-surface.md
ordered_subpage: evaluate-rational-basis.md
ordered_subpage: project-a-point.md
ordered_subpage: locate-a-point-in-a-volume.md
ordered_subpage: measure-a-patch.md
ordered_subpage: transform-a-patch.md
ordered_subpage: free-form-deformation.md
ordered_subpage: move-volume-control.md
ordered_subpage: change-curve-weight.md
ordered_subpage: insert-a-knot.md
ordered_subpage: remove-a-knot.md
ordered_subpage: refine-a-patch.md
ordered_subpage: elevate-degree.md
ordered_subpage: reduce-degree.md
ordered_subpage: set-domain.md
ordered_subpage: reverse-a-patch.md
ordered_subpage: slice-a-volume.md
ordered_subpage: extract-a-subpatch.md
ordered_subpage: split-a-volume.md
ordered_subpage: extract-bezier-element.md
ordered_subpage: join-volume-patches.md
ordered_subpage: build-block-volume.md
ordered_subpage: build-radial-volume.md
ordered_subpage: sample-volume-mesh.md
ordered_subpage: sample-a-multipatch.md
ordered_subpage: map-mesh-nodes.md
ordered_subpage: export-volume-vtk.md
ordered_subpage: export-curve-iges.md
ordered_subpage: control-ids-on-a-knot-span.md
ordered_subpage: integrate-a-surface-field.md
ordered_subpage: curve-length-sensitivity.md
ordered_subpage: shared-control-sensitivity.md
ordered_subpage: shared-face-volume-sensitivity.md

To use ForCAD in your own fpm project, start with [Evaluate your first NURBS curve](../tutorials/first-curve.html). The same project can run the complete programs in these guides. To try the examples distributed with ForCAD, [build the library](build-library.html) and [run the bundled curve example](run-curve-example.html).

## Construct geometry

| Starting point | Operation |
| --- | --- |
| Local axes or a tilted work plane | [Define a frame](../how-to/working-frame.html) and [align a part between frames](transform-a-patch.html#align-two-frames) |
| Known dimensions | [Construct a built-in curve, surface or volume](../reference/api.html#built-in-shapes) |
| A smooth closed loop | [Construct a periodic curve and check its seam](periodic-curve.html) |
| An existing profile | [Extrude in a direction](extrude-a-surface.html), [revolve about an axis](revolve-a-profile.html) or [sweep along a path](sweep-a-profile.html) |
| Ordered profiles | [Loft through sections](loft-sections.html) |
| Boundary curves or faces | [Fill a surface or volume block](fill-from-boundaries.html) |
| A polygonal profile | [Round or chamfer a corner](round-a-profile-corner.html) |
| Measured positions | Fit [a curve to points](fit-a-curve.html), [a surface to a grid](fit-a-surface.html) or [a volume to a 3D grid](fit-a-volume.html) |

## Inspect geometry

| Known quantity | Find |
| --- | --- |
| Surface parameters | [A point and its tangents](evaluate-a-surface.html) or [rational basis values](evaluate-rational-basis.html) |
| Physical coordinates | [The nearest surface point](project-a-point.html) or [parameters inside a volume](locate-a-point-in-a-volume.html) |
| A curve, surface or volume | [Length, area or volume](measure-a-patch.html) |

## Edit a patch

| Goal | Operation |
| --- | --- |
| Move geometry | [Transform the entire patch](transform-a-patch.html) |
| Change its shape | [Move a control point](move-volume-control.html), [change a weight](change-curve-weight.html) or [deform the control net with a NURBS lattice](free-form-deformation.html) |
| Change knot spans | [Insert a knot](insert-a-knot.html), [remove a knot](remove-a-knot.html) or [subdivide spans](refine-a-patch.html) |
| Change degree | [Elevate the degree](elevate-degree.html) or [reduce it within a tolerance](reduce-degree.html) |
| Change parameter coordinates | [Set interval bounds](set-domain.html) or [reverse direction](reverse-a-patch.html) |
| Extract geometry | [Take a face or section](slice-a-volume.html), [keep a parameter interval](extract-a-subpatch.html) or [extract a Bézier element](extract-bezier-element.html) |
| Divide geometry | [Split a patch in two](split-a-volume.html) |
| Recover from a failed edit | [Read the diagnostic and retry](handle-errors.html) |

## Connect, mesh and export

| Goal | Operation |
| --- | --- |
| Build connected volumes | [Join blocks that touch along part of a face](build-block-volume.html) or [define a curved solid by radius stations](build-radial-volume.html) |
| Connect patches | [Join two volumes and identify their shared controls](join-volume-patches.html) |
| Generate a structured mesh | [Get nodes and hex cells from one volume](sample-volume-mesh.html) or [size matching grids across a patch interface](sample-a-multipatch.html) |
| Reuse an existing mesh | [Map its nodes into a NURBS volume](map-mesh-nodes.html) |
| Write a geometry file | [Export sampled geometry to VTK](export-volume-vtk.html) or [export an exact curve to IGES](export-curve-iges.html) |

## Integrate and differentiate

| Goal | Operation |
| --- | --- |
| Assemble an IGA problem | [Find the active controls on a knot span](control-ids-on-a-knot-span.html), [integrate a surface field](integrate-a-surface-field.html) and [solve a Poisson system](../iga/index.html) |
| Differentiate a single patch | [Compute length sensitivity to a control or weight](curve-length-sensitivity.html) |
| Differentiate connected patches | [Vary a shared curve control](shared-control-sensitivity.html) or [a control or weight on a shared volume face](shared-face-volume-sensitivity.html) |

See the [public API reference](../reference/api.html) for argument types, array shapes and optional arguments, or [find the matching Studio operation](../reference/studio-fortran.html).

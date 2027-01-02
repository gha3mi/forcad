title: Core
ordered_subpage: fundamentals.md
ordered_subpage: notation.md
ordered_subpage: spline-geometry.md
ordered_subpage: multipatch.md
ordered_subpage: accuracy.md
ordered_subpage: parametric-models.md
ordered_subpage: study-design.md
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
ordered_subpage: analysis-fields.md
ordered_subpage: time-series.md
ordered_subpage: simulation.md
ordered_subpage: export-volume-vtk.md
ordered_subpage: export-curve-iges.md
ordered_subpage: control-ids-on-a-knot-span.md
ordered_subpage: integrate-a-surface-field.md
ordered_subpage: curve-length-sensitivity.md
ordered_subpage: shared-control-sensitivity.md
ordered_subpage: shared-face-volume-sensitivity.md
ordered_subpage: run-surface-poisson.md
ordered_subpage: run-volume-poisson.md
ordered_subpage: solve-poisson.md
ordered_subpage: share-interface-dofs.md
ordered_subpage: solve-two-patch-poisson.md
ordered_subpage: solve-two-volumes-poisson.md
ordered_subpage: iga.md

Choose a task, run the program and check its result against a known shape or field. Core works independently of the Studio window and the renderer.

| I want to… | Start here |
| --- | --- |
| Run a program in the checkout | [Build the library](../getting-started/build-library.html) and [generate a quarter circle](../getting-started/run-curve-example.html). |
| Write a program in my own project | [Evaluate a first curve](../getting-started/first-curve.html). Reuse its `app/main.f90` for the standalone programs below. |
| Understand the arrays | [Read a control net](spline-geometry.html), [trace an interface](multipatch.html) or [interpret an error bound](accuracy.html). |
| Find an argument or a returned shape | Open the [public API reference](../api/operations.html). |

Use the [notation guide](notation.html) alongside [geometry fundamentals](fundamentals.html). For field problems, start with [isogeometric analysis](iga.html).

## Work with a project

Use a Core `model` to [link dimensions, sweep a driver and compute a sensitivity](study-design.html). To edit an `.fcad` project, use a [Studio document](../api/document.html). A [native viewport](../api/viewport.html) displays the project interactively. The [Render API](../render/camera.html) also works without Qt.

## Construct geometry

| Starting point | Operation |
| --- | --- |
| Local axes or a tilted work plane | [Define a frame](../studio/working-frame.html) and [align a part between frames](transform-a-patch.html#align-two-frames) |
| Known dimensions | [Construct a built-in curve, surface or volume](../api/operations.html#built-in-shapes) |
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
| Generate a structured mesh | [Read one volume grid](sample-volume-mesh.html) or [join segments, quads and hexes](sample-a-multipatch.html) |
| Prepare FEM or IGA data | [Name mesh regions, exchange arrays and sample solver fields](analysis-fields.html) |
| Process changing fields | [Record and query a time series](time-series.html) or [connect an external solver](simulation.html) |
| Reuse an existing mesh | [Map its nodes into a NURBS volume](map-mesh-nodes.html) |
| Write a geometry file | [Export sampled geometry to VTK](export-volume-vtk.html) or [export an exact curve to IGES](export-curve-iges.html) |

## Integrate and differentiate

| Goal | Operation |
| --- | --- |
| Assemble an IGA problem | [Find the active controls on a knot span](control-ids-on-a-knot-span.html), [integrate a surface field](integrate-a-surface-field.html) and [solve a Poisson system](iga.html) |
| Differentiate a single patch | [Compute length sensitivity to a control or weight](curve-length-sensitivity.html) |
| Differentiate connected patches | [Vary a shared curve control](shared-control-sensitivity.html) or [a control or weight on a shared volume face](shared-face-volume-sensitivity.html) |

Find the [matching Studio operation](../api/studio-fortran.html).

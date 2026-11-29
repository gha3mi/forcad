title: Fortran API
ordered_subpage: build-library.md
ordered_subpage: run-curve-example.md
ordered_subpage: handle-errors.md
ordered_subpage: periodic-curve.md
ordered_subpage: extrude-a-surface.md
ordered_subpage: revolve-a-profile.md
ordered_subpage: sweep-a-profile.md
ordered_subpage: loft-sections.md
ordered_subpage: fit-a-curve.md
ordered_subpage: fit-a-surface.md
ordered_subpage: fit-a-volume.md
ordered_subpage: evaluate-a-surface.md
ordered_subpage: evaluate-rational-basis.md
ordered_subpage: project-a-point.md
ordered_subpage: locate-a-point-in-a-volume.md
ordered_subpage: measure-a-patch.md
ordered_subpage: transform-a-patch.md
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

[Evaluate your first NURBS curve](../tutorials/first-curve.html) to set up an fpm project. The complete programs below can replace that project’s `app/main.f90`. Run them with `fpm run --profile release` in the [compiler environment](../reference/build.html). To work in the ForCAD checkout itself, [build the library](build-library.html) and [run a bundled example](run-curve-example.html).

## Construct geometry

| Starting point | Task |
| --- | --- |
| Known dimensions | [Choose a built-in curve, surface or volume](../reference/api.html#built-in-shapes). |
| A smooth closed loop | [Construct a periodic curve and check its seam](periodic-curve.html). |
| An existing profile | [Extrude](extrude-a-surface.html), [revolve about an axis](revolve-a-profile.html), or [sweep along a path](sweep-a-profile.html). |
| Ordered profiles | [Loft through sections](loft-sections.html). |
| Measured positions | Fit [a curve to points](fit-a-curve.html), [a surface to a grid](fit-a-surface.html), or [a volume to a 3D grid](fit-a-volume.html). |

## Inspect geometry

- **Known parameters** · [Evaluate a surface point and its tangents](evaluate-a-surface.html), or [get rational basis values](evaluate-rational-basis.html).
- **Known physical position** · [Project onto a surface](project-a-point.html) or [find parameters inside a volume](locate-a-point-in-a-volume.html).
- **Physical size** · [Compute length, area or volume](measure-a-patch.html).

## Edit a patch

| Goal | Task |
| --- | --- |
| Move geometry | [Transform a whole patch](transform-a-patch.html), [move one control](move-volume-control.html), or [change its weight](change-curve-weight.html). |
| Change the spline space | [Insert a knot](insert-a-knot.html), [remove a knot](remove-a-knot.html), [subdivide spans](refine-a-patch.html), [raise the degree](elevate-degree.html), or [reduce it within a tolerance](reduce-degree.html). |
| Change parameter coordinates | [Set interval bounds](set-domain.html) or [reverse the direction](reverse-a-patch.html). |
| Work with a portion of geometry | [Take a face or section](slice-a-volume.html), [keep a parameter interval](extract-a-subpatch.html), [split into two patches](split-a-volume.html), or [extract a Bézier element](extract-bezier-element.html). |
| Handle a failed operation | [Read the diagnostic and retry an edit](handle-errors.html). |

## Connect, mesh and export

- **Assembly** · [Join two volumes and identify shared controls](join-volume-patches.html).
- **Meshing** · [Get a volume’s nodes and hex cells](sample-volume-mesh.html), [size grids across a patch interface](sample-a-multipatch.html), or [map an existing mesh onto a patch](map-mesh-nodes.html).
- **Exchange** · [Write sampled geometry to VTK](export-volume-vtk.html) or [export an exact curve to IGES](export-curve-iges.html).

## Integrate and differentiate

- **IGA** · [Find the controls active on a span](control-ids-on-a-knot-span.html) and [integrate a surface field](integrate-a-surface-field.html). The [IGA guides](../iga/index.html) use those operations to assemble and solve Poisson systems.
- **Shape sensitivity** · Differentiate [arc length with respect to a control or weight](curve-length-sensitivity.html), [length across a shared control](shared-control-sensitivity.html), or [two volumes at their shared face](shared-face-volume-sensitivity.html).

For argument types, array shapes and optional arguments, use the [public API reference](../reference/api.html). To find the corresponding operation in the GUI, use [Studio and Fortran equivalents](../reference/studio-fortran.html).

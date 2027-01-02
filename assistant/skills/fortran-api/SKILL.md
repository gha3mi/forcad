---
name: fortran-api
description: Write or review ForCAD programs using Core, Render and Studio, including numerical operations outside the live tools.
---

# Use the public Fortran API

## Choose the owner

For a programming request use the public modules below. For an open design use Studio tools. A library binding does not imply a live command. If the requested operation exists only in code, say so and provide the relevant Fortran approach. Never run exported code as a substitute for a denied edit.

## Core

Import only needed names from `forcad_core`. Use `real(rk)`, `_rk` literals, one-based indices and `X(i,d)` with point index first and coordinate second. Flatten U fastest, then V and W. Check the installed binding signature and optional arguments.

- Construct on the destination `curve`, `surface` or `volume`. Use `%define` for custom data, `%evaluate` for individual or batched queries and `%sample` only for a cached grid. Use `frame`, `transform`, `pattern`, `lattice` and `radial_station` for placement, repetition, deformation and radial geometry. For example, the document revolution angle uses radians while the Studio construction tool takes degrees.
- Connect same-rank patches with `multipatch_curve`, `multipatch_surface` or `multipatch_volume` and `connection`. Check interfaces before a shared DOF map. Use `mesh` and `mesh_conflict` for native cells and incompatible sizing. Core `%generate` accepts grid points, so 4 × 8 cells require 5 × 9 points. Use `iges_reader` for exchange.
- Use `model`, `feature`, `sketch_constraint` and `response` for linked features, `%design_sweep` and `%sensitivity`. Use `quantity`, `expression`, `field_input` and `scalar_field` for typed inputs and repeated evaluation.
- Reuse `algebra`, `grid`, `topology`, `splines` and `integration`. For isogeometric analysis check basis support, derivative coordinates, DOF numbering and quadrature weights before assembly. Avoid applying the geometric Jacobian twice. For direct rays reuse `surface_query` and per-worker `surface_workspace`. Distinguish a `surface_hit` from a miss, coincidence or unresolved query.

## Solver interfaces

Use `analysis_data` from `forcad_core` with the existing mesh or spline numbering. Start with `owner%analysis(data)` on the original mesh or spline. Use shared numbering for Studio IGA results. Use `%add_set` for named IDs, `%add_field` for solver values shaped `(entity,component)`, and `%range` or `%value` to inspect them. Reference cells and local sides together. Use `%in_set` for membership of one entity or cell and side pair. Keep nodal and cell fields distinct from IGA coefficient and element fields. Evaluate coefficients through the spline basis.

In Studio, use `document%visit_mesh(grid,reader)` for read-only access to `points, cells, node_offset, cell_offset, revision`. The reader is called once per disjoint part or once per conforming mesh. Add the offsets to local one-based IDs. For splines, use `document%visit_geometry(item,reader)` with `owner, revision`. Track `document%set_revision(item)` when named sets are inputs. Inspect existing sets and results through `document%visit_analysis(item,reader)` with arguments `data, revision`. Use Core `data%visit_set` or `data%visit_field` inside the reader. Never retain borrowed arrays or change their owner during a callback. For independent values request only the required fields with `%analysis(item,data,revision,fields=["T"])`.

Keep the source revision and pass it to `%add_field` after the external solve. Attach sets and results to the original target. Use `%set_field_view` for display-only color and displacement. Preserve the existing mesh and model coordinates. For a history, use `%analysis(item,data,revision,snapshot=.true.)`, `%append_step` with strictly increasing times in seconds and `%set_series` once. Use viewport `%set_time` or `%set_step` for display, and `%history` for one entity. Return only requested metadata or probes to chat.

- For an external producer with a displayed field, use `app%connect_results`. Omit capacity for display only. A positive capacity installs the recording on normal completion.
- To run a host solver, connect `simulation` from `forcad_core` to `start` and `read_sample`. In Core use `%update` and `%poll`, including the final available sample. In Studio transfer the idle connection with `app%connect_simulation`. Use `app%simulation("invalidate")` for changed host inputs. Accept a completed run only once, on request.
- Connect one producer or solver at a time. Prepare inputs on the document thread. Keep worker callbacks bounded and thread-safe, with no document or Qt calls. Never retain borrowed inputs. Assistant control requires explicit host opt-in and applicable approvals.

## Render and Studio

- Use `forcad_render` without Qt. Build a `scene` with `render_patch` or native `render_quad` data as appropriate. Query a `ray_hit` and distinguish a `surface_sample` from mesh identity. Use `camera`, `light`, `environment`, `material`, `texture`, `texture_mapping` and `texture_transfer` for appearance. Preserve referenced data throughout a draw.
- Choose `raster` for display or `renderer` and `frame_plan` for render jobs. Reuse `render_settings` and `render_context`. Inspect `render_statistics` and save the `image` only after completion.
- Use `forcad_studio` for a `document`, `target` and `selection`. `application` and `viewport` own native Qt interaction. Use document operations for history and stable identity. Document mesh generation takes cells.

## Check

Check `%err` immediately where provided. Use the exported `diagnostic` for operations with an explicit status output. Keep caller-owned outputs and diagnostics separate for concurrent work. Use an analytic invariant and a tolerance appropriate to scale. Report code as tested only after compiling and running it.

## Example

Measure one 10 × 20 panel directly. Its expected area is 200 square model units.

```fortran
program panel_area
    use forcad_core, only: rk, surface
    implicit none(type, external)
    type(surface) :: panel
    real(rk) :: area

    call panel%rectangle(lengths=[10.0_rk, 20.0_rk], counts=[2, 2])
    if (.not. panel%err%ok) error stop panel%err%get_message()
    call panel%area(area)
    if (.not. panel%err%ok) error stop panel%err%get_message()
    print *, area
end program panel_area
```

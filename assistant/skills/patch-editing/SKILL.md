---
name: patch-editing
description: Inspect and edit native control coordinates, weights, knots, degrees, ranges, exact patch sections, and free-form deformation.
---

# Edit native patches

1. Read the degrees, domains and counts with `inspect_patch`. Request `detail: "knots"` for knot values or `detail: "controls"` for exact coordinates and weights. For local control 5, use `offset: 4, limit: 1`. For a shared control, use `inspect_assembly` with `detail: "controls"` and the relevant control page. Use the IDs returned for the intended target and keep patch-local control IDs distinct from assembly-wide control IDs.
2. Use `edit_patch` with the appropriate operation and active parameter direction. Control positions use model units. Knot and domain values use the patch’s native parameter coordinates. Use `set_probe` to evaluate a parameter position when a physical point needs confirmation.
3. Run `preview_controls` with the planned control or weight edits and review dependent changes. Batch related control edits when they should share an Undo step. Use `preview_refinement` before assembly knot insertion or degree elevation, using the same starting member and operation as the edit.
4. For a split, read `split_members` for the retained lower and new upper patch IDs, including splits propagated across joins. Preview the mesh again before remeshing. For an extraction, use the returned `created` object.

For example, to move an existing U knot from 0.5 to 0.25, send `{"op":"move_knot","axis":"U","value":0.5,"to":0.25}` to `edit_patch` on the selected patch, or include its explicit `target`. Preserve the existing knot, requested destination and axis when correcting a rejected call.

## Free-form deformation

Select a curve, surface, volume, same-rank patches, geometry controls, or one multipatch. Call `inspect_lattice` to read the current lattice. If `draft_open` is true, the user and Assistant share that viewport preview. Page through handles with `handle_offset` and `handle_limit`, following `next_handle_offset`. To inspect geometry controls and pins, request `control_offset` and `control_limit` and follow `next_control_offset`. Request both pages together only when you need both.

Use `deform_selection` with `mode: "preview"` to show an ordered edit list in the viewer. Both lattice tools accept a request-level `frame` and `unit`. Use `"frame":"lattice"` for the axes captured when the lattice opened. To use the current working axes, send `"working_frame":true` and omit `frame`. For another placement, supply `"World"`, a saved frame name, or a frame object containing `origin` in World model units and dimensionless `x_direction` and `z_direction`. Defaults are World and model units. Read `position` on handles and geometry controls in the returned frame and unit. Their `world_position` and the preview cursor's `handle_position` use World and `model_unit`.

For example, after inspection identifies handle 14 on the requested U row, send `{"mode":"preview","frame":"lattice","unit":"mm","edits":[{"handle":14,"row":"u","offset":[0,0,5]}]}` to move that row 5 mm along local Z. Use `position` for an absolute point in the requested frame and `offset` for a displacement along its axes. A positive `weight` changes the handle's influence. To pin or release a geometry control, pass its patch and control IDs to `pin` or `unpin`. Knot, degree, row and domain operations use the lattice's U/V/W parameters. Reinspect handle IDs after changing the lattice structure.

For a unitless model, omit `unit` when the request uses model coordinates. A physical distance requires knowing the unit represented by each stored coordinate. If that unit is unknown, ask the user before assigning the project's model unit.

To try edits privately, send them to `inspect_lattice`. Both lattice tools use the same edit format. If a batch fails, correct the indicated zero-based edit index and retry the full batch. To finish a visible preview, send only `{"mode":"apply"}` or `{"mode":"cancel"}` to `deform_selection`. Resending already previewed edits would perform them a second time. Applying a changed deformation records one Undo.

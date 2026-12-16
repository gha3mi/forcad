---
name: patch-editing
description: Inspect and edit native control coordinates, weights, knots, degrees, ranges, exact patch sections, and free-form deformation.
---

# Edit native patches

For a linked feature, inspect the target with `inspect_design` and `scope: "parameters"` first. Use `edit_patch` with `op: "dimension"`, the driving `parameter` name or design ID, `design_revision`, and an `input` such as `{"value":30}`, `{"parameter":"Width"}` or `{"expression":"2*Width"}`. Include the patch `target` to verify membership. Never set `replace_expression` unless the user explicitly requests a new formula or asks to break the link. Review `updated_count` and the returned patch IDs. A stale revision requires a fresh inspection.

For project parameters, use the same operation and revision without a patch target. Use `action: "create"` with `name`, `quantity` (`length`, `angle` or `number`) and `input`. Use `action: "rename"` or `"duplicate"` with the existing `parameter` and new `name`. Before `action: "delete"`, inspect the parameter's users. Only unused parameters can be deleted.

1. Read the degrees, domains and counts with `inspect_patch`. Request `detail: "knots"` for knot values or `detail: "controls"` for exact coordinates and weights. For local control 5, use `offset: 4, limit: 1`. For a shared control, use `inspect_assembly` with `detail: "controls"` and the relevant control page. Use the IDs returned for the intended target and keep patch-local control IDs distinct from assembly-wide control IDs.
2. Use `edit_patch` with the appropriate operation and active parameter direction. Control positions default to World and model units. Knot and domain values use the patch’s native parameter coordinates. Use `set_probe` to evaluate a parameter position when a physical point needs confirmation.
3. Batch related control edits when they should share an Undo step. Use `preview_controls` to inspect dependent control or weight changes and `preview_refinement` to check propagation across an assembly when needed. Use the same target, starting member and inputs for the edit.
4. For a split, read `split_members` for the retained lower and new upper patch IDs, including splits propagated across joins. A split invalidates earlier mesh estimates. Use the updated IDs for remeshing and request a fresh estimate if sizing needs review. For an extraction, use the returned `created` object.

For example, to move an existing U knot from 0.5 to 0.25, send `{"op":"move_knot","axis":"U","value":0.5,"to":0.25}` to `edit_patch` on the selected patch, or include its explicit `target`. Preserve the existing knot, requested destination and axis when correcting a rejected call.

## Edit ordinary and shared controls

For `inspect_patch`, `inspect_assembly`, `closest_point`, `preview_controls` and `edit_patch` control operations, use `working_frame:true` for current working axes, or `frame` for World, a saved frame or a temporary frame. A temporary frame's origin is in World model units. Set the request-level `unit` for physical distances (`mm`, `cm`, `m`, `in`, `ft`). A unitless project needs an assigned model unit before interpreting physical distances. Returned `position` and `distance` use the declared frame and unit. `world_position` uses World and `model_unit`.

To move shared control 8 by +5 mm along the active Z axis, inspect the assembly's control page and replace the example IDs with its actual IDs. Send `{"op":"control","target":{"kind":"assembly","id":3},"working_frame":true,"unit":"mm","controls":[{"point":8,"offset":[0,0,5]}]}` to `preview_controls`. Read `updates` for requested points and `dependents` for automatic join corrections. Use `page_offset` and `limit` to page through dependents. After reviewing the result, send the same edit arguments to `edit_patch` for one Undo across all affected members. Use `position` for an absolute point or `offset` for a displacement. Weights are dimensionless.

For an exact snap, add `"snap":{"kind":"surface","id":4,"vertex":2}` to the point edit. Vertex numbers start at 1 and U varies fastest. Omit `vertex` to find a closest point, or give `face` (1–6) on a volume. The `position` or `offset` supplies the projection query; omitting both uses the control's current position. To snap to a grid in the requested frame, supply `"snap":{"grid_step":5}` in the request's length unit. A free grid snap rounds the two coordinates named by the current grid plane (XY, XZ or YZ) in the requested frame and retains the third. Set `"working_frame":true` to use the grid displayed in the viewport. An axis constraint rounds that axis. Use `constraint` (`free`, `x`, `y`, `z`, `xy`) to require the resolved displacement to lie along those axes. The viewport's separate snap and drag preferences can be inspected with `inspect_view` or changed with `set_workspace`. Workspace `grid_step` is in model units.

## Free-form deformation

Select a curve, surface, volume, same-rank patches, geometry controls, or one multipatch. Call `inspect_lattice` to read the current lattice. If `draft_open` is true, the user and Assistant share that viewport preview. Page through handles with `handle_offset` and `handle_limit`, following `next_handle_offset`. To inspect geometry controls and pins, request `control_offset` and `control_limit` and follow `next_control_offset`. Request both pages together only when you need both.

Use `deform_selection` with `mode: "preview"` to show an ordered edit list in the viewer. Both lattice tools accept a request-level `frame` and `unit`. Use `"frame":"lattice"` for the axes captured when the lattice opened. To use the current working axes, send `"working_frame":true` and omit `frame`. For another placement, supply `"World"`, a saved frame name, or a frame object containing `origin` in World model units and dimensionless `x_direction` and `z_direction`. Defaults are World and model units. Read `position` on handles and geometry controls in the returned frame and unit. Their `world_position` and the preview cursor's `handle_position` use World and `model_unit`.

For example, after inspection identifies handle 14 on the requested U row, send `{"mode":"preview","frame":"lattice","unit":"mm","edits":[{"handle":14,"row":"u","offset":[0,0,5]}]}` to move that row 5 mm along local Z. Use `position` for an absolute point in the requested frame and `offset` for a displacement along its axes. A positive `weight` changes the handle's influence. To pin or release a geometry control, pass its patch and control IDs to `pin` or `unpin`. Knot, degree, row and domain operations use the lattice's U/V/W parameters. Reinspect handle IDs after changing the lattice structure.

For a unitless model, omit `unit` when the request uses model coordinates. A physical distance requires knowing the unit represented by each stored coordinate. If that unit is unknown, ask the user before assigning the project's model unit.

To try edits privately, send them to `inspect_lattice`. Both lattice tools use the same edit format. If a batch fails, correct the indicated zero-based edit index and retry the full batch. To finish a visible preview, send only `{"mode":"apply"}` or `{"mode":"cancel"}` to `deform_selection`. Resending already previewed edits would perform them a second time. Applying a changed deformation records one Undo.

---
name: structured-meshing
description: Size, join and inspect meshes, manage named sets and explore FEM or IGA results on existing sources.
---

# Generate and inspect structured meshes

## Set the sizing rule

Use `mesh` on a patch, assembly or existing mesh with exactly one sizing rule. Specify U/V/W `cells` by active rank, member `patch_cells` by patch ID, or physical `target_size` in project units. For linked sizing use positive whole Number expressions for counts or a Length expression for target size. Set `reuse: true` for one existing mesh to retain its rule. A count of n cells corresponds to n + 1 grid points on an open axis.

| Source | Cells | Counts required across an explicit join |
| --- | --- | --- |
| Curve | Segments | Share endpoints even with different counts |
| Surface | Quads | Match the mapped edge direction |
| Volume | Hexes | Match both mapped tangential directions |

`synchronize` adjusts mapped counts. `conforming` shares nodes. Validate joins first. Equal counts on unrelated coincident patches do not weld them. Preserve exact counts unless a change is authorized. Target-size estimates synchronize by default.

## Generate and inspect

Call `mesh` directly for known sizing. For an estimate or a conflict, use `preview_mesh`. Review conflicting member IDs, mapped directions, proposed counts and total cells. Repeat the target and sizing with the returned `preview_revision` to commit. A replacement is one Undo.

Use `inspect_mesh_quality` for requested or suspected distortion. It samples corners and center. Negative scaled Jacobian indicates inversion. Low edge ratio alone can reflect deliberate anisotropy. Continue cells at `next_offset` and omitted findings at `next_finding_offset` without counting overlaps twice. Retain `mesh_revision` across pages. Use `pick_mesh_cell` with the returned one-based cell ID and revision. A selection item instead uses a part-local index and part.

For `set_mesh_view` choose a parametric layer or a physical cut. Use working X/Y/Z, grid, a selected planar face or `section_plane` with point and normal. Use a percentage or signed `section_offset` in model units. Check the resolved World plane. Flip `keep_side` without moving the plane. A cap has no native hex face. Turn off with `section_axis: "off"`.

## Connected solver

Use `inspect_simulation` to check the host connection and current update policy. Only when `connected` and `allow_assistant` are true may you use `set_simulation` on request. Supply the returned `generation` string and current `if_revision`. Never request executable paths, commands or credentials.

Choose `run` to schedule one solve or `stop` to cancel. A scheduled run may still be waiting for updated inputs. Inspect again before reporting completion. Use `accept` only with `available=true` and a user request to store the results as one undoable edit. A previously accepted run can still report `Current`. Never infer availability from status alone. Choose `manual`, `automatic` or `deferred` only to change how future solves start. These policies are independent of mesh updates. A generation change requires fresh inspection.

## Named sets and results

Use the current `target` from inspection. A generated mesh uses `kind: "mesh"` and one-based node or cell IDs. A curve, surface, volume or assembly uses coefficient and element IDs from the IGA numbering. Retain the returned `design_revision` as `if_revision` for later requests. Stop and recheck numbering after geometry or mesh edits.

- Use `inspect_sets` to list names or page one set by name. Follow `next_offset` while `has_more`. Use `edit_set` with `action: "add"`, a name, location and IDs. For `side`, pair each global cell ID with a local side number in `sides`. Update replaces all members. Never substitute a partial page. Rename takes `new_name`. Remove only the named set.
- Use `inspect_fields` for location, unit, rows and component counts. Give a field name and optional component to request its actual range. If no results are attached, check `inspect_simulation` before suggesting that the host supply fields through the Fortran API.
- Use `set_field_view` for an existing result. Use one-based components or zero for magnitude. Omit both bounds for automatic range. Set `lower` and `upper` together for comparisons. Supply a nodal or coefficient field in `deformation` and a display-only `scale` when requested. Its one to three components displace X, XY or XYZ in model coordinates. A scalar temperature is unsuitable for displacement. For IGA, pass `mesh_id` to choose between existing meshes of the same source. An empty field name turns results off.
- Check `inspect_fields` for recorded times and current playback. Display the target field before `set_field_view` with `action: "playback"`. Seek by one-based `step` or `time` in seconds. Use `playing`, positive `speed`, `loop` and `interpolate` for playback. While live, use only `follow`. For comparable colors across steps choose `global_range: true` without fixed bounds.
- Request `probe_field` with `history: true`, the desired `component`, `offset` and `limit` to read a history in pages. Pair the returned times and values, and report omitted steps.
- Use `probe_field` for a single one-based `row` in the field location. Use `include_sets: true` for set membership. A cell can belong to a side set through any of its local sides. Report the entity, values and unit. Distinguish stored coefficients from physical samples. Keep cell IDs separate from node IDs and reuse the original geometry.

## Check

Report mesh ID, node and element counts, validity and conforming status. State the actual range of a quality scan. Reinspect after regeneration.

## Example

For the joined panel in `geometry-construction`, substitute the returned assembly ID. Expect 2 × 4 × 8 = 64 quads and 2 × 5 × 9 − 9 = 81 distinct nodes.

```json
{"name":"mesh","arguments":{"target":{"kind":"assembly","id":1},"cells":[4,8],"conforming":true}}
```

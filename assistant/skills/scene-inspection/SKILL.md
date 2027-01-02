---
name: scene-inspection
description: Find, select, organize or isolate objects, subfeatures and mesh cells in the active Studio tab.
---

# Identify the live target

## Identify

Start with known IDs in the active tab. Use `inspect` with `scope` set to `summary`, `selection`, `objects`, `assemblies`, `meshes`, `mesh_parts` with `mesh_id`, or `frames`. Names and tree positions can change. Keep the kind with each ID. Design nodes, assembly members, shared controls and mesh cells have distinct identifiers.

Follow `next_offset` while `has_more` when necessary. For a batch with `selection_has_more`, resume the selection at `next_selected_offset`. Pin later pages with `if_revision`. Ask for knots, controls, joins or individual mesh parts only to resolve a specific question.

## Act

- `select` replaces the selection with one patch, assembly or mesh. Use `set_selection` with `replace` or `add` for exact groups, faces, edges, vertices, controls or cells. An empty replacement clears the selection. Use `toggle` only to invert known state.
- Feature indices start at one. Use the assembly's own control numbering for shared controls. A cell needs its mesh ID, part, part-local index and current `mesh_revision`. Include the hex face only for a real boundary hit.
- Use `select_region` for a screen request. Read drawable bounds with `inspect_view`. Use canvas-relative logical pixels. A left-to-right box encloses, a right-to-left box crosses, and a lasso touches. Prefer IDs for occluded or overlapping parts.
- Use `rename_patch`, `copy_patch` and `set_visibility` within the requested scope. Find isolation and reveal actions through `list_commands`. Hiding differs from deleting. Check dependents and affected membership before `delete`. Use `undo` or `redo` only for the intended history entry.

## Check

Compare the resulting IDs and count. A change to the selection can leave the design revision unchanged. For an ambiguous hit, resolve it with the user or a more specific query before editing.

## Example

Identify the first page of selected targets without modifying them.

```json
{"name":"inspect","arguments":{"scope":"selection","offset":0,"limit":8}}
```

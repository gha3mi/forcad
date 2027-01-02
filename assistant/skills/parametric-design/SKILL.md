---
name: parametric-design
description: Trace dependencies, edit dimensions or sketches, link new features and run read-only design sweeps and sensitivities.
---

# Preserve design intent

## Trace the driver

Use `inspect_design`. A `target` pairs a patch kind with its ID. A `node` is a design name or design ID. Use `parameters` for drivers, `features` for generated geometry and `inputs` or `users` for direct relationships. Follow pages for omitted links. A shape alone cannot recover a missing formula.

Prefer the independent driver. Check references from geometry, mesh rules, lights and materials. Preserve dimensions and quantities. A Number is dimensionless. Lengths use model units. Check the angle convention of the specific operation.

## Edit or study

- For `edit_patch` with `op: "dimension"`, supply current `design_revision`, `parameter`, and `input` containing exactly one of `value`, `parameter` or `expression`. Include `target` to check membership. Only set `replace_expression` for an explicit request to replace or disconnect a formula.
- Manage project parameters without a patch target. Create with `name`, `quantity` and `input`. Rename or duplicate by parameter and new name. Delete only unused parameters.
- For `sketch`, supply a name, current design revision, consistent XY or XYZ vertices and constraints. Use a named frame for a tilted plane. Constraint point numbers refer to vertices. A driver indexes the supplied dimensions from one. Inspect `free_dof` and redundant constraints before constraining further. Link a `sketch_edge` by one-based segment and fresh revision.
- For a linked primitive send a single `build_model` step with `design_revision` inside the step and `dimensions` in primitive order instead of `values`. Omit unused padding, preview, outputs and assembly. For example, give Width a value of 20 and Length the expression `2*Width`. For `construct` with a linked profile use a typed `distance` for extrusion or `angle_degrees` and an axis for revolution. Reuse the new revision each time. For a linked sweep or loft verify that all profile, spine or section inputs are linked and the requested options support retaining the dependency.
- For read-only studies supply a node or target and one `driver`, or ordered `drivers` and `responses`. A sweep accepts samples in model units or radians and returns trials by responses. Sensitivity accepts positive steps and returns responses by drivers. Report derivatives in response units divided by driver units.

## Check

Check `updated_count`, changed patch IDs, dependent results and stale meshes. On conflict inspect the affected branch again. Preserve links on failure. A successful study leaves the design unchanged.

## Example

For a linked 20 × 40 mm profile extruded by Depth, the expected volume derivative is 800 mm². Replace the illustrative volume ID and driver with inspected values.

```json
{"name":"inspect_design","arguments":{"scope":"sensitivity","target":{"kind":"volume","id":1},"driver":"Depth","step":0.125}}
```

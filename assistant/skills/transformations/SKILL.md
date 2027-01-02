---
name: transformations
description: Resolve working axes and pivots, move or transform geometry and make mirrors or linear and circular patterns.
---

# Place, align and pattern geometry

## Resolve the placement

Check `inspect` with scope `frames` and the current selection. Use `set_working_frame` by saved name or add `definition` with a World origin in model units and independent `x_direction` and `z_direction`. Activating a frame changes the reference. Moving geometry is a separate action.

Use `working_frame: true` or `frame` with a name or explicit definition when supported. Do not mix the two. Ordinary transforms default to World. Treat a displacement as a vector without origin translation. Points include the origin.

## Transform

- Use `transform_selection` for independent patches of one rank or a validated multipatch. Preserve joins by selecting the assembly. Move with `offset`. Rotate by degrees in X, Y, Z order. Scale by nonzero dimensionless factors. Supply the affine matrix as rows, with input components in columns and output components in rows. Apply the offset after the linear map about the pivot.
- Read `inspect_view` for `transform_pivot` when matching a handle. Use the frame origin, selection center or a point in the requested frame and unit. For `transform_scene`, choose a scene pivot and ordered axis steps. A move step takes a length, rotation takes degrees and scale takes a factor. Avoid transforming the scene to change a camera.
- For `align`, use the active working frame or explicit source and the destination. The origins and axes map directly. Self-alignment should produce no history entry.
- Use `pattern_selection` on whole patches or assemblies. Resolve a mirror plane from a frame or supported planar references, and a pattern axis from the requested direction or ordered references. Check the plane normal and handedness. A step repeats an increment. An extent spans all copies. A full ring excludes the endpoint. `copies` counts additional placements, so a six-position ring needs five copies. Use `reverse` to change full-circle winding. Link spacing or angle only for linked sources.

## Check

Verify the World pivot and one known landmark. Compare the number of placements and retained interfaces. For a reviewed pattern, use the returned `preview_revision` in `build_model` without rebuilding the placements.

## Example

Move the verified selection along local Z in a project with physical units.

```json
{"name":"transform_selection","arguments":{"op":"move","working_frame":true,"unit":"mm","offset":[0,0,5]}}
```

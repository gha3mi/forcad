---
name: scene-inspection
description: Read the live design, identify exact patch or mesh features, and inspect or adjust the ForCAD Studio viewport and selection.
---

# Inspect the scene

1. Use `inspect` for objects, selection, units, mesh summaries, and diagnostics. Choose `scope` (`objects`, `assemblies`, or `meshes`) when only one collection is needed. Follow `next_offset` until the target is identified. `inspect_patch` and `inspect_assembly` return summaries by default. Choose explicit detail for a specific question. Use `measure` for physical measurements in display units.
2. Read `inspect_view` for the actual camera, drawable bounds, panels, and display settings. Use `select` for one object or `set_selection` for exact collections and subfeatures. Use `select_region` only when selecting by viewport position. Its points are canvas-relative, and box drag direction changes the selection rule.
3. Use `set_workspace` to choose the working grid (XY, XZ or YZ). With `set_camera`, use a named preset with a World or Working reference, or `normal_to_grid` to face that plane. Inspect the screen-right, screen-up and toward-camera vectors to verify orientation. Use `set_parameter_view` for parameter-space changes. Discover current dialog-free commands with `list_commands` and pass a returned command name to `execute`. Inspect again to verify the resulting view or selection. Keep viewport selection and camera changes separate from geometry edits.

Use `closest_point` when you have physical coordinates. Supply the patch kind, ID and XYZ `point` in model units. For a volume, omit `face` to search the exterior or choose a specific face (1/2 U min/max, 3/4 V min/max, 5/6 W min/max). The result identifies the numerical candidate, its distance and native parameters. Follow with `select` and `set_probe` at those parameters if you need the local derivatives. Each U/V/W entry in `probe.derivatives` is an XYZ vector per unit of that native parameter, even when the input was normalized. The probe also reports the containing knot spans, the strongest basis function’s support and any local Jacobian diagnostic.

For a selected patch or assembly, rotate 90 degrees about world X with `transform_selection` and `{"op":"rotate","angles":[90,0,0]}`. For a whole-scene rotation, `transform_scene` takes `{"steps":[{"op":"rotate","axis":"X","value":90}]}`. Move uses a length and rotation uses degrees. Pass a top-level `frame` to express all steps about one frame origin and its axes. One Undo reverses the batch. For a local closest-point query, supply the same `frame` with the XYZ point. The returned position uses that frame and the patch parameters stay in U/V/W.

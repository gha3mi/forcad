---
name: scene-inspection
description: Read the live design, identify exact patch or mesh features, and inspect or adjust the ForCAD Studio viewport and selection.
---

# Inspect the scene

1. Use `inspect` for objects, selection, units, mesh summaries, and diagnostics. Choose `scope` (`objects`, `assemblies`, or `meshes`) when only one collection is needed. Follow `next_offset` until the target is identified. `inspect_patch` and `inspect_assembly` return summaries by default. Choose explicit detail for a specific question. Use `measure` for physical measurements in display units.
2. Read `inspect_view` for the actual camera, drawable bounds, panels, and display settings. Use `select` for one object or `set_selection` for exact collections and subfeatures. Use `select_region` only when selecting by viewport position. Its points are canvas-relative, and box drag direction changes the selection rule.
3. Use `set_camera`, `set_workspace`, and `set_parameter_view` for view changes. Discover current dialog-free commands with `list_commands` and pass a returned command name to `execute`. Inspect again to verify the resulting view or selection. Keep viewport selection and camera changes separate from geometry edits.

For a selected patch or assembly, rotate 90 degrees about world X with `transform_selection` and `{"op":"rotate","angles":[90,0,0]}`. For a whole-scene rotation, `transform_scene` takes `{"steps":[{"op":"rotate","axis":"X","value":90}]}`. Move uses a length and rotation uses degrees.

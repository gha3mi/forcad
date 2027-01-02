---
name: visualization
description: Set workspace panels, geometry and mesh visibility, sampling, grid, picking and parameter-space overlays.
---

# Control the viewport and overlays

## Read the view

Start with `inspect_view` and `{}` for the current camera, drawable area, active ribbon, panels, Scene filter, display layers and snapping. A view can change independently of model revisions. Record only the settings the request will change.

## Set the display

- Use `set_workspace` for panels, canvas, scene search, tabs, active tool and explicit display flags. Geometry, Meshes and Render are independent. For a mesh overlay enable geometry and meshes together. Check the source mesh is visible and current. Use mesh shading and picking deliberately. A display switch never generates a mesh.
- Use `list_commands` and `execute` to reach individual controls such as `display.control-net`, `display.physical-knots`, `multipatch.interfaces`, `layout.inspector` and `camera.fit-selection`. Inspect available arguments. An enabled tool mode can still require a GUI gesture.
- For parameter space select one patch. Choose the active axis and panels, then `set_parameter_view` for pan, zoom and volume orientation or fixed axis. Distinguish knot groups, physical knot lines, basis functions, derivatives, support and the probe. For a working plane choose XY, XZ or YZ and check grid spacing in model units. Control-drag constraints and snap preferences affect interactive input.
- For an exact canvas query use `inspect_view` with `pick`. A direct CAD face hit can return original parameters and `world_point`. A null result is a miss. Report an unresolved query explicitly. For native mesh cells use `pick_mesh_cell`.

## Tune only when requested

Use `view.sampling` or `set_workspace` for spacing and adaptive tolerance in pixels, refinement memory in MiB, samples per pixel and optional `auto_fps` with `target_fps`. Treat target FPS as a goal. `view_options.direct_nurbs` selects direct CAD face picking and Trace (1) or sampled quads (0). Keep still-image trace settings separate. Do not trade image quality for speed without agreement.

## Check

Read back the changed state. If something is missing, check layer, object visibility, isolation, clipping, selection and camera before changing geometry. Restore temporary presentation changes when appropriate.

## Example

Display geometry and meshes together with rendering off.

```json
{"name":"set_workspace","arguments":{"display":{"geometry":true,"meshes":true,"render":false}}}
```

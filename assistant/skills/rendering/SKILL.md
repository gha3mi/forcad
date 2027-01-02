---
name: rendering
description: Choose a camera and lens, render a still, diagnose unfinished traces or export an orbit sequence.
---

# Frame, trace and capture a scene

## Establish the shot

Call `inspect_view` with `{}` for a fresh camera. Check the active project, drawable size, visibility, clipping and current trace state. For a subject surrounded by a large backdrop, fit the subject selection instead of the whole scene. Use `set_workspace` to enable the requested Geometry and Render layers. Preserve sampling and appearance unless changes are requested.

Use `set_camera` for the view. Choose orthographic or perspective. For perspective pair `sensor_width_mm` with either `focal_length_mm` or horizontal `fov_degrees`. Choose one pose convention.

- Use a preset relative to World or the working frame, or `normal_to_grid`. Verify screen right, up and toward-camera vectors.
- Yaw and pitch are absolute World angles in degrees. Pan uses pixels.
- For exact placement give distinct World `eye` and `target` points in model units and a nonparallel `up` direction. Omit presets, references and yaw/pitch.

## Render and export

Send still settings separately from the pose. Settings alone configure the next trace. Include `trace: "start"` to begin. Set the requested samples, bounces, focus, aperture, filter and output scale. Adjust exposure through the lighting controls. Keep comparable runs at the same camera, scale, sampling and seed.

Poll `inspect_view` with `{}` at reasonable intervals. While `camera.trace_state` is `preparing`, `sampling` or `finishing`, wait for `finished` before `export_file` to a new viewport PNG. Distinguish a last completed frame's warnings from a pending result. Stop with `trace: "stop"` alone when requested.

For motion, `set_camera` can configure without writing. Use `export_file` with a new `.frames` destination, `frames`, `fps` and `rotation_degrees` to start export. Use `fps_denominator` for fractional rates. Supply World axis and pivot together. Translation uses World model units. Omit a repeated endpoint for loops. Temporal filtering is for sequences. Pause and resume are standalone sequence actions.

## Check

Verify the completed frame or sequence and reported destination. On timeout, check current state before retrying. Do not start a duplicate job, poll an idle or paused job indefinitely or call a pending export complete. If the view changed, verify that the result still matches the requested shot.

## Example

Start a four-sample still on an already framed scene with Render enabled.

```json
{"name":"set_camera","arguments":{"trace":"start","samples":4}}
```

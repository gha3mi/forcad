---
name: geometry-construction
description: Plan and build exact ForCAD curves, surfaces, and volumes from dimensions, sketches, or reference attachments.
---

# Construct geometry

1. Identify the requested dimensionality, feature relationships, and tolerances. Read the model units. Treat a photo or drawing as evidence for visible form and marked dimensions. Flag hidden geometry or scale that must be inferred.
2. For a new design, stage the ordered operations with `preview_model`. A step can reuse an earlier profile, path or section. For a circle, arc, rectangle, box, cylinder or tube, supply an optional `normal` vector to orient local +Z at the specified origin. Use `nurbs` for a custom curve, surface or volume. Give one degree and full knot vector per axis, X, XY or XYZ control points in U-fastest order, and optional positive weights. The control count along each axis is the knot count minus the degree minus one.
3. Use a `boundary` step to extract an exact edge or face from an earlier patch. Sides 1 through 6 are U min, U max, V min, V max, W min and W max. Use the resulting step as a profile for a later extrusion or loft. List only the final step numbers in `outputs` to leave construction geometry out of the project.
4. To stage a connected multipatch, give an `assembly` name. Identify intended joins with one-based **positions in outputs** and side numbers, or let ForCAD identify unique coincident interfaces. Review the viewport and `can_apply`. Resolve missing or ambiguous joins and orientation mismatches by revising the construction. Explain any dimensions you inferred.
5. Apply the reviewed geometry with `build_model` and only its `preview_revision`. One Undo removes the construction. To discard it, call `preview_model` with `cancel:true` and the same revision. For extrude, revolve, sweep and loft on existing geometry, pass live targets and `preview:true` to `construct`. Apply or cancel its revision through the same preview workflow. If a source changes, request a fresh preview. Keep the assembly ID for measurement and meshing.

For an oriented radial multipatch, pass `frame` to `build_curved_volume`. Station heights and angular sectors follow the local axes. Discover named frames with `inspect` and scope `frames`.

Use `construct` with picked boundaries to extrude, revolve around an edge, or loft between sections. For a connected extension specify the source volume assembly. Set `match_sections` for compatible sections with different degrees or knots. Use `follow_tolerance` for a moving-frame sweep when the profile must follow the spine.

Use `fill_surface` or `fill_volume` with boundaries in U min/max, V min/max, W min/max order. With `construct`, pass ordered picked edges or faces as `targets`, or identify whole curves and surfaces with `kind` and `profiles`. For an open degree-one planar profile, `fillet` uses a radius and `chamfer` uses a setback at an interior vertex. Mirror and repeat an existing patch or assembly with `pattern_selection`; `copies` counts additional instances.

For an extrusion from an existing surface, use `construct` with `kind: "surface"`, `profiles` containing the live surface ID, `name`, and an XYZ `vector`. Set `preview: true` to stage it. A signed `distance` can replace the vector for a normal extrusion. Use `preview_model` with `existing` inputs when a fill, fillet or chamfer must be previewed.

## Preview arguments

Pass a JSON object with an ordered `steps` array. Give every step a distinct name. For example, these arguments preview a surface by extruding a line. Each `source`, `spine` or `sections` reference is the one-based number of an earlier step.

```json
{
  "steps": [
    {"op":"line","name":"Profile","origin":[0,0,0],"values":[4,0,0]},
    {"op":"extrude","name":"Surface","source":1,"values":[0,3,0]}
  ],
  "outputs": [2]
}
```

| Operation | Required fields besides `op` and `name` |
| --- | --- |
| `point` | `origin` as XYZ |
| `line`, `circle`, `arc`, `rectangle`, `box`, `cylinder`, `tube` | `origin` and three numbers in `values`. The steps description gives the order for each primitive. |
| `nurbs` | `degrees`, `knots`, `points` |
| `existing` | `target` with its live kind and ID |
| `boundary` | `source`, `side` |
| `extrude` | `source`, `values` (displacement XYZ) |
| `revolve` | `source`, `origin` (axis point), `values` (axis direction), `angle` in degrees |
| `sweep` | `source`, `spine`. Omit `follow_tolerance` for translation, supply it for minimum twist, or also set `reference` for fixed roll. |
| `loft` | `sections` in order. Optional `parameters` gives one strictly increasing value per section. Use signed `orientations` with matched sections. |
| `fill_surface`, `fill_volume` | `sections` in order |
| `fillet`, `chamfer` | `source`, `corner`, `size` |

Use `profile_frame` only when a source drawn in XY should be placed on another plane before construction. The separate `frame` interprets numeric operation inputs such as a displacement or axis point. Existing world geometry stays in place by default.

Look up optional fields in the operation schema. A validation path such as `arguments.steps[1].values` identifies the second step. Correct that field and resubmit the full construction, including its outputs and assembly settings. Review the new preview before applying its revision. If two corrections produce the same diagnostic, consult the operation contract before retrying.

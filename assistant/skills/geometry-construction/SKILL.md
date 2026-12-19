---
name: geometry-construction
description: Plan and build exact ForCAD curves, surfaces, and volumes from dimensions, sketches, or reference attachments.
---

# Construct geometry

1. Identify the requested dimensionality, feature relationships, and tolerances. Read the model units. Treat a photo or drawing as evidence for visible form and marked dimensions. Flag hidden geometry or scale that must be inferred.
2. For a new design, send the ordered operations to `build_model`. A step can reuse an earlier profile, path or section. For a circle, arc, rectangle, box, cylinder or tube, supply an optional `normal` vector to orient local +Z at the specified origin. Use `nurbs` for a custom curve, surface or volume. Give one degree and full knot vector per axis, X, XY or XYZ control points in U-fastest order, and optional positive weights. The control count along each axis is the knot count minus the degree minus one.
3. Use a `boundary` step to extract an exact edge or face from an earlier patch. Sides 1 through 6 are U min, U max, V min, V max, W min and W max. Use the resulting step as a profile for a later extrusion or loft. List only the final step numbers in `outputs` to leave construction geometry out of the project.
4. To create a connected multipatch, give an `assembly` name. Identify intended joins with one-based **positions in outputs** and side numbers, or let ForCAD identify unique coincident interfaces. Check the construction result. Resolve missing or ambiguous joins and orientation mismatches by revising the construction. Explain any dimensions you inferred.
5. One successful construction creates one Undo entry. Use `construct` with live targets for construction from existing geometry. Keep the assembly ID for measurement and meshing.

## Keep dimensions linked

When the user wants editable dimensions or relationships, read `design_revision` from `inspect_design`. Send one `build_model` step with `origin`, `name`, `op`, `design_revision` and `dimensions`. Use the usual dimension order, omitting unused zeros. For a rectangle, for example, use `"dimensions":[{"name":"Width","value":20},{"name":"Length","expression":"2*Width"}]`. Use `{"parameter":"Width"}` to follow an existing parameter. Each field takes one value, expression or parameter. Numbers use model units or degrees. Lines take endpoint XYZ or length and angle. Omit outputs, assembly and preview for linked creation.

Use the returned revision and created patch ID for the next operation. To keep an extrusion linked to its profile, call `construct` with the whole linked profile, a typed `distance` such as `{"name":"Depth","value":5}` and the current `design_revision`. For a revolution use a typed `angle_degrees` and an axis. Use one operation per Undo step.

For an oriented radial multipatch, pass `frame` to `build_curved_volume`. Station heights and angular sectors follow the local axes. Discover named frames with `inspect` and scope `frames`.

Use `construct` with picked boundaries to extrude, revolve around an edge, or loft between sections. For a connected extension specify the source volume assembly. Set `match_sections` for compatible sections with different degrees or knots. Use `follow_tolerance` for a moving-frame sweep when the profile must follow the spine.

For a four-sided surface or six-sided volume, pass four curves/edges to `fill_surface` or six surfaces/faces to `fill_volume`. ForCAD matches their sides and orientations. Set `anchor` to the one-based input position for U min. Review `boundary_sides` for the input and signed axis map of each output side. To keep explicit U min/max, V min/max, W min/max order and orientations, pass `auto_arrange:false`.

For `fillet` or `chamfer`, choose interior control indices at junctions between straight spans. Find eligible indices on a live curve with `inspect_patch` and `detail:"corners"`. Pass `corner` for one index, or `corners` for several. Use `size` for radius or incoming setback. For an unequal chamfer add `second_distance` for the outgoing setback. The preview reports both trim points in world coordinates.

Use `pattern_selection` to copy one or more live patches and assemblies. Supply typed `targets`, or omit them to use the selection. A picked reference is excluded from an implicit selection. To copy an object about its own edge or face, pass the whole object in `targets` and the feature in `references`. Use `preview:true` to review the effective World direction, origin or step, copy count and output count. Apply the returned ticket with `build_model`. A changed project requires a new preview.

- **Mirror** uses a plane (XY, YZ or ZX) and optional origin, an arbitrary normal in `direction`, or `references` identifying a planar face or three ordered points.
- **Linear** takes a displacement vector, or a named axis or picked direction with signed `distance`. Use `spacing:"extent"` for the total displacement to the last copy.
- **Circular** takes an axis or direction and optional origin. A picked straight edge or two ordered points supplies both. Use a signed `angle` for step or extent. For an evenly spaced ring use `spacing:"full"` with optional `reverse:true`. A six-position ring needs five additional copies.

Numeric placement defaults to World. Supply a named or inline `frame`, or `working_frame:true` for the active frame. Picked references are already in World. Distances and origin coordinates use project units unless a `unit` is supplied.

For an extrusion from an existing surface, use `construct` with `kind: "surface"`, `profiles` containing the live surface ID, `name`, and an XYZ `vector`. Set `preview: true` to stage it. A signed `distance` can replace the vector for a normal extrusion.

## Construction arguments

Pass a JSON object with an ordered `steps` array. Give every step a distinct name. For example, these arguments build a surface by extruding a line. Each `source`, `spine` or `sections` reference is the one-based number of an earlier step.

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
| `nurbs` | `knots` and `points` in U-fastest order. Supply `degrees` to resolve ambiguous dimensions. |
| `existing` | `target` with its live kind and ID |
| `boundary` | `source`, `side` |
| `extrude` | `source`, `values` (displacement XYZ) |
| `revolve` | `source`, `origin` (axis point), `values` (axis direction), `angle` in degrees |
| `sweep` | `source`, `spine`. Omit `follow_tolerance` for translation, supply it for minimum twist, or also set `reference` for fixed roll. |
| `loft` | `sections` in order. Optional `parameters` gives one strictly increasing value per section. Use signed `orientations` with matched sections. |
| `fill_surface`, `fill_volume` | Four or six boundary `sections` |
| `fillet`, `chamfer` | `source`, `corner` or `corners`, `size` |

Use `profile_frame` only when a source drawn in XY should be placed on another plane before construction. The separate `frame` interprets numeric operation inputs such as a displacement or axis point. Existing world geometry stays in place by default.

Look up optional fields in the operation schema. A validation path such as `arguments.steps[1].values` identifies the second step. Correct that field and resubmit the full construction, including its outputs and assembly settings. Retry the corrected build directly. If the user asked to review the geometry first, request a fresh preview and use its revision. If two corrections produce the same diagnostic, consult the operation contract before retrying.

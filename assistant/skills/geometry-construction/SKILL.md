---
name: geometry-construction
description: Build exact primitives, custom NURBS, sweeps, lofts, fills and radial bodies from dimensions or existing boundaries.
---

# Construct curves, surfaces and volumes

## Choose the construction

Establish physical dimensions, rank, tolerances and functional interfaces. A drawing can establish marked dimensions. Treat scale, hidden parts and symmetry inferred from a photo as assumptions. Model load paths, clearances and distinct moving parts before cosmetic detail. For editable drivers see `parametric-design`.

Use `build_model` for an ordered construction in one Undo. Give steps unique names. Reference earlier step **numbers** starting at one. Use `existing` with a live target to reuse a patch. Retain only requested steps in `outputs`. Use `construct` for a direct operation on existing geometry, including picked edges and faces.

## Define the geometry

- For point, line, circle, arc, rectangle, box, cylinder or tube check the exact `origin` and `values` order in the step schema. Use `normal` for supported oriented primitives. The `frame` field defines how to interpret numeric operation inputs. Use `profile_frame` only to place an XY profile before construction.
- A custom `nurbs` needs complete nondecreasing knot vectors and control points. Supply one degree per active parameter direction. Each control count is knot count minus degree minus one. Flatten points and positive weights with U varying fastest, then V, then W. Check the physical coordinate dimension independently of rank.
- Extract a `boundary` by source and side. Sides 1–6 are U min/max, V min/max and W min/max in order. Extrude along a displacement. Revolve about a point and direction through a signed angle in degrees.
- For a sweep supply a spine. Omit `follow_tolerance` for translation, supply it for minimum twist, or add `reference` for fixed roll. Check profile placement and tangent degeneracy. For lofts order sections, align orientations and use increasing parameters. Use `match_sections` for compatible sections with unequal degrees or knots.
- Fill four curves or edges with `fill_surface`, six surfaces or faces with `fill_volume`. Use `anchor` for the U-min input position. Set `auto_arrange: false` only for preordered and oriented boundaries. Verify the signed mapping in `boundary_sides`.
- For blends inspect eligible curve corners before choosing fillet radius or chamfer size. Use `build_curved_volume` for radial multipatches with stations and sectors in the specified frame.

## Check

Include `assembly` and intended joins for connected outputs. Join references index the output list. Use `preview_model` for review or uncertainty, then the reviewed revision with `build_model`. Verify output kinds, extents and actual joins. An error in `steps[1]` refers to step two. Correct the full plan without dropping outputs.

## Example

Two adjacent rectangular surfaces share the edge at X = 10 in model units. Retain both in a single multipatch.

```json
{"name":"build_model","arguments":{
  "steps":[
    {"op":"rectangle","name":"Left","origin":[0,0,0],"values":[10,20,0]},
    {"op":"rectangle","name":"Right","origin":[10,0,0],"values":[10,20,0]}
  ],
  "outputs":[1,2],"assembly":"Panel"
}}
```

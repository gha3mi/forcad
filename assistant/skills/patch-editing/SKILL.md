---
name: patch-editing
description: Change controls, weights, knots and degrees, split or extract geometry, fit data and deform a lattice with preserved joins.
---

# Edit a patch or deformation lattice

## Choose the representation

For linked dimensions follow `parametric-design` before changing the control net. Read `inspect_patch` for degree, native intervals and counts. Request `knots`, `controls` or `corners` only when needed. For point 5 request offset 4 and limit 1. Use `inspect_assembly` for shared control IDs. Keep these separate from a member's local point numbers.

## Change the patch

- With `edit_patch` give an explicit `target` and operation. Batch related `controls`. Use absolute `position`, relative `offset` or positive dimensionless `weight`. A free grid snap rounds the two grid coordinates and retains the third. Set `working_frame: true` to match the visible grid. For an exact vertex, closest point or volume face, identify the snap target separately. Apply an axis constraint only if the resolved displacement satisfies it.
- Use `preview_controls` to review `updates` and automatic `dependents`. Page dependents with `page_offset`. For assembly knot insertion or degree elevation use `preview_refinement` with the starting `member` patch ID, local axis and requested values. Commit through `edit_patch` with the same edit inputs, excluding paging fields.
- Use native U/V/W values for knots, intervals, split and section operations. Distinguish insertion and elevation from moving a knot or changing shape. For removal, reduction and B-spline or NURBS fitting, check the achieved error. Reversal changes parameter direction. For a split read `split_members` for lower and upper IDs, including propagated splits. Use returned IDs for extracted patches, sections, edges, faces or Bézier pieces.

## Deform a region

Select same-rank geometry, controls or one multipatch. With `inspect_lattice` check `draft_open` before disturbing a user's work. Page handles separately from geometry controls and pins. `frame: "lattice"` selects the axes captured at fit. A row is parametric, its displacement is physical. Pin by patch and local control. Refresh handles after structural edits.

`deform_selection` applies supplied edits or commits an open draft in one Undo. Use preview for requested review and cancel only an intended draft. For a single linked patch with no draft use `linked_copy` alone with optional unit, a handle and working-frame offsets or expressions.

## Check

Verify the requested displacement or weight, affected members and continuity. Invalidate old mesh estimates, check for stale meshes and re-read new IDs.

## Example

Review a 5 mm shift along working Z. Substitute the current assembly and shared control IDs.

```json
{"name":"preview_controls","arguments":{"op":"control","target":{"kind":"assembly","id":3},"working_frame":true,"unit":"mm","controls":[{"point":8,"offset":[0,0,5]}]}}
```

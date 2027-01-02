---
name: measurement
description: Measure length, area, volume or a signed displacement, find a closest point and evaluate native derivatives.
---

# Measure and probe geometry

## Choose a question

Use `measure` on a patch or assembly for its physical length, area or volume. Give exact kind and ID or verify the selection. For a distance supply two ordered vertices or select them in order. Displacement points from first to second. Vertices are one-based with U varying fastest. Compare the vector norm to the reported distance.

A scalar measure is frame invariant. Signed components depend on the requested axes. Distinguish model units from display units, which are the default for `measure`. Use a physical unit only with a known model scale. Express powers correctly for area and volume.

## Locate a point

Use `closest_point` with kind, ID and query XYZ in World, a named or explicit frame, or the active working frame. For a volume the default searches its exterior. Use `search: "include_interior"` to include a point inside the solid, or restrict to a face. An explicit edge excludes face and interior search. Displacement goes from query to candidate. Check the face or edge ID, distance and returned parameters. Report a numerical candidate, especially near ties or degeneracies.

## Probe and check

A closest-point query leaves the selection and probe unchanged. To evaluate the candidate, select that patch and send the returned native U/V/W coordinates to `set_probe` in rank order. Use `normalized: true` only for fractions of the active intervals. Read an existing probe through `inspect` with `scope: "probe"` without moving it.

Check physical position, knot spans, strongest basis support and any Jacobian diagnostic. Derivatives are XYZ vectors per unit of native parameter even with normalized input. A zero derivative cannot define a direction. A single sample cannot establish global regularity.

## Example

For a 5 mm thick block aligned with the working frame, verify the local Z separation between corners 1 and 5. Substitute the inspected volume ID. Expect displacement [0, 0, 5] mm and distance 5 mm.

```json
{"name":"measure","arguments":{"working_frame":true,"unit":"mm","vertices":[{"kind":"volume","id":1,"vertex":1},{"kind":"volume","id":1,"vertex":5}]}}
```

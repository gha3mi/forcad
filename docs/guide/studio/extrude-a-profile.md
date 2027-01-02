title: Extrude a profile
category: Create

Extrude a curve to make a surface, or extrude a surface to make a volume. The displacement gives both the direction and distance from the original profile.

An edge can serve directly as a curve profile and a volume face as a surface profile. The same rule applies to [revolve](revolve-a-profile.html), [sweep](sweep-a-profile.html) and [loft](loft-sections.html). For a sweep, choose a curve or edge for the path. For a loft, select sections of the same dimension in order.

1. Choose **Create → Extrude**. Pick a curve or surface in the viewport, or choose its name from **Pick profile**.
2. Drag the distance handle and release, or enter a signed distance and press **Enter**. For a 4 × 2 rectangle in the XY plane, enter **0.5** along +Z. This produces a block half a unit high.
3. Find the new surface or volume in **Scene**. The original profile remains available. For the block, select the volume and check **Model → Measure** for **4 cubic units**. One **Undo** removes the extrusion.

Choose **Auto normal** for a planar face, or choose an axis in the working frame. **Custom** accepts a direction vector. The signed distance sets the extrusion length. With a local frame active, **Frame XY** treats the source XY coordinates as coordinates on the working plane.

To extend a multipatch, select an exterior volume face, choose the **Extend** entry for its assembly and enter an outward displacement. One **Undo** removes both the volume and the join.

**In Fortran**

[Extrude the same surface with the public API](../core/extrude-a-surface.html) and check the resulting volume.

## Ask the Assistant

Select the rectangle and [attach the selection](../assistant/attach-context.html). Try “Extrude this surface 0.5 mm along world +Z, keep the original and report the new volume.” With the 4 × 2 mm rectangle above, [check the result](../assistant/review-edits.html) against 4 mm³.

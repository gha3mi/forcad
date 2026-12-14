title: Extrude a profile
category: Construction

Extrude a curve to make a surface, or extrude a surface to make a volume. The displacement gives both the direction and distance from the original profile.

1. Choose **Create → Extrude**. Pick a curve or surface in the viewport, or select it with **Choose by name**.
2. Drag the distance handle and release, or enter a signed distance and press **Enter**. For a rectangle in the XY plane, a distance of **0.5** along +Z gives a block half a unit high.
3. Find the new surface or volume in **Scene**. The original profile remains available. One **Undo** removes the extrusion.

<figure class="doc-figure">
  <a href="../../media/extrude-profile.webp"><img src="../../media/extrude-profile.webp" width="1156" height="40" alt="The Extrude bar with a signed distance of 0.5 mm along the automatic normal."></a>
</figure>

Choose **Auto normal** for a planar face, or choose an axis in the working frame. **Custom** accepts a direction vector. The signed distance sets the extrusion length. With a local frame active, **Place in frame** treats the source XY coordinates as coordinates on the working plane.

To extend a multipatch, select an exterior volume face, choose the **Extend** entry for its assembly and enter an outward displacement. One Undo removes both the volume and the join.

**Fortran equivalent.** [Extrude the same surface with the public API](../fortran/extrude-a-surface.html) and check the resulting volume.

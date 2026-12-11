title: Extrude a profile
category: Construction

Extrude a curve to make a surface, or extrude a surface to make a volume. The displacement gives both the direction and distance from the original profile.

1. Select a curve or surface in the viewport or **Scene**, then choose **Create → Extrude**.
2. Drag the distance handle and release, or enter a signed distance and press **Enter**. For a rectangle in the XY plane, a distance of **0.5** along +Z gives a block half a unit high.
3. Find the new surface or volume in **Scene**. The original profile remains available. One **Undo** removes the extrusion.

For an exact displacement vector, choose **Options…** while the tool is active. Select the profile, enter the X, Y and Z components, then choose **Extrude**. The example below uses (0, 0, 0.5).

You can also pick an edge or face in the viewport before opening **Extrude**. For a planar face, choose **Planar face normal** and enter a signed distance. Positive distance points outward on an exterior volume face. To add the extension to its volume assembly, select **Extend** and the assembly name under **Result**. The new volume and its join share one Undo step.

For an extrusion along the working frame, choose **Frame X**, **Frame Y** or **Frame Z** under **Direction** and enter a signed distance. With a local frame active, **Place XY profile on the working plane** treats the source XY coordinates as coordinates on that plane. Leave it clear to use the source in its current position.

<figure class="doc-figure" markdown="1">

[![Extrude dialog with the Base surface selected, the result named Block, and displacement X 0, Y 0, Z 0.5](../../media/extrude-profile.webp)](../../media/extrude-profile.webp)

<figcaption>Check the result type at the upper right before creating the patch.</figcaption>
</figure>

**Fortran equivalent.** [Extrude the same surface with the public API](../fortran/extrude-a-surface.html) and check the resulting volume.

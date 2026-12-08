title: Extrude a profile
category: Construction

Extrude a curve to make a surface, or extrude a surface to make a volume. The displacement gives both the direction and distance from the original profile.

1. Select a curve or surface under **Scene → Geometry**. To try the example shown here, create a **Rectangle** on the **Create** tab, name it **Base** and keep the default dimensions.
2. Choose **Create → Extrude**. Check **Input type** and **Profile**, then enter a name for the result.
3. Set the X, Y and Z components of **Displacement**. For the rectangle in the XY plane, enter **0**, **0**, **0.5** to make a block half a unit high.
4. Choose **Extrude**. The block appears under **Scene → Geometry → Volumes**, and the original rectangle remains under **Surfaces**.

You can also pick an edge or face in the viewport before opening **Extrude**. For a planar face, choose **Planar face normal** and enter a signed distance. Positive distance points outward on an exterior volume face. To add the extension to its volume assembly, select **Extend** and the assembly name under **Result**. The new volume and its join share one Undo step.

## Pull a joined volume face in the viewport

1. Switch the viewport pick target to **Faces**. Right-click a planar exterior face on a volume that belongs to exactly one assembly and choose **Pull joined face**.
2. Drag the **Pull** handle outward. If the face normal points directly at you and the handle is hidden, orbit slightly first. The lightweight outline during the drag is a guide, not the validated geometry.
3. Release to stage the exact volume and join in the construction preview. Choose **Apply** to commit or **Discard** to leave the model unchanged. Press **Esc** during the drag to cancel. A committed extension and its join share one Undo step.

<figure class="doc-figure" markdown="1">

[![Extrude dialog with the Base surface selected, the result named Block, and displacement X 0, Y 0, Z 0.5](../../media/extrude-profile.webp)](../../media/extrude-profile.webp)

<figcaption>Check the result type at the upper right before creating the patch.</figcaption>
</figure>

**Fortran equivalent.** [Extrude the same surface with the public API](../fortran/extrude-a-surface.html) and check the resulting volume.

## Keep the result linked

For a profile that will change, select **Keep linked to the source profiles** before building the preview, then **Apply**. Use a whole curve or surface and create a separate extrusion, not a joined face extension. Editing profile controls rebuilds the extrusion in the same Undo step. The extrusion keeps its original displacement vector. Split or delete a source and Studio keeps the last output and marks the link in the output’s context menu instead of guessing at a replacement.

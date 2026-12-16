title: Move a patch by an exact distance
category: Construction

With **World** active, move a [box](create-a-box.html) two units along world Z. A model transform changes its control coordinates. Orbiting the camera changes only your view. To move along a part’s own axes, [activate its working frame](working-frame.html).

1. Select **Block** in Scene. Choose **Model → Exact…** (**Ctrl+T**).
2. Choose **Move**. Leave X and Y at `0` and enter `2` for Z. With physical [project units](choose-units.html), enter the distance in the display unit.
3. Check the name at the top, then choose **Apply transform**. To verify the displacement, open **Patch → Points + weights** and inspect a corner. The original minimum Z of the example block is now 2. **Undo** restores it.

<figure class="doc-figure">
  <a href="../../media/transform-block.webp"><img src="../../media/transform-block.webp" width="460" height="190" alt="Transform geometry for Block with Move selected and Z translation set to 2."></a>
  <figcaption>Enter offsets from the current position. X and Y stay fixed when only Z has an offset.</figcaption>
</figure>

**Move**, **Rotate** and **Scale** use the active working frame for both handles and numeric inputs. Drag an axis or enter X, Y and Z in the bar below the ribbon. The selection follows the values as you type. Press **Enter** or click in the viewport to finish. With **Snap** enabled in the viewport toolbar (or while holding **Shift**), a move uses the configured grid spacing, rotation uses 15° increments and scaling uses increments of 0.1.

For rotation, scale and affine transforms, choose **Center**, **Origin** or **Custom** as the pivot. **Origin** uses the working frame origin. The selection center is the midpoint of the world bounds of all selected control points, including hidden multipatch members. A custom pivot uses the active frame and display unit. To transform joined patches together, select their multipatch in Scene. One **Undo** restores all its members.

For a shear, open **Model → Exact…** and choose **Transform matrix**. Each matrix row gives one output axis and each column one input axis in the active frame. Start with the identity matrix and enter `0.5` in row X, column Y. For every unit along Y from the pivot, the geometry moves half a unit along X. With millimetres as the display unit, enter `5` for the Z translation to move the result another 5 mm along local Z in the same edit.

**Fortran equivalent.** [Apply a transform to a volume](../fortran/transform-a-patch.html) and check the coordinates.

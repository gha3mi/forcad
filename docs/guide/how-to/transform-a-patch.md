title: Move a patch by an exact distance
category: Construction

With **World** active, move a [box](create-a-box.html) two units along world Z. A model transform changes its control coordinates. Orbiting the camera changes only your view. To move along a part’s own axes, [activate its working frame](working-frame.html).

1. Select **Block** in Scene and choose **Model → Move**.
2. In the bar below the ribbon, leave X and Y at `0` and enter `2` for Z. With physical [project units](choose-units.html), enter the distance in the display unit.
3. Press **Enter**. To check the result, open **Patch → Points + weights**. The lowest corner now has Z = 2. **Undo** restores the original position.

<figure class="doc-figure">
  <a href="../../media/transform-block.webp"><img src="../../media/transform-block.webp" width="616" height="40" alt="Move bar in World coordinates with X and Y set to zero and Z set to two."></a>
</figure>

**Move**, **Rotate** and **Scale** use the active working frame for both handles and numeric inputs. Drag an axis or enter X, Y and Z in the bar below the ribbon. The selection follows the values as you type. Press **Enter** or click in the viewport to finish. With **Snap** enabled in the viewport toolbar (or while holding **Shift**), a move uses the configured grid spacing, rotation and scaling use the increments in **Snap → Snap settings**. They start at 15° and 0.1 respectively.

For rotation, scale and affine transforms, choose **Center**, **Origin** or **Custom** as the pivot. **Origin** uses the working frame origin. The selection center is the midpoint of the world bounds of all selected control points, including hidden multipatch members. A custom pivot uses the active frame and display unit. To transform joined patches together, select their multipatch in Scene. One **Undo** restores all its members.

For a shear, choose **Model → Affine**. Select **Row X** and enter `0.5` for Y. For every unit along Y from the pivot, the geometry moves half a unit along X. With millimetres as the display unit, switch to **Offset** and enter `5` for Z. Choose **Transform** to shear and move 5 mm along local Z in one edit.

**Fortran equivalent.** [Apply a transform to a volume](../fortran/transform-a-patch.html) and check the coordinates.

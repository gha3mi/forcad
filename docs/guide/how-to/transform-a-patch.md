title: Move a patch by an exact distance
category: Construction

With **World** active, move a [box](create-a-box.html) two units along world Z. A model transform changes its control coordinates. Orbiting the camera changes only your view. To move along a part’s own axes, [activate its working frame](working-frame.html).

1. Select **Block** in Scene. Choose **Model → Exact transform…** (**Ctrl+T**).
2. Choose **Move**. Leave X and Y at `0` and enter `2` for Z. With physical [project units](choose-units.html), enter the distance in the display unit.
3. Check the name at the top, then choose **Apply transform**. To verify the displacement, open **Patch → Points + weights** and inspect a corner. The original minimum Z of the example block is now 2. **Undo** restores it.

<figure class="doc-figure">
  <a href="../../media/transform-block.webp"><img src="../../media/transform-block.webp" width="460" height="190" alt="Transform geometry for Block with Move selected and Z translation set to 2."></a>
  <figcaption>Enter offsets from the current position. X and Y stay fixed when only Z has an offset.</figcaption>
</figure>

For a mouse-driven move, choose **Model → Move** and drag an axis handle. **Rotate** and **Scale** also offer handles. For an exact rotation, choose **Rotate** in the transform dialog and check the pivot before applying the angles.

**Fortran equivalent.** [Apply a transform to a volume](../fortran/transform-a-patch.html) and check the coordinates.

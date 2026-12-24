title: Set a parameter domain
category: Patch editing

Change the parameter interval of one direction while preserving the physical shape of the patch.

1. Select one patch and choose **Patch → Set domain**. The first range field in **Parameter Space** receives focus.
2. Select **U**, **V** or **W**. The two fields show the current bounds for that direction.
3. Enter finite lower and upper bounds. The upper bound must exceed the lower bound. Press **Enter** in either field to update the interval.

<figure class="doc-figure">
  <a href="../../media/set-domain.webp"><img src="../../media/set-domain.webp" width="339" height="416" alt="The U range fields show 2 and 6. The U ruler spans the same interval."></a>
</figure>

For example, changing the U interval from \([0,1]\) to \([2,6]\) changes the midpoint parameter from 0.5 to 4. Both values evaluate to the same physical point.

**Fortran equivalent.** [Change a parameter interval and evaluate the same physical point](../fortran/set-domain.html).

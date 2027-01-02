title: Set a parameter domain
category: Patch

Change the parameter interval of one direction while preserving the physical shape of the patch.

1. Select one patch and choose **Patch → Set domain**. The first range field in **Parameter Space** receives focus.
2. Select **U**, **V** or **W**. The two fields show the current bounds for that direction.
3. Enter finite lower and upper bounds. The upper bound must exceed the lower bound. Press **Enter** in either field to update the interval.

For example, changing the U interval from \([0,1]\) to \([2,6]\) changes the midpoint parameter from 0.5 to 4. Both values evaluate to the same physical point.

**In Fortran**

[Change a parameter interval and evaluate the same physical point](../core/set-domain.html).

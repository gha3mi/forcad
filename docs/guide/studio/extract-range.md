title: Extract part of a patch
category: Patch

Keep a portion of a curve, surface or volume as a separate patch of the same dimension.

1. Select the source patch in Scene. Choose **Patch → Extract → Range**.
2. In **Parameter Space**, choose an axis and drag the two markers on its ruler. The 3D view shows both limits. For the [example box](create-a-box.html), choose **U** and enter `0.25` and `0.75` for the lower and upper bounds.
3. Choose **Extract** or press **Enter**. The new volume occupies the middle half of the box along U. Hide the source and measure the new volume. Expect 4 cubic units. One **Undo** removes the extracted patch.

To divide a patch into two adjacent pieces, [split it](split-a-patch.html). To give the whole shape different parameter bounds, [set its domain](set-domain.html).

**In Fortran**

[Extract a volume subpatch](../core/extract-a-subpatch.html) and compare it with the original.

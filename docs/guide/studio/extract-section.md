title: Extract a section at one parameter
category: Patch

Hold one parameter fixed to make a surface from a volume, or a curve from a surface. On a curved patch, the section follows the parameter lines and can itself be curved.

1. Select a surface or volume in Scene and choose **Patch → Extract → Section**.
2. In **Parameter Space**, choose the direction to hold fixed. Drag the section marker on the parameter ruler or type its exact value. The highlighted section follows in the 3D view.
3. For the [example box](create-a-box.html), choose **W**, enter `0.5` and press **Enter** or choose **Extract**. The new surface lies halfway through the box and measures 8 square units. Hide the source to see it alone. For a surface source the result is a curve.

**In Fortran**

[Slice a volume and check a point on the resulting surface](../core/slice-a-volume.html). To retain a whole interval along W, [extract a range](extract-range.html).

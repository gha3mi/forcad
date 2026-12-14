title: Fill a surface or volume from boundaries
category: Construction

1. Select four curves or edges for a surface, or six surfaces or faces for a volume. Under **Create → Boundary fill**, choose **Surface** or **Volume**.
2. Leave **Match automatically** selected. The first input defines **U min** and its parameter directions. Pick a different first input to change the orientation of the result. The remaining boundaries can be selected in any order.
3. Check the side assignments and choose **Create**. One Undo removes it.

Use **Use parameter-side order** when the inputs are already oriented and arranged as U min, U max, V min, V max, then W min and W max for a volume. ForCAD matches the degrees and knots on copies of the input patches. The boundary endpoints must meet and neighboring faces must agree along their whole shared edge. Check the interior of a strongly curved fill before meshing.

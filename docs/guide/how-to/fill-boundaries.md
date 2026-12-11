title: Fill a surface or volume from boundaries

1. Select four curves or edges for a surface, or six surfaces or faces for a volume. Open **Create → Boundary fill**.
2. Leave **Match automatically** selected. The first input defines **U min** and its parameter directions. Pick a different first input to change the orientation of the result. The remaining boundaries can be selected in any order.
3. Choose **Preview**. The viewport labels each side with its source input and signed parameter directions. Check the assignments and choose **Apply** to create the patch. One Undo removes it.

Use **Use parameter-side order** when the inputs are already oriented and arranged as U min, U max, V min, V max, then W min and W max for a volume. ForCAD matches the degrees and knots on copies of the input patches. The boundary endpoints must meet and neighboring faces must agree along their whole shared edge. Check the interior of a strongly curved fill before meshing.

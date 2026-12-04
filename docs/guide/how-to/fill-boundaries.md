title: Fill a surface or volume from boundaries

1. For a surface, select four curves or edges. For a volume, select six surfaces or faces. Pick them in parameter-side order to prefill the dialog.
2. Open **Create → Boundary fill** and choose **Surface** or **Volume**.
3. Check or change each assignment to **U min**, **U max**, **V min**, **V max**, and, for a volume, **W min** and **W max**. Directions run along the retained parameter axes. For example, U min and U max both run along increasing V on a surface.
4. Name the result and choose **Create**.

The boundaries must agree after accounting for their parameter directions, spline bases and rational weights. If the fill is rejected, check the selected sides and shared endpoints or edges. A successful fill produces an editable tensor-product patch. Inspect the interior before using a strongly curved fill for simulation.

title: Reduce the degree of a patch
category: Patch editing

Use degree reduction to simplify a patch within a permitted physical error.

1. Select a single patch and choose **Patch → Reduce degree**.
2. In the bar below the ribbon, choose a direction. Set **Degree** to the number of steps to remove. The arrow shows the current and requested degrees.
3. Set **Tolerance** to the maximum permitted change in model units. Use a finite, nonnegative value.
4. Choose **Reduce** or press **Enter**. The status bar shows the achieved degree and error bound. ForCAD may accept fewer steps than requested.

<figure class="doc-figure">
  <a href="../../media/reduce-degree.webp"><img src="../../media/reduce-degree.webp" width="678" height="40" alt="Reduce bar with V selected, a change from degree 2 to 1 and a tolerance of 1e-8."></a>
</figure>

If no step meets the tolerance, the patch stays unchanged. Adjust the settings and retry or press **Esc** to close the bar.

**Fortran equivalent.** [Reduce a curve degree and check the accepted steps and error bound](../fortran/reduce-degree.html).

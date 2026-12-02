title: Extract part of a patch
category: Patch editing

Keep a portion of a curve, surface or volume as a separate patch of the same dimension.

1. Select the source patch in Scene. Choose **Patch → Extract range**.
2. Select the direction and enter an increasing pair of bounds inside **Current range**. For the [example box](create-a-box.html), choose **U**, **Lower** `0.25` and **Upper** `0.75`.
3. Choose **Extract range**. Select **Block · U extract** under **Geometry → Volumes**. The original **Block** is still listed. Hide it to see the extracted solid. In this example the result occupies the middle two units of the four-unit width.

<figure class="doc-figure">
  <a href="../../media/extract-volume-range.webp"><img src="../../media/extract-volume-range.webp" width="450" height="240" alt="Extract range on Block in U, with lower 0.25 and upper 0.75 inside the original range of 0 to 1."></a>
  <figcaption>Only the chosen direction is shortened. The other parameter ranges are retained.</figcaption>
</figure>

To divide a patch into two adjacent pieces, [split it](split-a-patch.html). To give the whole shape different parameter bounds, [set its domain](set-domain.html).

**Fortran equivalent.** [Extract a volume subpatch](../fortran/extract-a-subpatch.html) and compare it with the original.

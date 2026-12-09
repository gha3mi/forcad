title: Extract a section at one parameter
category: Patch editing

Hold one parameter fixed to make a surface from a volume, or a curve from a surface. On a curved patch, the section follows the parameter lines and can itself be curved.

1. Select a surface or volume in Scene and choose **Patch → Extract section**.
2. Choose the direction to hold fixed and read **Current range**. For the [example box](create-a-box.html), select **W** and enter `0.5` in **Section at**.
3. Choose **Extract surface**. Under **Geometry → Surfaces**, the box now has a separate section at half its height. Click the eye beside the source to see the section alone. For a surface source, the dialog offers **Extract curve** and the result appears under **Curves**.

Turn on **Keep linked to the source** if the section should follow later edits. The link keeps the same native U, V, or W value, not the same percentage of the domain or a fixed plane in space. A linked extrusion or loft built from the section follows too, as part of the same edit and Undo. If the source is split or the value moves outside its domain, the result keeps its last valid geometry; use **Trace Links** to inspect what happened.

<figure class="doc-figure">
  <a href="../../media/extract-volume-section.webp"><img src="../../media/extract-volume-section.webp" width="450" height="240" alt="Extract section dialog with W selected, current range 0 to 1 and section value 0.5."></a>
  <figcaption>U and V still vary across this surface. W is fixed everywhere on it.</figcaption>
</figure>

**Fortran equivalent.** [Slice a volume and check a point on the resulting surface](../fortran/slice-a-volume.html). To retain a whole interval along W, [extract a range](extract-range.html).

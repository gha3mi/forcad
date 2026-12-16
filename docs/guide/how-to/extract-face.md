title: Extract a volume face
category: Patch editing

Create an independent NURBS surface from one of the six parameter boundaries of a volume.

1. Select the volume under **Scene → Geometry → Volumes** and choose **Patch → Extract → Face**.
2. Choose a boundary. For the [example box](create-a-box.html), **W max · 1** is its top face. Choosing the button creates the surface immediately.
3. Look under **Geometry → Surfaces** for **Block · W = 1**. To inspect the surface by itself, click the eye beside the original volume. **Undo** reverses the extraction.

<figure class="doc-figure">
  <a href="../../media/extract-volume-face.webp"><img src="../../media/extract-volume-face.webp" width="388" height="255" alt="Extract face dialog with U min, U max, V min, V max, W min and W max and their parameter values."></a>
  <figcaption>The labels identify parameter boundaries. Their physical orientation depends on the source volume.</figcaption>
</figure>

If you know the face by sight, choose **Faces** in the [viewport selection filter](select-objects.html), right-click the face and choose **Extract face**. For an interior surface, [extract a section](extract-section.html).

**Fortran equivalent.** Call `volume%slice(dir, Xt)` at the lower or upper bound of the chosen direction. [See the complete slice example](../fortran/slice-a-volume.html).

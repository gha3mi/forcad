title: Extract a volume face
category: Patch editing

Create an independent NURBS surface from one of the six parameter boundaries of a volume.

1. Select the volume under **Scene → Geometry → Volumes** and choose **Patch → Extract → Face**.
2. Choose a boundary in the menu to create the surface. For the [example box](create-a-box.html), **W max · 1** is its top face. The labels identify parameter boundaries, so their physical orientation depends on the volume.
3. Look under **Geometry → Surfaces** for **Block · W = 1**. To inspect the surface by itself, click the eye beside the original volume. **Undo** reverses the extraction.

<figure class="doc-figure">
  <a href="../../media/extract-volume-face.webp"><img src="../../media/extract-volume-face.webp" width="137" height="184" alt="Face menu showing the six boundaries of the example box."></a>
</figure>

If you know the face by sight, choose **Faces** in the [viewport selection filter](select-objects.html), right-click the face and choose **Extract face**. For an interior surface, [extract a section](extract-section.html).

**Fortran equivalent.** Call `volume%slice(dir, Xt)` at the lower or upper bound of the chosen direction. [See the complete slice example](../fortran/slice-a-volume.html).

title: Extract a volume face
category: Patch

Create an independent NURBS surface from one of the six parameter boundaries of a volume.

1. Select the volume under **Scene → Geometry → Volumes** and choose **Patch → Extract → Face**.
2. Choose a boundary in the menu to create the surface. For the [example box](create-a-box.html), **W max · 1** is its top face. The labels identify parameter boundaries, so their physical orientation depends on the volume.
3. Look under **Scene → Geometry → Surfaces** for the entry ending in **W = 1**. The example face has area 8 square units. To inspect the surface by itself, click the eye beside the original volume. **Undo** reverses the extraction.

If you know the face by sight, choose **Faces** in the [viewport selection filter](select-objects.html), right-click the face and choose **Extract face**. For an interior surface, [extract a section](extract-section.html).

**In Fortran**

Call `volume%slice(dir, Xt)` at the lower or upper bound of the chosen direction. [See the complete slice example](../core/slice-a-volume.html).

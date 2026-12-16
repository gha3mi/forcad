title: Select objects and features
category: Selection and inspection

1. To pick a known patch by name, expand **Geometry** in **Scene** and select its row. For a whole assembly, select its row under **Multipatches** or choose **Multipatch → Pick group** and click a member in the viewport. For a generated mesh, use the entry under **Meshes**.
2. Open **Selection** at the left end of the viewport toolbar. Choose **Click** under **Method**, then choose what to pick under **Targets**. For example, choose **Faces**, click a volume face and use **Model → Measure** to measure that face.
3. For multiple objects, choose **Model → Box** and drag in the viewport. A left-to-right box takes enclosed items. A right-to-left box includes crossed items. Use **Lasso** to draw a freehand region. **Shift** adds items and **Ctrl** toggles them.
4. Click the selection in the status bar to open **Inspector**, or press **Shift+F** to frame it. Choose **Click** to return to single clicks or **Clear selection** to deselect everything.

<figure class="doc-figure">
  <a href="../../media/select-viewport.webp"><img src="../../media/select-viewport.webp" width="244" height="427" alt="Selection menu with Click and Auto active. Other targets include faces, edges, vertices, multipatches, control points and mesh cells."></a>
  <figcaption>The upper group chooses the gesture. The lower group chooses what it picks. Mesh-cell picking becomes available when a mesh is visible.</figcaption>
</figure>

Press **Ctrl+F** to search Scene. Matching multipatches stay collapsed. A match inside a multipatch opens the path to the member. Use the filter beside the search field to narrow the results. Click the active filter to remove it without clearing the search.

Click the eye beside a row to change visibility. Right-click a patch for **Domain plots** and other patch commands. For mesh-cell selection, [inspect an interior cell](inspect-mesh-interior.html). For a control point, [edit its coordinates](change-control-point.html).

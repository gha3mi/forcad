title: Select objects and features
category: Selection and inspection

1. To pick a known patch by name, expand **Geometry** in **Scene** and select its row. For a whole assembly, select its row under **Multipatches** or choose **Multipatch → Pick group** and click a member in the viewport. For a generated mesh, use the entry under **Meshes**.
2. To pick from the model, open the **Selection filter** at the left end of the viewport toolbar. Choose **Select** under **Method**, then a target under **Pick**. For example, choose **Faces** and click a volume face to use **Model → Measure** on that face.
3. For multiple objects, choose **Model → Box** and drag in the viewport. A left-to-right box takes enclosed items. A right-to-left box includes crossed items. Use **Lasso** to draw a freehand region. **Shift** adds items and **Ctrl** toggles them.
4. Read the main status bar to confirm the selection. **Shift+F** frames it. Choose **Select** to return to single clicks, or **Model → Clear** to remove the current selection.

<figure class="doc-figure">
  <a href="../../media/select-viewport.webp"><img src="../../media/select-viewport.webp" width="343" height="446" alt="Open viewport Selection filter. The Method group offers Select, Box selection and Lasso selection. Pick includes Faces, Edges, Vertices, Multipatches, Control points and mesh cells."></a>
  <figcaption>The upper group chooses the gesture. The lower group chooses what it picks. Mesh-cell picking becomes available when a mesh is visible.</figcaption>
</figure>

Press **Ctrl+F** to search Scene. Matching multipatches stay collapsed. A match inside a multipatch opens the path to the member. Use the filter beside the search field to narrow the results. Click the active filter to remove it without clearing the search.

Click the eye beside a row to change visibility. Right-click a patch for **Domain plots** and other patch commands. For mesh-cell selection, [inspect an interior cell](inspect-mesh-interior.html). For a control point, [edit its coordinates](change-control-point.html).

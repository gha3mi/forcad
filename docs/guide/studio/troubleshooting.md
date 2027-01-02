title: Diagnose a Studio problem
category: Workspace

Open **Messages** on the right of the status bar for the cause of the last failed operation. Check the active project tab before making another edit. Each tab has its own view and Undo history.

## A command is disabled

1. Press **Esc** to leave the current tool. Use **Ctrl+K** to find the command.
2. Check the number and kind of objects in the status bar. For a solid, select the volume in **Scene → Geometry**. A face picked in the viewport can give a different set of commands.
3. For an assembly operation, select the parent under **Multipatches**. For cell inspection, select the generated entry under **Meshes**.

See [selection modes](select-objects.html) and [navigation shortcuts](controls.html#navigate-and-select).

## An object has disappeared

Check its eye in **Scene** and its layer on the viewport toolbar. **Geometry** and **Meshes** can be visible together. **Render** controls appearance. To find the object, select its row and use **View → Fit selection**. Use **Fit all** to return to the whole model.

For a partly hidden grid, choose **Mesh → Exterior** and **No cut** in the mesh bar. To expose cells behind a solid, leave **Meshes** on and turn off **Geometry**. [Inspect an interior layer](inspect-mesh-interior.html).

## A result is missing

- For saved fields, select the owner and reopen **Mesh → Display fields**. Check **Meshes** and the source mesh. A spline needs a current display mesh.
- If [Simulation](simulation.html) is absent, open the host application that supplied the solver. A project can replay stored results on its own.
- If an edit invalidated the run, check the mesh and [named sets](named-sets.html) before solving again. Verify that **Accept** succeeded before saving.

## A mesh no longer fits

- After editing the source geometry, choose **Mesh → Update stale** in manual mode. [Check the update mode](mesh-a-volume.html#update-meshes-after-geometry-edits) if this happens often.
- For a gap between members, run **Multipatch → Check**. Verify the paired boundaries and their direction. A reversed edge or swapped face changes which counts must agree.
- For matching grids with duplicate nodes, check that the members have an explicit join and enable **Share nodes** when [remeshing the assembly](mesh-a-multipatch.html).

Pick the cell again after remeshing. Its old number may belong to a different cell.

## Navigation is slow

Try one change at a time in the same view. Compare the frame time in the status bar while repeating the same orbit.

1. Switch **Render** off to isolate lighting and shadows. This preserves the materials. Hide an unused mesh layer.
2. Enable **View → Auto FPS** to adjust sampling during motion. Stop moving and check the settled image.
3. Open **View → Sampling** to inspect spacing, tolerance and antialiasing. A finer surface grid or more samples per pixel increases the work for a settled frame. [Compare the quality controls](controls.html#customize-viewport-quality) before saving a new view.

Watch the status bar for a long operation. Where available, **×** requests cancellation. For a still image, check the trace progress before exporting.

## A project opens with unexpected settings

A saved camera, display layers and sampling follow the project. Save explicitly after changing the view. To reset the local layout and controls, use **Project → Options → Restore workspace defaults**. This leaves project files intact. [Check where each setting lives](save-project.html#what-follows-the-project).

For a failed Assistant request, [inspect the tool result](../assistant/review-edits.html#work-with-a-result) before repeating the request.

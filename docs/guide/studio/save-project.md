title: Save a project
category: Project

1. Activate the project tab you want to save. Click **Save** at the top right or press **Ctrl+S**.
2. If prompted for a destination, choose the project folder and enter a name ending in `.fcad`.
3. To create a separate copy on disk, use **Project → Save as** (**Ctrl+Shift+S**) and give it a different name.

Reopen the file with **Project → Open**. Double-click a linked feature under **Scene → Features** to [edit its parameters](project-parameters.html). For example, changing `Width` also updates a height defined as `2 * Width` and any linked extrusion.

The [FCAD file](file-formats.html) keeps the geometry, assemblies, meshes, [working frames](working-frame.html), units and formulas. Undo history stays in the current session. [Chats, attachments and viewport captures](../assistant/project-data.html) are stored separately.

## What follows the project

Save the project to keep the current camera and lens, grid plane and spacing, visible layers, edge and background styles, mesh sections, direct NURBS mode and viewport sampling. Changing a view alone does not mark the model as edited or add an Undo step. Press **Ctrl+S** before closing to keep the new view.

Each tab has its own view. New projects start with the standard view. A document saved without a viewport opens fitted to its geometry. A standalone document that already has a saved view keeps it on save.

[Materials and lighting](appearance.html) travel with the model. Studio embeds each referenced image once without its original path or metadata. Generated textures keep their editable formula. Saving a textured project runs in the background while editing is paused. Save includes an assigned image even if compression is still running. Cancelling an import before assignment leaves the previous image in place.

The project also keeps named sets, attached fields and accepted [simulation results](simulation.html). A host can opt into the saved solver policy when reconnecting. Solver code, live connections and the playback position stay outside the file.

## What stays on this computer

Studio keeps window and panel layout, navigation, snapping and picking preferences, selection highlighting and Auto FPS settings in `studio.ini`. Assistant preferences stay local. The refinement memory budget applies to the current session only.

By default, `studio.ini` is in the `.forcad-studio` directory beside the executable. Set `FORCAD_STUDIO_CONFIG_DIR` to choose another local directory. Use **Project → Options → Restore workspace defaults** to reset the layout and controls. This does not rewrite saved projects.

## Copying between projects

[Copy selected objects](copy-between-projects.html) to keep their appearance under a different project's lighting, or [import an FCAD file](import-fcad.html) for a larger transfer.

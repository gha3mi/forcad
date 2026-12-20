title: Save a project
category: Projects and exchange

1. Activate the project tab you want to save. Click **Save** at the top right or press **Ctrl+S**.
2. If prompted for a destination, choose the project folder and enter a name ending in `.fcad`.
3. To create a separate copy on disk, use **Project → Save as** (**Ctrl+Shift+S**) and give it a different name.

Reopen the file with **Project → Open**. Double-click a linked feature under **Scene → Features** to [edit its parameters](project-parameters.html). For example, changing `Width` also updates a height defined as `2 * Width` and any linked extrusion.

The project keeps the geometry, assemblies, meshes, [working frames](working-frame.html), units and formulas. Undo history stays in the current session. [Chats, attachments and viewport captures](../assistant/project-data.html) are stored separately.

Studio saves the oldest format that preserves the project. Cylindrical, spherical, box and triplanar [textures](../reference/studio.html#map-a-texture) require format 7. Surface UV and planar textures use format 6. Studio saves each referenced image once, without the source path or original metadata. Custom [lighting](../reference/studio.html) requires format 5. Named materials, face assignments and parameter links require format 4. Local metallic or roughness values require format 3. Other projects use format 2.

Copying geometry between projects transfers the materials with their current values and referenced images. Frame origins and physical tile lengths convert to the destination model units. Turns, normalized spans and offsets stay unchanged. Copies are independent of the original parameters and use the destination project’s lighting.

Studio also opens format 1 files as independent patches. Use **Save as** to keep the original file for older versions of Studio.

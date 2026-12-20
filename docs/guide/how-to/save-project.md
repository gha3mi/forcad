title: Save a project
category: Projects and exchange

1. Activate the project tab you want to save. Click **Save** at the top right or press **Ctrl+S**.
2. If prompted for a destination, choose the project folder and enter a name ending in `.fcad`.
3. To create a separate copy on disk, use **Project → Save as** (**Ctrl+Shift+S**) and give it a different name.

Reopen the file with **Project → Open**. Double-click a linked feature under **Scene → Features** to [edit its parameters](project-parameters.html). For example, changing `Width` also updates a height defined as `2 * Width` and any linked extrusion.

The project keeps the geometry, assemblies, meshes, [working frames](working-frame.html), units and formulas. Undo history stays in the current session. [Chats, attachments and viewport captures](../assistant/project-data.html) are stored separately.

Projects with [named materials](../reference/studio.html) use file format 4. The file includes material definitions, face assignments and parameter links. Copying geometry into a different project transfers the materials it uses with their current values. The new project has its own parameter table, so its copies are independent of the original drivers.

Without named materials, an explicit metallic or roughness value requires format 3. Other projects use format 2. Studio also opens format 1 files as independent patches. Use **Save as** to keep the original file for older versions of Studio.

title: Save a project
category: Projects and exchange

1. Activate the project tab you want to save. Click **Save** at the top right or press **Ctrl+S**.
2. If prompted for a destination, choose the project folder and enter a name ending in `.fcad`.
3. To create a separate copy on disk, use **Project → Save as** (**Ctrl+Shift+S**) and give it a different name.

Reopen the file with **Project → Open**. Double-click a linked feature under **Scene → Features** to [edit its parameters](project-parameters.html). For example, changing `Width` also updates a height defined as `2 * Width` and any linked extrusion.

The project keeps the geometry, assemblies, meshes, [working frames](working-frame.html), units and formulas. Undo history stays in the current session. [Chats, attachments and viewport captures](../assistant/project-data.html) are stored separately.

Studio saves the oldest format that preserves the project. Each referenced image is stored once without its original path or metadata. Generated textures keep their editable formula. Saving a textured project runs in the background while editing is paused. Save includes an assigned image even if compression is still running. Cancelling an import before assignment leaves the previous image in place.

| Project data | Minimum format |
| --- | ---: |
| [Texture placement links](../reference/studio.html#drive-a-finish-with-a-parameter), mesh sizing links or parameter-driven patterns | 19 |
| [Reflections and transmission](../reference/studio.html#reflect-and-transmit-the-scene) | 18 |
| [Surface detail](../reference/studio.html#adjust-surface-detail) and encoded fields | 17 |
| [Environment lighting](../reference/studio.html#light-the-model-with-a-sky) | 16 |
| [Cast shadows](../reference/studio.html#cast-shadows-from-a-project-light) | 15 |
| [Project lights](../reference/studio.html#adjust-project-lighting) | 14 |
| [HDR output or retained custom display settings](../reference/studio.html#adjust-hdr-output) | 13 |
| [Spatial textures anchored to a multipatch member](../reference/studio.html#map-a-texture) | 12 |
| [Patch-local spatial textures](../reference/studio.html#map-a-texture) | 11 |
| [Volume UVW fields](../reference/studio.html#follow-a-volume-across-its-faces) | 10 |
| [Texture formulas](../reference/studio.html#generate-a-texture-from-a-formula) linked to project parameters | 9 |
| Texture formulas without parameter links or point light settings | 8 |
| Cylindrical, spherical, box or triplanar projections | 7 |
| [Surface UV or planar textures](../reference/studio.html#map-a-texture) | 6 |
| [Camera lighting](../reference/studio.html#adjust-project-lighting) | 5 |
| Named materials, face assignments or parameter links | 4 |
| Local metallic or roughness values | 3 |
| Basic project | 2 |

Copying geometry between projects transfers the materials with their current values and referenced images. Frame origins and physical tile lengths convert to the destination model units. Turns, normalized spans and offsets stay unchanged. Copies use the destination project’s lighting. Include the anchor patch to keep a moving texture frame. Copying only the other members captures the current placement as a fixed frame.

Pasting a linked texture keeps its pixels and replaces parameter names with their current values. If the result exceeds 256 characters, Studio keeps only the image. Edits in the source project leave the copy unchanged.

Studio also opens format 1 files as independent patches. Use **Save as** to keep the original file for older versions of Studio.

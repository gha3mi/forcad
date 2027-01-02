title: Copy objects between project tabs
category: Project

1. Open both `.fcad` files with **Project → Open**. Each project has its own tab.
2. In the source tab, select the geometry in **Scene**. Use **Ctrl+click** to add or remove objects from the selection. Choose **Project → Copy** (**Ctrl+C**).
3. Click the destination project’s tab and choose **Project → Paste** (**Ctrl+V**). The pasted objects are selected in the destination scene.
4. Save the destination project (**Ctrl+S**).

## Materials and texture coordinates

Copying geometry between projects transfers the materials with their current values and referenced images. Frame origins and physical tile lengths convert to the destination model units. Turns, normalized spans and offsets stay unchanged. Copies use the destination project’s lighting. Include the anchor patch to keep a moving texture frame. Copying only the other members captures the current placement as a fixed frame.

Pasting a linked texture keeps its pixels and replaces parameter names with their current values. If the result exceeds 256 characters, Studio keeps only the image. Edits in the source project leave the copy unchanged.

To transfer an entire model, [import the FCAD project](import-fcad.html).

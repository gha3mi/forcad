title: Attach context to a message

Type `@` in the message box to find a patch, multipatch or mesh by name or number. Choose an object to insert its name and identifier without changing the viewport selection.

Type `/` at the start of a line to find a request such as `/measure` or `/mesh`. Click a suggestion or use the arrow keys and **Enter** or **Tab** to insert it. **Esc** dismisses the suggestions. Edit the request before sending it.

| To share | How to attach it |
| --- | --- |
| Files | Drop one or more local files onto the Assistant or choose **Attach files…**. |
| Clipboard image | Paste into the message box with **Ctrl+V** or **Cmd+V** on macOS. |
| Selection | Select the items in Scene, the viewport or Parameter Space and choose **Attach selection**. This can include a face, control point or mesh cell. |
| Current view | Frame the detail in the 3D viewport and choose **Attach screenshot**. The image excludes the Assistant panel. |

<figure class="doc-figure">
  <a href="../../media/assistant-attach-selection.webp"><img src="../../media/assistant-attach-selection.webp" width="332" height="114" alt="Assistant draft with the Block selection attached to a measurement request."></a>
  <figcaption>The buttons below the draft attach files, a selection or a viewport screenshot.</figcaption>
</figure>

Select a PNG or JPEG attached as image input to see its thumbnail. Other files appear by name. Use **×** to remove the selected attachment. Each message includes its own attachments. While the Assistant works, prepare a follow-up with new attachments and send it when the current request finishes.

For example, attach a drawing and a patch, then ask “Which dimensions in this drawing are needed to rebuild the selected patch?” Choose a vision-capable model for image interpretation. See [Assistant project data](project-data.html) for storage and sharing details.

## Large selections and files

The message and selection each have an independent 8,000-byte UTF-8 limit. For a large selection, Studio attaches a summary and leaves every item selected. With **Studio tools** enabled, the lead can inspect the current selection in pages. Otherwise, attach a smaller group.

Studio can include plain text up to 24 KiB and PNG or JPEG images up to 4 MiB and 16,777,216 pixels each. Other files travel as project references. An agent’s file permissions determine whether it can open them. If the combined attachment input exceeds 32 MiB, send smaller groups. Encoded images can take more space than the original files.

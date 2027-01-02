title: Render a project with the Assistant
category: Design

Start with a saved practice copy. Select a curved patch in **Scene**, open **Assistant** and choose **Studio tools → Ask for approval**. Use **View → Shaded** with **Geometry** and **Render** enabled.

## Check the finish before editing

> Inspect the selected object's material. List the other patches or faces that would change if we edited it. Leave the project unchanged.

If you want the change to affect only your selection, ask for a new [material](../studio/appearance.html#share-a-material) copied from the current finish. You can target several patches or multipatches together. For a face override, identify one volume and the face, for example **W max**.

> Copy the current finish to a new material named Satin on the selected patches. Set roughness to 35%. Keep the other values.

Check the target count and any parameter links before approving. **Undo** restores the whole selection's previous finishes in one step. Editing a shared material later affects all of its users.

## Position a light

For a project in millimeters with the model near the World origin, try this request.

> Add a rectangular light called Panel at (0, 0, 500) mm in World coordinates. Aim it down the Z axis. Set width and height to 400 mm and luminance to 30 cd/m². Enable shadows with eight samples. Let volumes cast shadows on surfaces and meshes.

Check the position, direction and object groups in **View → Lighting → Sources**. If the light misses the model, check the project units and target position. Increasing the panel size softens shadow edges. Increasing the number of samples reduces noise. [Project lights and shadows](../studio/appearance.html#cast-shadows-from-a-project-light) affect the entire scene.

## Render and verify a still

1. Ask for the camera pose first. For example, “Use perspective with a 36 mm sensor and a 60° horizontal field of view. Fit the selected object.” Check the composition.
2. Ask for the [still settings](../studio/output.html#trace-a-still-image) separately. “Trace 16 samples per pixel with one diffuse bounce at viewport size. Wait for the trace to finish and report any rendering warnings.”
3. Watch the sample count in the status bar. If a capture times out, check the current trace state and whether a file was written before repeating it.
4. Ask for a PNG of the completed trace. Review the export path, then use **Open file** on the result. To preserve the camera, [save the project](../studio/save-project.html). A PNG records only the image.

For a client using Studio tools, send `set_camera` the settings `{"samples":16}`, then send `{"trace":"start"}` in a separate call. Query `inspect_view` with `{}` after edits. Wait for `camera.trace_state` to read `finished` before PNG export. For optional [sampling controls](../studio/output.html#sample-and-reconstruct), use `area_budget`, `pilot` and `stratified`.

## Refine the result

| Goal | Request and check |
| --- | --- |
| [Project an image](../studio/appearance.html#map-a-texture) | Import the image under **View → Material → Texture**. Ask for a shared planar frame anchored to the first member. Check alignment across the join. |
| [Repeat a procedural field](../studio/appearance.html#generate-a-texture-from-a-formula) | Define a **Number** parameter `Bands`. Ask for `frac(Bands*u)` with planar mapping. Change `Bands` to check the link. |
| [Map surface detail](../studio/appearance.html#adjust-surface-detail) | Ask for the green channel as roughness and blue as metallic, both at scale 1, with image color off. Review **Unbind** before replacing a formula. |
| [Transmit light](../studio/appearance.html#reflect-and-transmit-the-scene) | Ask for a closed boundary, 100% transmission and IOR 1.5 for a lens. Confirm that all users of the material are whole volumes. |
| [Use the sky](../studio/appearance.html#light-the-model-with-a-sky) | Import a panorama and ask for diffuse light and reflections with a 30° sky rotation. Check the project image ID and background choice. |

Material inspection reports image IDs, dimensions and placement. Screenshots can reveal the image itself. Check [where Assistant data goes](project-data.html) before sharing a capture.

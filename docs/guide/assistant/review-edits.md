title: Review a tool request

1. Before sending the request, select **Studio tools** and **Ask for approval** in the Assistant.
2. When **ForCAD Studio approval** appears, read the operation, target, and any values shown. Use **Locate** when available to frame the target without changing the selection. **Details** shows the exact tool arguments.
3. Choose **Allow once** to run that request or **Deny** to decline it. Watch the activity stream for the result before deciding on the next request.

**Approve for me** lets the agent change the project and write exports without confirmation. Both modes use the same Studio checks. An **Agent permission** prompt comes from the agent's own permission system.

Studio waits up to 30 seconds for a tool to start and gives you two minutes to review an edit. Running work has a separate time budget. If a result is late or too large to display, check the project and the activity stream before repeating an edit. A completed change still counts even when Studio omits the details.

## Editing examples

Ask the Assistant to build a new assembly to create its patches and joins together in one approved edit. To review it on screen first, explicitly ask for a preview. The viewport shows the proposed patches and labels the joining sides. You can ask for a different profile, dimension or join while the proposal is on screen. Choose **Apply preview** in the viewport to create the geometry in one Undo step, or **Discard** to clear the proposal. You can also ask the Assistant to apply it through the approval flow.

For a [shared material](../reference/studio.html), check the name and affected patches before approving a change. To keep other objects unchanged, ask for a new material on the selected patches or multipatches, or on one volume face. One **Undo** restores the whole selection’s previous finishes. For example, “Copy the current finish to a new material called Panel on the W max face. Set roughness to 35%.”

Import a local image in [View → Material → Texture](../reference/studio.html#map-a-texture) first. Then try “Use Panel’s image on Trim. Project onto World XY and repeat every 20 by 10 model units.” For a pipe, try “Wrap the image around the Pipe frame’s Z axis. Repeat four times around and every 20 model units along the axis.” To move a pattern with a patch, try “Use box projection on Trim with Patch local.” Each patch gets its own origin and axes. For a pattern that moves with an assembly, try “Project Panel across this multipatch with a shared planar frame. Use the first member as the anchor and check for seams.” The placement affects all objects using Panel.

The Assistant can inspect image IDs, dimensions and placement. Material inspection omits the original file path and pixels. A viewport screenshot can show the image.

To [generate a texture](../reference/studio.html#generate-a-texture-from-a-formula) with an existing **Number** parameter, try “Set Panel’s field to `frac(Bands*u)` and use planar mapping.” For a pattern that follows one volume, try “Set Panel’s field to `mix(u,v,w)` with Volume UVW.” Each volume has its own coordinates. Check the material and parameter names before approval. Ask “Which parameters drive Panel’s texture?” to verify the links.

To adjust [surface detail](../reference/studio.html#adjust-surface-detail), try “Use Panel’s image for data only. Map green to roughness and blue to metallic, then set clearcoat to 25%.” Check the shared material, channels and texture color switch. Map scales are multipliers. A scale of 1 keeps the original channel values. A literal can replace a parameter link, so check any **Unbind** line before approval.

For [reflections and transmission](../reference/studio.html#reflect-and-transmit-the-scene), try “On the whole Lens volume, set the shared Glass material to a closed boundary, 100% transmission and IOR 1.5. Link absorption distance to the Thickness length and set red tint to 60%.” Check that every user of Glass is a whole volume. A thin sheet passes light straight through and ignores absorption. For a mirror, ask for 100% reflection. Each approved material edit takes one **Undo**.

After the viewport updates, ask “Did the last frame have any rendering warnings?” The Assistant can check for ambiguous boundaries, ray memory limits and sky display problems.

To frame a screenshot, try “Switch to [perspective](../reference/studio.html#set-the-camera-lens) with a 36 mm sensor and a 60° horizontal field of view.” Camera changes leave the project and Undo history unchanged.

Use `set_camera` with still image settings such as `{"samples":16}` to configure the next trace. Send pose changes separately. Start with `{"trace":"start"}` and check `inspect_view` for progress. A screenshot waiting for viewport refinement can still be cancelled.

For a [still image](../reference/studio.html#trace-a-still-image), try “Turn on Geometry and Render, use Shaded and trace 16 samples per pixel with one diffuse bounce at twice the viewport size. Check progress before saving a screenshot.” The Assistant can stop a run. Reframe the view before starting another run.

[Lighting](../reference/studio.html#adjust-project-lighting) affects the entire project. Try “Add a rectangular light called Panel in the World frame, 500 mm above the origin, facing down the Z axis. Set its width to twice the length parameter Span, height to 400 mm and luminance to 30 cd/m².” Check the frame, units and expression before approval. Ask for the evaluated width after changing Span.

To [cast shadows](../reference/studio.html#cast-shadows-from-a-project-light), try “Enable shadows on Panel with 8 samples. Let volumes cast shadows on surfaces and meshes.” Check the light name and both object groups before approval. Increase the panel size for softer edges or the sample count for smoother edges.

After [importing an HDR panorama](../reference/studio.html#light-the-model-with-a-sky), try “Use the imported environment for diffuse light and reflections. Keep the workspace background and rotate the sky by 30°.” The Assistant selects the project image by ID. Inspection omits file paths and pixels, but screenshots can show the panorama.

The key light is separate. Try “Place the point key at (10, 20, 50) mm in the working frame with a half-intensity range of 40 mm.” To include every shaded face and retain detail in bright areas, try “Enable [HDR sRGB](../reference/studio.html#adjust-hdr-output), set exposure to −1 stop and highlight compression to 0.4.”

For a mirror or pattern, ask for a preview of the selected patches or assemblies. For example, “Preview six positions around this edge, including the original.” Check the axis, angle between positions and number of new objects before applying. One Undo removes all copies.

For an ordinary or shared geometry control, try “Preview moving point 8 on this assembly 5 mm along the working frame’s Z axis.” The preview shows the requested point before and after the move, plus any controls that must move to preserve a smooth join. Check the frame, units and affected controls before approving. One Undo restores the whole edit.

You can also ask to snap a control to a specific patch vertex, the nearest point on a named surface or volume face, or a grid of a given spacing. Specify a reference point for the nearest-point search if needed. If you ask for movement along an axis or in a plane, Studio checks that the snap target satisfies that constraint.

For a [free-form deformation](../how-to/free-form-deformation.html), specify both the row and its physical direction. For example, ask “Preview moving the U row through handle 14 by 5 mm along the lattice’s local Z axis. Keep the pinned controls fixed.” The fitted axes stay fixed if the current working frame changes. You can also ask for coordinates in the current working frame, World, another named frame, or a temporary frame. You can adjust the same preview in the viewport before applying it in one Undo.

For measurements, ask “Measure from the first selected vertex to the second in working-frame millimeters.” The result includes a distance and signed XYZ components. For a volume, specify whether a closest-point search should use its exterior, a particular face, or include the interior.

Use `inspect` with `{"scope":"probe","working_frame":true,"unit":"mm"}` to read the current probe without moving it. `set_probe` takes the same frame and unit options. They apply to physical position and derivatives. U/V/W and knot spans always use the patch’s native parameters.

If the model is unitless, use model units or [assign the model’s length unit](../how-to/choose-units.html) before requesting a distance in millimeters, centimeters, meters, inches, or feet.

For existing geometry, you can [review the joins in an assembly](review-assembly-joins.html) or [compare mesh sizes](preview-mesh-sizing.html) before approving the edit.

## Check an available command

Ask “Which commands can I use on this selection? Check their inputs without changing the model.” The Assistant can look up commands by name, shortcut or keyword. For example, `list_commands` with `{"query":"model.extrude","include_schema":true}` returns the arguments, approval requirement and Undo support for extrusion when available.

For large projects, start with `inspect` and `{"scope":"summary"}`. Use `scope` with `selection`, `objects` or `assemblies` and page through the results with `offset` and `limit`. Pass the returned `design_revision` as `if_revision` to guard an edit against intervening changes. If the revision is stale, inspect again. On the first page, `inspect_view` can return the current view of the same project with `revision_changed: true`. Restart light pagination after a revision change and verify target IDs before editing.

When an edit fails, read the reason in the status bar and open **Messages** for context and a suggested correction. An invalid edit leaves the previous model and Undo history intact.

For an MCP client, read the `diagnostic` object when present. Its `code`, `category`, `location`, `message`, `suggestion` and `severity` fields identify the [original ForCAD cause](../reference/api.html#diagnostics) or a Studio check. A warning can accompany a successful edit. Check the returned counts before requesting any remaining work.

For an inspection, check the relevant assembly, interface or probe for a nested `diagnostic`. For example, a valid probe can report a singular Jacobian (2095) or reversed orientation (2096). Its point remains available.

| Request outcome | Next step |
| --- | --- |
| Invalid request (2101) | Use the argument path in `error` to correct the input. |
| Review expired or the document changed (2102) | Inspect the current selection and request approval again. |
| Edit declined (2103) | Keep the document unchanged. |
| Material edit rejected (2104) | Check the selected objects, face and shared material links. The whole selection keeps its previous finish. |

## Work with a result

**Failed** identifies a single request. If the Assistant corrects it in the same turn and the edit succeeds, the linked failure changes to **Recovered**. The original explanation stays visible. Corrections go through the same approval checks.

Hover over a linked result to mark the affected objects in the viewport. The available actions depend on the result.

| Result | Actions |
| --- | --- |
| Geometry edit | **Highlight** marks the target. **Select** makes it the active selection. |
| Assembly | **Locate** frames the affected geometry. **Show joins** displays the interfaces. |
| Measurement or closest point | **Copy value** copies the result. |
| Mesh | **Show mesh** displays the mesh. **Inspect** enables cell picking. |
| Issue | **Explain** and **Fix** put a follow-up in the message box for review before sending. |

**Undo** on an edit is available only while it is the latest project edit. Older results cannot change a different revision. Use **Edit** beside a previous question to reuse its text. Attach the relevant files or selection again before sending.

**Stop** interrupts work still in progress. If an edit has already finished, use **Undo** in the main window to reverse the most recent committed project edit. Repeat for any earlier edits you also want to reverse. Undo applies to the project and cannot retract an exported file.

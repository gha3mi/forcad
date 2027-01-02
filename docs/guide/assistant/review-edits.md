title: Review a tool request
category: Start

1. Before sending the request, select **Studio tools** and **Ask for approval** in the Assistant.
2. When **ForCAD Studio approval** appears, read the operation, target, and any values shown. Use **Locate** when available to frame the target without changing the selection. **Details** shows the exact tool arguments.
3. Choose **Allow once** to run that request or **Deny** to decline it. Watch the activity stream for the result before deciding on the next request.

**Approve for me** lets the agent change the project and write exports without confirmation. Both modes use the same Studio checks. An **Agent permission** prompt comes from the agent's own permission system.

Studio waits up to 30 seconds for a tool to start and gives you two minutes to review an edit. Running work has a separate time budget. If a result is late or too large to display, check the project and the activity stream before repeating an edit. A completed change still counts even when Studio omits the details.

## Editing examples

Describe the target, units and intended result. If you want to check the scope first, ask for a preview and ask the Assistant to wait. Review the affected objects before approving a write.

| Request | What to verify |
| --- | --- |
| Build two patches and join them | Ask for `preview_model` with the ordered steps, named outputs and assembly. Check the proposed geometry and sides. Ask for `build_model` with the reviewed revision to create the model in one edit. |
| Join existing patches | Use [`preview_interfaces`](review-assembly-joins.html) to identify matching and missing pairs. Confirm orientation and continuity. |
| Adjust a shared point | Ask `preview_controls` to show point 8 moving 5 mm along the working frame's Z axis. Check which neighboring controls must follow to preserve the join. |
| Refine a connected patch | Ask `preview_refinement` which members and directions will change. Verify the affected knot spans. |
| Generate a mesh | Use [`preview_mesh`](preview-mesh-sizing.html) for counts and sizing conflicts. Check the final cell count and shared nodes. |
| Change a finish or camera | [Inspect shared materials and render a still](render-a-project.html). Keep camera pose and image settings in separate requests. |

### Position geometry precisely

For a mirror or pattern, ask for a preview of the selected patches or assemblies. For example, “Preview six positions around this edge, including the original.” Check the axis, angle between positions and number of new objects before applying. One **Undo** removes all copies.

Ask to snap a control to a specific patch vertex, the nearest point on a named surface or volume face, or a grid of a given spacing. Specify a reference point for the nearest-point search if needed. If you ask for movement along an axis or in a plane, Studio checks that the snap target satisfies that constraint.

For a [free-form deformation](../studio/free-form-deformation.html), specify both the row and its physical direction. For example, ask “Preview moving the U row through handle 14 by 5 mm along the lattice’s local Z axis. Keep the pinned controls fixed.” The fitted axes stay fixed if the current working frame changes. You can also ask for coordinates in the current working frame, World, another named frame, or a temporary frame. You can adjust the same preview in the viewport before applying it in one Undo.

### Measure without editing

For measurements, ask “Measure from the first selected vertex to the second in working-frame millimeters.” The result includes a distance and signed XYZ components. For a volume, specify whether a closest-point search should use its exterior, a particular face, or include the interior.

Use `inspect` with `{"scope":"probe","working_frame":true,"unit":"mm"}` to read the current probe without moving it. `set_probe` takes the same frame and unit options. They apply to physical position and derivatives. U/V/W and knot spans always use the patch’s native parameters.

If the model is unitless, use model units or [assign the model’s length unit](../studio/choose-units.html) before requesting a distance in millimeters, centimeters, meters, inches, or feet.

## Check an available command

Ask “Which commands can I use on this selection? Check their inputs without changing the model.” The Assistant can look up commands by name, shortcut or keyword. For example, `list_commands` with `{"query":"model.extrude","include_schema":true}` returns the arguments, approval requirement and Undo support for extrusion when available.

Use `execute` with `{"command":"view.direct-nurbs","arguments":{"enabled":true}}` to enable direct intersections. Use `view.sampling` for quality settings, `display.lighting` for light sources and the environment, and `display.output` for the key light, exposure and HDR output. Exact operations such as `model.move` remain discoverable alongside interactive tools.

For patch edits and meshing, an explicit `target` takes precedence over the selection. With several objects selected, specify one target. An invalid target leaves the selection and model unchanged.

For large projects, start with `inspect` and `{"scope":"summary"}`. Use `scope` with `selection`, `objects` or `assemblies` and page through the results with `offset` and `limit`. Pass the returned `design_revision` as `if_revision` to guard an edit against intervening changes. If the revision is stale, inspect again with `inspect_view` and `{}`, then verify the affected IDs before retrying. On the first page, `inspect_view` can return the current view of the same project with `revision_changed: true`. Restart light pagination after a revision change.

### Diagnose a rejected request

When an edit fails, read the reason in the status bar and open **Messages** for context and a suggested correction. An invalid edit leaves the previous model and Undo history intact.

For an MCP client, read the `diagnostic` object when present. Its `code`, `category`, `location`, `message`, `suggestion` and `severity` fields identify the [original ForCAD cause](../api/diagnostics.html) or a Studio check. A warning can accompany a successful edit. Check the returned counts before requesting any remaining work.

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

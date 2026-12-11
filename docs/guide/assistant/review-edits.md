title: Review a tool request

1. Before sending the request, select **Tools: Live** and **Ask for approval** in the Assistant.
2. When **ForCAD Studio approval** appears, read the operation, target, and any values shown. An agent may inspect the project before requesting a change.
3. Choose **Allow once** to run that request or **Deny** to decline it. Watch the activity stream for the result before deciding on the next request.

For a new assembly, ask the Assistant to preview the construction. The viewport shows the proposed patches and labels the joining sides. You can ask for a different profile, dimension or join while the proposal is on screen. Choose **Apply preview** in the viewport to create the geometry in one Undo step, or **Discard** to clear the proposal. You can also ask the Assistant to apply it through the approval flow.

For a mirror or pattern, ask for a preview of the selected patches or assemblies. For example, “Preview six positions around this edge, including the original.” Check the axis, angle between positions and number of new objects before applying. One Undo removes all copies.

For a [free-form deformation](../how-to/free-form-deformation.html), specify both the row and its physical direction. For example, ask “Preview moving the U row through handle 14 by 5 mm along the lattice’s local Z axis. Keep the pinned controls fixed.” The fitted axes stay fixed if the current working frame changes. You can also ask for coordinates in the current working frame, World, another named frame, or a temporary frame. You can adjust the same preview in the viewport before applying it in one Undo.

If the model is unitless, use model units or [assign the model’s length unit](../how-to/choose-units.html) before requesting a distance in millimeters, centimeters, meters, inches, or feet.

For existing geometry, you can [review the joins in an assembly](review-assembly-joins.html) or [compare mesh sizes](preview-mesh-sizing.html) before approving the edit.

**Approve for me** lets the agent run Studio changes and write exports without this confirmation. An **Agent permission** prompt comes from the agent's own permission system.

**Stop** interrupts work still in progress. If an edit has already finished, use **Undo** in the main window to reverse the most recent committed project edit. Repeat for any earlier edits you also want to reverse. Undo applies to the project and cannot retract an exported file.

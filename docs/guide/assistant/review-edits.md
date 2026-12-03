title: Review a tool request

1. Before sending the request, select **Tools: Live** and **Ask for approval** in the Assistant.
2. When **ForCAD Studio approval** appears, read the operation, target, and any values shown. An agent may inspect the project before requesting a change.
3. Choose **Allow once** to run that request or **Deny** to decline it. Watch the activity stream for the result before deciding on the next request.

For a new assembly, ask the Assistant to preview the construction. The viewport shows the proposed patches and labels the joining sides. You can ask for a different profile, dimension or join while the proposal is on screen. Choose **Apply preview** in the viewport to create the geometry in one Undo step, or **Discard** to clear the proposal. You can also ask the Assistant to apply it through the approval flow.

For routine meshing, the Assistant can generate the mesh and report ForCAD’s node count, element count and conforming status. Ask for a sizing preview when you want to compare counts before generation. If you need to investigate distortion or inversion, request a cell-quality check. Click a finding in the tool result to highlight that exact cell. The check samples the scaled Jacobian and edge-length ratio at each cell’s corners and centre. For a surface cell, orientation is measured relative to its centre normal. A sampled check can miss an inversion inside a cell.

**Approve for me** lets the agent run Studio changes and write exports without this confirmation. An **Agent permission** prompt comes from the agent's own permission system.

**Stop** interrupts work still in progress. If an edit has already finished, use **Undo** in the main window to reverse the most recent committed project edit. Repeat for any earlier edits you also want to reverse. Undo applies to the project and cannot retract an exported file.

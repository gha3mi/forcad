title: Edit linked dimensions

Change a parameter once and let ForCAD rebuild the features that depend on it. Start in an empty project with millimetres as the model unit and a [connected Assistant](connect-agent.html).

1. Ask the Assistant to create a linked profile and extrusion.

    > Create a rectangle with Width = 20 mm and Length = 2 * Width. Extrude it 5 mm along its normal. Name the extrusion distance Depth and keep all three dimensions editable.

2. Open **Model → Parameters** to see [all project parameters](../how-to/project-parameters.html). Switch back to **Selection** and select the volume. In **Inspector**, check that **Width** and **Depth** are driving dimensions and **Length** shows the expression `2 * Width`.
3. Ask the Assistant to change the driver.

    > Set Width to 30 mm. Keep the formula for Length and leave Depth unchanged.

4. Check the approval request if prompted. The rectangle and extrusion update together. The dimensions are now 30 × 60 × 5 mm. **Measure** should give a volume of 9,000 mm³.
5. Choose **Undo** once. The solid returns to 20 × 40 × 5 mm.

If a patch has no linked dimensions, the Assistant cannot recover a formula from its shape. For a linked patch, ask which dimensions drive it before editing. A shared driver can affect several features. To replace a formula, state the new relationship explicitly.

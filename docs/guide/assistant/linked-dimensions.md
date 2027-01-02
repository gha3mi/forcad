title: Edit linked dimensions
category: Design

Change a parameter once and let ForCAD rebuild the features that depend on it. Start in an empty project with millimeters as the model unit and a [connected Assistant](connect-agent.html).

1. Ask the Assistant to create a linked profile and extrusion.

    > Create a rectangle with Width = 20 mm and Length = 2 * Width. Extrude it 5 mm along its normal. Name the extrusion distance Depth and keep all three dimensions editable.

2. Double-click the extrusion under **Scene → Features**. In the [Parameters table](../studio/project-parameters.html), check that **Width** and **Depth** are driving dimensions and **Length** shows the expression `2 * Width`.
3. Ask the Assistant to change the driver.

    > Set Width to 30 mm. Keep the formula for Length and leave Depth unchanged.

4. Check the approval request if prompted. The rectangle and extrusion update together. The dimensions are now 30 × 60 × 5 mm. **Model → Measure** should give a volume of 9,000 mm³.
5. Choose **Undo** once. The solid returns to 20 × 40 × 5 mm.

If a patch has no linked dimensions, the Assistant cannot recover a formula from its shape. For a linked patch, ask which dimensions drive it before editing. A shared driver can affect several features. To replace a formula, state the new relationship explicitly.

## Study the volume without changing it

After Undo, ask the Assistant to sweep Depth over 5, 6 and 7 mm. Expect
4,000, 4,800 and 5,600 mm³. Ask for the sensitivity to Depth with a
0.125 mm step. The result is 800 mm². The same [Fortran study](../core/study-design.html)
explains the matrix layout and the working-frame convention.

The read-only command `design.inspect` accepts a linked `target` or feature
`node`, plus `driver`. Choose `scope` equal to `sweep` with 1–128 `samples`
or `sensitivity` with an optional positive `step`. Use model lengths or
radians for inputs. The result reports the driver unit, model unit and
measure power. Divide the measure unit by the driver unit for a derivative.

For several drivers, use the names or design node IDs returned by
`design.inspect`. The Assistant can request a table in one call.

```json
{
  "scope": "sweep",
  "drivers": ["Depth", "Width"],
  "responses": ["Surface1", "Volume1"],
  "samples": [[5, 20], [7, 25]]
}
```

Substitute the actual feature names. Each input row is one trial in driver
order. The returned rows contain the area and volume in response order,
here `[[800, 4000], [1250, 8750]]`. Change `scope` to `sensitivity` and
replace `samples` with `"steps": [0.125, 0.125]` to get
`[[0, 80], [800, 400]]`. Each derivative row is one response and each
column one driver. Read the corresponding `response_units` and
`driver_units` in the same order. Omit steps for automatic spacing.

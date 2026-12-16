title: Drive geometry with project parameters
category: Modeling

Open **Model → Parameters** or choose **Parameters** in the Inspector. The table covers the active project, even when nothing is selected.

1. In a new project, [set the model unit](choose-units.html) to millimetres.
2. Enter `Width`, choose **Length**, enter `20` and press **Enter**.
3. Choose **New**. Create a second length, `Height`, with the expression `2 * Width`.
4. In **Create → Rectangle**, enter `Width` and `Height` in the two dimension fields. This links the rectangle to both parameters.
5. Double-click the **Expression** cell for `Width`, enter `30` and press **Enter**. The rectangle now measures 30 × 60 mm. **Undo** restores both dimensions in one step.

Filter by **Driving** for literal values or **Derived** for formulas. The expression field below the table suggests parameter names and functions such as `sqrt(` and `sin(`. Choose **ƒx** to insert a function at the cursor. A plain length uses the display unit, a plain angle uses degrees and a **Number** has no unit. A cycle or incompatible unit leaves the last valid model intact.

**Select dependent geometry** follows the selected parameter through other formulas to its linked patches. Expand **Scene → Features** to see how those patches were built. Choose **Selection** in the Inspector to edit only the selected feature's dimensions.

Double-click a name to rename it throughout the design. **Duplicate** copies its expression. **Delete** is available once nothing uses it. Named project parameters are saved in the `.fcad` file even before they drive a feature.

title: Drive geometry with project parameters
category: Modeling

**Model → Design → Parameters** opens the project table in the Inspector. To see the inputs for one feature, double-click it under **Scene → Features** or select its geometry and choose **Inspector → Selection → Edit parameters**. The same table shows its own and inherited inputs. Click **×** beside the feature name to remove that filter while keeping the search and role filters.

1. In a new project, [set the model unit](choose-units.html) to millimetres.
2. In the blank row, enter `Width` under **Name**. Leave the type set to **Length**, enter `20` under **Expression** and press **Enter**.
3. Choose **New**. In the new row, enter `Height` and `2 * Width`, then choose **Create**.
4. In **Create → Rectangle**, enter `Width` and `Height` in the two dimension fields. This links the rectangle to both parameters.
5. Double-click the **Expression** cell for `Width`, enter `30` and press **Enter**. The rectangle now measures 30 × 60 mm. **Undo** restores both dimensions in one step.

Filter by **Driving** for literal values or **Derived** for formulas. As you type in an **Expression** cell, the editor suggests parameter names and functions such as `sqrt(` and `sin(`. Choose **ƒx** to insert a function at the cursor. A plain length uses the display unit, a plain angle uses degrees and a **Number** has no unit. A cycle or incompatible unit leaves the last valid model intact.

**Select dependent geometry** follows the selected parameter through other formulas to its linked patches. Changing a shared parameter updates all its dependents, even when the table is filtered.

Double-click a name to rename it throughout the design. **Duplicate** copies its expression. **Delete** is available once nothing uses it. Named project parameters are saved in the `.fcad` file even before they drive a feature.

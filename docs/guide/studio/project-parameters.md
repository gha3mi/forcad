title: Drive geometry with project parameters
category: Model

**Model → Design → Parameters** opens the project table in the Inspector. To see the inputs for one feature, double-click it under **Scene → Features** or select its geometry and choose **Inspector → Selection → Edit parameters**. The same table shows its own and inherited inputs. Click **×** beside the feature name to remove that filter while keeping the search and role filters.

1. In a new project, [set the model unit](choose-units.html) to millimeters and **Display unit** to **Same as model**. Open **Model → Parameters**.
2. In the blank row, enter `Width` under **Name**. Leave the type set to **Length**, enter `20` under **Expression** and press **Enter**.
3. Choose **New**. In the new row, enter `Height` and `2 * Width`, then choose **Create**.
4. In **Create → Rectangle**, enter `Width` and `Height` in the two dimension fields. Select the rectangle and use **Model → Measure** to check an area of **800 mm²**.
5. Double-click the **Expression** cell for `Width`, enter `30` and press **Enter**. The rectangle now measures 30 × 60 mm, giving **1,800 mm²**. **Undo** restores both dimensions in one step.

Filter by **Driving** for literal values or **Derived** for formulas. As you type in an **Expression** cell, the editor suggests parameter names and functions such as `sqrt(` and `sin(`. Choose **ƒx** to insert a function at the cursor. A plain length uses the display unit, a plain angle uses degrees and a **Number** has no unit. A cycle or incompatible unit leaves the last valid model intact.

**Select dependent geometry** follows the selected parameter through other formulas to its linked patches. Changing a shared parameter updates all its dependents, even when the table is filtered.

Double-click a name to rename it throughout the design. **Duplicate** copies its expression. **Delete** is available once nothing uses it. Named project parameters are saved in the `.fcad` file even before they drive a feature.

## Compare designs without editing the model

Select a driving parameter. The first field below the table lists drivers,
the second lists responses. Opening Parameters from a linked feature fills
in its name. Enter additional parameter or feature names separated by commas.

- **Sweep** takes space-separated values in driver order. With drivers
  `Depth, Width`, enter `5 20 7 25` for two trials. Each result row shows
  the inputs followed by the requested parameters, lengths, areas or volumes.
- **d/dx** takes one positive step per driver. Leave the field blank for
  automatic spacing. Each cell gives the change in the row response per
  unit of the column driver.

Use model units or radians for study inputs. A page holds up to 128
drivers, responses or trials per axis. Cancel a long study from the status
bar. The document and Undo history remain unchanged, including on failure.
See the [linked extrusion example](../assistant/linked-dimensions.html)
for expected numerical results.

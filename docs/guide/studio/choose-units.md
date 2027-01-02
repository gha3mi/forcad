title: Set model and display units
category: Project

1. Choose **Project → Units** or click the unit in the status bar. Both open the same row below the ribbon.
2. Set **Model unit** to the unit of the stored coordinates. For example, if a stored width of `4` represents 4 mm, choose **Millimeters (mm)**. Assigning the model unit changes how the stored numbers are interpreted.
3. Choose **Display unit** for measurements and unit-aware coordinate fields. Choose **Same as model** to use the stored unit, or select a different unit to convert displayed values.
4. Choose **Set units** or press **Enter**. Press **Esc** to leave the settings unchanged. One **Undo** restores both units.

To check the conversion, measure a [4 × 2 × 1 mm block](create-a-box.html) with **Model → Measure**. With **Same as model** the volume is **8 mm³**. Leave **Model unit** in millimeters, set **Display unit** to **Centimeters (cm)** and measure again. The same block now reads **0.008 cm³**.

[Save the project](save-project.html) to retain its settings. Parameter values such as U and V have their own [domain](set-domain.html).

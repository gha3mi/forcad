title: Set model and display units
category: Projects and exchange

1. Choose **Project → Units** or click the unit in the status bar. Both open the same row below the ribbon.
2. Set **Model unit** to the unit of the stored coordinates. For example, if a stored width of `4` represents 4 mm, choose **Millimeters (mm)**. Assigning the model unit changes how the stored numbers are interpreted.
3. Choose **Display unit** for measurements and unit-aware coordinate fields. Choose **Same as model** to use the stored unit, or select a different unit to convert displayed values.
4. Choose **Set units** or press **Enter**. Press **Esc** to leave the settings unchanged. One **Undo** restores both units.

<figure class="doc-figure">
  <a href="../../media/choose-model-display-units.webp"><img src="../../media/choose-model-display-units.webp" width="640" height="40" alt="Project units bar with Millimeters for Model unit and Centimeters for Display unit."></a>
  <figcaption>The stored coordinates use millimeters. Measurements use centimeters.</figcaption>
</figure>

To check the conversion, select the [4 × 2 × 1 mm block](create-a-box.html) and choose **Model → Measure**. With the settings above, the volume is 0.008 cm³.

[Save the project](save-project.html) to retain its settings. Parameter values such as U and V have their own [domain](set-domain.html).

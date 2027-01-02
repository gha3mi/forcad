title: Play a recorded field
category: Meshes

Start with [a saved recording](../examples/simulation.html#try-a-larger-project) or accept the results of [a simulation](simulation.html).

## Seek and play

Select the mesh or spline that owns the results. In **Mesh → Display fields**, choose a recorded field and then **Playback**. Move the slider or enter a one-based step or a time in seconds. A manual seek pauses the clock. **Play** follows the recorded timestamps at the requested speed. **Loop** restarts at the first sample. **Linear** interpolates components between samples. Leave it off to hold the last sample, for example when viewing a material phase.

## Compare steps

**Auto range** follows the displayed values. **Global range** keeps the recorded extrema for the selected component or magnitude. For IGA these are coefficient extrema, which may exceed the values sampled on the display mesh. **Fixed range** uses two explicit limits. Limits change the colors only. Select **Probe field** and **History** to plot a single entity over time. A probe on a mesh uses its original numbering even when displacement is visible.

[Save the project](save-project.html) to keep the samples. Studio indexes recordings in the FCAD file and loads frames on demand. Keep the source file available while using it. Playback position, speed and the live connection belong to the session. Changing the mesh numbering invalidates its results.

For live data, use **Follow** to hold or resume the view while the producer continues. See [playback from Fortran](../api/viewport.html#navigate-a-recorded-field) or [inspect the history with the Assistant](../assistant/simulation.html).

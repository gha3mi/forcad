title: Display and probe a field
category: Meshes

Run the [meshed plate example](../api/document.html#create-and-save-a-plate) and open `build/document.fcad`. Its 32 hexes share 90 nodes. The example uses a linear temperature profile so you can check the display without installing a solver.

## Display and probe

1. Select the plate mesh. Open **Mesh → Display fields** and choose **Temperature**. The bottom is 300 K and the top is 310 K.
2. Change the colormap. **Auto range** follows the displayed values. Use **Fixed range** with the same limits for several cases when comparing colors.
3. For vectors select a component or **Magnitude**. Choose a nodal or coefficient displacement with one to three columns and set the scale to exaggerate motion. Components follow the model X, Y and Z axes. The stored coordinates stay unchanged.
4. Use **Mesh → Probe field** for the original components at an entity ID. A viewport probe instead returns the displayed scalar at the picked location. For IGA this is the interpolation on the display mesh. Use [Core evaluation](../core/analysis-fields.html#use-spline-coefficients) for the value at exact spline parameters.
5. Choose **Field off** to return to the ordinary view. Changing a palette, scale or probe leaves the edit history unchanged.

Nodal fields use the mesh's connectivity. Cell fields remain flat. For IGA choose a patch or multipatch with a current mesh. Studio samples coefficients at existing mesh nodes and element data at cell centers. Use an explicit `mesh=` target in Fortran to choose between several grids.

For changing values, [play a recording](playback.html) or [run a connected solver](simulation.html). To inspect a region on the plate, [open its named sets](named-sets.html).

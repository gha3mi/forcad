title: Studio controls
category: Reference

Use **Ctrl+K** to find a command. Choose a [selection mode](select-objects.html) for the target, then edit its values below the ribbon. **Scene** shows the objects in the active tab. **Inspector** exposes the current selection and [design parameters](project-parameters.html).

On narrow windows, some ribbon commands show only their icons. Hover over an icon to read its name and shortcut in the status bar. Use the horizontal scrollbar if a tab needs more space.

**Save**, **Undo**, **Redo**, **Inspector** and **Assistant** stay at the top right. The row below the ribbon shows the working frame or the active tool's settings.

## Navigate and select

| Viewport action | Input |
| --- | --- |
| Orbit | Right-drag or Shift+middle-drag |
| Pan | Middle-drag |
| Zoom | Scroll, Ctrl++ or Ctrl+- |
| Fit all visible geometry | F |
| Restore the isometric view | R |
| Fit the selection | Shift+F |
| Inspect an object | Double-click it in the viewport or Scene |
| Isolate or restore | Click **Isolate selection** in the Scene header. Click it again to restore visibility. |
| Add to selection | Shift+click |
| Toggle an item in the selection | Ctrl+click |
| Clear the selection or cancel area selection | Esc |
| Show or hide the selection | Ctrl+Shift+H |
| Recall the last curve, surface, or volume | Ctrl+1, Ctrl+2, or Ctrl+3 |

[Select objects and features](select-objects.html) shows where to switch between clicking, box selection and lasso selection, and how to pick faces or whole assemblies.

Click **Snap** to switch snapping off and back on with the same target. Use its arrow to change the target or [constrain a control drag](working-frame.html). **Closest point** projects a dragged control point onto a nearby visible patch. [Project a point in Fortran](../core/project-a-point.html) shows how to read its surface parameters and physical position.

## Edit in the viewport

The bar below the ribbon shows the active tool. Close it with **×** to return to the working frame. If the controls extend beyond the window, scroll inside the bar. The tool icon and close button stay in place.

| Action | Input |
| --- | --- |
| Adjust a dimension | Drag its label. Hold Shift for finer steps, or type the value in its field. |
| Transform on one axis | Drag the handle, or click the axis and type an exact value. |
| Edit controls | Choose **Pick points** in **Patch** or **Multipatch**. Click it again to restore the previous display. |
| Keep a measurement visible | Choose **Show on model** in **Measure**. |
| Adjust mesh density | Use the + and − handles for one direction. For the [whole mesh](mesh-a-multipatch.html#set-the-sizing), use the **Coarser** and **Finer** grid buttons. |

Press Enter to accept a value or Esc to cancel the current edit. Undo restores the previous geometry or mesh.

## Work in Parameter Space

Open **Patch → Domain plots** with a curve, surface, or volume selected.

| Action | Input |
| --- | --- |
| Zoom or pan the parameter view | Scroll to zoom, middle-drag to pan |
| Orbit a volume’s parameter cube | Right-drag or Shift+middle-drag |
| Move a knot group | In **Knots**, drag the handle or double-click an interior knot and enter its value. |
| Change knot multiplicity | Use the [Patch ribbon commands](edit-a-patch.html#refine-or-reparameterize) |

The [Chess tutorial](../getting-started/explore-studio.html#inspect-a-volume-patch) shows how the probe corresponds to a point on the geometry.

## Display the model

The three buttons at the right of the viewport toolbar work independently in each project tab.

| Button | What it controls |
| --- | --- |
| **Geometry** | Shows curves, surfaces, volumes and their guides. Turn it off to inspect a mesh on its own. |
| **Meshes** | Overlays mesh lines on visible geometry. Turn **Geometry** off to see the mesh alone. **Mesh → Fill faces** controls shading for standalone meshes and section cuts. |
| **Render** | Uses project materials, textures, lighting and ray effects. Turn it off for faster navigation with basic shading and object colors. |

New tabs start with **Geometry** on. Generating a mesh turns **Meshes** on. The buttons preserve individual eye settings in Scene and leave Undo history unchanged.

Under **View → Presets**, choose **Controls** to show the control lattice on selected geometry or **Clean** to hide construction guides. The viewport toolbar also offers both presets under **Display**. Turn on **Knot lines** to see knot boundaries on the physical patch.

| To see | Control |
| --- | --- |
| Members of the selected multipatch | **Multipatch → Patch colors** temporarily colors neighboring patches and their shaded mesh faces. |
| Saved joins | **Multipatch → Continuity** colors shared endpoints, edges and face outlines by their continuity constraint. |
| Joins that need attention | **Multipatch → Issues** highlights invalid joins, ambiguous matches and matching boundaries without a saved join. |
| Continuous shaded faces | **View → Shaded** |
| Show or hide patch boundaries | Toggle **View → Edges** in **Shaded** mode. **Wireframe** always draws the outlines and remembers your shaded edge setting. |
| Geometry outlines | **View → Wireframe** |
| Adjust viewport detail | Open **View → Sampling** to set spacing, tolerance and antialiasing. |
| Keep navigation responsive | Turn on **Auto FPS** to adjust detail during orbit, pan and zoom. Full detail returns when the camera stops. |
| Interior mesh cells | [**Mesh → Cell layer**](inspect-mesh-interior.html) |

Use the eye beside a Scene row to toggle visibility. **View → Translucent** lets you see overlapping geometry.

- <a id="set-the-camera-lens"></a>[Set the camera lens](output.html#set-the-camera-lens)
- <a id="trace-a-still-image"></a>[Trace a still image](output.html#trace-a-still-image)
- <a id="sample-and-reconstruct"></a>[Sample and reconstruct](output.html#sample-and-reconstruct)
- <a id="export-a-camera-orbit"></a>[Export a camera orbit](output.html#export-a-camera-orbit)

### Materials, textures and lighting

Open the [appearance controls](appearance.html) to change a finish or the illumination.

<span id="edit-a-material"></span>[Edit a material](appearance.html#edit-a-material) · <span id="share-a-material"></span>[Share a material](appearance.html#share-a-material) · <span id="map-a-texture"></span>[Map a texture](appearance.html#map-a-texture) · <span id="generate-a-texture-from-a-formula"></span>[Generate a texture from a formula](appearance.html#generate-a-texture-from-a-formula)

<span id="follow-a-volume-across-its-faces"></span>[Follow a volume across its faces](appearance.html#follow-a-volume-across-its-faces) · <span id="adjust-surface-detail"></span>[Adjust surface detail](appearance.html#adjust-surface-detail) · <span id="reflect-and-transmit-the-scene"></span>[Reflect and transmit the scene](appearance.html#reflect-and-transmit-the-scene) · <span id="adjust-project-lighting"></span>[Adjust project lighting](appearance.html#adjust-project-lighting)

<span id="cast-shadows-from-a-project-light"></span>[Cast shadows from a project light](appearance.html#cast-shadows-from-a-project-light) · <span id="light-the-model-with-a-sky"></span>[Light the model with a sky](appearance.html#light-the-model-with-a-sky) · <span id="adjust-the-key-light"></span>[Adjust the key light](appearance.html#adjust-the-key-light) · <span id="adjust-hdr-output"></span>[Adjust HDR output](appearance.html#adjust-hdr-output)

<span id="drive-a-finish-with-a-parameter"></span>[Drive a finish with a parameter](appearance.html#drive-a-finish-with-a-parameter)

### Customize viewport quality

Studio uses the degree and knot spans of each patch to choose its starting grid. Straight directions with a constant displacement and equal paired weights need only two endpoints. The exact NURBS geometry stays unchanged.

Open **View → Sampling**. Changes take effect in the viewport. The NURBS geometry, mesh connectivity and picking stay unchanged.

| Setting | Initial value | What to adjust |
| --- | --- | --- |
| **Spacing** | 5 px | Increase the spacing to draw fewer samples on small or distant patches. Decrease it to retain more detail. |
| **Adaptive** | On | Refine curved areas as they grow on screen, within the available display memory. Turn it off to use only the base grid. |
| **Tolerance** | 0.25 px | Lower the target screen error for smoother close-ups. Applies when **Adaptive** is on. |
| **Budget** | 0 MiB | Limit the estimated memory used to size adaptive grids for this session. Zero uses the available budget. This setting does not cap total process memory. |
| **AA** | 2× | Increase samples per pixel to smooth edges while modeling or inspecting meshes. Use 1× to disable antialiasing. |
| **Render AA** | 4× | Set antialiasing separately for **Render**. Both AA controls support powers of two from 1× to 64×. |
| **Target** | 60 fps | Set the desired frame rate for **Auto FPS**. Larger scenes may run below this rate. |

For complex scenes, enable **View → Auto FPS**. Studio adjusts detail during orbit, pan and zoom using the time to draw the scene and its overlays. It limits the response to a single slow frame and restores detail gradually as frames get faster. When movement stops, the view returns to full quality. Leave **Auto FPS** off for fixed quality during navigation.

To compare [direct CAD intersections](#customize-navigation-and-appearance) with the display grid, keep the same camera and light. In **Project → Options → Appearance**, choose **Trace & picking** and toggle **Direct NURBS**. Inspect a curved silhouette or its shadow. The switch leaves the generated mesh and its cell identifiers intact.

The Assistant uses the same controls. For example, `set_workspace` accepts `{"spacing_px":5,"tolerance_px":0.25,"adaptive":true,"samples_per_pixel":2,"render_samples_per_pixel":4,"target_fps":60,"auto_fps":true}`. Omit any settings to keep their current values.

Spacing, tolerance, adaptive sampling and both AA settings are saved with the [project](save-project.html). Auto FPS and its target are personal preferences. Command-line captures use the saved project view and ignore personal preferences.

While a project is open, the status bar shows viewport performance just before **Messages**. **fps** measures the frame rate during consecutive redraws. A dash means there are too few frames to measure a rate. **ms** is the time to render the last frame. **Cache** measures the memory used by the viewport image, refined display grids, HDR buffer and shadow index. Compact windows keep the value in MiB and omit the Cache label. Home hides the readout.

### Customize navigation and appearance

Open **Project → Options → Interaction** or **Appearance**. Choose a group in the bar below the ribbon. Changes are live. **Reset** restores just the active group. Navigation, snap and picking controls and selection highlighting stay local. **Save** records the other appearance settings with the project. Changing these controls leaves Undo history unchanged.

| Group | What to adjust |
|---|---|
| **Navigation** | Orbit speed in degrees per pixel, zoom factor per wheel step, and the delay in milliseconds before a zoom settles. **Min. resolution** limits how far Auto FPS can reduce the linear resolution. Set it to 50% to allow at most a two-pixel step. |
| **Snap** | Rotation and scale increments and the distance in pixels for finding a snap target. The **Snap** menu also opens this group. Grid spacing stays in model units. |
| **Picking** | Vertex, edge and control-point hit radii in pixels, and the on-screen length of transform handles. |
| **Geometry edges** and **Mesh edges** | Set color, width and opacity independently. Use `auto` for mesh edges to keep automatic contrast. |
| **Selection** and **Control points** | Change the highlight color, width and opacity, the marker radius, or the colors of individual and shared points. |
| **Background** | Enter top and bottom colors as `#RRGGBB`. Use the same color twice for a solid background. |
| **Grid** and **Grid lines** | Change the target number of visible divisions, major-line interval, line color, width and opacity. These settings leave snap distances unchanged. |
| **Trace & picking** | Enable **Direct NURBS** to query CAD faces during picking, tracing, shadows and reflections. Viewport navigation still uses sampled geometry. |
| **Axes** | Set size in pixels, position from the left and bottom as percentages, and label visibility. Size zero hides the axes. |

For example, the Assistant can set a 5° rotation increment and a solid background in one `set_workspace` call.

```json
{"view_options":{"rotation_step_deg":5,"background_top":"#182330","background_bottom":"#182330"}}
```

### Inspect a multipatch

Select one multipatch in **Scene**. Use **Patch colors** on its own or combine it with **Continuity** or **Issues**. The display colors leave the saved patch colors unchanged.

Click a legend entry to isolate that category. Click it again to restore the full overlay. Hover over a marker or outline to highlight both patches and read their boundary names, orientation and validation result in the status bar.

| Color | Meaning |
| --- | --- |
| Blue | C0 or G0, matching positions |
| Green or cyan | G1 or C1, respectively |
| Purple or gold | G2 or C2, respectively |
| Indigo | Higher order. Hover to see the exact order. |
| Dashed gray | Free, a registered join without a continuity constraint |
| Dashed red | A saved join failed validation |
| Orange or peach | Ambiguous match or unjoined pair, respectively |

Click a saved join to edit the two boundaries named below the ribbon.

- Choose **Free**, **C · Parametric** or **G · Geometric**. For C or G, enter the continuity order. For G above order zero, enter one transition derivative per order, separated by spaces, in **Derivatives** (**Jet** in compact windows).
- For edges, **Reverse** changes the direction of the second edge. For faces, **Flip** reverses the indicated axis on the second face. **Swap** exchanges the two axes after the flips.

Each accepted change takes one **Undo** step. Press **Esc** to close the controls.

For an unjoined pair, choose **Multipatch → Edit…** to review the boundaries before adding the join. Ordinary exterior boundaries need no join. [How interface orientation works](../core/multipatch.html)

## Workspace

| Action | Shortcut |
| --- | --- |
| Open the interaction guide | F1 |
| Find a command | Ctrl+K |
| Find objects in Scene | Ctrl+F |
| Toggle domain plots | Shift+F11 |
| Toggle Assistant | Ctrl+Shift+A |
| Toggle Canvas only | Ctrl+Shift+F |
| Toggle fullscreen | F11 |
| Previous or next project tab | Ctrl+Shift+Tab or Ctrl+Tab |

The status bar keeps command guidance and warnings visible while work runs. A single progress bar shows the current task, with a percentage when the total is known or sample counts during tracing. Hover over the bar for details. Use **×** beside the bar to stop a task when cancellation is available.

Click the selection to open **Inspector**, the unit symbol to change project units, or **Review** to see a pending Assistant request. **Messages** opens at the latest entry for the current project. Scroll up to read older entries without losing your place as new ones arrive.

Choose **About ForCAD Studio** at the right end of the ribbon’s top row to check the running version, see the author and license, or open the GitHub repository and handbook.

## Projects and edits

| Action | Shortcut |
| --- | --- |
| Create a project | Ctrl+N |
| Open a project | Ctrl+O |
| Close the active project tab | Ctrl+W |
| Import IGES geometry | Ctrl+I |
| Save | Ctrl+S |
| Save as | Ctrl+Shift+S |
| Capture a workspace image | Ctrl+Alt+S |
| Enter an exact transform | Ctrl+T |
| Edit control points and weights | Ctrl+E |
| Create a multipatch | Ctrl+Shift+M |
| Delete selected objects | Delete while the viewport or Scene has focus |
| Copy or paste objects between project tabs | Ctrl+C, Ctrl+V |
| Undo | Ctrl+Z |
| Redo | Ctrl+Shift+Z or Ctrl+Y |

## File formats

See [File formats](file-formats.html) for import and export commands. For hidden objects, stale meshes or slow navigation, see [Diagnose a Studio problem](troubleshooting.html).

title: Studio controls

[TOC]

On narrow windows, some ribbon commands show only their icons. Hover over an icon to read its name and shortcut in the status bar. Use the horizontal scrollbar if a tab needs more space.

**Save**, **Undo**, **Redo**, **Inspector** and **Assistant** stay at the top right. The row below the ribbon shows the working frame or the active tool's settings.

## Navigate and select

| Viewport action | Input |
| --- | --- |
| Orbit | Right-drag or Shift+middle-drag |
| Pan | Middle-drag |
| Zoom | Scroll |
| Fit all visible geometry | F |
| Restore the isometric view | R |
| Fit the selection | Shift+F |
| Inspect an object | Double-click it in the viewport or Scene |
| Isolate or restore | Click **Isolate selection** in the Scene header. Click it again to restore visibility. |
| Add to selection | Shift+click |
| Toggle an item in the selection | Ctrl+click |
| Clear the selection or cancel area selection | Esc |
| Recall the last curve, surface, or volume | Ctrl+1, Ctrl+2, or Ctrl+3 |

[Select objects and features](../how-to/select-objects.html) shows where to switch between clicking, box selection and lasso selection, and how to pick faces or whole assemblies.

Click **Snap** to switch snapping off and back on with the same target. Use its arrow to change the target or [constrain a control drag](../how-to/working-frame.html). **Closest point** projects a dragged control point onto a nearby visible patch. [Project a point in Fortran](../fortran/project-a-point.html) shows how to read its surface parameters and physical position.

## Edit in the viewport

The bar below the ribbon shows the active tool. Close it with **×** to return to the working frame. If the controls extend beyond the window, scroll inside the bar. The tool icon and close button stay in place.

| Action | Input |
| --- | --- |
| Adjust a dimension | Drag its label. Hold Shift for finer steps, or type the value in its field. |
| Transform on one axis | Drag the handle, or click the axis and type an exact value. |
| Edit controls | Choose **Pick points** in **Patch** or **Multipatch**. Click it again to restore the previous display. |
| Keep a measurement visible | Choose **Show on model** in **Measure**. |
| Adjust mesh density | Use the + and − handles for one direction. For the [whole mesh](../how-to/mesh-a-multipatch.html#set-the-sizing), use the **Coarser** and **Finer** grid buttons. |

Press Enter to accept a value or Esc to cancel the current edit. Undo restores the previous geometry or mesh.

## Work in Parameter Space

Open **Patch → Domain plots** with a curve, surface, or volume selected.

| Action | Input |
| --- | --- |
| Zoom or pan the parameter view | Scroll to zoom, middle-drag to pan |
| Orbit a volume’s parameter cube | Right-drag or Shift+middle-drag |
| Move a knot group | In **Knots**, drag the handle or double-click an interior knot and enter its value. |
| Change knot multiplicity | Use the [Patch ribbon commands](../how-to/edit-a-patch.html#refine-or-reparameterize) |

The [Chess tutorial](../tutorials/explore-studio.html#inspect-a-volume-patch) shows how the probe corresponds to a point on the geometry.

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
| Interior mesh cells | [**Mesh → Cell layer**](../how-to/inspect-mesh-interior.html) |

Use the eye beside a Scene row to toggle visibility. **View → Translucent** lets you see overlapping geometry.

### Set the camera lens

In **View → Camera**, click **Camera lens** below **Isometric view**. Keep **Orthographic** for parallel edges or choose **Perspective** to make distant objects appear smaller.

- **Lens** sets the sensor width and focal length in millimetres. Edit **FOV** to specify the horizontal angle in degrees instead. For example, a 36 mm sensor and an 18 mm focal length give a 90° field of view.
- **Eye** and **Target** position the camera and its aim point in World coordinates using model units.
- **Up** sets the vertical direction in World coordinates. Use a vector that is not parallel to the viewing direction.

Press **Enter** or leave a field to update the view. Camera changes stay in the current tab and leave the geometry and Undo history unchanged.

### Trace a still image

1. Turn on **Geometry** and **Render** and choose **Shaded**. Frame the model before starting.
2. Open **View → Camera lens → Output**. Set **Samples** per pixel, **Bounces** for diffuse light and **Scale** for the output dimensions. For a quick direct-light check, use one sample and zero bounces.
3. Choose **Trace**. Watch the sample count in the status bar. Use **Screenshot** when the image finishes. This saves the traced view without the interface. Check **HDR file** on **Output** to preserve linear radiance in a Radiance `.hdr` file instead of the displayed PNG.
4. Choose **Exit** to return to modeling. **Stop**, a camera move or a scene edit discards the current image. Changing exposure can reuse the accumulated light.

| Setting | Effect |
| --- | --- |
| Samples and bounces | More samples reduce noise. Use 1–8 bounces for light reflected by nearby surfaces, including emissive textures. Zero keeps direct lighting and the material’s reflection and transmission settings. |
| Scale | Multiply both dimensions by 1–8. Doubling scale needs four times the pixels. Reduce scale if the image exceeds the memory budget. |
| Limits | Set a sampling time in seconds or an estimated RMS error in linear RGB, expressed as a percentage of 1. Zero disables that limit. The error check starts after four samples. The first limit reached ends the run. Allow time for at least one complete pass. |
| Seed | Keep the same seed, view and sample count for repeatable comparisons. Disable time and error limits when comparing fixed sample counts. |
| Focus | In **Perspective**, enter the aperture diameter and focus distance in model units. Zero aperture keeps a pinhole camera. Zero focus targets the camera’s aim point. Picking uses the geometric camera. |
| AO radius | With zero diffuse bounces, darken ambient light near neighboring faces within this distance. Zero disables ambient occlusion. |

### Edit a material

Select one or more patches or multipatches in **Scene** and choose **View → Material**. Overlapping members change once. Select a single volume to override a face. Click the color swatch or enter `#RRGGBB`. **Opacity** ranges from 0% (transparent) to 100% (opaque).

For shaded surfaces and volumes, set **Metallic** from 0% (nonmetal) to 100% (metal). Lower **Roughness** for sharper highlights or raise it for softer reflections. With both fields set to **Auto**, Studio uses CAD shading until you enable [surface detail](#adjust-surface-detail) or [HDR output](#adjust-hdr-output), or a [project light](#adjust-project-lighting) or [environment](#light-the-model-with-a-sky) contributes. Setting one uses 0% metallic or 50% roughness for the other until you edit it.

Press **Enter** or leave a field to finish an edit. **Mixed** means that members have different values. Changing one field leaves the others alone. Each edit takes one **Undo**.

### Share a material

Select surfaces, volumes or their multipatches. Choose **View → Material**, then **Library** in the first menu. A new project starts with an empty library.

- **New** copies the first patch’s finish into a named material and assigns it to the whole selection. Enter a unique name first.
- **Assign** uses an existing material. Editing **Shared** values updates every patch and face using it. For members with different links, assign a common material or detach them before editing.
- To rename a material, select it, enter a new name and click the pencil. Assignments and parameter links stay intact.
- **Detach** keeps the current base color, opacity, metallic and roughness locally. The texture, maps and optical settings stay with the named material. **Remove** deletes an unused library entry.
- For a single volume, select **Whole** or one of its six faces in **Library**. A face override takes precedence over the whole volume. **Clear** restores inheritance on that face. **Reset** on the whole object also clears its face overrides.

When a volume splits, its exterior keeps the original face materials. Each new cut face inherits its volume’s material, including on connected patches. Reversing U, V or W keeps the finish on the same physical face. An extracted boundary surface takes the face finish, while an interior section takes the volume finish.

### Map a texture

1. Select a surface, volume, face or multipatch. In **View → Material → Library**, create or assign a named material. For the image's original colors under neutral light, set the shared color to white. Other colors tint the image.
2. Choose **Texture → Import…** and select an opaque PNG or JPEG, or choose an image already in the project. Set **Repeat** to tile it or **Clamp** to extend the edge colors. Choose **None** to clear the texture.
3. In **Texture**, choose the projection and, when available, a frame. In **Mapping**, set the tile size, offsets and rotation. Each edit updates all uses of the named material and takes one **Undo** to reverse.

| Projection | Placement | Tile U and Tile V |
| --- | --- | --- |
| **Surface UV** | Follows each face from its lower-left parameter corner. Splitting a patch restarts UV on each new face. | Fractions of the parameter range. Set both to 1 for a single image. |
| **Planar** | Projects along local Z onto XY. Use one plane to span several patches. | Both in model units. |
| **Cylindrical** | Wraps around local Z. Align the frame with the cylinder axis. | U in turns, V in model units along Z. |
| **Spherical** | Wraps around the frame origin, from the south pole to the north pole. | U in turns, V as a fraction of the pole-to-pole span. |
| **Box** | Chooses YZ, XZ or XY by the strongest component of the surface normal. Best for sharp corners. | Both in model units. |
| **Triplanar** | Blends the three box projections on sloping and curved faces. Costs more per frame. | Both in model units. |

For a pipe, choose **Cylindrical** with U = 0.25 and V = 20 in a millimetre project. The image repeats four times around the pipe and every 20 mm along it. A turn starts on +X and runs toward +Y. Use a whole number of repeats around the circumference to align the seam.

Offsets are fractions of a tile. **Turn °** rotates counterclockwise. For spatial projections, choose how the image moves.

- **World** or a **named frame** keeps one projection across patches. Studio captures the frame when selected. Select it again to pick up later frame edits.
- **Patch local** moves and rotates with each patch while keeping physical tile lengths. The first control anchors the image. U sets the X axis and V sets the XY plane. At a collapsed corner, Studio uses the next independent directions. A patch with no usable plane keeps its base finish.
- **Shared #N** follows member patch N of a selected multipatch. Every use of the material shares that origin and orientation, even if the anchor is hidden or belongs to another group.

For a pattern that moves across joins, select the multipatch, choose **Planar** and pick **Shared #N** in the frame list. Choose a member whose first controls define stable directions. Reversing, splitting or reshaping that member can change the frame. If the anchor disappears or its controls no longer define a plane, the base finish remains. Restore the member or select another frame.

A shared projection prevents the pattern from restarting at each patch. **Box** and **Triplanar** can still change across a crease. Check the placement hint for possible seams. Switching to **Surface UV** resets the frame.

Use images you have permission to share. Studio accepts opaque PNG and JPEG files up to 64 MiB and 8,192 pixels per axis. The decoded images and their smaller filtering levels share a budget based on available memory. For example, a 4,096 × 4,096 image needs about 85 MiB including filtering levels. Clearing the last link lets Studio compress the image in memory. Its ID and storage reservation stay available for Undo until the project closes. [Saving](../how-to/save-project.html) embeds only images still linked to materials.

### Generate a texture from a formula

To control the number of repeating gradients on a named material, use a project parameter.

1. In [Model → Design → Parameters](../how-to/project-parameters.html), create a **Number** named `Bands` with value `8`.
2. Select an object with the material assigned. In **View → Material → Field**, enter `frac(Bands*u)` and press **Enter**.
3. Change `Bands` to `12`. Every use of the material now shows twelve gradients per tile. One **Undo** restores the parameter and texture together.

Renaming the parameter updates the formula. Only independent project **Number** parameters can drive a field. The names `u`, `v` and `pi` are reserved.

- `u` runs from left to right and `v` from bottom to top across one tile. Both range from 0 to 1.
- `frac(x)` repeats a ramp, `mix(a,b,t)` blends from a to b as t goes from 0 to 1, and `noise(x,y)` gives smooth, repeatable variation.
- Use up to 256 characters and return a unitless intensity from 0 (black) to 1 (the material color). For a mottled gradient try `mix(u,v,noise(4*u,4*v))`.

Set **px / side** for the square tile. **Tile UV** accepts 1–1024 pixels and starts at 256. Studio stores the chosen size with the image and resamples when the size, formula or its inputs change. [Moving or resizing the mapping](#map-a-texture) reuses the image. Invalid edits keep the previous texture. Clear the formula to remove the field.

#### Follow a volume across its faces

In **View → Material → Field**, select **Volume UVW** and enter `mix(u,v,w)`. The gradient follows U on the bottom face and V on the top face. The four connecting faces blend between them.

- Each volume uses its own normalized U, V and W axes. Surfaces use `w = 0`. The name `w` is reserved only in **Volume UVW**.
- Use a power of two from 2 to 1024 pixels per side. Studio samples all six faces at that resolution. The field follows the patch without a projection frame, wrapping or tile controls.
- Coordinates restart on each volume. For one pattern across a multipatch, use **Tile UV** with a shared planar or other spatial projection.
- To return to **Tile UV**, remove any reference to the W coordinate first. If a tile uses a Number called `W`, rename it before switching to **Volume UVW**.

### Adjust surface detail

Select a shaded surface or volume with a [named material](#share-a-material) and choose **View → Material → Detail**. Changes apply to every patch and face sharing that material.

Use **Amount %** for optical properties. These work without an image.

- **Specular** adjusts the reflection of a nonmetal seen straight on. The range from 0% to 100% corresponds to 0% to 4% reflectance.
- **Anisotropy** stretches direct highlights along the texture tangent as you increase it from zero.
- **Clearcoat** adds a glossy outer layer. At zero the base finish is uncovered.

To vary roughness across a face without importing an image, enter `0.2+0.6*u` in [Field](#generate-a-texture-from-a-formula). In **Detail**, turn off **Texture color**, select **Roughness map** and choose **Luminance**. At **Scale** 1, roughness runs from 20% to 80% across the tile. The base color stays unchanged. Select **Off** to return to the shared roughness value.

All maps use the same [image or field and placement](#map-a-texture). For a packed image, you can assign **Green** to roughness and **Blue** to metallic. The numeric channels use byte values divided by 255. Fields supply linear intensities. **Luminance** combines red, green and blue with weights 0.2126, 0.7152 and 0.0722. Keep **Texture color** on only if the image should also tint the base color.

| Map | Effect of **Scale** (0 to 100, default 1) |
| --- | --- |
| **Roughness**, **Metallic** | Replace the shared value with the selected channel times the scale, capped at 1. |
| **Opacity** | Multiply the shared opacity by the scaled channel, capped at 1. This controls transparency without refraction. |
| **Emission** | Add linear radiance from a single channel or **RGB**. Values can exceed 1. Use [HDR output](#adjust-hdr-output) to control highlights. Emission does not light nearby objects. |
| **Height** | Scale the apparent relief from changes in the selected channel. |
| **Normal** | Scale the slope from a tangent-space **RGB** image. A pixel of (128, 128, 255) is flat. |

Material maps affect shaded surface and volume faces only. They leave geometry, mesh, picking and shadow caster shapes unchanged. Height and normal maps change shading without moving the silhouette. Clearing a texture disables the maps and turns **Texture color** back on. Map scales, their [links](#drive-a-finish-with-a-parameter) and optical properties are retained.

### Reflect and transmit the scene

Select a shaded surface or volume with a [named material](#share-a-material) and choose **View → Material → Detail**. Leave **Opacity** at 100% to see the full effect. Picking still selects the original geometry.

- For a mirror, set **Reflection** to 100%. Place another object in front of it. Rays that miss the model see the [sky](#light-the-model-with-a-sky) when **Background** or **Specular** is enabled. Otherwise they return black.
- For a window, choose **Boundary → Thin sheet** and set **Transmission** to 100%. Light passes straight through. **IOR** (index of refraction, 1–4, default 1.5) controls how much light reflects at the two interfaces, especially at grazing angles.
- For a solid, assign the material to the **Whole** volume. Clear different face overrides and use a separate material for any surfaces. Choose **Boundary → Closed volume** and increase **Transmission**. Light bends at entry and exit according to **IOR**.
- To tint a closed volume, set **Absorption** to a distance in model units and enter the percentages of linear light remaining in **Tint red**, **Tint green** and **Tint blue**. With **Absorption** at 10 and **Tint red** at 50%, a path of 20 units retains 25% of its red light from absorption alone. Zero distance disables absorption.

Both **Reflection** and **Transmission** start at 0%. Studio mixes reflection first. With 20% reflection and 50% transmission, 40% of the light goes through the glass calculation, which can reflect some of it again.

**Ray depth** limits scene hits after the first visible face to 1–8 (default 2). Increase it for reflections within reflections. More hits take longer. Inside a closed volume, Studio allows up to four boundary crossings per level of ray depth to handle total internal reflection. If a ray encounters another object before it exits, reaches the internal limit, cannot find an exit or meets an ambiguous boundary, Studio warns and uses local shading. Use a thin sheet for an open surface.

### Adjust project lighting

Open **View → Lighting** with any project open. Lighting affects shaded surfaces, volumes and filled mesh faces. No geometry selection is required.

1. In **Sources**, choose a type and click **+**. Give the light a unique name. To add another type, click **+** first, then change the new light’s type under **Source**.
2. Select **Frame** and choose **World**, a named frame or **Camera**. Camera coordinates start at the target, with X right, Y down and Z toward the eye.
3. Edit **Position**, **Direction** and **Intensity** as available. Direction points away from the light. Press **Enter** or leave the field to update the view.

| Type | Intensity | Geometry |
| --- | --- | --- |
| Directional | Illuminance in lux (lx) | Parallel rays along **Direction** |
| Point | Luminous intensity in candela (cd) | Light in all directions from **Position** |
| Spot | Luminous intensity in candela (cd) | **Cone** angles are measured from the beam axis. Keep the inner angle at or below the outer angle and both below 90°. |
| Rectangle | Luminance in cd/m² | Full width and height in **Size**. **Up axis** sets the vertical orientation. |
| Disk | Luminance in cd/m² | Full diameter in **Size** |

Distances use model units. Unitless projects treat one unit as one metre for lighting. Local sources use inverse-square falloff. Set **Cutoff** to limit their reach or enter zero for no limit.

Set **Kelvin** to 1000–40000 K for a color temperature or zero to use **Linear RGB**. Editing an RGB value switches back to RGB. The eye button hides a source without losing its settings. The trash button removes it. **Undo** reverses one edit.

To drive the width of a rectangle light, create a length parameter named `Span` in [Model → Parameters](../how-to/project-parameters.html). Under **Size**, enter `=2*Span` for the width. Editing `Span` now updates the light. Enter a number to replace the expression.

### Cast shadows from a project light

In **View → Lighting → Sources**, select a light, choose **Shadows** and check **Enabled**. Only this light is blocked. Other lights and the fill can still illuminate the shadow. Shadows are off for new lights.

- For sharp shadows, use a directional, point or spot light. For softer edges, increase **Size** on a rectangle or disk. Increase **Samples** under **Shadows** to smooth stepped edges. The range is 1–256. More samples take longer to draw.
- **Cast by** chooses which objects block the light. **Receive on** chooses where shadows appear. Select surfaces, volumes, meshes or a combination. Only filled mesh faces participate. A translucent face blocks light like an opaque one. Fully transparent faces do not block light.
- Leave **Tolerance** at zero for automatic handling of surface precision. A positive offset in model units ignores very close intersections. Too large a value can separate shadows from their objects. Use an expression such as `=Span/100000` to scale the offset with the model.

Shadows use the model’s display quads, including objects outside the view. Mesh shading samples the center of each filled cell face. Mesh lines and selection marks keep their colors. Shadows, reflections and transmission share an index of these quads. Studio reuses it when the camera moves.

Studio budgets a quarter of available memory for a new index. If the operating system cannot report available memory, Studio uses 256 MiB. If the index exceeds the budget, the viewport draws without the ray effects and reports the required and budgeted sizes. Hide unused objects or reduce display detail. Reducing ray depth alone keeps the same index.

### Light the model with a sky

Open **View → Lighting → Environment**. The project starts with the environment off and zero sky radiance.

1. For a procedural sky, set **Horizon**, **Zenith** and **Ground** in linear RGB. Values can exceed 1. For a panorama, use **Map → Import HDR…** to select a latitude–longitude Radiance RGBE file (`.hdr`). Each project stores one map. Switching back to **Procedural** keeps it available.
2. In **Contributions**, check **Enabled** and choose any combination of **Background** (visible sky), **Diffuse** (sky illumination) and **Specular** (sky reflections softened by material roughness). Leave **Background** off to keep the workspace backdrop. To reflect nearby objects, use [Reflection](#reflect-and-transmit-the-scene) on a material.
3. In **Gain & angle**, adjust brightness or rotate the sky counterclockwise about world +Z. Enter a number or a parameter expression such as `=2*Gain`. A single Undo restores the previous edit.

Use [perspective](#set-the-camera-lens) to see the panorama. In orthographic view, parallel rays sample a single sky direction across the background.

For a procedural sun, check **Sun**, set **Sun direction** toward the sun in world coordinates before rotation, then set **Sun disc** diameter in degrees and radiance. Check **External sun** if a separate source already provides sunlight. The disc stays visible without lighting the scene twice.

HDR files must use `FORMAT=32-bit_rle_rgbe` with Y then X resolution. Studio reads scanlines in batches, checks the decoded size against available memory and preserves the imported resolution. It can use a smaller working map for lighting when memory is limited. The map replaces the procedural sky and sun. Importing another map replaces the previous one. **Remove HDR map** deletes it from the project.

Saving a project embeds the decoded HDR pixels without the source path or header metadata. A whole-project import brings in the evaluated sky and its panorama only when the destination has no environment. Copying individual objects leaves the destination lighting unchanged.

### Adjust the key light

**View → Lighting → Key light** adjusts the standard key alongside project lights.

| Control | Effect |
| --- | --- |
| **EV** | Exposure from −8 to 8 stops. Each additional stop doubles the light before display conversion. |
| **Key ×** | Main light intensity from 0 to 8. Zero turns off the key while keeping the fill and project lights. |
| **Camera → Azimuth** | Horizontal angle from −180° to 180°. Zero faces the viewer. Positive angles move the light to the right. |
| **Camera → Elevation** | Vertical angle from −90° to 90°. Positive angles raise the light. |

**Camera** follows the view. Choose **Point** to keep the light fixed as the camera moves. Enter **X**, **Y** and **Z** in the working frame and **Range** in model units. At that distance the key light falls to half strength. **Reset** restores the key and output settings while keeping project lights and materials.

### Adjust HDR output

In **View → Lighting → Output**, choose **HDR sRGB** for normal viewing or **HDR linear** to display values without the sRGB transfer curve. Both retain bright detail until the final display conversion.

- If highlights look washed out, lower **EV** on the **Key light** page. Dropping one stop halves the light before compression.
- To keep detail in bright regions, raise **Compress** from 0 (off) toward 1 (strongest).
- Use **R ×**, **G ×** and **B ×** for white balance. Each gain ranges from 0 to 8. Leave all three at 1 for neutral color.

Switch back to **CAD** to disable HDR and retain the output settings. HDR uses extra memory for linear colors. Mesh lines, selection marks and labels keep their usual colors.

### Drive a finish with a parameter

Create a value or expression under [Model → Parameters](../how-to/project-parameters.html). In the assigned material's **Links** page, choose a property, select the parameter and click **Set link**.

- For **Tile U** and **Tile V**, use a positive **Length** for model units or a positive **Number** for fractions and turns. See [projection units](#map-a-texture). Changing projection drops incompatible links.
- For **Offset U** and **Offset V**, use a **Number** in tiles. For **Rotation**, use an **Angle**.
- For **Absorption**, use a **Length** from 0 to 10¹² model units.
- For **IOR**, use a **Number** from 1 to 4.
- For map scales, use a **Number** from 0 to 100 as a multiplier. A scale of 0.5 halves the effect. A roughness or metallic map takes precedence over that property’s linked base value.
- All other linked properties use a **Number** from 0 to 100 as a percentage, including **Reflection**, **Transmission** and the three tint channels.

Change the parameter to update every use. To edit the value directly again, choose **Literal** and click **Set link**.

### Customize viewport quality

Studio uses the degree and knot spans of each patch to choose its starting grid. Straight directions with a constant displacement and equal paired weights need only two endpoints. The exact NURBS geometry stays unchanged.

Open **View → Sampling**. Changes take effect in the viewport. The NURBS geometry, mesh connectivity and picking stay unchanged.

| Setting | Initial value | What to adjust |
| --- | --- | --- |
| **Spacing** | 5 px | Increase the spacing to draw fewer samples on small or distant patches. Decrease it to retain more detail. |
| **Adaptive** | On | Refine curved areas as they grow on screen, within the available display memory. Turn it off to use only the base grid. |
| **Tolerance** | 0.25 px | Lower the target screen error for smoother close-ups. Applies when **Adaptive** is on. |
| **AA** | 2× | Increase samples per pixel to smooth edges while modeling or inspecting meshes. Use 1× to disable antialiasing. |
| **Render AA** | 4× | Set antialiasing separately for **Render**. Both AA controls support powers of two from 1× to 64×. |
| **Target** | 60 fps | Set the desired frame rate for **Auto FPS**. Larger scenes may run below this rate. |

For complex scenes, enable **View → Auto FPS**. Studio adjusts detail during orbit, pan and zoom using the time to draw the scene and its overlays. It limits the response to a single slow frame and restores detail gradually as frames get faster. When movement stops, the view returns to full quality. Leave **Auto FPS** off for fixed quality during navigation.

The Assistant uses the same controls. For example, `set_workspace` accepts `{"spacing_px":5,"tolerance_px":0.25,"adaptive":true,"samples_per_pixel":2,"render_samples_per_pixel":4,"target_fps":60,"auto_fps":true}`. Omit any settings to keep their current values.

Studio remembers these preferences when launched without arguments. Command-line captures use the initial values.

While a project is open, the status bar shows viewport performance just before **Messages**. **fps** measures the frame rate during consecutive redraws. A dash means there are too few frames to measure a rate. **ms** is the time to render the last frame. **Cache** measures the memory used by the viewport image, refined display grids, HDR buffer and shadow index. Compact windows keep the value in MiB and omit the Cache label. Home hides the readout.

### Customize navigation and appearance

Open **Project → Options → Interaction** or **Appearance**. Choose a group in the bar below the ribbon. Changes are live. **Reset** restores just the active group. These are local preferences and leave the project and its Undo history unchanged.

| Group | What to adjust |
|---|---|
| **Navigation** | Orbit speed in degrees per pixel, zoom factor per wheel step, and the delay in milliseconds before a zoom settles. **Min. resolution** limits how far Auto FPS can reduce the linear resolution. Set it to 50% to allow at most a two-pixel step. |
| **Snap** | Rotation and scale increments and the distance in pixels for finding a snap target. The **Snap** menu also opens this group. Grid spacing stays in model units. |
| **Picking** | Vertex, edge and control-point hit radii in pixels, and the on-screen length of transform handles. |
| **Geometry edges** and **Mesh edges** | Set color, width and opacity independently. Use `auto` for mesh edges to keep automatic contrast. |
| **Selection** and **Control points** | Change the highlight color, width and opacity, the marker radius, or the colors of individual and shared points. |
| **Background** | Enter top and bottom colors as `#RRGGBB`. Use the same color twice for a solid background. |
| **Grid** and **Grid lines** | Change the target number of visible divisions, major-line interval, line color, width and opacity. These settings leave snap distances unchanged. |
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

Each accepted change takes one Undo step. Press **Esc** to close the controls.

For an unjoined pair, choose **Multipatch → Edit…** to review the boundaries before adding the join. Ordinary exterior boundaries need no join. [How interface orientation works](../explanation/multipatch.html)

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
| Open a project | Ctrl+O |
| Save | Ctrl+S |
| Save as | Ctrl+Shift+S |
| Capture a workspace image | Ctrl+Alt+S |
| Delete selected objects | Delete while the viewport or Scene has focus |
| Copy or paste objects between project tabs | Ctrl+C, Ctrl+V |
| Undo | Ctrl+Z |
| Redo | Ctrl+Shift+Z or Ctrl+Y |

## File formats

See [File formats](file-formats.html) for import and export support and the commands for each format.

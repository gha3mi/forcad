title: Studio controls

[TOC]

## Navigate and select

| Viewport action | Input |
| --- | --- |
| Orbit | Right-drag or Shift+middle-drag |
| Pan | Middle-drag |
| Zoom | Scroll |
| Fit all visible geometry | F |
| Restore the isometric view | R |
| Fit the selection | Shift+F |
| Add to selection | Shift+click |
| Toggle an item in the selection | Ctrl+click |
| Clear the selection or cancel area selection | Esc |
| Recall the last curve, surface, or volume | Ctrl+1, Ctrl+2, or Ctrl+3 |

[Select objects and features](../how-to/select-objects.html) shows where to switch between clicking, box selection and lasso selection, and how to pick faces or whole assemblies.

In the viewport's **Snap** menu, **Snap to closest point** projects a dragged control point onto a nearby visible patch. [Project a point in Fortran](../fortran/project-a-point.html) shows how to read its surface parameters and physical position.

## Explicit choices on the canvas

- **Extrude:** Pick a point, vertex, curve, edge, surface, or face. Drag its handle in the view plane, or enter all three world displacement components. Whole curves and surfaces remain linked to the result. Point traces and picks of subfeatures produce independent results.
- **Point construction:** Extrude traces a line, Revolve traces an exact rational arc, Sweep translates the exact path to the point, and Loft through ordered points produces a curve. Curves and surfaces still produce the next-dimensional result.
- **Fillet and chamfer:** Turn on Controls and select the interior corner of a planar degree-one curve. Drag the size handle or enter the radius or setback. The operation creates a separate exact curve; the original stays. ForCAD does not currently have a general surface or volume edge-blending operation.
- **Fill:** Pick four oriented curves or six oriented faces in the indicated parameter-boundary order. ForCAD validates compatible boundaries before creating the patch.
- **Extract:** Select a vertex, edge, or volume face, then extract independent exact NURBS geometry. Use the NURBS tool for sections inside a patch.

- **Delete or dissolve:** Select a whole curve, surface, volume, or mesh for Delete. When you select a point, edge, face, or cell, **Select whole** makes the scope explicit first. Dissolving a multipatch keeps its members. Existing joins and dependency checks still apply; Undo restores a successful deletion.
- **Color:** Select a whole shape or assembly, click **Color**, then choose a swatch or type a six-digit RGB hex value. The color changes on the model without leaving the canvas. Mesh colors are separate. Color edits can be undone.
- **Exact placement:** Select **Move**, then **Place XYZ** to move the visible pivot to an absolute world coordinate, in the displayed units. For local work, pick a control point and use its exact coordinates and weight, or enter points in the chosen drawing plane.
- **Large models:** While moving the view or a shape, Studio can display a lighter sampled mesh grid without changing the model. Cell editing and sections retain exact data.

- **Pull a face or surface:** Select it, then click the exact spot to move. Choose a radius in the displayed units, or explicitly select **Fit radius**. Drag **View** for free motion in the current view plane, **Normal** for the local face normal where available, or **X**, **Y**, **Z** for world axes. Enter all three direction components, including zeros, to use **Vector**. The chosen axis is retained when it points into the screen; drag up or down for depth. Release validates the edit. Existing pins and joins still apply.
- **Extend face:** Adds a joined patch outward along an eligible flat boundary's normal. This differs from reshaping the existing face. Select the face itself; hovering a face is not a selection.
- **Revolve:** Pick the profile and axis, then choose a signed angle with the slider or enter it exactly, including decimals. No angle is chosen in advance.
- **Pick a profile:** In Canvas Only, select the particular edge or face when the operation needs one. Studio does not substitute the last hovered face for a selected volume.


## Work in Parameter Space

Open **Patch → Parameter panels** with a curve, surface, or volume selected.

| Action | Input |
| --- | --- |
| Zoom or pan the parameter view | Scroll to zoom, middle-drag to pan |
| Orbit a volume’s parameter cube | Right-drag or Shift+middle-drag |
| Move a knot group | Choose **Knots**, then drag its handle |
| Change an exact knot value or its multiplicity | Use the [Patch ribbon commands](../how-to/edit-a-patch.html#refine-or-reparameterize) |

The [Chess tutorial](../tutorials/explore-studio.html#inspect-a-volume-patch) shows how the probe corresponds to a point on the geometry.

## Display the model

The **Display** menu in the viewport toolbar groups shading, presets and guides. **Control structure** makes the control lattice visible on selected geometry. **Clean preview** clears the construction guides. Turn on **Knot lines** to see knot boundaries on the physical patch.

| To see | Control |
| --- | --- |
| Continuous shaded faces | **View → Shaded** |
| Show or hide patch boundaries | Toggle **View → Edges** in **Shaded** mode. **Wireframe** always draws the outlines and remembers your shaded edge setting. |
| Geometry outlines | **View → Wireframe** |
| Adjust viewport detail | **View → Viewport quality**. Choose **Fast** for large scenes, **Balanced** for everyday work, **Fine** for smoother curves or **Presentation** for close-ups. |
| Keep navigation responsive | Enable **Fast navigation** for a lighter preview during orbit, pan and zoom. The viewport restores the selected quality when movement stops. |
| Interior mesh cells | [**Mesh → Cell layer**](../how-to/inspect-mesh-interior.html) |

### Review views you can share

In the viewport toolbar, open **Display → Saved views → Save current view**. This remembers the camera, layers and mesh section without changing model geometry or Undo. Choose **Add or edit view note** to leave a short instruction, such as “Check clearance at the outlet seam.” Use **Read view note** to reread it without moving the camera.

**Export saved view** creates a `.fcview.ini` file with the view and note, not the geometry, selection or project path. Send it alongside the matching project. The recipient opens that project, chooses **Import saved view**, then uses **Restore saved view** to see it. An import does not move the camera or replace an existing bookmark. New views keep the same model-space focus and framing on different screen sizes when the project units match. Older view files use relative framing. The Assistant can list saved review notes and save, restore or annotate a named view.

To change a patch’s color, select it in Scene and choose **View → Color**. **Translucent** lets you see overlapping geometry. Use the eye next to the Scene row to toggle visibility.

## Workspace

| Action | Shortcut |
| --- | --- |
| Open the interaction guide | F1 |
| Find a command | Ctrl+K |
| Find objects in Scene | Ctrl+F |
| Toggle Parameter panels | Shift+F11 |
| Toggle Assistant | Ctrl+Shift+A |
| Find a command from the canvas | Ctrl+K |
| Toggle fullscreen | F11 |
| Previous or next project tab | Ctrl+Shift+Tab or Ctrl+Tab |

The status bar at the bottom of the workspace gives selection details, command guidance, and feedback after edits.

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

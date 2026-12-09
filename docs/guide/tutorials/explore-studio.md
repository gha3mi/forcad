title: Explore a project in Studio

Open the bundled Chess project and follow one point from a volume's parameter
cube to its position on a chess piece. This exercise leaves the model intact.

## Open Chess

1. [Install and launch Studio](../how-to/install.html#launch-studio).
2. On Home, select **Chess** under **Samples**. The board and pieces appear in
   a project tab. The **Scene** tree lists the geometry.
3. Right-drag in the viewport to see the board from the side. Scroll in, then press **F** to fit the visible pieces again.

<figure class="doc-figure" markdown="1">

![ForCAD Studio Home screen with project actions and screenshot previews of the ten samples](../../media/studio-home.webp)

<figcaption>Choose the Chess preview to open the board and pieces.</figcaption>
</figure>

## Separate the viewport layers

**Saved views.** In **3D display → Saved views**, choose **Save current view** to bookmark a camera angle, layer setup, or mesh section. Saved views stay on this computer and belong to this project. Restoring one does not change geometry or use an Undo step. Save the project once before adding its first view. If a recall takes you away from useful work, choose **Back to previous view** to return without undoing a model edit.

In **3D display → Layers**, choose **Geometry**, **Knot lines**, **Control points**, or **Mesh** independently. Turn off Mesh to see the underlying CAD, or turn off Geometry to inspect the mesh or selected-patch guides without the surface. Hidden layers are not deleted or changed in the Scene tree. Equal-spacing parameter guides are under **Advanced guides** and do not duplicate physical knot lines when Knot lines is on.

## Measure viewport responsiveness

In **3D display → Responsiveness**, select **Start or reset recording**. Orbit,
pan or zoom, and pause between gestures. **Show measurements** reports the median
and 95th percentile of the latest 64 samples for each measure: first scene paint
after input, and return to normal detail after releasing the drag or stopping
the scroll. These are app paint times; they do not measure display hardware or
later background refinement. **Stop recording** keeps the results for this session.

## Inspect a volume patch

1. In **Scene**, find **Geometry → Volumes**. If the branch is collapsed,
   click its arrow. Select one named patch inside it and press **Shift+F**
   to frame that patch.
2. Select **Patch → Parameter panels**. You should now see **Parameter Space
   (U–V–W)** and **Basis Functions**.
3. In **Parameter Space**, select **Probe** and drag inside the cube. Open
   **Inspector** to see the normalized U, V, W inputs and the evaluated
   position in physical space. To place the probe exactly halfway along each
   direction, set all three inputs to `0.5`.
4. Select **W** at the top of **Parameter Space**. The plot title changes to
   **Basis Functions (W)**. Switch the plot to **First derivative**, then back
   to **Basis functions**, to compare the two at the same probe position.
5. Press **F** in the 3D viewport to frame the whole scene again.

<figure class="doc-figure" markdown="1">

![Selected Chess volume patch with its parameter cube, basis plot, and Inspector](../../media/studio-parameters.webp)

<figcaption>The parameter cube shows U, V, and W. The 3D viewport shows where the selected patch sits in the model.</figcaption>
</figure>

## Extend a planar assembly face

On an exterior planar face of a volume in a single assembly, right-click and choose
**Pull joined face**. Drag the handle outward, or type a positive distance in
the project's display units. Up/Down nudges by 0.1 display units, even if you're
looking straight at the face. The status bar shows the distance. Press **Enter**
after using the keyboard to open the construction preview. **Apply** creates
the joined volume as one undoable edit; **Esc** cancels an active pull before
the construction preview opens, and **Discard** closes that preview.

To inspect one physical boundary next, [select a volume face](../how-to/select-objects.html) and [measure it](../how-to/measure-geometry.html). To work from a blank project, [create your first box](../how-to/create-a-box.html).

## Work from a blank canvas

An ordinary launch opens a canvas with direct New, Open, Save, Undo, Fit and
viewer layers. **New** opens another untitled canvas without asking for a folder.
There is no ribbon or right-click menu in this view. Click
empty space to return to the create actions after modifying an object.
**Ctrl+Shift+F** switches to or from the expert workspace.

## Create and modify from the canvas

Use **Sketch** or **Draw box** without opening a ribbon tab. After sketching
two or more points, choose **Review**. Select a patch to show **Move** and
**Shape**, or click an exterior face of one assembly to show **Pull face**.
With compatible profiles, choose **Loft**. Reverse the last section in the
preview if needed. With a profile and a curve path, choose **Sweep**; the
preview names each role. Choose **Mesh**
for a selected patch or assembly, adjust the size slider, then **Estimate**
and **Generate**. Open the expert workspace only for advanced commands.

## Sketch a curve

Choose **Sketch** in **Create**. Click points on the XY plane. Use **Top view**
if the plane looks edge-on. Shift-drag from the first or last point to set its
Bezier handle. Press **Backspace** to remove the last point, **Enter** to review
and **Apply** to create the curve. Press **Esc** to leave the sketch unchanged.

## Build from canvas picks

Select one piece, choose **Loft**, **Sweep**, or **Join**, then click the
remaining inputs. Studio marks their roles on the canvas. **Review** shows
the proposed result before any edit. **Join** connects matching boundaries
of the original patches; it does not create duplicates. Select an assembly and
choose **Check joins** to see whether its seam constraints hold. **Cancel** preserves
the original model and its prior selection.

Use **Isolate** to see a selection without its surroundings and **Exit isolate**
to return to the previous view. **Export** reviews selected geometry for IGES, or exports
a selected mesh as VTK. On a selected mesh, **Check mesh** locates an
inverted or near-degenerate cell and shows its source patch. **Next check**
continues through the cells without checking the whole mesh at once.

Click the first section, then Shift-click the rest in loft order. In **Create →
From canvas picks**, choose **Loft picks**. Use **Flip last** to reverse the
last section’s U direction in the preview without modifying the source.
For **Sweep picks**, select a curve or surface first, then Shift-click the
path curve or edge. Review the preview before choosing **Apply**.
The original Loft and Sweep dialogs remain available for advanced settings.

## Place exact shapes without entering dimensions

Choose **Place shape**, then Point, Line, Rectangle, Circle, Arc, Cylinder
or Tube. Use the prompts to set endpoints, radii, and height by clicking in
the canvas, and apply the exact preview. **Draw box** remains a shortcut.
For a curved face, choose **Grab surface** and pull the material itself;
**Pull face** is the separate exact operation for adding a joined patch.

## Revolve and edit NURBS on the canvas

Pick a profile and choose **Revolve**. Click a straight curve or edge for
the axis, or click two vertices. Drag the angle to set its extent and
direction, then **Review** and **Apply**.

Pick a patch and choose **NURBS** to work in U, V or W without opening
the expert workspace. The position slider shows the native parameter.
Use **Insert knot**, **Remove knot**, **Elevate**, or **Split**. On a
joined patch, insertion, removal, and elevation use connected refinement.
If a mapped knot cannot be removed across every member, Studio keeps
the original model and tells you why. **Extract** previews a section, or
an exact face at an endpoint. **Linked** makes the extracted section follow
the source at that native parameter.

## Pick through overlapping patches

In **Select** mode, Alt-click where patches overlap. Repeat at the same spot
to cycle through the whole patches under the pointer. The status shows your
position in the list. This does not change ordinary face, edge, or mesh picks.

## Locate a reported seam problem

Open **Find problems** and choose a reported interface. Studio selects both
named member boundaries and frames the members when both are shown. It won’t
unhide geometry or change the assembly. The status shows the assembly,
interface, and two sides.

## Present the model

Choose **Toggle presentation** in the viewport display menu or Command
Finder. Editing guides and handles are hidden; the camera, selected objects,
and layer settings are not changed. Right-drag to orbit, middle-drag to pan,
and scroll to zoom. Press **Esc** in the viewport to return to editing.

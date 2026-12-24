title: Work in local coordinates
category: Construction

Use a working frame to build on an inclined face or enter dimensions along a part’s own axes.

1. Select a planar face and a straight edge that points along the intended X direction. Click **New coordinate frame** beside the working frame selector above the viewport. The face center supplies the origin, the face normal supplies Z and the edge sets X in the plane. Three vertices also work, in the order origin, positive X, then a point on the positive Y side of the XY plane.
2. Name the frame **Flange** in the bar below the ribbon. Switch between **Origin**, **X direction** and **Z normal** to check each vector in World coordinates. Choose **Create** or press **Enter**. To adjust a saved frame, use **Edit working frame** beside the selector. **Update** moves the linked geometry with the frame.
3. Choose **Create → Rectangle**. Entering an origin of `(0, 0, 0)` places it at the frame origin. Width and height follow local X and Y. A box also extends along local Z.
4. Use **Model → Move** to enter a displacement along those axes.
5. To place a patch or multipatch in another frame, select it and choose **Model → Align frames**. In the bar below the ribbon, **From** starts at the active frame. Choose **To** and click **Align** or press **Enter**. The source origin and axes map onto the destination origin and axes. The working frame stays selected.
6. Choose **World** in the frame selector above the viewport to resume global input. Switching frames leaves existing geometry in place. Saving the project preserves named frames and the active choice.

**Copy and deform.** Use **Model → Copies → Duplicate** for a copy in place. For a displacement, choose **Offset copy**, select the source in the bar below the ribbon, and enter the new name and X, Y, Z offsets in the displayed frame. Press **Enter** or **Copy** to create the patch, or **Esc** to leave without copying. **Model → Deform** fits a new control lattice along the active frame. Its binding stays fixed when the working frame changes.

### Move control points in the working frame

Show the control points and select the points to move. Open the arrow beside **Snap** above the viewport. Under **Control drag**, choose **Free** for a screen-plane drag, **X**, **Y** or **Z** for an axis, or **XY plane** to keep the grabbed control's local Z. The colored axis guides appear at the selected point. Orbit the view if the chosen axis points toward you or the XY plane appears edge-on.

For example, select a shared control on a tilted flange, choose **Z**, and drag along the blue axis until the status bar reports **5 mm**. The frame and starting point stay fixed for the gesture. Releasing the mouse moves the selected controls together in one Undo step. Amber points preview dependent controls at smooth joins.

The **Snap** menu also offers **Working grid**, **Vertices** and **Closest point**. Set **Grid spacing** in the project display units. Zooming can hide intermediate grid lines while the snap spacing stays fixed. A free drag snaps along both axes of the selected grid and keeps the proposed perpendicular coordinate. An **XY plane** constraint keeps the starting local Z, regardless of the visible grid. An axis drag rounds only that axis. Vertex and closest-point snapping use exact patch geometry and accept a target only if it lies on the selected axis or plane within model precision. Hold **Shift** to use the chosen snap target temporarily.

### Orient the grid and camera

Turn on **View → Guides → Grid**. In **View → Reference**, choose **Grid XY**, **Grid XZ** or **Grid YZ**. The grid also works in an empty project. Each plane passes through the active frame origin. Click **Look normal to the working grid** beside the working frame selector to align the camera with the chosen plane.

| Grid | Right on screen | Up on screen | Looking from |
| --- | --- | --- | --- |
| XY | +X | +Y | +Z |
| XZ | +X | +Z | −Y |
| YZ | +Y | +Z | +X |

The **World / Working** selector in **View → Reference** sets the reference for the next standard view. For example, **Working → Top** looks down the active frame’s Z axis with its X axis pointing right. Changing the frame or grid leaves the camera in place until a view is chosen. Switching views retains the current zoom and pan. Each open tab remembers its view.

The Assistant uses the same controls. For example, set the grid with `set_workspace` and `{"grid_plane":"XZ"}`, then use `set_camera` with `{"preset":"normal_to_grid"}`. For a standard view relative to the active frame, use `{"reference":"working","preset":"front"}`. Numeric yaw and pitch use World axes.

**Inspect a section.** Mesh sections can follow a working-frame axis or the active grid plane. A plane captured from a face stays fixed in World coordinates. See [Inspect a layer of volume mesh cells](inspect-mesh-interior.html) for offsets, flipping and cell picking.

**One operation.** For a rectangle or another planar primitive, choose **Use selection** in its placement field to orient that operation directly from the selected geometry.

**Assistant.** Ask for the available coordinate frames. A construction step can specify a saved name such as `"frame":"Flange"`, or supply a temporary frame. For example, a rectangle step for a tilted face is

```json
{"op":"rectangle","name":"Flange face","origin":[0,0,0],"values":[4,2,0],
 "frame":{"origin":[10,0,5],"x_direction":[1,0,1],"z_direction":[-1,0,1]}}
```

The Assistant can also pass a frame to `build_curved_volume`, `transform_scene` and `closest_point`. Those tools default to World. Closest-point positions use the requested frame and U/V/W remain native patch parameters. The Assistant accepts working-frame, grid and fixed mesh cuts through `set_mesh_view`. Its `section_offset` uses model units. Frame origins use model units. Axis directions and NURBS weights are dimensionless.

**Fortran API.** Pass the optional frame directly to a primitive constructor. This example creates the same tilted rectangle.

```fortran
program inclined_rectangle
    use forcad, only: rk, nurbs_surface, coordinate_frame, make_coordinate_frame
    implicit none
    type(nurbs_surface) :: face
    type(coordinate_frame) :: flange
    logical :: ok

    call make_coordinate_frame([10._rk,0._rk,5._rk], [1._rk,0._rk,1._rk], &
                               [-1._rk,0._rk,1._rk], flange, ok)
    if (.not.ok) error stop "Invalid frame"
    call face%set_tetragon([4._rk,2._rk], [2,2], frame=flange)
end program
```

To use the same XZ orientation in Fortran, import `plane_xz` from `forcad` and assign `section = flange%on_plane(plane_xz)` to another `coordinate_frame`.

The block and radial multipatch builders accept the same `frame=` argument. Define all block bounds or radial stations in that one local system. For deformation, `lattice%fit(points,error,frame=flange)` takes world-space 3D controls and fits the lattice along the frame axes.

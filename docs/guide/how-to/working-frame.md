title: Work in local coordinates
category: Construction

Use a working frame to build on an inclined face or enter dimensions along a part’s own axes.

1. Select a planar face and a straight edge that points along the intended X direction. Choose **Create → Coordinates → New frame**. The face center supplies the origin, the face normal supplies Z and the edge sets X in the plane. Three vertices also work, in the order origin, positive X, then a point on the positive Y side of the XY plane.
2. Check the origin and axis directions in World coordinates. Give the frame a name such as **Flange** and choose **Create and use**. The colored axes in the viewport mark its origin.
3. Choose **Create → Rectangle**. Entering an origin of `(0, 0, 0)` places it at the frame origin. Width and height follow local X and Y. A box also extends along local Z.
4. Use **Model → Move** to enter a displacement along those axes. To place an existing patch or multipatch in another frame, activate its source frame and choose **Model → Align frames**. Select the destination and apply.
5. Choose **World** in the frame selector above the viewport to resume global input. Switching frames leaves existing geometry in place. Saving the project preserves named frames and the active choice.

**Copy and deform.** In **Create → Copy patch**, offsets follow the axes named in the dialog. **Model → Deform** fits a new control lattice along the active frame. Its binding stays fixed when the working frame changes.

**Inspect a section.** Enable **Working grid** and use **View → Normal to XY** to look straight at the active working plane. On a visible volume mesh, choose **Cut X**, **Cut Y** or **Cut Z** to cut perpendicular to that frame axis. Drag the slider for a percentage of the visible mesh extent, or enter a signed **Offset** in display units and press Enter. The offset is measured from the frame origin. U/V/W cell layers still follow the patch directions.

**One operation.** For a rectangle or another planar primitive, choose **Use selection** in its placement field to orient that operation directly from the selected geometry.

**Assistant.** Ask for the available coordinate frames. A construction step can specify a saved name such as `"frame":"Flange"`, or supply a temporary frame. For example, a rectangle step for a tilted face is

```json
{"op":"rectangle","name":"Flange face","origin":[0,0,0],"values":[4,2,0],
 "frame":{"origin":[10,0,5],"x_direction":[1,0,1],"z_direction":[-1,0,1]}}
```

The Assistant can also pass a frame to `build_curved_volume`, `transform_scene` and `closest_point`. Those tools default to World. Closest-point positions use the requested frame and U/V/W remain native patch parameters. A mesh cut uses the active working frame and accepts `section_offset` in model units. Frame origins use model units. Axis directions and NURBS weights are dimensionless.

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

The block and radial multipatch builders accept the same `frame=` argument. Define all block bounds or radial stations in that one local system. For deformation, `lattice%fit(points,error,frame=flange)` takes world-space 3D controls and fits the lattice along the frame axes.

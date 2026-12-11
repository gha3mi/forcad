title: Work in local coordinates
category: Construction

Use a working frame to build on an inclined face or enter dimensions along a part’s own axes.

1. Select a planar face and a straight edge that points along the intended X direction. Choose **Create → Coordinates → New frame**. The face center supplies the origin, the face normal supplies Z and the edge sets X in the plane. Three vertices also work, in the order origin, positive X, then a point on the positive Y side of the XY plane.
2. Check the origin and axis directions in World coordinates. Give the frame a name such as **Flange** and choose **Create and use**. The colored axes in the viewport mark its origin.
3. Choose **Create → Rectangle**. Entering an origin of `(0, 0, 0)` places it at the frame origin. Width and height follow local X and Y. A box also extends along local Z.
4. Use **Model → Move** to enter a displacement along those axes. To place an existing patch or multipatch in another frame, activate its source frame and choose **Model → Align frames**. Select the destination and apply.
5. Choose **World** in the frame selector above the viewport to resume global input. Switching frames leaves existing geometry in place. Saving the project preserves named frames and the active choice.

**One operation.** For a rectangle or another planar primitive, choose **Use selection** in its placement field to orient that operation directly from the selected geometry.

**Assistant.** Ask for the available coordinate frames. A construction step can specify a saved name such as `"frame":"Flange"`, or supply a temporary frame. For example, a rectangle step for a tilted face is

```json
{"op":"rectangle","name":"Flange face","origin":[0,0,0],"values":[4,2,0],
 "frame":{"origin":[10,0,5],"x_direction":[1,0,1],"z_direction":[-1,0,1]}}
```

Assistant coordinates default to World when the request omits a frame. Frame origins use model units. Axis directions and NURBS weights are dimensionless.

**Fortran API.** Build a shape in local coordinates and apply the frame once. This example creates the same tilted rectangle.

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
    call face%set_tetragon([4._rk,2._rk], [2,2])
    call face%transform(flange%axes, flange%origin)
end program
```

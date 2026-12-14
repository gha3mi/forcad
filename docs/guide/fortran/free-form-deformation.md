title: Apply free-form deformation to a patch control net
category: Geometry editing

This example bends a planar quadratic curve into 3D. A translated working frame tilts its local Z axis toward world Y and Z. Moving the middle U row of the lattice by five units along that axis raises the middle control while the end controls stay pinned.

```fortran
program bend_curve
    use forcad, only: rk, nurbs_curve, nurbs_control_lattice, coordinate_frame, make_coordinate_frame
    implicit none
    type(nurbs_curve) :: curve
    type(nurbs_control_lattice) :: lattice
    type(coordinate_frame) :: frame
    real(rk) :: xy(3,2), midpoint(3)
    real(rk), allocatable :: edited(:,:), local_position(:)
    character(:), allocatable :: error
    logical :: ok

    xy(:,1) = [0.0_rk, 1.0_rk, 2.0_rk]
    xy(:,2) = 2.0_rk
    call curve%set(degree=2, nc=3, Xc=xy)
    call make_coordinate_frame([10.0_rk, 2.0_rk, -1.0_rk], &
                               [1.0_rk, 0.0_rk, 0.0_rk], &
                               [0.0_rk, 0.6_rk, 0.8_rk], frame, ok)
    if (.not.ok) error stop 'Invalid frame'
    call lattice%fit(curve%get_Xc(), error, nc=[3,3,3], frame=frame, spatial=.true.)
    if (len(error)>0) error stop error

    frame = lattice%get_frame()
    local_position = lattice%handle_position(14, frame)
    print '(a,3f8.3)', 'Handle 14 in the working frame = ', local_position
    call lattice%edit_handle(14, error, row=1, offset=[0.0_rk, 0.0_rk, 5.0_rk], weight=2.0_rk, frame=frame)
    if (len(error)>0) error stop error
    call lattice%evaluate(edited, error, pinned=[.true.,.false.,.true.])
    if (len(error)>0) error stop error
    call curve%modify_Xc(edited, spatial=.true.)
    if (.not.curve%err%ok) error stop 'Could not update the curve'

    midpoint = curve%cmp_Xg(0.5_rk)
    print '(a,3f8.3)', 'Middle control in world XYZ = ', edited(2,:)
    print '(a,3f8.3)', 'Curve midpoint in world XYZ = ', midpoint
end program
```

The middle control moves from world `(1, 2, 0)` to `(1, 3.2, 1.6)`. The quadratic curve passes through `(1, 2.6, 0.8)` at its midpoint. The patch keeps its degree, knots and weights. Only the lattice row receives the new weight.

Supply one world-coordinate row per control. With `spatial=.true.`, fitting fills missing Y or Z coordinates with zero and evaluation returns world XYZ. The default fit retains the original coordinate count. A fit with a frame requires XYZ controls or `spatial=.true.`. Use `modify_Xc(edited, spatial=.true.)` to replace planar or one-coordinate patch controls with the evaluated XYZ coordinates. Flat lattice axes bind at their midpoint.

## Choose a handle or row

Handle indices are one-based with U varying fastest. In the example, `row=1` selects handles 13, 14 and 15. Use `row=2` for V, `row=3` for W, or omit `row` to edit one handle. Supply `position` to place the selected handle at an absolute point, or `offset` to move it by a vector. Other handles in the chosen row move by the same displacement. Supply `weight` alone for a weight-only edit.

`handle_position` and `edit_handle` use World by default. Pass the captured frame or another valid frame explicitly for local coordinates. Its origin applies to positions and its axes determine the direction of offsets. Refining the lattice preserves the captured fit frame.

For a multipatch, concatenate the member control nets before fitting, split the returned rows back into their respective patches, and validate the assembly’s joins. Every preview starts from the original geometry controls.

## Refine the control lattice

Insert a knot in U, raise the degree in V and change the parameter bounds in W. Reuse the same pinning when evaluating the new lattice.

```fortran
call lattice%volume%insert_knots(dir=1, Xth=[0.5_rk], r=[1])
call lattice%volume%elevate_degree(dir=2, t=1)
lattice%volume = lattice%volume%reparameterize(dir=3, a=-1.0_rk, b=1.0_rk)
call lattice%evaluate(edited, error, pinned=[.true.,.false.,.true.])
if (len(error)>0) error stop error
```

The binding keeps each source control at its relative position in the parameter interval. Query `get_nc()`, `get_Xc()` and `get_Wc()` on the volume again after changing the basis, because handle indices can change. For coarsening, use the volume’s `remove_knots` or `reduce_degree` and check how many steps ForCAD accepted.

See [Apply free-form deformation in Studio](../how-to/free-form-deformation.html).

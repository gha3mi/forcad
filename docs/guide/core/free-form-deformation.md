title: Apply free-form deformation to a patch control net
category: Geometry editing

This example bends a planar quadratic curve into 3D. A translated working frame tilts its local Z axis toward world Y and Z. Moving the middle U row of the lattice by five units along that axis raises the middle control while the end controls stay pinned.

```fortran
program bend_curve
    use forcad_core, only: rk, curve, lattice, frame
    implicit none(type, external)

    type(curve) :: profile
    type(lattice) :: cage
    type(frame) :: fixture
    real(rk) :: xy(3,2), midpoint(3)
    real(rk), allocatable :: edited(:,:), local_position(:)
    character(:), allocatable :: error
    logical :: ok

    xy(:,1) = [0.0_rk, 1.0_rk, 2.0_rk]
    xy(:,2) = 2.0_rk
    call profile%define(degree=2, counts=3, points=xy)
    call fixture%define([10.0_rk, 2.0_rk, -1.0_rk], &
                               [1.0_rk, 0.0_rk, 0.0_rk], &
                               [0.0_rk, 0.6_rk, 0.8_rk], ok)
    if (.not. ok) error stop "Invalid frame"
    call cage%fit(profile%control_points(), error, nc=[3,3,3], frame=fixture, spatial=.true.)
    if (len(error) > 0) error stop error

    fixture = cage%frame()
    local_position = cage%handle_position(14, fixture)
    print "(a,3f8.3)", "Handle 14 in the working frame = ", local_position
    call cage%edit_handle(14, error, row=1, offset=[0.0_rk, 0.0_rk, 5.0_rk], weight=2.0_rk, frame=fixture)
    if (len(error) > 0) error stop error
    call cage%evaluate(edited, error, pinned=[.true.,.false.,.true.])
    if (len(error) > 0) error stop error
    call profile%set_control_points(edited, spatial=.true.)
    if (.not. profile%err%ok) error stop "Could not update the curve"

    midpoint = profile%evaluate(0.5_rk)
    print "(a,3f8.3)", "Middle control in world XYZ = ", edited(2,:)
    print "(a,3f8.3)", "Curve midpoint in world XYZ = ", midpoint
end program bend_curve
```

The middle control moves from world `(1, 2, 0)` to `(1, 3.2, 1.6)`. The quadratic curve passes through `(1, 2.6, 0.8)` at its midpoint. The patch keeps its degree, knots and weights. Only the lattice row receives the new weight.

Supply one world-coordinate row per control. With `spatial=.true.`, fitting fills missing Y or Z coordinates with zero and evaluation returns world XYZ. The default fit retains the original coordinate count. A fit with a frame requires XYZ controls or `spatial=.true.`. Use `set_control_points(edited, spatial=.true.)` to replace planar or one-coordinate patch controls with the evaluated XYZ coordinates. Flat lattice axes bind at their midpoint.

## Choose a handle or row

Handle indices are one-based with U varying fastest. In the example, `row=1` selects handles 13, 14 and 15. Use `row=2` for V, `row=3` for W, or omit `row` to edit one handle. Supply `position` to place the selected handle at an absolute point, or `offset` to move it by a vector. Other handles in the chosen row move by the same displacement. Supply `weight` alone for a weight-only edit.

`handle_position` and `edit_handle` use World by default. Pass the captured frame or another valid frame explicitly for local coordinates. Its origin applies to positions and its axes determine the direction of offsets. Refining the lattice preserves the captured fit frame.

For a multipatch, concatenate the member control nets before fitting, split the returned rows back into their respective patches, and validate the assembly’s joins. For independent trials, evaluate each deformation against the same original control net.

## Refine the control lattice

Insert a knot in U, raise the degree in V and change the parameter bounds in W. Reuse the same pinning when evaluating the new lattice.

```fortran
call cage%volume%insert_knots(direction=1, knots=[0.5_rk], multiplicity=[1])
call cage%volume%elevate_degree(direction=2, degree_steps=1)
cage%volume = cage%volume%reparameterize(direction=3, a=-1.0_rk, b=1.0_rk)
call cage%evaluate(edited, error, pinned=[.true.,.false.,.true.])
if (len(error) > 0) error stop error
```

The binding keeps each source control at its relative position in the parameter interval. Query `control_count()`, `control_points()` and `stored_weights()` on the volume again after changing the basis, because handle indices can change. For coarsening, use the volume’s `remove_knots` or `reduce_degree` and check how many steps ForCAD accepted.

See [Apply free-form deformation in Studio](../studio/free-form-deformation.html).

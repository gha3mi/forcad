title: Move a volume control point
category: Patch editing

Raise one corner of a unit cube from 1 to 1.25 along Z. The cube has two controls in each parameter direction. Its last control, shown as **2, 2, 2** in Studio, is row 8 in the public API.

```fortran
program move_volume_control
    use forcad, only: rk, nurbs_volume
    implicit none
    type(nurbs_volume) :: block
    real(rk), allocatable :: corner(:)

    call block%set_hexahedron(L=[1.0_rk, 1.0_rk, 1.0_rk], nc=[2, 2, 2])
    if (.not. block%err%ok) error stop "Could not create the block"
    call block%modify_Xc(X=1.25_rk, num=8, dir=3)
    if (.not. block%err%ok) error stop "Could not edit the coordinate"

    corner = block%cmp_Xg([1.0_rk, 1.0_rk, 1.0_rk])
    print '(3f8.3)', corner
end program move_volume_control
```

The program prints `1.000 1.000 1.250`. The block uses implicit unit weights throughout the edit. In `modify_Xc`, `dir=3` selects the physical coordinate Z. The parameter direction W indexes the control lattice. See [control array ordering](../reference/api.html#patch-data-and-evaluation) for the row number on a larger lattice.

## Move along a working-frame axis and snap to a grid

Here local X points along world Y. Move the corner 0.63 model units along local X, then snap that coordinate to the nearest half-unit measured from the frame origin. The local Y and Z coordinates stay fixed.

```fortran
program snap_volume_corner
    use forcad, only: rk, nurbs_volume, coordinate_frame, make_coordinate_frame
    implicit none
    type(nurbs_volume) :: block
    type(coordinate_frame) :: frame
    real(rk), allocatable :: controls(:,:)
    real(rk) :: candidate(3), target(3)
    logical, parameter :: x_only(3) = [.true., .false., .false.]
    logical :: ok

    call block%set_hexahedron(L=[1.0_rk, 1.0_rk, 1.0_rk], nc=[2,2,2])
    if (.not.block%err%ok) error stop 'Could not create the block'
    controls = block%get_Xc()
    call make_coordinate_frame([1.0_rk, 0.25_rk, 0.0_rk], &
                               [0.0_rk, 1.0_rk, 0.0_rk], &
                               [0.0_rk, 0.0_rk, 1.0_rk], frame, ok)
    if (.not.ok) error stop 'Invalid frame'
    call frame%resolve_edit(controls(8,:), candidate, ok, offset=[0.63_rk, 0.0_rk, 0.0_rk])
    if (.not.ok) error stop 'Invalid offset'
    call frame%grid_point(candidate, 0.5_rk, target, ok, axes=x_only)
    if (.not.ok) error stop 'Invalid grid'
    if (.not.frame%accepts_displacement(target-controls(8,:), x_only, 1.0e-12_rk)) error stop 'Off axis'
    controls(8,:) = target
    call block%modify_Xc(controls)
    if (.not.block%err%ok) error stop 'Could not update the controls'
    print '(3f8.3)', block%get_Xc(8)
end program snap_volume_corner
```

The program prints world coordinates `1.000 1.750 1.000`. To place the same corner directly, call `resolve_edit` with `position=[1.5_rk, 0.0_rk, 1.0_rk]`. A local position includes the frame origin and an offset uses only its axes. Passing a zero offset or re-entering the current local position preserves the original world coordinates exactly.

Omit `axes` from `grid_point` to snap all three local coordinates. Halfway values snap away from the frame origin. To check a candidate from another source, pass its world displacement to `accepts_displacement`. The tolerance is the allowed distance in model units from the selected local axis or plane.

**Studio equivalent.** [Move a control point](../how-to/change-control-point.html) shows the same edit in the coordinate table.

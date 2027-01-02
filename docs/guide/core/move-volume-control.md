title: Move a volume control point
category: Patch editing

Raise one corner of a unit cube from 1 to 1.25 along Z. The cube has two controls in each parameter direction. Its last control, shown as **2, 2, 2** in Studio, is row 8 in the public API.

```fortran
program move_volume_control
    use forcad_core, only: rk, volume
    implicit none(type, external)

    type(volume) :: block
    real(rk), allocatable :: corner(:)

    call block%box(lengths=[1.0_rk, 1.0_rk, 1.0_rk], counts=[2, 2, 2])
    if (.not. block%err%ok) error stop "Could not create the block"
    call block%set_control_points(value=1.25_rk, index=8, coordinate=3)
    if (.not. block%err%ok) error stop "Could not edit the coordinate"

    corner = block%evaluate([1.0_rk, 1.0_rk, 1.0_rk])
    print "(3f8.3)", corner
end program move_volume_control
```

The program prints `1.000 1.000 1.250`. The block uses implicit unit weights throughout the edit. In `set_control_points`, `coordinate=3` selects the physical coordinate Z. The parameter direction W indexes the control lattice. See [control array ordering](../api/operations.html#patch-data-and-evaluation) for the row number on a larger lattice.

## Move along a working-frame axis and snap to a grid

Here local X points along world Y. Move the corner 0.63 model units along local X, then snap that coordinate to the nearest half-unit measured from the frame origin. The local Y and Z coordinates stay fixed.

```fortran
program snap_volume_corner
    use forcad_core, only: rk, volume, frame
    implicit none(type, external)

    type(volume) :: block
    type(frame) :: fixture
    real(rk), allocatable :: controls(:,:)
    real(rk) :: candidate(3), target(3)
    logical, parameter :: x_only(3) = [.true., .false., .false.]
    logical :: ok

    call block%box(lengths=[1.0_rk, 1.0_rk, 1.0_rk], counts=[2,2,2])
    if (.not. block%err%ok) error stop "Could not create the block"
    controls = block%control_points()
    call fixture%define([1.0_rk, 0.25_rk, 0.0_rk], &
                               [0.0_rk, 1.0_rk, 0.0_rk], &
                               [0.0_rk, 0.0_rk, 1.0_rk], ok)
    if (.not. ok) error stop "Invalid frame"
    call fixture%resolve_edit(controls(8,:), candidate, ok, offset=[0.63_rk, 0.0_rk, 0.0_rk])
    if (.not. ok) error stop "Invalid offset"
    call fixture%grid_point(candidate, 0.5_rk, target, ok, axes=x_only)
    if (.not. ok) error stop "Invalid grid"
    if (.not. fixture%accepts_displacement(target-controls(8,:), x_only, 1.0e-12_rk)) error stop "Off axis"
    controls(8,:) = target
    call block%set_control_points(controls)
    if (.not. block%err%ok) error stop "Could not update the controls"
    print "(3f8.3)", block%control_points(8)
end program snap_volume_corner
```

The program prints world coordinates `1.000 1.750 1.000`. To place the same corner directly, call `resolve_edit` with `position=[1.5_rk, 0.0_rk, 1.0_rk]`. A local position includes the frame origin and an offset uses only its axes. Passing a zero offset or re-entering the current local position preserves the original world coordinates exactly.

Omit `axes` from `grid_point` to snap all three local coordinates. Halfway values snap away from the frame origin. To check a candidate from another source, pass its world displacement to `accepts_displacement`. The tolerance is the allowed distance in model units from the selected local axis or plane.

**Studio equivalent.** [Move a control point](../studio/change-control-point.html) shows the same edit in the coordinate table.

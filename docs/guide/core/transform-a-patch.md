title: Transform a patch about a pivot
category: Patch editing

Turn a block through 90° about a vertical line through `(1, 0, 0)`, then move it up by 3 units. Set the rotation in radians and pass the placement to the patch.

```fortran
program transform_a_patch
    use forcad_core, only: rk, volume, transform
    implicit none(type, external)

    type(volume) :: part
    type(transform) :: turn
    logical :: ok
    real(rk) :: corner(3)
    real(rk), parameter :: origin(3) = [1.0_rk,0.0_rk,0.0_rk], shift(3) = [0.0_rk,0.0_rk,3.0_rk]

    call part%box(lengths=[2.0_rk,1.0_rk,1.0_rk], counts=[2,2,2])
    if (.not. part%err%ok) error stop "Could not build the part"
    call turn%set_axis_rotation([0.0_rk,0.0_rk,1.0_rk],acos(-1.0_rk)/2,ok)
    if (.not. ok) error stop "Invalid rotation"
    turn%pivot = origin
    turn%offset = shift
    call part%transform(turn)
    if (.not. part%err%ok) error stop "Could not transform the part"
    corner = part%evaluate([1.0_rk,0.0_rk,0.0_rk])
    print "(3f8.3)", corner
end program transform_a_patch
```

To express the same operation in a [working frame](spline-geometry.html#working-frames), supply the pivot, rotation and offset in local coordinates. For a `frame` named `tilted`, insert `call turn%resolve_frame(tilted)` just before `call part%transform(turn)`. Resolve the transform once. Its new pivot includes the frame origin, while its offset uses the axes alone.

In the world frame, the corner originally at `(2, 0, 0)` moves to `(1, 1, 3)`. For a point \(\mathbf{x}\), the map is \(\mathbf{c}+A(\mathbf{x}-\mathbf{c})+\mathbf{t}\), where `pivot` is \(\mathbf{c}\) and `offset` is \(\mathbf{t}\). Both optional vectors default to zero.

A diagonal matrix scales the coordinate axes. Use a square matrix with the same dimension as the physical coordinates. The operation updates the controls and any previously sampled geometry in place. To move connected members together, call the assembly’s `transform` with the same arguments.

## Align two frames

To move a part between [working frames](../studio/working-frame.html) in Studio, use **Model → Align frames**. In Fortran, pass two `frame` values to [`%align`](../../type/spatial_transform.html). The returned translation already accounts for both origins. Use it with the default pivot.

```fortran
type(transform) :: placement
call placement%align(source, target)
call part%transform(placement)
```

Here `placement%linear` is a `real(rk)` matrix of shape `(3,3)` and `placement%offset` is a `real(rk)` vector of length 3. A point at the source origin moves to the target origin, and the source axes rotate onto the target axes.

## Mirror and pattern copies

Use a `pattern` to place copies about an arbitrary plane or axis. The original plus seven additional copies divide a full turn into eight 45° steps. The first copy begins at 45° and the last at 315°.

```fortran
program circular_copies
    use forcad_core, only: rk, volume, pattern, circular_pattern, &
        pattern_full, transform, diagnostic
    implicit none(type, external)

    type(volume) :: original, copies(7)
    type(pattern) :: layout
    type(transform) :: placement
    type(diagnostic) :: issue
    logical :: ok
    integer :: i

    call original%box(lengths=[2.0_rk,1.0_rk,1.0_rk], counts=[2,2,2])
    layout = pattern(mode=circular_pattern, copies=size(copies), spacing=pattern_full, &
        origin=[-2.0_rk,0.0_rk,0.0_rk], direction=[0.0_rk,1.0_rk,1.0_rk])
    do i = 1, size(copies)
        copies(i) = original
        call layout%placement(i, placement, ok, diagnostic=issue)
        if (.not. ok) error stop issue%get_message()
        call copies(i)%transform(placement)
        if (.not. copies(i)%err%ok) error stop copies(i)%err%get_message()
    end do
end program circular_copies
```

| Mode | Inputs | Spacing |
| --- | --- | --- |
| `mirror_copy` | `origin` is a point on the plane and `direction` is its normal. | One reflected copy. |
| `linear_pattern` | `direction` gives the displacement vector. | `pattern_step` uses that vector between copies. `pattern_extent` places the last copy at the supplied displacement. |
| `circular_pattern` | `origin` is a point on the axis and `direction` sets its positive sense by the right-hand rule. | `pattern_step` and `pattern_extent` take a signed rotation in radians. `pattern_full` includes the original once and uses the sign of `rotation` to choose direction. |

`copies` always counts additional instances. Each index starts from the original geometry. A tilted placement can embed a planar curve or surface in 3D. A mirrored volume keeps its original handedness by reversing its three parameter directions. Call its `sample` method if a new sample grid is needed.

For a signed distance along a direction, set `layout%direction = layout%displacement(axis, distance)`. For an assembly, prepare the placement once per copy and apply it to each member. To repeat the placement on an array named `members`, declare an equally sized array `placed` and an integer `j`, then use this loop after the `%placement` check.

```fortran
do j = 1, size(members)
    placed(j) = members(j)
    call placed(j)%transform(placement)
    if (.not. placed(j)%err%ok) error stop placed(j)%err%get_message()
end do
```

For reflected volumes, use `layout%join` to map the interface sides and derivative data before connecting the new members. See [pattern diagnostics](../api/diagnostics-geometry.html#mirror-and-patterns).

**Studio equivalent.** [Mirror or pattern geometry](../studio/pattern-geometry.html).

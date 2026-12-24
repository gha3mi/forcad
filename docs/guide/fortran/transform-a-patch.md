title: Transform a patch about a pivot
category: Patch editing

Turn a block through 90° about a vertical line through `(1, 0, 0)`, then move it up by 3 units. Pass one matrix and the two vectors to `transform`. The `rotation` helper takes X, Y and Z angles in degrees.

```fortran
program transform_a_patch
    use forcad, only: rk, nurbs_volume, rotation
    implicit none
    type(nurbs_volume) :: part
    real(rk) :: turn(3,3), corner(3)
    real(rk), parameter :: origin(3) = [1._rk,0._rk,0._rk], shift(3) = [0._rk,0._rk,3._rk]

    call part%set_hexahedron(L=[2._rk,1._rk,1._rk], nc=[2,2,2])
    if (.not. part%err%ok) error stop "Could not build the part"
    turn = rotation(alpha=0._rk, beta=0._rk, theta=90._rk)
    call part%transform(linear=turn, center=origin, translation=shift)
    if (.not. part%err%ok) error stop "Could not transform the part"
    corner = part%cmp_Xg([1._rk,0._rk,0._rk])
    print '(3f8.3)', corner
end program
```

To express the same operation in a working frame, store the matrix, displacement and pivot in variables of kind `rk`. Call `frame%resolve_affine(linear, displacement, pivot)` once, then pass the converted values to the patch or multipatch `transform` method. The displacement follows the frame axes. The pivot also includes its origin.

The corner originally at `(2, 0, 0)` moves to `(1, 1, 3)`. For a point \(\mathbf{x}\), the map is \(\mathbf{c}+A(\mathbf{x}-\mathbf{c})+\mathbf{t}\), where `center` is \(\mathbf{c}\) and `translation` is \(\mathbf{t}\). Both optional vectors default to zero.

A diagonal matrix scales the coordinate axes. Use a square matrix with the same dimension as the physical coordinates. The operation updates the controls and any previously sampled geometry in place. To move connected members together, call the assembly’s `transform` with the same arguments.

## Align two frames

To move a part between [working frames](../how-to/working-frame.html) in Studio, use **Model → Align frames**. In Fortran, pass two `coordinate_frame` values to [`align_frames`](../../proc/align_frames.html). The returned translation already accounts for both origins. Use it with the default pivot.

```fortran
call align_frames(source, target, linear, offset)
call part%transform(linear=linear, translation=offset)
```

Here `linear` is a `real(rk)` matrix of shape `(3,3)` and `offset` is a `real(rk)` vector of length 3. A point at the source origin moves to the target origin, and the source axes rotate onto the target axes.

## Mirror and pattern copies

Use a `geometry_pattern` to place copies about an arbitrary plane or axis. For example, distribute the original volume and seven copies evenly about a tilted axis:

```fortran
program circular_copies
    use forcad, only: rk, nurbs_volume, geometry_pattern, circular_pattern, pattern_full, apply_pattern_placement
    implicit none
    type(nurbs_volume) :: original, copies(7)
    type(geometry_pattern) :: pattern
    character(:), allocatable :: error
    integer :: i

    call original%set_hexahedron(L=[2._rk,1._rk,1._rk], nc=[2,2,2])
    pattern = geometry_pattern(mode=circular_pattern, copies=size(copies), spacing=pattern_full, &
        origin=[-2._rk,0._rk,0._rk], direction=[0._rk,1._rk,1._rk])
    do i = 1, size(copies)
        copies(i) = original
        call apply_pattern_placement(copies(i), pattern, i, error)
        if (len(error) > 0) error stop error
    end do
end program
```

| Mode | Inputs | Spacing |
| --- | --- | --- |
| `mirror_copy` | `origin` is a point on the plane and `direction` is its normal. | One reflected copy. |
| `linear_pattern` | `direction` gives the displacement vector. | `pattern_step` uses that vector between copies. `pattern_extent` places the last copy at the supplied displacement. |
| `circular_pattern` | `origin` is a point on the axis and `direction` sets its positive sense by the right-hand rule. | `pattern_step` and `pattern_extent` take a signed angle in degrees. `pattern_full` includes the original once and uses the sign of `angle` to choose direction. |

`copies` always counts additional instances. Each index starts from the original geometry. A tilted placement can embed a planar curve or surface in 3D. A mirrored volume keeps its original handedness by reversing its three parameter directions. Call its `create` method if a new sample grid is needed.

For a signed distance along a direction, set `pattern%direction = pattern_displacement(axis, distance)`. For an assembly, prepare the placement once per copy and apply it to each member. This subroutine returns the placed volumes in the same order as the inputs.

```fortran
subroutine copy_members(pattern, i, members, placed)
    use forcad, only: rk, nurbs_volume, geometry_pattern, pattern_transform, pattern_placement
    use fordebug, only: debug
    implicit none
    type(geometry_pattern), intent(in) :: pattern
    integer, intent(in) :: i
    type(nurbs_volume), intent(in) :: members(:)
    type(nurbs_volume), intent(out) :: placed(size(members))
    type(pattern_transform) :: placement
    type(debug) :: issue
    real(rk) :: linear(3,3), offset(3), pivot(3)
    character(:), allocatable :: error
    integer :: j

    call pattern_placement(pattern, i, linear, offset, pivot, error, prepared=placement)
    if (len(error) > 0) error stop error
    do j = 1, size(members)
        placed(j) = members(j)
        call placement%apply(placed(j), issue)
        if (.not. issue%ok) error stop issue%get_message()
    end do
end subroutine
```

For reflected volumes, use `pattern_join` to map the interface sides and derivative data before connecting the new members. See [pattern diagnostics](../reference/api.html#mirror-and-patterns).

**Studio equivalent.** [Mirror or pattern geometry](../how-to/pattern-geometry.html).

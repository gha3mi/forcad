title: Sweep a curve along a path
category: Construction

Move a tilted line along a circular path. The lower endpoint follows the path and the upper endpoint retains its offset of one unit along both X and Z.

Set `origin` to the point on the profile that should coincide with the start of the path. The [`surface%sweep` method](../../type/nurbs_surface.html) translates the profile along the path. The profile, path and origin can have different coordinate counts. The result uses the largest count, with missing trailing coordinates treated as zero.

```fortran
program sweep_a_line
    use forcad_core, only: rk, curve, surface
    implicit none(type, external)

    type(curve) :: edge, rail
    type(surface) :: wall
    real(rk) :: ends(2, 3)

    call rail%circle(center=[0.0_rk, 0.0_rk, 0.0_rk], radius=2.0_rk)
    ends(1,:) = [2.0_rk, 0.0_rk, 0.0_rk]
    ends(2,:) = [3.0_rk, 0.0_rk, 1.0_rk]
    call edge%define(knots_u=[0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], points=ends, degree=1)
    if (.not. rail%err%ok .or. .not. edge%err%ok) error stop "Could not create the curves"
    call wall%sweep(edge, rail, origin=ends(1,:))
    if (.not. wall%err%ok) error stop "Sweep failed"
    print "(3f8.3)", wall%evaluate(parameters=[1.0_rk, 0.5_rk])
end program sweep_a_line
```

Halfway around the path, the upper end is at `(-1, 0, 1)`.

## Follow the tangent

Import `minimum_twist` from `forcad_core` and set `transport=minimum_twist` to carry the starting orientation around a bend. In the example above, a radial section stays radial as it travels around the circle.

```fortran
call wall%sweep(edge, rail, transport=minimum_twist, tolerance=0.001_rk, origin=ends(1,:), &
                    reference=[0.0_rk, 0.0_rk, 1.0_rk])
```

Choose the orientation rule to suit the path.

| Rule | Behavior |
| --- | --- |
| Omit `transport` | Translate the profile exactly while keeping its orientation fixed. |
| `transport=minimum_twist` | Rotate each frame from the preceding tangent to the new one. |
| Add `reference=` | Orient the section using a fixed direction. Keep it away from parallel to the tangent. |

Split a sharp corner into smooth path segments before sweeping. A cusp leaves the frame undefined. A wrapped path also needs matching position and tangent at the seam. If minimum twist leaves a rotational mismatch there, try a fixed reference.

At each station the transported section retains its NURBS geometry. Between stations, the sweep interpolates linearly. It checks `tolerance` in model units at three locations per interval. As with other [sampled errors](accuracy.html), check independent locations for critical clearances and tighten the tolerance if necessary.

**Studio equivalent.** [Sweep a profile along a curve](../studio/sweep-a-profile.html).

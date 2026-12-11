title: Sweep a curve along a path
category: Construction

Move a tilted line along a circular path. The lower endpoint follows the path and the upper endpoint retains its offset of one unit along both X and Z.

Set `origin` to the point on the profile that should coincide with the start of the path. The [sweep interface](../../interface/sweep.html) translates the profile along the path. The profile, path and origin can have different coordinate counts. The result uses the largest count, with missing trailing coordinates treated as zero.

```fortran
program sweep_a_line
    use forcad, only: rk, nurbs_curve, nurbs_surface, sweep
    implicit none
    type(nurbs_curve) :: edge, rail
    type(nurbs_surface) :: wall
    real(rk) :: ends(2, 3)

    call rail%set_circle(center=[0.0_rk, 0.0_rk, 0.0_rk], radius=2.0_rk)
    ends(1,:) = [2.0_rk, 0.0_rk, 0.0_rk]
    ends(2,:) = [3.0_rk, 0.0_rk, 1.0_rk]
    call edge%set(knot=[0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], Xc=ends, degree=1)
    if (.not. rail%err%ok .or. .not. edge%err%ok) error stop "Could not create the curves"
    wall = sweep(edge, rail, origin=ends(1,:))
    if (.not. wall%err%ok) error stop 'Sweep failed'
    print '(3f8.3)', wall%cmp_Xg(Xt=[1.0_rk, 0.5_rk])
end program
```

Halfway around the path, the upper end is at `(-1, 0, 1)`.

## Follow the tangent

Import `sweep_follow` from `forcad` to carry the starting orientation around a bend. In the example above, a radial section stays radial as it travels around the circle.

```fortran
wall = sweep_follow(edge, rail, tolerance=0.001_rk, origin=ends(1,:), &
                    reference=[0.0_rk, 0.0_rk, 1.0_rk])
```

The reference direction stabilizes the orientation and must stay away from the path tangent. Omit it for minimum-twist transport. Each step rotates the preceding section frame to the next tangent. Rotating or translating both inputs carries the sweep with them. Split a path with a sharp corner into smooth pieces before sweeping. A wrapped path needs matching position and tangent at the seam. Minimum twist also checks that the section closes within tolerance. If it leaves a rotational seam, choose a fixed reference. A cusp or a reference parallel to the tangent leaves the frame undefined. The section itself retains its NURBS geometry at each station. Between stations, the sweep interpolates linearly and checks the absolute displacement tolerance in model units at three points per interval. The tolerance applies to these samples. For critical clearance, check independent points along the path and reduce the tolerance as needed. Use `sweep` when a fixed orientation and exact NURBS translation are desired.

**Studio equivalent.** [Sweep a profile along a curve](../how-to/sweep-a-profile.html).

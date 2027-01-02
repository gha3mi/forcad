title: Revolve a curve into a surface
category: Construction

Revolve a line parallel to the Z axis to construct a quarter-cylinder wall of radius 2 and height 3.

The [`%revolve` method](../../type/nurbs_surface.html) accepts the angle in radians. The first surface parameter follows the line and the second follows the rotation.

```fortran
program quarter_cylinder
    use forcad_core, only: rk, curve, surface
    implicit none(type, external)

    type(curve) :: line
    type(surface) :: wall
    real(rk) :: ends(2, 3)

    ends(1,:) = [2.0_rk, 0.0_rk, 0.0_rk]
    ends(2,:) = [2.0_rk, 0.0_rk, 3.0_rk]
    call line%define(knots_u=[0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk], points=ends, degree=1)
    if (.not. line%err%ok) error stop "Could not create the line"
    call wall%revolve(line, pivot=[0.0_rk, 0.0_rk, 0.0_rk], &
        axis=[0.0_rk, 0.0_rk, 1.0_rk], angle=acos(-1.0_rk)/2)
    if (.not. wall%err%ok) error stop "Revolve failed"
    print "(3f8.3)", wall%evaluate(parameters=[1.0_rk, 1.0_rk])
end program quarter_cylinder
```

The upper endpoint moves to `(0.000, 2.000, 3.000)`. The radius stays 2 at every angle. As an independent check, the curved wall has area \(2\times3\times\pi/2=3\pi\). For a tilted axis, supply a point on the axis as `pivot` and a nonzero direction as `axis`. The positive angle follows the right-hand rule.

**Studio equivalent.** [Revolve a profile](../studio/revolve-a-profile.html).

title: Evaluate a surface point and its tangents
category: Evaluation

Call `%evaluate` with the two surface parameters. Omit `order` for the position. Pass `order=[1, 0]` for the U tangent or `order=[0, 1]` for the V tangent. Each returns one vector in physical coordinates.

This bilinear patch has three corners in the XY plane and one raised corner. Its position is \(\mathbf{S}(u,v)=(2u,3v,uv)\) for \(u,v\in[0,1]\). In the control array, U varies first.

```fortran
program evaluate_a_surface
    use forcad_core, only: rk, surface
    implicit none(type, external)

    type(surface) :: patch
    real(rk) :: control(4, 3)
    real(rk), parameter :: uv(2) = [0.25_rk, 0.5_rk]

    control(1,:) = [0.0_rk, 0.0_rk, 0.0_rk]
    control(2,:) = [2.0_rk, 0.0_rk, 0.0_rk]
    control(3,:) = [0.0_rk, 3.0_rk, 0.0_rk]
    control(4,:) = [2.0_rk, 3.0_rk, 1.0_rk]
    call patch%define(counts=[2, 2], points=control)
    if (.not. patch%err%ok) error stop "Could not create the surface"

    print "(a,3f8.3)", "Point ", patch%evaluate(uv)
    print "(a,3f8.3)", "U     ", patch%evaluate(uv, order=[1, 0])
    print "(a,3f8.3)", "V     ", patch%evaluate(uv, order=[0, 1])
end program evaluate_a_surface
```

| At \((u,v)=(0.25,0.5)\) | X | Y | Z |
| --- | ---: | ---: | ---: |
| Position | 0.500 | 1.500 | 0.125 |
| U tangent, \(\partial\mathbf{S}/\partial u\) | 2.000 | 0.000 | 0.500 |
| V tangent, \(\partial\mathbf{S}/\partial v\) | 0.000 | 3.000 | 0.250 |

The tangent components give the change in physical position per unit of the corresponding parameter. See the [surface type reference](../../type/nurbs_surface.html) for mixed derivatives and one-sided limits at knots.

**Studio equivalent.** Select a surface and open **Inspector → Selection → Probe**. Enter [normalized U and V coordinates](spline-geometry.html) to inspect the point. Expand **First derivatives** for the tangent vectors.

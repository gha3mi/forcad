title: Loft a surface between two curves
category: Construction

Construct a tapered surface between two circles. The radius changes from 2 to 1 over a height of 3.

Pass the sections to [`%loft`](../../type/nurbs_surface.html) in their geometric order. With two sections the default degree along the loft is one.

```fortran
program tapered_wall
    use forcad_core, only: rk, curve, surface
    implicit none(type, external)

    type(curve) :: sections(2)
    type(surface) :: wall

    call sections(1)%circle(center=[0.0_rk, 0.0_rk, 0.0_rk], radius=2.0_rk)
    call sections(2)%circle(center=[0.0_rk, 0.0_rk, 3.0_rk], radius=1.0_rk)
    if (.not. all(sections%err%ok)) error stop "Could not create the sections"
    call wall%loft(sections)
    if (.not. wall%err%ok) error stop "Loft failed"
    print "(3f8.3)", wall%evaluate(parameters=[0.0_rk, 0.5_rk])
end program tapered_wall
```

The program prints `(1.500, 0.000, 1.500)`, a point on the middle circle.

## Sections with different degrees or knots

Set `match=.true.` on `%loft` when the sections describe corresponding profiles with different domains, degrees, or interior knots. It prepares copies using affine reparameterization, degree elevation and knot insertion. The input sections keep their original geometry and parameterization.

```fortran
call wall%loft(sections, match=.true., degree=1)
```

By default, the first point of each section corresponds to the first point of the next. If the second curve runs backward, pass `axes=[1,-1]`. For surface sections, each column of `axes(2,n)` is a signed permutation of U and V, such as `[-2,1]`. Check the section seams on closed profiles. Corresponding endpoints and sides must describe the intended design.

For three sections, `call wall%loft(sections, match=.true., parameters=[-1.0_rk, 0.25_rk, 2.0_rk])` interpolates the middle section at `0.25_rk` in the new direction. The supplied values define the actual parameter domain and must increase in section order. Lofting an ordered sequence of surfaces gives a volume with W as the section direction.

**Studio equivalent.** [Loft between two sections](../studio/loft-sections.html).

title: Elevate a surface degree
category: Patch editing

Raise the degree around a rational annulus from quadratic to cubic. U runs around the ring and V runs from its inner circle to its outer circle. In `elevate_degree(direction=1, degree_steps=1)`, `direction=1` selects U and `degree_steps=1` adds one degree.

```fortran
program elevate_surface_degree
    use forcad_core, only: surface, rk
    implicit none(type, external)

    type(surface) :: ring
    real(rk), parameter :: probe(2) = [1.0_rk / 6.0_rk, 0.5_rk]
    real(rk), allocatable :: before(:), after(:)

    call ring%ring(center=[0.0_rk, 0.0_rk, 0.0_rk], radius1=1.0_rk, radius2=2.0_rk)
    if (.not. ring%err%ok) error stop "Could not create the annulus"
    before = ring%evaluate(probe)

    call ring%elevate_degree(direction=1, degree_steps=1)
    if (.not. ring%err%ok) error stop "Degree elevation failed"
    after = ring%evaluate(probe)

    print "(a,2(1x,i0))", "Degrees U V:", ring%degree()
    print "(a,2(1x,i0))", "Controls U V:", ring%control_count()
    print "(a,3f8.3)", "Point:", after
    if (maxval(abs(after - before)) > 100 * epsilon(1.0_rk)) error stop "Probe moved"
end program elevate_surface_degree
```

The degrees change from `2 1` to `3 1` and the control net grows from `7 × 2` to `10 × 2`. The point halfway across the ring at \(u=1/6\) still evaluates to `(0.750, 1.299, 0.000)` in model coordinates.

For a curve, use `curve%elevate_degree(degree_steps=1)`. A volume takes the same arguments as the surface, with `direction=3` available for W.

**Studio equivalent.** [Elevate the degree of a patch](../studio/elevate-degree.html) with **U** selected and **Degree** set to **+1**.

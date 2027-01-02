title: Reduce a curve degree within a tolerance
category: Patch editing

Find out how far a cubic curve can be simplified within a given distance in model units. The arch below has an exact quadratic representation. A straight line cannot follow it within the chosen tolerance.

```fortran
program reduce_curve_degree
    use forcad_core, only: rk, curve, diagnostic
    implicit none(type, external)

    type(curve) :: arch
    type(diagnostic) :: issue
    real(rk) :: controls(4, 2), bound
    real(rk), parameter :: tolerance = sqrt(epsilon(1.0_rk))
    integer :: reduced

    controls(:, 1) = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk]
    controls(:, 2) = [0.0_rk, 2.0_rk, 2.0_rk, 0.0_rk]
    call arch%define(points=controls)
    if (.not. arch%err%ok) error stop "Could not create the arch"

    call arch%reduce_degree(degree_steps=2, tolerance=tolerance, reduced=reduced, error_bound=bound, diagnostic=issue)
    if (.not. arch%err%ok) error stop "Invalid degree reduction"
    if (.not. issue%ok) print *, issue%format()
    print "(a,i0)", "Degrees removed: ", reduced
    print "(a,i0)", "Final degree: ", arch%degree()
    print "(a,es10.2)", "Error bound: ", bound
    print "(a,2f8.3)", "Midpoint: ", arch%evaluate(0.5_rk)
    if (reduced /= 1 .or. bound > tolerance) error stop "Unexpected reduction"
end program reduce_curve_degree
```

ForCAD accepts one of the two requested steps. Warning 1136 explains why the second step would exceed the tolerance. The final degree is 2, and the midpoint is `(1.500, 1.500)`. The [error bound](accuracy.html) applies to the physical change across the whole call. Check `err%ok`, then read `reduced` to distinguish zero, partial, and full acceptance.

**Studio equivalent.** [Reduce the degree of a patch](../studio/reduce-degree.html) uses **Degree** and **Tolerance** for the same two inputs.

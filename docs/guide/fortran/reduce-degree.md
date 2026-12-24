title: Reduce a curve degree within a tolerance
category: Patch editing

Find out how far a cubic curve can be simplified within a given distance in model units. The arch below has an exact quadratic representation. A straight line cannot follow it within the chosen tolerance.

```fortran
program reduce_curve_degree
    use forcad, only: rk, nurbs_curve
    use fordebug, only: debug
    implicit none
    type(nurbs_curve) :: arch
    type(debug) :: issue
    real(rk) :: controls(4, 2), bound
    real(rk), parameter :: tolerance = sqrt(epsilon(1._rk))
    integer :: reduced

    controls(:, 1) = [0._rk, 1._rk, 2._rk, 3._rk]
    controls(:, 2) = [0._rk, 2._rk, 2._rk, 0._rk]
    call arch%set(Xc=controls)
    if (.not. arch%err%ok) error stop "Could not create the arch"

    call arch%reduce_degree(t=2, tol=tolerance, reduced=reduced, error_bound=bound, diagnostic=issue)
    if (.not. arch%err%ok) error stop "Invalid degree reduction"
    if (.not. issue%ok) print *, issue%format()
    print '(a,i0)', "Degrees removed: ", reduced
    print '(a,i0)', "Final degree: ", arch%get_degree()
    print '(a,es10.2)', "Error bound: ", bound
    print '(a,2f8.3)', "Midpoint: ", arch%cmp_Xg(0.5_rk)
    if (reduced /= 1 .or. bound > tolerance) error stop "Unexpected reduction"
end program
```

ForCAD accepts one of the two requested steps. Warning 1136 explains why the second step would exceed the tolerance. The final degree is 2, and the midpoint is `(1.500, 1.500)`. The returned `error_bound` bounds the physical change from the original curve across the whole call. Check `err%ok`, then read `reduced` to distinguish zero, partial, and full acceptance.

**Studio equivalent.** [Reduce the degree of a patch](../how-to/reduce-degree.html) uses **Degree** and **Tolerance** for the same two inputs.

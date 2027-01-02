title: Remove a knot from a curve
category: Patch editing

Use `remove_knots` to lower the multiplicity of an interior knot. `multiplicity` gives the number of copies to try. The result in `removed` tells you how many ForCAD accepted.

This quadratic curve already needs one knot at \(u=0.5\). Insert an extra copy there, then request removal of both copies. Evaluate the curve on each side of the knot and at the knot to check the edit.

```fortran
program remove_a_knot
    use forcad_core, only: rk, curve
    implicit none(type, external)

    type(curve) :: profile
    real(rk), parameter :: knots(7) = [0.0_rk, 0.0_rk, 0.0_rk, 0.5_rk, 1.0_rk, 1.0_rk, 1.0_rk]
    real(rk), parameter :: probes(3) = [0.25_rk, 0.5_rk, 0.75_rk]
    real(rk) :: controls(4, 2)
    real(rk), allocatable :: before(:,:), after(:,:)
    integer, allocatable :: multiplicity(:), removed(:)

    controls(:,1) = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk]
    controls(:,2) = [0.0_rk, 0.0_rk, 1.0_rk, 0.0_rk]
    call profile%define(knots_u=knots, points=controls, degree=2)
    call profile%insert_knots(knots=[0.5_rk], multiplicity=[1])
    if (.not. profile%err%ok) error stop "Could not prepare the curve"

    before = profile%evaluate(probes)
    multiplicity = profile%multiplicity()
    print "(a,i0)", "Multiplicity before: ", multiplicity(2)
    call profile%remove_knots(knots=[0.5_rk], multiplicity=[2], removed=removed)
    if (.not. profile%err%ok) error stop "Invalid knot removal request"

    after = profile%evaluate(probes)
    multiplicity = profile%multiplicity()
    print "(a,i0)", "Copies removed: ", removed(1)
    print "(a,i0)", "Multiplicity after: ", multiplicity(2)
    print "(a,es10.2)", "Largest sampled coordinate change: ", maxval(abs(after - before))
end program remove_a_knot
```

The multiplicity falls from **2 to 1**. The largest coordinate change at the three probes is zero. One copy was removable with the default roundoff test. The remaining knot is needed to represent this curve. A valid request can return fewer copies than requested with `profile%err%ok` still true. Requesting more copies than the stored multiplicity is an invalid request.

Use an exact interior value from `knots()` when working with imported knots. For approximate removal, the optional `tolerance` sets a physical error budget in model units and `error_bound` reports a bound on the accepted change.

**Studio equivalent.** [Remove a knot](../studio/remove-knot.html) shows how to set the copy count and read the accepted count.

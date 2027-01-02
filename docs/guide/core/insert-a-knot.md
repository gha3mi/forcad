title: Insert a knot in a curve
category: Patch editing

Insert one knot halfway along a quadratic arch. Check the control count and compare the physical midpoint before and after the edit.

```fortran
program insert_a_knot
    use forcad_core, only: rk, curve
    implicit none(type, external)

    type(curve) :: profile
    real(rk) :: controls(3, 2)
    real(rk), allocatable :: before(:), after(:)

    controls(:, 1) = [0.0_rk, 1.0_rk, 2.0_rk]
    controls(:, 2) = [0.0_rk, 2.0_rk, 0.0_rk]
    call profile%define(points=controls)
    if (.not. profile%err%ok) error stop "Could not construct the curve"
    before = profile%evaluate(0.5_rk)

    call profile%insert_knots(knots=[0.5_rk], multiplicity=[1])
    if (.not. profile%err%ok) error stop "Could not insert the knot"
    after = profile%evaluate(0.5_rk)
    print "(a,i0)", "Control points: ", profile%control_count()
    print "(a,2f8.3)", "Midpoint: ", after
    if (maxval(abs(after - before)) > 100 * epsilon(1.0_rk)) error stop "Midpoint moved"
end program insert_a_knot
```

The control count increases from three to four. The midpoint still prints as `1.000 1.000`. The array `knots` supplies the knot values, and `multiplicity` specifies the number of copies to insert at each value. To undo an insertion programmatically, [request knot removal and check the accepted count](remove-a-knot.html).

For a surface or volume, the binding also takes `direction` to select the parameter direction. See the [surface](../../type/nurbs_surface.html) and [volume](../../type/nurbs_volume.html) declarations.

**Studio equivalent.** [Insert a knot](../studio/insert-knot.html) in **Patch → Insert knot**.

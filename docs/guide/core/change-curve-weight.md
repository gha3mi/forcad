title: Change a curve weight
category: Patch editing

Double the third weight of a quadratic Bézier curve and check its midpoint. The control points stay fixed. All weights must be finite and positive.

```fortran
program change_curve_weight
    use forcad_core, only: rk, curve
    implicit none(type, external)

    type(curve) :: arch
    real(rk) :: points(3,2)

    points(:,1) = [0,1,2]
    points(:,2) = [0,2,0]
    call arch%define(points=points)
    if (.not. arch%err%ok) error stop arch%err%get_message()
    print "(2f8.3)", arch%evaluate(0.5_rk)
    call arch%set_weights(value=2.0_rk, index=3)
    if (.not. arch%err%ok) error stop arch%err%get_message()
    print "(2f8.3)", arch%evaluate(0.5_rk)
end program change_curve_weight
```

At \(u=0.5\), the [rational basis](evaluate-rational-basis.html) changes from \((1,2,1)/4\) to \((1,2,2)/5\). The point moves from \((1,1)\) to \((1.2,0.8)\), toward the third control \((2,0)\).

The [curve binding](../../type/nurbs_curve.html) also accepts a complete weight vector. Call `%sample` again before exporting a grid sampled before the edit.

**Studio equivalent.** [Change a control-point weight](../studio/change-weight.html) in **Patch → Points + weights**.

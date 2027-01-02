title: Reverse a parameter direction
category: Patch editing

Reverse a line so that increasing U traverses it from its former end to its former start. This is useful when two profiles describe the same edge in opposite directions.

```fortran
program reverse_a_patch
    use forcad_core, only: rk, curve
    implicit none(type, external)

    type(curve) :: edge, reversed
    real(rk) :: forward(2), backward(2)

    call edge%define(points=reshape([0.0_rk,6.0_rk,0.0_rk,2.0_rk],[2,2]))
    if (.not. edge%err%ok) error stop "Could not define the line"
    reversed = edge%reverse()
    if (.not. reversed%err%ok) error stop "Could not reverse the line"

    forward = edge%evaluate(0.75_rk)
    backward = reversed%evaluate(0.25_rk)
    print "(2f7.2)", forward, backward
end program reverse_a_patch
```

Both lines print `4.50  1.50`. On an interval \([a,b]\), the reversed curve at \(u\) follows the original at \(a+b-u\) inside a continuous span. The result keeps the same interval. To reverse just one axis on a surface or volume, pass `direction=1` for U, `direction=2` for V, or `direction=3` for W on a volume.

To change the numerical bounds of an interval, use [Set a parameter domain](set-domain.html).

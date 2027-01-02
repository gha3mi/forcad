title: Refine the knot spans of a surface
category: Patch editing

Give a rectangular surface two unequal U spans, then divide each span in half. The example also increases the U degree by one. Both operations preserve the physical surface.

```fortran
program refine_a_patch
    use forcad_core, only: rk, surface
    implicit none(type, external)

    type(surface) :: patch
    real(rk), parameter :: probe(2) = [0.5_rk, 0.5_rk]
    real(rk) :: before(3), after(3)

    call patch%rectangle(lengths=[2.0_rk, 1.0_rk], counts=[2, 2])
    call patch%insert_knots(direction=1, knots=[0.25_rk], multiplicity=[1])
    if (.not. patch%err%ok) error stop "Could not prepare the surface"
    before = patch%evaluate(probe)

    call patch%refine(direction=1, divisions=2, degree_steps=1)
    if (.not. patch%err%ok) error stop "Could not refine the U spans"

    after = patch%evaluate(probe)
    if (maxval(abs(after - before)) > 100 * epsilon(1.0_rk)) error stop "Probe moved"
    print "(a,*(1x,f5.3))", "U knots:", patch%knots(1)
    print "(a,2(1x,i0))", "Degrees U V:", patch%degree()
    print "(a,2(1x,i0))", "Controls U V:", patch%control_count()
end program refine_a_patch
```

The inserted knots are `0.125` and `0.625`, the midpoints of `[0, 0.25]` and `[0.25, 1]`. U now has four positive-length spans. The degrees are `2 1` and the control counts are `7 2`. The midpoint probe still evaluates to `(1, 0.5, 0)`.

For \(d\) divisions of a span \([a,b]\), `refine` inserts each interior value \(a+(b-a)j/d\) once, for \(j=1,\ldots,d-1\). Repeated knots do not create extra spans.

**Studio equivalent.** Create a 2-by-1 rectangle and [insert a U knot](../studio/insert-knot.html) at 0.25. Open [Refine patch](../studio/refine-patch.html), choose **U**, set **Divisions** to **2** and **Degree** to **+1**. Studio elevates the degree before inserting the new knots.

title: Extract a face or section from a volume
category: Patch editing

Cut a cross-section one quarter of the way up a tube. The result is a NURBS surface you can evaluate, measure or export. For this tube, U runs around the circumference, V from inner to outer radius, and W from base to top.

```fortran
program slice_a_volume
    use forcad_core, only: rk, volume, surface
    implicit none(type, external)

    type(volume) :: tube
    type(surface) :: section
    real(rk), parameter :: w = 0.25_rk
    real(rk) :: on_section(3), in_tube(3)

    call tube%ring(center=[0.0_rk,0.0_rk,0.0_rk], radius1=1.0_rk, radius2=2.0_rk, length=8.0_rk)
    if (.not. tube%err%ok) error stop "Could not build the tube"
    section = tube%slice(direction=3, parameter=w)
    if (.not. section%err%ok) error stop "Could not extract the section"

    on_section = section%evaluate([0.0_rk,0.5_rk])
    in_tube = tube%evaluate([0.0_rk,0.5_rk,w])
    if (maxval(abs(on_section - in_tube)) > 100*epsilon(w)) error stop "Section mismatch"
    print "(3f8.3)", on_section
end program slice_a_volume
```

The program prints `1.500  0.000  2.000`. The section has the tube’s original radii and lies at a height of 2. Its two parameters are the remaining axes, U and V, in their original order.

To get the base or top face, use the lower or upper bound of W. Here the bounds are 0 and 1. A surface also accepts `slice(dir, Xt)` and returns a curve. Use [range extraction](extract-a-subpatch.html) when the result should still be a volume.

**Studio equivalent.** [Extract a section](../studio/extract-section.html) or [extract a boundary face](../studio/extract-face.html).

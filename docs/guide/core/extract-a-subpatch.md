title: Extract a parameter range
category: Patch editing

Keep the middle half of a rectangular block along U. Use `restrict` when you want an independent patch with the same rank as the original. The inputs are parameter values. For the 8-unit block in this example, the U interval from 0.25 to 0.75 spans X from 2 to 6.

```fortran
program extract_a_subpatch
    use forcad_core, only: rk, volume
    implicit none(type, external)

    type(volume) :: stock, slab
    real(rk) :: slab_volume, first(3), last(3)

    call stock%box(lengths=[8.0_rk,3.0_rk,2.0_rk], counts=[2,2,2])
    if (.not. stock%err%ok) error stop "Could not build the stock"
    slab = stock%restrict(direction=1, a=0.25_rk, b=0.75_rk)
    if (.not. slab%err%ok) error stop "Could not extract the interval"

    first = slab%evaluate([0.25_rk,0.0_rk,0.0_rk])
    last = slab%evaluate([0.75_rk,1.0_rk,1.0_rk])
    call slab%volume(slab_volume)
    if (.not. slab%err%ok) error stop "Could not measure the slab"
    print "(3f8.3)", first, last
    print "(f8.3)", slab_volume
end program extract_a_subpatch
```

The corner coordinates are `(2, 0, 0)` and `(6, 3, 2)`. The enclosed volume is 24 cubic units. The result retains U bounds **0.25 and 0.75**, so use these values to probe its ends. To give the extracted patch a different interval, [reparameterize it](set-domain.html).

For surfaces and volumes, choose one parameter direction per call. A curve takes just `a` and `b`. Both bounds must lie inside the source interval, with `a < b`. To keep both pieces on either side of one cut, [split the patch](split-a-volume.html).

**Studio equivalent.** [Extract a parameter range](../studio/extract-range.html).

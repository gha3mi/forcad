title: Recover from a rejected edit
category: Setup

A weight must be finite and positive. If an edit fails, inspect the diagnostic on the object, correct the input and reset the diagnostic before retrying. This program deliberately submits zero as the second weight of a line.

```fortran
program retry_a_weight
    use forcad_core, only: rk, curve
    implicit none(type, external)

    type(curve) :: profile
    real(rk) :: weights(2)
    logical :: changed

    call profile%define(points=reshape([0.0_rk,1.0_rk,0.0_rk,0.0_rk],[2,2]))
    if (.not. profile%err%ok) error stop "Could not build the line"

    call profile%set_weights(value=0.0_rk, index=2, changed=changed)
    if (profile%err%has_error()) then
        if (changed .or. profile%err%get_code() /= 1003) error stop "Unexpected result"
        print "(a)", profile%err%format()
        call profile%err%reset()
        call profile%set_weights(value=2.0_rk, index=2, changed=changed)
    end if
    if (profile%err%has_error() .or. .not. changed) error stop "Weight edit failed"
    weights = profile%stored_weights()
    print "(2f6.2)", weights
end program retry_a_weight
```

Code `1003` at `set_weights` identifies the invalid weight. The rejected edit preserves the original controls and weights. The successful retry prints `1.00  2.00`.

Check `err%has_error()` immediately after a call that can fail. See [Diagnostics](../api/diagnostics.html) for warnings and error codes. For operations that return a new patch, such as [range extraction](extract-a-subpatch.html), check the returned object’s diagnostic. In an integration loop, check the patch diagnostic after each quadrature call, as in [Integrate a field over a surface](integrate-a-surface-field.html).

title: Extrude a surface into a volume
category: Construction

Give `%extrude` a surface and a displacement vector in model coordinates. The new volume retains the profile’s U and V parameterization. W runs from the original profile at zero to its translated copy at one.

For a surface \(\mathbf S\) and displacement \(\mathbf d\), the extrusion is \(\mathbf x(u,v,w)=\mathbf S(u,v)+w\mathbf d\). Its Jacobian determinant is \((\mathbf S_u\times\mathbf S_v)\cdot\mathbf d\). A displacement tangent to the profile gives a singular map at that point.

```fortran
program extrude_a_surface
    use forcad_core, only: rk, surface, volume
    implicit none(type, external)

    type(surface) :: base
    type(volume) :: block
    real(rk) :: capacity

    call base%rectangle(lengths=[4.0_rk, 2.0_rk], counts=[2, 2])
    if (.not. base%err%ok) error stop "Could not create the base"
    call block%extrude(base, [0.0_rk, 0.0_rk, 0.5_rk])
    if (.not. block%err%ok) error stop "Could not extrude the surface"
    call block%volume(capacity)
    if (.not. block%err%ok) error stop block%err%get_message()
    print "(f5.3)", capacity
end program extrude_a_surface
```

Run `fpm run --profile release`. The 4 × 2 base and half-unit displacement give a volume of `4.000` cubic model units. Passing a curve to [`surface%extrude`](../../type/nurbs_surface.html) produces a surface.

To put a profile drawn in XY onto a local plane, use `%placed` and pass the desired coordinate frame. For example, `call solid%extrude(face%placed(frame), distance * frame%axes(:,3))` places a copy of the face on the frame and extrudes along its normal. The same placement works for a curve profile.

**Studio equivalent.** [Extrude a profile](../studio/extrude-a-profile.html) shows the same block and displacement in the Create ribbon.

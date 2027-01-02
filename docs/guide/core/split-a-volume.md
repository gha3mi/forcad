title: Split a volume at a parameter
category: Patch editing

Split a unit cube halfway along U. The two output patches retain their original parameter intervals. The upper patch starts at \(u=0.5\), so use that value to evaluate either side of the cut.

```fortran
program split_a_volume
    use forcad_core, only: rk, volume
    implicit none(type, external)

    type(volume) :: block, lower, upper
    real(rk), parameter :: seam(3) = [0.5_rk, 0.5_rk, 0.5_rk]
    real(rk) :: lower_volume, upper_volume

    call block%box(lengths=[1.0_rk, 1.0_rk, 1.0_rk], counts=[2, 2, 2])
    call block%split(direction=1, parameter=seam(1), left=lower, right=upper)
    if (.not. lower%err%ok .or. .not. upper%err%ok) error stop "Split failed"

    print "(a,3f8.3)", "Lower face ", lower%evaluate(seam)
    print "(a,3f8.3)", "Upper face ", upper%evaluate(seam)
    call lower%volume(lower_volume)
    call upper%volume(upper_volume)
    if (.not. lower%err%ok .or. .not. upper%err%ok) error stop "Measurement failed"
    print "(a,2f8.3)", "Volumes    ", lower_volume, upper_volume
end program split_a_volume
```

Both faces evaluate to `(0.500, 0.500, 0.500)` at the middle of the cut. The pieces each occupy `0.500` cubic model units. For a different cut, pass a strictly interior parameter on the chosen axis (`direction=1` for U, `2` for V, `3` for W).

For a member of a connected assembly, use its `split_member` procedure. The lower children keep their existing IDs. The returned array maps each original member to its new upper child, or zero when it was unaffected.

```fortran
! assembly is an existing multipatch_volume.
integer, allocatable :: upper_ids(:)
call assembly%split_member(member=1,axis=2,parameter=0.25_rk,upper_ids=upper_ids)
if (.not. assembly%err%ok) error stop "Assembly split failed"
print *, "Upper child of member 1",upper_ids(1)
```

The same procedure is available on curve and surface assemblies. A split can propagate through several members. ForCAD rejects a cut that would open a wrapped parameter seam, require multiple distinct cuts in one member, or invalidate an existing interface. Restriction of full Bernstein interface jets along a cut is currently unsupported. On failure check `err` before using the output IDs.

**Studio equivalent.** [Split a patch](../studio/split-a-patch.html) shows how to enter the same parameter on the U ruler in **Parameter Space**.

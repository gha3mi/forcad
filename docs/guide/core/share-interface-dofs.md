title: Share scalar degrees of freedom across an interface
category: Isogeometric analysis

Make a scalar field continuous across a matching patch edge. Two bilinear unit squares meet at \(x=1\). With \(C^0\) continuity, the two pairs of coefficients on the edge share global IDs, so eight patch-local coefficients need only six unknowns.

Save the program as `app/main.f90` in the [first-curve fpm project](../getting-started/first-curve.html#add-the-dependency) and run `fpm run --profile release`.

```fortran
program share_interface_dofs
    use forcad_core, only: rk, surface, multipatch_surface
    implicit none(type, external)

    type(surface) :: left, right
    type(multipatch_surface) :: assembly
    integer :: left_id, right_id, element
    integer, allocatable :: dof_map(:), unshared(:,:), shared(:,:)

    call left%rectangle(lengths=[1.0_rk, 1.0_rk], counts=[2, 2])
    if (.not. left%err%ok) error stop "Could not create the left patch"
    right = left
    call right%transform(offset=[1.0_rk, 0.0_rk, 0.0_rk])

    call assembly%add_patch(left, id=left_id)
    call assembly%add_patch(right, id=right_id)
    call assembly%connect(left_id, "u_max", right_id, "u_min", continuity=0)
    if (.not. assembly%err%ok) error stop "Could not connect the patches"
    if (.not. assembly%is_valid()) error stop "Invalid interface"

    dof_map = assembly%dof_map()
    unshared = assembly%elements()
    shared = assembly%elements(shared=.true.)
    if (any(shared(1,[2,4]) /= shared(2,[1,3]))) error stop "Interface IDs differ"
    print "(a,i0)", "Scalar unknowns: ", maxval(dof_map)
    do element = 1, size(shared, 1)
        if (any(dof_map(unshared(element,:)) /= shared(element,:))) error stop "Connectivity mismatch"
        print "(a,i0,a,4i3)", "Element ", element, ": ", shared(element,:)
    end do
end program share_interface_dofs
```

| Element | Global coefficient IDs, U varying fastest | IDs on the shared edge |
| --- | --- | --- |
| 1 · left patch | 1, 2, 3, 4 | 2, 4 at U max |
| 2 · right patch | 2, 5, 4, 6 | 2, 4 at U min |

Use each row of `shared` when assembling that element into the global system. This direct sharing applies here because both patches have clamped knots in the normal (U) direction, matching linear bases along the edge (V) and unit weights. For a [reversed edge](sample-a-multipatch.html#sample-connected-curves-and-surfaces), compare the second row in the opposite edge order. The sample grid has separate node IDs. Changing the sampling resolution leaves the coefficient IDs above unchanged.

[Solve Poisson across the join](solve-two-patch-poisson.html) to use the shared IDs in a stiffness matrix and check the two traces of the solved field.

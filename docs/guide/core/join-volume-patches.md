title: Join two volume patches
category: Multipatch assembly

Register two adjacent blocks in a volume assembly and pair their touching faces. This example uses matching V and W directions on both sides and checks positional continuity (\(C^0\)) across the join.

```fortran
program join_volume_patches
    use forcad_core, only: rk, volume, multipatch_volume
    implicit none(type, external)

    type(volume) :: left, right
    type(multipatch_volume) :: assembly
    integer :: a, b
    integer, allocatable :: map(:)

    call left%box(lengths=[0.5_rk, 1.0_rk, 0.5_rk], counts=[2, 2, 2])
    right = left
    call right%transform(offset=[0.5_rk, 0.0_rk, 0.0_rk])

    call assembly%add_patch(left, id=a)
    call assembly%add_patch(right, id=b)
    call assembly%connect(a, "u_max", b, "u_min", continuity=0)
    if (.not. assembly%err%ok) error stop "Could not record the interface"
    if (.not. assembly%is_valid()) error stop "Interface validation failed"

    map = assembly%dof_map()
    print "(a,i0)", "Patches: ", assembly%patch_count()
    print "(a,i0)", "Interfaces: ", assembly%connection_count()
    print "(a,i0)", "Distinct control IDs: ", maxval(map)
end program join_volume_patches
```

The program prints **2 patches**, **1 interface** and **12 distinct control IDs**. Each member still owns eight control points. The four pairs on the shared face receive common IDs in the assembly map.

For partial face contacts, [build a block assembly](build-block-volume.html) with `%block` to subdivide the contact into complete faces. For circular sections, [connect a sequence of radius stations](build-radial-volume.html) with `%radial`. Both return a `multipatch_volume` ready for [conforming meshing](sample-a-multipatch.html).

**Studio equivalent.** [Join two volume patches](../studio/join-volume-patches.html) shows the corresponding **U max** and **U min** faces in the interface editor. For a join with different face orientations, see [Multipatch interfaces](multipatch.html).

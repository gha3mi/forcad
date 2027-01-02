title: Join blocks along part of a face
category: Multipatch assembly

Build an L-shaped solid on an inclined plane. The first block spans two units along local Y. The second touches only the lower half of its right face. [`%block`](../../type/nurbs_multipatch_volume.html) splits the first block at the end of the contact so the resulting patches meet along whole faces.

Each column of `lower` and `upper` gives the opposite corners of one block in the same [coordinate frame](../studio/working-frame.html). Run this program with the [Core dependency](../getting-started/first-curve.html#add-the-dependency).

```fortran
program stepped_block
    use forcad_core, only: rk, frame, multipatch_volume, mesh, diagnostic
    implicit none(type, external)

    type(frame) :: fixture
    type(multipatch_volume) :: solid
    real(rk) :: lower(3,2), upper(3,2)
    type(mesh) :: discretization
    type(diagnostic) :: issue
    integer, allocatable :: owner(:)
    character(:), allocatable :: error
    logical :: ok

    call fixture%define([0.0_rk,0.0_rk,0.0_rk], [1.0_rk,0.0_rk,1.0_rk], &
                               [-1.0_rk,0.0_rk,1.0_rk], ok)
    if (.not. ok) error stop "Invalid frame"

    lower(:,1) = [0.0_rk,0.0_rk,0.0_rk]
    upper(:,1) = [1.0_rk,2.0_rk,1.0_rk]
    lower(:,2) = [1.0_rk,0.0_rk,0.0_rk]
    upper(:,2) = [2.0_rk,1.0_rk,1.0_rk]
    call solid%block(lower, upper, owner, error, fixture)
    if (len(error) > 0) error stop error
    print "(a,3(1x,i0))", "Source blocks:", owner

    call solid%sample(counts=[2,2,2])
    if (.not. solid%err%ok) error stop "Sampling failed"
    call discretization%from_samples(solid, ok, issue)
    if (.not. ok) error stop issue%get_message()
    print "(i0,a,i0,a)", size(discretization%points,1), " nodes, ", size(discretization%cells,1), " hexes"
end program stepped_block
```

The source IDs are **1 1 2**. Two patches came from the first block and one from the second. Sampling two points per direction gives one hex per patch. Both joins share four node IDs each, so the mesh has **16 nodes and 3 hexes**.

For a finer grid, [set counts per patch or use a target size](sample-a-multipatch.html). For patches that already have matching faces, [register the joins directly](join-volume-patches.html).

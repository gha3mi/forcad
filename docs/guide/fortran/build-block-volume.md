title: Join blocks along part of a face
category: Multipatch assembly

Build an L-shaped solid on an inclined plane. The first block spans two units along local Y. The second touches only the lower half of its right face. [`build_block_volume`](../../proc/build_block_volume.html) splits the first block at the end of the contact so the resulting patches meet along whole faces.

Each column of `lower` and `upper` gives the opposite corners of one block in the same [coordinate frame](../how-to/working-frame.html). Run this program with the [Core dependency](../tutorials/first-curve.html#add-the-dependency).

```fortran
program stepped_block
    use forcad, only: rk, coordinate_frame, make_coordinate_frame, &
                      nurbs_multipatch_volume, build_block_volume
    implicit none
    type(coordinate_frame) :: frame
    type(nurbs_multipatch_volume) :: solid
    real(rk) :: lower(3,2), upper(3,2)
    real(rk), allocatable :: nodes(:,:)
    integer, allocatable :: owner(:), hexes(:,:)
    character(:), allocatable :: error
    logical :: ok

    call make_coordinate_frame([0._rk,0._rk,0._rk], [1._rk,0._rk,1._rk], &
                               [-1._rk,0._rk,1._rk], frame, ok)
    if (.not. ok) error stop "Invalid frame"

    lower(:,1) = [0._rk,0._rk,0._rk]
    upper(:,1) = [1._rk,2._rk,1._rk]
    lower(:,2) = [1._rk,0._rk,0._rk]
    upper(:,2) = [2._rk,1._rk,1._rk]
    call build_block_volume(lower, upper, solid, owner, error, frame)
    if (len(error) > 0) error stop error
    print '(a,3(1x,i0))', "Source blocks:", owner

    call solid%create(res=[2,2,2])
    if (.not. solid%err%ok) error stop "Sampling failed"
    call solid%get_conforming_mesh(nodes, hexes, error)
    if (len(error) > 0) error stop error
    print '(i0,a,i0,a)', size(nodes,1), " nodes, ", size(hexes,1), " hexes"
end program
```

The source IDs are **1 1 2**. Two patches came from the first block and one from the second. Sampling two points per direction gives one hex per patch. Both joins share four node IDs each, so the mesh has **16 nodes and 3 hexes**.

For a finer grid, [set counts per patch or use a target size](sample-a-multipatch.html). For patches that already have matching faces, [register the joins directly](join-volume-patches.html).

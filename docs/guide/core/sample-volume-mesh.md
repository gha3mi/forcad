title: Get hexahedral nodes and cells
category: Meshing

Sample a 4 × 3 × 2 block into 24 linear hexahedra. Pass **points per direction** to `sample`. The 4, 3 and 2 cells along the three axes need 5, 4 and 3 points respectively.

```fortran
program sample_volume_mesh
    use forcad_core, only: rk, volume
    implicit none(type, external)

    type(volume) :: block
    real(rk), allocatable :: points(:,:)
    integer, allocatable :: cells(:,:)

    call block%box(lengths=[4.0_rk,3.0_rk,2.0_rk], counts=[2,2,2])
    if (.not. block%err%ok) error stop "Could not build the block"
    call block%sample(counts=[5, 4, 3])
    if (.not. block%err%ok) error stop "Could not sample the block"
    points = block%samples()
    cells = block%sample_cells()
    print "(a,2(1x,i0))", "Point array:", shape(points)
    print "(a,2(1x,i0))", "Cell array: ", shape(cells)
end program sample_volume_mesh
```

The point array has 60 rows and three coordinate columns. The cell array has 24 rows of eight node indices each. For example, `points(cells(1,:),:)` gives the eight corner coordinates of the first cell in connectivity order.

[Export the sampled cells to VTK](export-volume-vtk.html) to inspect them in another application. For a volume assembly, [set sampling counts on each member](sample-a-multipatch.html).

**Studio equivalent.** [Mesh a volume](../studio/mesh-a-volume.html). Enter cell counts, then check nodes and cells in the status bar.

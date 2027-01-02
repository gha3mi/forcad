title: Mesh connected curves, surfaces and volumes
category: Meshing

Construct a conforming mesh in three steps. Identify the matching boundaries with `%connect`, generate each member grid with `%sample`, then call `%from_samples` to give corresponding nodes a common ID. All three ranks use the same `mesh` type.

| Member type | Each member’s sample counts | Shared nodes | IDs per cell |
| --- | --- | --- | ---: |
| `curve` | U | Endpoint | 2 |
| `surface` | U × V | Edge | 4 |
| `volume` | U × V × W | Face | 8 |

## Sample connected curves and surfaces

Two curves meet at a corner. Their endpoints must refer to the same node. The two rectangular sheets below meet along a reversed edge. On the first sheet V runs from \(y=0\) to \(4\). On the second it runs from \(4\) to \(0\), so the join specifies `reverse=.true.`.

```fortran
program mesh_curves_and_surfaces
    use forcad_core, only: rk, curve, surface, multipatch_curve, multipatch_surface, mesh, diagnostic
    implicit none(type, external)

    type(curve) :: edge
    type(surface) :: face
    type(multipatch_curve) :: chain
    type(multipatch_surface) :: sheets
    type(mesh) :: joined
    type(diagnostic) :: issue
    real(rk) :: xyz(4,3)
    logical :: ok

    xyz = 0
    xyz(:,1) = [0,2,0,2]
    xyz(:,2) = [0,0,4,4]
    call edge%define(points=xyz(:2,:))
    call chain%add_patch(edge)
    call edge%define(points=xyz([2,4],:))
    call chain%add_patch(edge)
    call chain%connect(1, "right", 2, "left", 0)
    call chain%sample(counts=[3,4])
    if (.not. chain%err%ok) error stop chain%err%get_message()
    call joined%from_samples(chain, ok, issue)
    if (.not. ok) error stop issue%get_message()
    print "(i0,a,i0,a)", size(joined%points,1), " nodes, ", size(joined%cells,1), " segments"
    if (joined%cells(2,2) /= joined%cells(3,1)) error stop "Disconnected endpoint"

    call face%define(counts=[2,2], points=xyz)
    call sheets%add_patch(face)
    xyz(:,1) = xyz(:,1) + 2
    call face%define(counts=[2,2], points=xyz([3,4,1,2],:))
    call sheets%add_patch(face)
    call sheets%connect(1, "u+", 2, "u-", 0, reverse=.true.)
    call sheets%sample(counts=reshape([3,5,5,5], [2,2]))
    if (.not. sheets%err%ok) error stop sheets%err%get_message()
    call joined%from_samples(sheets, ok, issue)
    if (.not. ok) error stop issue%get_message()
    print "(i0,a,i0,a)", size(joined%points,1), " nodes, ", size(joined%cells,1), " quads"
    if (any(joined%cells(9:21:4,1) /= [15,12,9,6])) error stop "Incorrect seam orientation"
end program mesh_curves_and_surfaces
```

Expect **6 nodes and 5 segments**, then **35 nodes and 24 quads**. The second sheet starts at the far end of the edge, so its first column of cells refers to seam nodes in descending order. Each node has an XYZ row in `joined%points`. Each row of `joined%cells` contains one-based indices into that array.

## Check cell counts before sampling

For two adjacent blocks, keep the U counts independent and resolve mismatches along V and W before allocating a grid. The input `counts(direction, patch)` gives **sample points**. The sizing operation `%resolve_mesh_cells` takes **cells**, one fewer in each direction.

```fortran
program sample_a_multipatch
    use forcad_core, only: rk, volume, multipatch_volume, mesh, mesh_conflict, diagnostic
    implicit none(type, external)

    type(volume) :: left, right, member
    type(multipatch_volume) :: pair
    type(mesh) :: discretization
    type(mesh_conflict), allocatable :: conflicts(:)
    type(diagnostic) :: issue
    integer, allocatable :: cells(:,:)
    integer :: a, b, i, counts(3,2), requested_total, total
    logical :: ok

    call left%box(lengths=[2.0_rk,1.0_rk,1.0_rk], counts=[2,2,2])
    right = left
    call right%transform(offset=[2.0_rk,0.0_rk,0.0_rk])
    call pair%add_patch(left, id=a)
    call pair%add_patch(right, id=b)
    call pair%connect(a, "u_max", b, "u_min", continuity=0)
    if (.not. pair%is_valid()) error stop "Invalid interface"

    counts(:,a) = [3,5,3]
    counts(:,b) = [6,3,4]
    call pair%resolve_mesh_cells(counts-1, cells, issue, conflicts=conflicts, &
        requested_total=requested_total, total=total)
    if (.not. issue%ok) error stop issue%get_message()
    print "(3(1x,i0))", size(conflicts), requested_total, total
    call pair%sample(counts=cells+1, synchronize=.false.)
    if (.not. pair%err%ok) error stop pair%err%get_message()
    do i = 1, pair%patch_count()
        member = pair%patch(i)
        print "(a,i0,a,3(1x,i0))", "Patch ", i, " samples:", member%sample_count()
    end do
    call discretization%from_samples(pair, ok, issue)
    if (.not. ok) error stop issue%get_message()
    print "(i0,a,i0,a)", size(discretization%points,1), " nodes, ", size(discretization%cells,1), " hexes"
end program sample_a_multipatch
```

| Member | Requested U × V × W | Resolved U × V × W | Hexes |
| --- | --- | --- | ---: |
| Left | 3 × 5 × 3 | 3 × 5 × 4 | 24 |
| Right | 6 × 3 × 4 | 6 × 5 × 4 | 60 |

Both tangential directions conflict. The original request has \(16+30=46\) cells. Resolving both conflicts gives **84 hexes** and **160 distinct nodes** (\(60+120-20\)). The common face contributes 20 shared node IDs.

For automatic sizing without a separate count check, replace the block from `call pair%resolve_mesh_cells` through `call pair%sample` with `call pair%sample(counts=counts, synchronize=.true.)`. To compare alternatives without changing the request, use `synchronize=.false.` with an allocatable `synchronized=` output on `%resolve_mesh_cells`. Add `conforming=.true.` to reject unmatched counts.

## Use a target edge size

For a physical sizing target, replace that same block with a single call.

```fortran
call pair%sample(target_size=0.5_rk, synchronize=.true.)
```

Each block now has 5 × 3 × 3 points and 16 cells. The joined mesh has 81 nodes and 32 hexes. On curved patches, sizing uses directional control polygon lengths as estimates. Check actual edge lengths when a physical limit matters.

See [how orientation affects a join](multipatch.html), [read a single volume grid](sample-volume-mesh.html) or [generate a conforming mesh in Studio](../studio/mesh-a-multipatch.html).

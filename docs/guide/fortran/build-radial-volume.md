title: Build a curved solid from radius stations
category: Multipatch assembly

Create a solid with circular ends of radius 2 and a wider middle. [`build_radial_volume`](../../proc/build_radial_volume.html) fills the center with four patches and wraps eight sectors around them. This avoids collapsing a row of control points onto the axis.

Set a positive radius at each station in increasing Z order. The `control_radius` on the second station controls the quadratic profile **between** the two ends. Run this program with the [Core dependency](../tutorials/first-curve.html#add-the-dependency).

```fortran
program curved_solid
    use forcad, only: rk, radial_volume_station, build_radial_volume, &
                      radial_core_count, nurbs_multipatch_volume, nurbs_volume
    implicit none
    type(radial_volume_station) :: station(2)
    type(nurbs_multipatch_volume) :: solid
    type(nurbs_volume) :: sector
    integer, allocatable :: ids(:,:)
    character(:), allocatable :: error
    real(rk), allocatable :: point(:)

    station%z = [0._rk,2._rk]
    station%radius = 2._rk
    station(2)%control_radius = 4._rk
    call build_radial_volume(station, solid, ids, error)
    if (len(error) > 0) error stop error

    sector = solid%get_patch(ids(radial_core_count + 1, 1))
    point = sector%cmp_Xg([1._rk,0.5_rk,0.5_rk])
    print '(i0,a,i0,a)', solid%get_npatch(), " patches, ", solid%get_nconnection(), " joins"
    print '(a,f5.2,a,f5.2)', "Z =", point(3), "  radius =", norm2(point(:2))
end program
```

The program reports **12 patches and 20 joins**. In `ids`, the first index selects a patch within the cross section and the second selects the span between stations. Sampling the first outer sector at \(U=1\) gives **radius 3** at \(Z=1\). The quadratic midpoint radius is \((2 + 2\times 4 + 2)/4 = 3\). Leave `control_radius` at zero for a linear change between successive radii.

For a tilted axis, pass `frame=` as in the [block example](build-block-volume.html). The stations then follow local Z, while `cmp_Xg` returns world coordinates. To generate hex cells, [sample the joined volume](sample-a-multipatch.html).

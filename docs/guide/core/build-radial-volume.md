title: Build a curved solid from radius stations
category: Multipatch assembly

Create a solid with circular ends of radius 2 and a wider middle. [`%radial`](../../type/nurbs_multipatch_volume.html) fills the center with four patches and wraps eight sectors around them. This avoids collapsing a row of control points onto the axis.

Set a positive radius at each station in increasing Z order. The `control_radius` on the second station controls the quadratic profile **between** the two ends. Run this program with the [Core dependency](../getting-started/first-curve.html#add-the-dependency).

```fortran
program curved_solid
    use forcad_core, only: rk, radial_station, radial_core_count, multipatch_volume, volume
    implicit none(type, external)

    type(radial_station) :: station(2)
    type(multipatch_volume) :: solid
    type(volume) :: sector
    integer, allocatable :: ids(:,:)
    character(:), allocatable :: error
    real(rk), allocatable :: point(:)

    station%z = [0.0_rk,2.0_rk]
    station%radius = 2.0_rk
    station(2)%control_radius = 4.0_rk
    call solid%radial(station, ids, error)
    if (len(error) > 0) error stop error

    sector = solid%patch(ids(radial_core_count + 1, 1))
    point = sector%evaluate([1.0_rk,0.5_rk,0.5_rk])
    print "(i0,a,i0,a)", solid%patch_count(), " patches, ", solid%connection_count(), " joins"
    print "(a,f5.2,a,f5.2)", "Z =", point(3), "  radius =", norm2(point(:2))
end program curved_solid
```

The program reports **12 patches and 20 joins**. In `ids`, the first index selects a patch within the cross section and the second selects the span between stations. Sampling the first outer sector at \(U=1\) gives **radius 3** at \(Z=1\). The quadratic midpoint radius is \((2 + 2\times 4 + 2)/4 = 3\). Leave `control_radius` at zero for a linear change between successive radii.

For a tilted axis, pass `frame=` as in the [block example](build-block-volume.html). The stations then follow local Z, while `evaluate` returns world coordinates. To generate hex cells, [sample the joined volume](sample-a-multipatch.html).

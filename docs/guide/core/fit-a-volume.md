title: Fit a NURBS volume to a sample grid
category: Fitting

Fit a quarter-ring volume from 108 positions on a structured grid. U follows the angle, V increases from the inner to the outer radius, and W increases through the thickness. The example generates known positions so you can check the fit at an interior point between measurement stations.

Use one row per measurement in both `uvw` and `measured`. With U varying fastest, the one-based row for sample \((i,j,k)\) is \(i+n_u[(j-1)+n_v(k-1)]\). For your own measurements, fill each `measured(row,:)` with the physical coordinates recorded at the corresponding parameter triple.

```fortran
program fit_a_volume
    use forcad_core, only: rk, volume
    implicit none(type, external)

    type(volume) :: sector
    integer, parameter :: n(3) = [9, 4, 3], ends(2) = [-1, -1]
    real(rk), parameter :: bounds(2) = [0.0_rk, 1.0_rk], probe(3) = [0.37_rk, 0.42_rk, 0.58_rk]
    real(rk) :: uvw(product(n),3), measured(product(n),3), point(3), distance
    integer :: i, j, k, row

    do k = 1, n(3)
        do j = 1, n(2)
            do i = 1, n(1)
                row = i + n(1)*((j-1) + n(2)*(k-1))
                uvw(row,:) = real([i-1, j-1, k-1],rk) / real(n-1,rk)
                measured(row,:) = position(uvw(row,:))
            end do
        end do
    end do

    call sector%define(degree=[2,1,1], breaks_u=bounds, breaks_v=bounds, breaks_w=bounds, &
                   continuity_u=ends, continuity_v=ends, continuity_w=ends)
    if (.not. sector%err%ok) error stop "Could not define the spline space"
    call sector%fit_nurbs(parameters=uvw, points=measured, counts=n, max_iterations=100, tolerance=1.0e-10_rk)
    if (.not. sector%err%ok) then
        call sector%err%print()
        error stop "Volume fitting failed"
    end if
    point = sector%evaluate(probe)
    distance = norm2(point - position(probe))
    print "(a,3f9.4)", "Fitted point (mm):", point
    print "(a,f9.5)", "Error at probe (mm):", distance
    if (distance > 0.03_rk) error stop "Probe exceeds 0.03 mm tolerance"
contains
    pure function position(parameter) result(xyz)
        real(rk), intent(in) :: parameter(3)
        real(rk) :: xyz(3), angle, radius
        angle = acos(-1.0_rk)*parameter(1)/2.0_rk
        radius = 20.0_rk + 10.0_rk*parameter(2)
        xyz = [radius*cos(angle), radius*sin(angle), 15.0_rk*parameter(3)]
    end function position
end program fit_a_volume
```

The twelve controls and their positive weights are fitted to all 108 samples. At the unused parameter triple \((0.37,0.42,0.58)\), the fitted point is approximately \((20.2412,13.2992,8.7000)\) mm. Its distance from the known point is **0.01947 mm**. This checks one location. With measured data, reserve independent points across the region where you need to meet a tolerance.

To compare polynomial and rational fits on the same quarter-ring samples, run `pixi run -e gnu fpm run --features example-core,release --example example-fit-volume`. The [program](https://github.com/gha3mi/forcad/blob/main/examples/core/example_fit_volume.f90) checks the Jacobian sign at the quadrature points and reports both RMS point error and relative volume error. Open `build/fit_volume_bspline.vtk` and `build/fit_volume_nurbs.vtk` to compare the distance at each sample.

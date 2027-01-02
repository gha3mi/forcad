title: Fit a B-spline curve to measured points
category: Fitting

Fit a quadratic curve to five measured positions with known parameter values. Each row of `measurements` holds a measured point, and the corresponding entry in `u` identifies its location along the curve. The least-squares fit adjusts the controls to minimize the [RMS distance](accuracy.html#interpret-distances) at those parameters.

```fortran
program fit_a_curve
    use forcad_core, only: rk, curve
    implicit none(type, external)

    type(curve) :: profile
    real(rk), parameter :: u(5) = [0.0_rk, 0.25_rk, 0.5_rk, 0.75_rk, 1.0_rk]
    real(rk) :: measurements(5, 2), rms
    real(rk), allocatable :: fitted(:,:)

    measurements(:,1) = [0.0_rk, 1.0_rk, 2.0_rk, 3.0_rk, 4.0_rk]
    measurements(:,2) = [0.125_rk, 0.5_rk, 1.0_rk, 1.0_rk, -0.125_rk]
    call profile%define(breaks_u=[0.0_rk, 1.0_rk], degree=2, continuity_u=[-1, -1])
    if (.not. profile%err%ok) error stop "Could not define the spline space"
    call profile%fit_bspline(parameters=u, points=measurements, counts=size(u))
    if (.not. profile%err%ok) error stop "Curve fitting failed"

    fitted = profile%evaluate(u)
    rms = sqrt(sum((fitted - measurements)**2) / size(u))
    print "(a,i0)", "Control points: ", profile%control_count()
    print "(a,2f8.3)", "Fitted midpoint: ", fitted(3,:)
    print "(a,f9.6)", "RMS distance: ", rms
end program fit_a_curve
```

The single quadratic span has three controls. At the middle parameter the fit gives \((2,1)\), and the RMS distance is approximately 0.176777 model units. Each residual compares positions at the supplied parameter. To estimate closest-point distances instead, project each measurement onto the curve.

For your own data, supply at least as many measurements as control points and distribute their parameters across the active spans so that the controls are independently determined. To fit both control positions and positive weights, use `fit_nurbs`. With either fitting method, evaluate the updated geometry with `evaluate`, or call `sample` again to refresh previously cached samples. For measurements arranged in two directions, [fit a surface](fit-a-surface.html).

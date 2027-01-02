title: Fit a surface to grid measurements
category: Fitting

Fit a bilinear surface to nine example height readings on a panel 100 mm wide and 60 mm high. The measurement grid supplies the parameter pairs \((u,v)=(x/100,y/60)\). Each row of `uv` corresponds to the same row of `measurements`, with U varying fastest.

```fortran
program fit_a_surface
    use forcad_core, only: rk, surface
    implicit none(type, external)

    type(surface) :: panel
    real(rk), parameter :: x(3) = [0.0_rk, 50.0_rk, 100.0_rk], y(3) = [0.0_rk, 30.0_rk, 60.0_rk]
    real(rk), parameter :: height(9) = [1.10_rk, 1.40_rk, 1.70_rk, &
                                        0.90_rk, 1.58_rk, 1.90_rk, &
                                        0.70_rk, 1.40_rk, 2.10_rk]
    real(rk) :: uv(9,2), measurements(9,3)
    real(rk), allocatable :: fitted(:,:)
    integer :: i, j, row

    do j = 1, size(y)
        do i = 1, size(x)
            row = i + (j - 1) * size(x)
            uv(row,:) = [x(i)/100.0_rk, y(j)/60.0_rk]
            measurements(row,:) = [x(i), y(j), height(row)]
        end do
    end do

    call panel%rectangle(lengths=[100.0_rk, 60.0_rk], counts=[2, 2])
    if (.not. panel%err%ok) error stop "Could not define the surface"
    call panel%fit_bspline(parameters=uv, points=measurements, counts=[size(x), size(y)])
    if (.not. panel%err%ok) error stop "Surface fitting failed"

    fitted = panel%evaluate(uv)
    print "(a,3f8.2)", "Fitted center (mm): ", fitted(5,:)
    print "(a,f6.2)", "Largest height residual (mm): ", maxval(abs(fitted(:,3) - height))
end program fit_a_surface
```

The fitted center is \((50,30,1.42)\) mm. Its measured height is 1.58 mm, giving the largest absolute height residual, **0.16 mm**. The least-squares fit uses all nine positions to determine the four controls.

For a larger grid, `counts` gives the number of measurement stations in U and V. Each direction needs at least as many independent stations as controls. If you have positions along a single profile, [fit a curve](fit-a-curve.html). For measurements through the thickness, [fit a volume to a 3D grid](fit-a-volume.html).

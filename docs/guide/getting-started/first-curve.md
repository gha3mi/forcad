title: Evaluate your first NURBS curve

Build a quadratic curve with three control points and evaluate it at the middle of its parameter interval. Then move the middle control point and predict the new result.

## Add the dependency

[Prepare a ForCAD checkout](build.html#prepare-a-checkout). In the checkout root, run `pixi shell -e gnu` to open a shell with fpm and a compiler. Replace `gnu` with your [compiler environment](build.html#supported-compilers).

Create a project folder called `first-curve` alongside the `forcad` folder. Add an `app` subfolder and save this manifest as `first-curve/fpm.toml`.

```toml
name = "first-curve"

[dependencies]
forcad = { path = "../forcad", features = ["core"] }
```

## Write the program

Save the following as `first-curve/app/main.f90`. Each row of `points` holds one control point. The knot vector clamps both ends of the interval [0, 1]. Omitting the weights gives every point unit weight.

```fortran
program first_curve
    use forcad_core, only: curve, rk
    implicit none(type, external)

    type(curve) :: profile
    real(rk), parameter :: knots(6) = [0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
    real(rk) :: points(3, 2), midpoint(2)

    points(1, :) = [0.0_rk, 0.0_rk]
    points(2, :) = [1.0_rk, 2.0_rk]
    points(3, :) = [2.0_rk, 0.0_rk]

    call profile%define(knots_u=knots, points=points)
    if (.not. profile%err%ok) error stop profile%err%get_message()

    midpoint = profile%evaluate(0.5_rk)
    print "(2(f6.3,1x))", midpoint
end program first_curve
```

## Run the program

In the same compiler shell, change to the `first-curve` directory and run the program.

```sh
fpm run --profile release
```

The program prints `1.000  1.000`. At parameter 0.5 the three basis values are 0.25, 0.5 and 0.25. The middle control point contributes half its height to the result.

Change the second row to `[1.0_rk, 4.0_rk]` and run the program again. The midpoint rises to (1, 2) while both endpoints stay fixed.

Next, [use rational weights to form a circular arc](run-curve-example.html) or explore the [public API](../api/operations.html).

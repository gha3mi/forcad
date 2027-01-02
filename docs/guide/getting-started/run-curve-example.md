title: Run the bundled curve example
category: Setup

Run the curve example from the checkout root. Replace `gnu` with your [compiler environment](build.html#supported-compilers).

```sh
pixi run -e gnu fpm run --features example-core,release --example example-curve
```

The [program](https://github.com/gha3mi/forcad/blob/main/examples/core/example_curve.f90) defines a quarter circle with a radius of two inches. At parameter 0.5 the coordinates are approximately `(1.414214, 1.414214, 0)`. The midpoint is two inches from the origin.

Open `build/curve_samples.vtk` and `build/curve_controls.vtk` together in [ParaView](https://www.paraview.org/) to compare the sampled arc with its control polygon. The program also opens `build/curve.iges` and measures the midpoint error after the IGES round trip. Small differences come from the precision of the text records.

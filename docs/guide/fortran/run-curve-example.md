title: Run the bundled curve example
category: Setup

Run the curve example from the checkout root. Replace `gnu` with your [compiler environment](../reference/build.html#supported-compilers).

```sh
pixi run -e gnu fpm run --features examples,release --example demo_curve
```

The example writes `examples/output/vtk/demo_curve_Xg.vtk` for the sampled curve and `examples/output/vtk/demo_curve_Xc.vtk` for its control polygon. Open the sampled curve in a VTK viewer such as [ParaView](https://www.paraview.org/).

The [example source](https://github.com/gha3mi/forcad/blob/v1.1.0/examples/core/demo_curve.f90) shows how it creates the control polygon, samples the curve, and writes each file.

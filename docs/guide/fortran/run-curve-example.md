title: Run the bundled curve example
category: Setup

From the ForCAD checkout, open a [compiler shell](../reference/build.html#build-and-run) and run the curve example.

```sh
fpm run --example demo_curve --profile examples
```

The example writes `example/output/vtk/demo_curve_Xg.vtk` for the sampled curve and `example/output/vtk/demo_curve_Xc.vtk` for its control polygon. Open the sampled curve in a VTK viewer such as [ParaView](https://www.paraview.org/).

The [example source](https://github.com/gha3mi/forcad/blob/v1.0.0/example/core/demo_curve.f90) shows how it creates the control polygon, samples the curve, and writes each file.

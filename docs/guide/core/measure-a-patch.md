title: Measure a patch in Fortran
category: Evaluation

The measure follows the rank of the patch. Each binding integrates over physical space and returns a `real(rk)` result.

The example measures a tube of length 30 mm with outer radius 20 mm and inner radius 15 mm. It then repeats the calculations for a longitudinal half of the same tube. Only the curved outer rim contributes to the arc length.

| Patch | Full tube | Half tube |
| --- | ---: | ---: |
| `rim%length` | 125.66371 mm | 62.83185 mm |
| `base%area` | 549.77871 mm² | 274.88936 mm² |
| `tube%volume` | 16,493.36143 mm³ | 8,246.68072 mm³ |

Run the [measurement example](https://github.com/gha3mi/forcad/blob/main/examples/core/example_measure.f90) from the checkout root with your [compiler environment](../getting-started/build.html#supported-compilers).

```sh
pixi run -e gnu fpm run --features example-core,release --example example-measure
```

Check each patch's `err%ok` before using its result. For curved or rational patches, [check convergence](accuracy.html#validate-a-map-and-its-integrals) by increasing the [quadrature order](../api/operations.html).

**Studio equivalent.** [Measure a selected patch](../studio/measure-geometry.html) using **Model → Measure**.

For the straight-line distance between two physical points, call `frame%measure_displacement(first, last, components, distance)`. All arguments use model units. The scalar distance is independent of the frame, and the three signed components follow its axes from the first point to the last.

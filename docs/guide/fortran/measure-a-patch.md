title: Measure a patch in Fortran
category: Evaluation

Declare the result as `real(rk)` and call the binding for the rank of your initialized patch. All three integrate in the physical coordinates of the patch.

| Patch | Call | Runnable example |
| --- | --- | --- |
| Curve | `call curve%cmp_length(value)` | [Line segment of length 2](https://github.com/gha3mi/forcad/blob/v1.1.0/examples/core/cmp_length.f90) |
| Surface | `call surface%cmp_area(value)` | [Square of area 4](https://github.com/gha3mi/forcad/blob/v1.1.0/examples/core/cmp_area.f90) |
| Volume | `call volume%cmp_volume(value)` | [Cube of volume 8](https://github.com/gha3mi/forcad/blob/v1.1.0/examples/core/cmp_volume.f90) |

Check the patch's `err%ok` before using the result. If your coordinates are in millimeters, length is in mm, area in mm², and volume in mm³.

Run the volume example from the checkout root with your [compiler environment](../reference/build.html#supported-compilers).

```sh
pixi run -e gnu fpm run --features examples,release --example cmp_volume
```

It prints approximately `8`. The [public API reference](../reference/api.html) links to the optional integration arguments.

**Studio equivalent.** [Measure a selected patch](../how-to/measure-geometry.html) using **Model → Measure**.

For the straight-line distance between two physical points, call `frame%measure_displacement(first, last, components, distance)`. All arguments use model units. The scalar distance is independent of the frame, and the three signed components follow its axes from the first point to the last.

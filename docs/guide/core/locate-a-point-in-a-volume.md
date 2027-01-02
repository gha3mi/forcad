title: Locate a physical point in a volume
category: Evaluation

Use `closest_point` on a volume to recover parameters for a physical position. The search includes the interior and all boundaries. For an inverse query, check the physical distance between the input and the returned point as well as the solver diagnostic.

The [volume query example](https://github.com/gha3mi/forcad/blob/main/examples/core/example_closest_point.f90) uses a 4 × 2 × 3 mm block. Run it from the checkout root.

```sh
pixi run -e gnu fpm run --features example-core,release --example example-closest-point
```

| Query (mm) | Returned \((u,v,w)\) | Closest position (mm) | Distance (mm) |
| --- | --- | --- | ---: |
| \((3,0.5,1.5)\) | \((0.75,0.25,0.5)\) | \((3,0.5,1.5)\) | 0 |
| \((3,0.5,4)\) | \((0.75,0.25,1)\) | \((3,0.5,3)\) | 1 |

The map is \(\mathbf x=(4u,2v,3w)\) mm. Dividing the interior query coordinates by the side lengths recovers its parameters. The exterior query reaches the W max face. On a general curved volume the solver can converge to a local minimum. A residual within your physical tolerance verifies a match. A larger residual alone cannot establish that the point lies outside.

**Studio equivalent.** In [Measurements](../studio/measure-geometry.html), choose **Include interior** for the same search. On a volume, **Snap → Closest point** targets the visible exterior face. For a query restricted to a known face in Fortran, extract that face with `slice`, then [project onto the resulting surface](project-a-point.html).

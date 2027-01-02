title: Project a point onto a surface
category: Evaluation

Use `closest_point` to project a physical position onto the continuous surface. It returns the parameters and, optionally, the physical position. If you need the ID of an existing sampled vertex, use `nearest_sample` on a grid created with `sample`.

The example projects \((3,0.5,4)\) mm onto a 4 × 2 mm face at \(z=3\) mm. Both parameter intervals are \([0,1]\).

Run the [closest-point example](https://github.com/gha3mi/forcad/blob/main/examples/core/example_closest_point.f90) from the checkout root.

```sh
pixi run -e gnu fpm run --features example-core,release --example example-closest-point
```

| Search | Result | Distance |
| --- | --- | ---: |
| `face%nearest_sample` on a 2 × 2 grid | Vertex 2 at (4, 0, 3) | 1.500 mm |
| `face%closest_point` | UV (0.75, 0.25) at (3, 0.5, 3) | 1.000 mm |
| `edge%closest_point` on the lower edge | U = 0.75 at (3, 0, 3) | 1.118 mm |

The face projection removes only the vertical offset of 1 mm. The lower edge adds a lateral offset of 0.5 mm. To measure that clearance, first extract the edge using `edge = face%slice(direction=2, parameter=0.0_rk)`. Refining the sample grid changes which vertices you can snap to.

On a folded surface, several local minima can exist. To start near a known feature, pass an in-domain parameter pair as `initial_parameters`. For a position inside a solid, [query the volume](locate-a-point-in-a-volume.html).

**Studio equivalent.** In the viewport **Snap** menu, choose **Closest point** and drag a control point near another visible patch. For a numerical query from a program, use the [surface API](../../type/nurbs_surface.html).

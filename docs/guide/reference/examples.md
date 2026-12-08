title: Bundled examples

## Studio projects

Choose a screenshot under **Home → Samples** to open an editable project. The files are in `example/studio/`. To select a chess piece and inspect its parameter space, follow [Explore a project in Studio](../tutorials/explore-studio.html).

| Examples | What to explore |
| --- | --- |
| Chess, Head | Multipatch volumes and freeform surfaces |
| Plate, Airfoil | Structured quadrilateral meshes on surfaces |
| Bracket, Gear, Nozzle | Structured hexahedral meshes in solids and passages |
| Pipe | Free-form deformation with an editable control lattice |
| Joint, Frame | Rolled steel connections and braced framing |

<div class="doc-gallery" markdown="1">

<figure class="doc-figure" markdown="1">

![Chess board and pieces next to the Scene tree in ForCAD Studio](../../media/studio-chess.webp)

<figcaption>Chess illustrates multipatch volumes and saved meshes.</figcaption>
</figure>

<figure class="doc-figure" markdown="1">

![Two views of the Head sample with surface patch edges visible in ForCAD Studio](../../media/studio-head.webp)

<figcaption>Head uses surface patches to model the face, glasses, and cap.</figcaption>
</figure>

</div>

## Fortran examples

The Fortran programs are in `example/core/`, and the benchmark is in `example/benchmark/`. From the checkout root, open a [compiler shell](build.html) and run a target by name. Examples write exports under `example/output/`, grouped by format (`vtk/`, `iges/`, and `ppm/`). Choose a target below to read the program and see its output filenames.

```sh
fpm run --example example_plate_hole_4_3d --profile examples
```

| Example target | Topic |
| --- | --- |
| [`demo_curve`](https://github.com/gha3mi/forcad/blob/v1.0.0/example/core/demo_curve.f90) | Create and sample a NURBS curve |
| [`demo_surface`](https://github.com/gha3mi/forcad/blob/v1.0.0/example/core/demo_surface.f90) | Refine a surface and export its parameter lines |
| [`demo_volume`](https://github.com/gha3mi/forcad/blob/v1.0.0/example/core/demo_volume.f90) | Create and export a volume patch |
| [`shape_circle`](https://github.com/gha3mi/forcad/blob/v1.0.0/example/core/shape_circle.f90) | Construct an exact rational circle. Try `shape_ring_2d` or `shape_ring_3d` for a surface or solid. |
| [`example_helix_pipe`](https://github.com/gha3mi/forcad/blob/v1.0.0/example/core/example_helix_pipe.f90) | Construct a helical pipe |
| [`example_plate_hole_4_3d`](https://github.com/gha3mi/forcad/blob/v1.0.0/example/core/example_plate_hole_4_3d.f90) | Construct a plate volume with an elliptical cutout |
| [`put_to_nurbs`](https://github.com/gha3mi/forcad/blob/v1.0.0/example/core/put_to_nurbs.f90) | Map the supplied 23,200 nodes and 20,577 hex cells into a volume. [Try it with two cells first](../fortran/map-mesh-nodes.html). |
| [`nearest_point_2d`](https://github.com/gha3mi/forcad/blob/v1.0.0/example/core/nearest_point_2d.f90) | Query a surface for the position nearest a physical point. Compare [sampled and continuous queries](../fortran/project-a-point.html). |
| [`lsq_fit_bspline_3d`](https://github.com/gha3mi/forcad/blob/v1.0.0/example/core/lsq_fit_bspline_3d.f90) | Fit a spline volume to sampled data |
| [`lsq_fit_nurbs_2d`](https://github.com/gha3mi/forcad/blob/v1.0.0/example/core/lsq_fit_nurbs_2d.f90) | Fit a rational surface to torus samples and report relative errors by coordinate. Try `lsq_fit_nurbs_1d` or `lsq_fit_nurbs_3d` for other patch ranks. |
| [`poisson_iga_solver_2d`](https://github.com/gha3mi/forcad/blob/v1.0.0/example/core/poisson_iga_solver_2d.f90) | [Run the unit-square Poisson problem and inspect its field](../iga/run-surface-poisson.html) |
| [`poisson_iga_solver_3d`](https://github.com/gha3mi/forcad/blob/v1.0.0/example/core/poisson_iga_solver_3d.f90) | [Inspect the field inside the unit cube and verify its error](../iga/run-volume-poisson.html) |
| [`forcad_benchmark`](https://github.com/gha3mi/forcad/tree/v1.0.0/example/benchmark) | Benchmark geometry, meshing and analysis workflows |

To time a single workflow, run the benchmark with a case name. Each run also checks its numerical result. `--help` lists the available cases and groups.

```sh
fpm run --example forcad_benchmark --profile benchmarks -- --case mesh-volume --size small --repeat 3
```

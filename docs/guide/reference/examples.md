title: Bundled examples

## Studio projects

Choose a screenshot under **Home → Samples** to open an editable project. The files are in `examples/studio/`. To select a chess piece and inspect its parameter space, follow [Explore a project in Studio](../tutorials/explore-studio.html).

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

The Fortran examples are in `examples/core/`. Run a target by name from the checkout root. Replace `gnu` with your [compiler environment](build.html#supported-compilers). Examples write exports under `examples/output/`, grouped by format (`vtk/`, `iges/`, and `ppm/`). Choose a target below to read the program and see its output filenames.

```sh
pixi run -e gnu fpm run --features examples,release --example example_plate_hole_4_3d
```

| Example target | Topic |
| --- | --- |
| [`demo_curve`](https://github.com/gha3mi/forcad/blob/dev/examples/core/demo_curve.f90) | Create and sample a NURBS curve |
| [`demo_surface`](https://github.com/gha3mi/forcad/blob/dev/examples/core/demo_surface.f90) | Refine a surface and export its parameter lines |
| [`demo_volume`](https://github.com/gha3mi/forcad/blob/dev/examples/core/demo_volume.f90) | Create and export a volume patch |
| [`shape_circle`](https://github.com/gha3mi/forcad/blob/dev/examples/core/shape_circle.f90) | Construct an exact rational circle. Try `shape_ring_2d` or `shape_ring_3d` for a surface or solid. |
| [`example_helix_pipe`](https://github.com/gha3mi/forcad/blob/dev/examples/core/example_helix_pipe.f90) | Construct a helical pipe |
| [`example_plate_hole_4_3d`](https://github.com/gha3mi/forcad/blob/dev/examples/core/example_plate_hole_4_3d.f90) | Construct a plate volume with an elliptical cutout |
| [`put_to_nurbs`](https://github.com/gha3mi/forcad/blob/dev/examples/core/put_to_nurbs.f90) | Map the supplied 23,200 nodes and 20,577 hex cells into a volume. [Try it with two cells first](../fortran/map-mesh-nodes.html). |
| [`nearest_point_2d`](https://github.com/gha3mi/forcad/blob/dev/examples/core/nearest_point_2d.f90) | Query a surface for the position nearest a physical point. Compare [sampled and continuous queries](../fortran/project-a-point.html). |
| [`lsq_fit_bspline_3d`](https://github.com/gha3mi/forcad/blob/dev/examples/core/lsq_fit_bspline_3d.f90) | Fit a spline volume to sampled data |
| [`lsq_fit_nurbs_2d`](https://github.com/gha3mi/forcad/blob/dev/examples/core/lsq_fit_nurbs_2d.f90) | Fit a rational surface to torus samples and report relative errors by coordinate. Try `lsq_fit_nurbs_1d` or `lsq_fit_nurbs_3d` for other patch ranks. |
| [`poisson_iga_solver_2d`](https://github.com/gha3mi/forcad/blob/dev/examples/core/poisson_iga_solver_2d.f90) | [Run the unit-square Poisson problem and inspect its field](../iga/run-surface-poisson.html) |
| [`poisson_iga_solver_3d`](https://github.com/gha3mi/forcad/blob/dev/examples/core/poisson_iga_solver_3d.f90) | [Inspect the field inside the unit cube and verify its error](../iga/run-volume-poisson.html) |

## Benchmarks

### Core

The programs in `benchmark/core/` time geometry, meshing and analysis workflows. Each case in `forcad_benchmark` checks its numerical result. Use `--help` to list cases and groups.

```sh
pixi run -e gnu fpm run --features benchmark,release --example forcad_benchmark -- --case mesh-volume --size small --repeat 3
```

### Studio

The benchmark in `benchmark/studio/` runs Qt offscreen at 1536 × 900. It opens a temporary copy of Chess by default. To use another project, pass `--project "path/to/model.fcad"`.

```sh
pixi run -e gnu fpm run --features studio-benchmark,release --example studio_benchmark -- --repeat 3 --csv build/gnu.csv
```

For a compiler comparison, change `gnu` in both the environment and the output filename. Keep the project, repeat count, hardware and `OMP_NUM_THREADS` the same. Run one compiler at a time.

- **Views** — `--case fit` uses the opening view. `--case close` zooms in four wheel steps. The default runs both in Presentation mode with Fast Navigation off.
- **Timing** — Each view gets one warm-up pass. Each measured pass includes nine orbit and nine zoom frames. The table shows median and 95th-percentile frame times, throughput and peak process memory. CSV rows separate input-to-paint time from rendering time. Loading, settling, picking and file writes are outside the timed intervals.
- **Checks** — Each input must move the camera and draw a full-quality frame. After each pass, Studio compares picks at 54 viewport positions with the warm-up results. Add `--capture build/gnu-frames` to save the warm-up viewport PNGs and pick IDs for comparison. Choose a new directory and a new CSV filename for each run.

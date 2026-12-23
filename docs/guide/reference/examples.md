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
| [`demo_curve`](https://github.com/gha3mi/forcad/blob/v1.1.0/examples/core/demo_curve.f90) | Create and sample a NURBS curve |
| [`demo_surface`](https://github.com/gha3mi/forcad/blob/v1.1.0/examples/core/demo_surface.f90) | Refine a surface and export its parameter lines |
| [`demo_volume`](https://github.com/gha3mi/forcad/blob/v1.1.0/examples/core/demo_volume.f90) | Create and export a volume patch |
| [`shape_circle`](https://github.com/gha3mi/forcad/blob/v1.1.0/examples/core/shape_circle.f90) | Construct an exact rational circle. Try `shape_ring_2d` or `shape_ring_3d` for a surface or solid. |
| [`example_helix_pipe`](https://github.com/gha3mi/forcad/blob/v1.1.0/examples/core/example_helix_pipe.f90) | Construct a helical pipe |
| [`example_plate_hole_4_3d`](https://github.com/gha3mi/forcad/blob/v1.1.0/examples/core/example_plate_hole_4_3d.f90) | Construct a plate volume with an elliptical cutout |
| [`put_to_nurbs`](https://github.com/gha3mi/forcad/blob/v1.1.0/examples/core/put_to_nurbs.f90) | Map the supplied 23,200 nodes and 20,577 hex cells into a volume. [Try it with two cells first](../fortran/map-mesh-nodes.html). |
| [`nearest_point_2d`](https://github.com/gha3mi/forcad/blob/v1.1.0/examples/core/nearest_point_2d.f90) | Query a surface for the position nearest a physical point. Compare [sampled and continuous queries](../fortran/project-a-point.html). |
| [`lsq_fit_bspline_3d`](https://github.com/gha3mi/forcad/blob/v1.1.0/examples/core/lsq_fit_bspline_3d.f90) | Fit a spline volume to sampled data |
| [`lsq_fit_nurbs_2d`](https://github.com/gha3mi/forcad/blob/v1.1.0/examples/core/lsq_fit_nurbs_2d.f90) | Fit a rational surface to torus samples and report relative errors by coordinate. Try `lsq_fit_nurbs_1d` or `lsq_fit_nurbs_3d` for other patch ranks. |
| [`poisson_iga_solver_2d`](https://github.com/gha3mi/forcad/blob/v1.1.0/examples/core/poisson_iga_solver_2d.f90) | [Run the unit-square Poisson problem and inspect its field](../iga/run-surface-poisson.html) |
| [`poisson_iga_solver_3d`](https://github.com/gha3mi/forcad/blob/v1.1.0/examples/core/poisson_iga_solver_3d.f90) | [Inspect the field inside the unit cube and verify its error](../iga/run-volume-poisson.html) |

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

For a compiler comparison, change `gnu` in both the environment and the output filename. Keep the project, repeat count, hardware and `OMP_NUM_THREADS` the same. Run one compiler at a time. With OpenMP enabled, Studio limits the active threads to the available processors and the amount of work in each frame.

- **Views** — `--case fit` uses the opening view. `--case close` zooms in four wheel steps. By default both run with fixed quality and adaptive refinement.
- **Sampling** — Set `--spacing 5 --tolerance 0.25 --aa 2` to specify the default modeling settings explicitly. Spacing and tolerance are in pixels. With Render, the default is 4 samples per pixel. Use `--no-adaptive` to disable curvature refinement.
- **Navigation** — Add `--auto-fps 60` to target 60 fps during movement. The CSV records the target (zero when off), actual samples per pixel and pixel step for each frame. Keep Auto FPS off when comparing compilers at fixed quality.
- **Timing** — Each view gets one warm-up pass. Each measured pass includes nine orbit and nine zoom frames. The terminal reports median and 95th-percentile frame times, throughput and peak process memory. CSV rows separate input-to-paint time from rendering time. Loading, settling, picking and file writes are outside the timed intervals.
- **Viewport** — The benchmark starts with geometry and basic shading. Use `--meshes` to overlay visible meshes or `--meshes-only` to benchmark them alone. Add `--render` to use the project's appearance. Texture, lighting and ray options enable rendering automatically.
- **Profiling** — Add `--stages build/stages.csv` for a separate per-frame breakdown in milliseconds. Use `raster_ms` for elapsed raster time. The `band_*` columns sum work across parallel bands and can exceed elapsed time. Within `band_faces_ms`, `grid_coverage_ms` measures native opaque grid traversal, coverage and fill, and `grid_shading_ms` measures vertex shading. Compare these with `band_lines_ms` to identify costly frames. The extra clocks affect timings. Leave diagnostics off for compiler comparisons.
- **Rendering** — Each CSV row counts the geometry and mesh points projected for that frame (`projected_points`) and the display quads submitted for rasterization (`display_quads`). Copying a projected point to a volume face adds no projection. Quads are counted before occlusion, once even if they span several rendering bands.
- **Textures** — Add `--texture cylindrical` to map one generated 512 × 512 checkerboard onto the project's surfaces and volumes. Other choices are `uv`, `planar`, `spherical`, `box` and `triplanar`. Add `--patch-local` to a spatial projection to follow each patch. The CSV project label includes the projection and placement. Omit the option for the original appearance.
- **Surface detail** — Compare `--texture triplanar` with `--texture triplanar --detail`. The latter maps roughness, metallic and height from the same tile and enables anisotropy and clearcoat. Preparation of filtered image levels happens before timing. The CSV marks this run with `[detail]`.
- **Fields** — Add `--field` to generate a 256 × 256 grayscale tile before timing. Use `--texture planar --field` to change the default UV projection to planar. Use `--texture uvw` for a shared `mix(u,v,w)` field on the six volume faces. Surfaces use the slice at `w = 0`.
- **Camera** — The benchmark uses orthographic projection by default. Add `--perspective` to repeat the navigation sequence with a perspective lens. Compare runs with the same projection and visible workload.
- **Lighting** — Compare `--light camera` and `--light point` at the same 40% roughness. Both accept the texture options above. Add `--hdr` to resolve shaded faces in linear light. The CSV project label includes `[HDR]` when this mode is active.
- **Scene rays** — Add `--reflection 40` or `--transmission 60` for percentages on the temporary material. Transmission treats faces as thin sheets. Use `--closed` with transmission to assign the material only to volumes. Use isolated volumes with unambiguous exit faces. Set `--ray-depth` from 1 to 8 to bound successive scene hits. For a direct comparison, keep the same texture, sky and camera in both runs.
- **Environment** — Use `--sky` for a repeatable procedural sky or `--environment scene.hdr` for a local Radiance panorama. Both enable the background, diffuse light and reflections on the temporary project. Add `--perspective --hdr` to see the background vary across the frame. The warm-up includes filter preparation.
- **Shadows** — Compare `--lights 1` with `--lights 1 --shadows` for one point source. Use `--area-samples 4` to replace it with a disk and sample four positions per shadow. This option enables shadows and accepts 1–256 samples. Without `--lights`, either shadow option adds one source. The CSV project label records the settings.
- **Project lights** — Add `--lights 1`, `--lights 4` or `--lights 16` to the same run. The temporary project gains that many point lights around the model. Total intensity stays constant as the count changes. The CSV records the added count in the project label. Use `--render` alone for the original lighting.
- **Checks** — Each input must move the camera and draw a full-quality frame. After each pass, Studio compares picks at 54 viewport positions with the warm-up results. Add `--capture build/gnu-frames` to save the warm-up viewport PNGs and pick IDs for comparison. Choose a new directory and a new CSV filename for each run.

#### Compare Studio builds

Pass one CSV per build. The chart reads the project, viewport settings and compiler details from the CSVs. fpm reads the ForCAD version from `VERSION` at build time and the benchmark records it in each CSV. Visible patch counts describe the scene at load time. Zooming in can put some patches outside the viewport.

```sh
pixi run -e gnu fpm run --features studio-plot,release --example studio_plot -- build/gnu.csv build/intel.csv build/flang.csv
```

Open `build/studio-plots/comparison.png` or `comparison.svg`. Use `-o DIRECTORY` to save a separate report for another project.

- **Navigation speed** shows frames per second for orbit and zoom. Each bar shows total frames divided by total input-to-paint time. With multiple passes, the thin line spans the slowest and fastest passes. Zoom is relative to the opening view.
- **Peak memory** shows the process peak in MiB through the last measured frame. The terminal includes the final picking checks, which can raise the peak.

The footer shows the mean per frame for each view, combining measured orbit and zoom frames across builds. These counts describe the rendering work and can change with the camera even when the project stays the same.

The chart lists selected performance flags. Each CSV retains the full output of `compiler_options()`, which can include local paths.

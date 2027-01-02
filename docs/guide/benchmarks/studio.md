title: Studio benchmark

Choose any current `.fcad` project. Studio runs Qt offscreen on a temporary copy. Use the same input file, optional panorama and source revision when comparing builds.

## Studio

Use `--project FILE` to benchmark a model, or [`--results`](#simulation-and-result-playback) for a generated plate. Start with a single configuration and use a suite for a compiler comparison. Keep navigation, interaction and Trace timings in separate CSVs.

### Single configuration

This run measures the Robotic Arm at fixed sampling with rendering enabled. The explicit filename keeps the result separate from later suites.

```sh
pixi run -e gnu fpm run --features benchmark-studio,release --example benchmark-studio -- --project examples/studio/robot.fcad --no-adaptive --render --csv build/robot.csv
```

The Qt window measures 1536 × 900 pixels. The CSV records the actual viewport size. By default Studio measures the opening view (`fit`) and a view four wheel steps closer (`close`). Each view has one warm-up and three measured passes. A pass has nine orbit frames and nine zoom frames.

Studio compares picks at 54 viewport positions with the warm-up results. Picking, loading, settling and file writes run outside the frame timer. Use `--capture DIR` to save warm-up PNGs and pick IDs in a new directory.

| Goal | Options for a single run |
| --- | --- |
| Choose a camera | `--case fit` or `--case close`. Add `--perspective` for perspective projection. |
| Change layers | Start with shaded geometry. Use `--meshes` for an overlay, `--meshes-only` for visible meshes or `--render` for project appearance. |
| Control sampling | `--spacing` and `--tolerance` use pixels. `--aa` sets samples per pixel. Use `--help` for permitted values and current defaults. |
| Compare direct queries | Use `--geometry quads` and `--geometry nurbs` with geometry visible. Direct mode uses the original CAD boundaries for picking and Trace. Navigation still draws a sampled grid. |
| Test motion quality | Compare `--auto-fps 60` separately. The CSV records the target, actual sample count and pixel step. |
| Map textures | `--texture` accepts `uv`, `planar`, `cylindrical`, `spherical`, `box`, `triplanar` and `uvw`. Add `--patch-local` for spatial projections, `--detail` for surface channels or `--field` for a generated texture. |
| Change lighting | Choose `--light camera` or `--light point`. Add `--lights N` for N lights sharing fixed total intensity. Use `--hdr` for linear shading. |
| Add shadows | Use `--shadows` for point shadows or `--area-samples 4` for disk shadows. Both add a source when needed. |
| Change surroundings | Use either `--sky` for a procedural sky or `--environment scene.hdr` for a local panorama. |
| Trace scene rays | `--reflection 40` and `--transmission 60` set percentages. Add `--closed` for transmission through volumes and `--ray-depth N` to bound successive hits. |

Texture, lighting and ray options turn on rendering. Change one variable at a time and use a fresh CSV for each configuration.

### Repeatable adaptive measurements

Fix `--refinement-mib N` for each run. Zero uses available memory. Compare the per-patch `refinement_point_limit`, retained `grid_bytes`, `projected_points` and `display_quads` before attributing speed differences to a compiler.

Refinement can complete at different moments during a gesture. Compare settled `*-rest-*.png` images and pick maps from `--capture`. Use `--no-adaptive` on both builds for a frame-by-frame comparison. Check `max_settle_event_ms` for the longest Qt event dispatch while settling before the measured gesture.

### Full comparison

Run the available compilers one at a time. This Bash example uses Chess, eight reference threads and all applicable configurations. Replace the project and thread count as needed. Keep matching timing files together in `build/benchmark/studio/`.

```sh
project=examples/studio/chess.fcad
export OMP_NUM_THREADS=8

pixi run -e gnu fpm run --features benchmark-studio,release --example benchmark-studio -- --suite all --project "$project"
pixi run -e intel fpm run --features benchmark-studio,release --example benchmark-studio -- --suite all --project "$project"
pixi run -e flang fpm run --features benchmark-studio,release --example benchmark-studio -- --suite all --project "$project"
pixi run -e nvhpc fpm run --features benchmark-studio,release --example benchmark-studio -- --suite all --project "$project"
pixi run -e gnu fpm run --features plot-benchmark,release --example plot-benchmark -- studio
```

The plotter writes one `build/benchmark/studio/comparison.svg`. It checks project content using `project_id`. To select individual files or change the format, see [Comparing builds](index.html#comparing-builds).

Each suite configuration runs in a fresh process with five measured passes per view by default. Cases that require missing inputs, such as a visible mesh, are skipped. To see configuration IDs without opening a project, run the following.

```sh
pixi run -e gnu fpm run --features benchmark-studio,release --example benchmark-studio -- --list
```

- **Selection.** Choose groups or IDs such as `--suite display,texture,reflection-3`. Available groups are `display`, `quality`, `aa`, `spacing`, `tolerance`, `texture`, `lighting`, `rays`, `depth`, `scaling` and `stress`. Shared reference cases run once.
- **Scaling.** Suites use `OMP_NUM_THREADS` or eight when unset. By default, scaling adds powers of two below the reference count. Set `--threads 1,4,8` to choose the extra counts. Studio can use fewer workers on small frames.
- **Optional inputs.** Add `--environment scene.hdr` to include a panorama in the lighting group. Add `--stages build/gnu-stages.csv` for a separate profiling run per case. Pair each timing file with its profile when plotting, for example `build/benchmark/studio/gnu.csv --stages build/gnu-stages.csv`.

### Reading the figure

| Quantity | Interpretation |
| --- | --- |
| Navigation speed | Frames divided by total input-to-paint time. Whiskers span the slowest and fastest passes. Use `--case close` or `--action orbit` on the plotter to narrow the selection. |
| Frame time | Median, P95 and P99 across selected frames. The upper percentiles use nearest rank. With fewer than 100 frames P99 equals the maximum. |
| Peak memory | Process peak in MiB through the last measured frame, including warm-up. |
| OpenMP speedup | FPS relative to one thread for the same build and gesture when available. |
| Workload | Projected points and display quads per frame averaged across builds for the reference configuration. Quads are counted once before occlusion. |
| Footer | Compiler names, versions, bar patterns and one shared benchmark command. Set the project, compiler and optional panorama paths on the local machine. |

For a single configuration, request both `--csv FILE` and `--stages FILE` to retain ordinary and detailed timings. Use `raster_ms` for elapsed raster time. The `band_*` columns sum parallel work and can exceed elapsed time. Compare `grid_coverage_ms` and `grid_shading_ms` with `band_lines_ms` to locate slow frames. Extra clocks can affect timings.

### Selection and editing feedback

Measure hover, selections and guide changes with the camera fixed. Plot these results separately from navigation timings.

```sh
pixi run -e gnu fpm run --features benchmark-studio,release --example benchmark-studio -- --project examples/studio/robot.fcad --case fit --no-adaptive --render --shadows --repeat 3 --interactions build/feedback.csv
pixi run -e gnu fpm run --features plot-benchmark,release --example plot-benchmark -- studio build/feedback.csv --case fit -o build/feedback
```

Repetition zero captures the first pass. Later passes measure warm queries, mouse and tree selections, guide toggles and clearing. Available actions depend on visible objects. `first_paint_ms` measures time to the first viewport paint. A value of −1 means Qt delivered no paint for the action. `feedback_ms` includes queued event processing until the viewport settles.

Check `scene_paints`, `shade_passes`, `trace_resets` and `coverage_bytes` to distinguish a repaint from a new shading pass. Use `--rebuild-coverage` for an idle comparison without retained depth. To test feedback during Trace instead, combine `--interactions build/live.csv` with `--trace build/samples.csv --spp 4`.

### Simulation and result playback

Use a generated 128 × 64 quad plate for repeatable measurements without a project file or an external solver.

```sh
pixi run -e gnu fpm run --features benchmark-studio,release --example benchmark-studio -- --results --repeat 5 --interactions build/results.csv
pixi run -e gnu fpm run --features plot-benchmark,release --example plot-benchmark -- studio build/results.csv -o build/results
```

Each pass borrows the plate and mesh, publishes four temperature samples through the simulation callbacks, accepts the recording and displays it. The benchmark checks a recorded step and an interpolated time against *T(x,t) = 300 + 50x + t* K. It then invalidates the run and rebuilds the mesh for the next pass. The original geometry stays in the document.

Use `dispatch_ms` for direct API calls and `feedback_ms` for the whole interaction, including worker completion and queued paints. Compare `peak_bytes` across repeats to track the process high-water mark, which includes Qt and Undo history. It cannot measure current field storage. Plot these timings separately from navigation and other interaction runs.

### Progressive stills

Measure the Studio Trace job separately from viewport FPS. This mode requires fixed geometry and excludes suites, mesh overrides, Auto FPS and viewport stages.

```sh
pixi run -e gnu fpm run --features benchmark-studio,release --example benchmark-studio -- --project examples/studio/robot.fcad --trace build/stills.csv --spp 4 --bounces 1 --seed 192 --repeat 3
```

Each view warms up once. Add `--capture DIR` to save its warm-up HDR. Setup ends when Studio initializes sampling. Total time runs from the Trace request through the final Qt update, including setup, event scheduling and display conversion. File export and initial project loading stay outside the still timer. The longest event-processing call indicates responsiveness.

### Orbit export and stress cases

To include sequence output costs, choose a fresh capture directory. Each repeat and warm-up creates an independent sequence. The CSV separates sampling packets from total wall time. Use `--filter 0` for raw output, `1` for spatial reconstruction or `2` for temporal reconstruction.

```sh
pixi run -e gnu fpm run --features benchmark-studio,release --example benchmark-studio -- --project examples/studio/robot.fcad --trace build/orbit.csv --capture build/orbit --frames 3 --fps 30 --orbit 65 --filter 2 --case fit --spp 2 --bounces 0 --repeat 1
```

For viewport stress tests use `--suite stress` or choose one `--stress` case. The options cover camera flight (`flight`), near clipping (`near`), translucent layers (`overlap`), uneven patches (`uneven`) and a dense mesh cut (`section`). These changes affect the temporary scene only.

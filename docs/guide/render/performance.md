title: Sampling and performance

Start with a fixed seed, image size, geometry and camera. Measure the cost of each stage before changing its settings. Keep a known hit and a reference image alongside the timing.

## Choose what to sample

Three controls affect different errors.

| Symptom | Control | Check |
| --- | --- | --- |
| A curved silhouette looks faceted. | Increase Core mesh counts along the curved direction or [trace the original surface](camera.html#direct-cad-in-a-render-scene). | Measure depth, normal and silhouette error before shading. |
| A projected edge looks jagged. | Set `sample_count=` in `raster%initialize`. Choose a value from `raster_sample_counts`, currently 1, 2, 4, 8, 16, 32 or 64. | Inspect the edge after resolving the row. More samples require more depth and color storage. |
| A traced image looks noisy. | Increase `render_settings%samples` or enable stratified sampling. Check the light sample count for noisy penumbrae. | Compare linear RGB with an independent, higher-sample reference. |

For a fixed trace the number of primary samples is width × height × `scale`² × `samples`. At 320 × 180 with four samples and `scale=1` that is 230,400. At `scale=2` the output is 640 × 360 and costs 921,600 primary samples. Secondary rays and light samples add work.

A single sample uses the pixel center. With multiple samples `stratified=.true.` distributes the sample positions across the pixel. Set a nonnegative `seed` for repeatable comparisons. A perspective lens can sample a finite `aperture` diameter in model units. Set `focus` to the focus distance or leave it at zero to use the target distance.

## Set a stopping rule

| Mode | Settings | When sampling stops |
| --- | --- | --- |
| Fixed | `samples=16` | After 16 passes. Use this mode to measure throughput. |
| Global error | `samples=64, tolerance=0.01_dp` | From the fourth pass, stop when the estimated RMS standard error over linear RGB falls below the threshold or the sample limit is reached. |
| Adaptive | `samples=64, pilot=4, tolerance=0.01_dp` | Use four independent pilot passes to allocate retained samples by 4 × 4 tile. Strong transitions retain the full budget. |
| Time limit | `samples=64, seconds=2.0_dp` | Check wall time at packet boundaries. A final packet can overrun the deadline. |

`tolerance` is a fraction of reference white. The estimate describes sampling noise. Geometry error, biased lighting and isolated bright pixels can remain visible at low RMS error. Pilot passes add work and never enter the final mean. Use a pilot count from 4 through `samples`, a positive tolerance and no time limit. Call `settings%is_valid()` before starting.

`bounces` limits diffuse transport. For local occlusion, set `bounces=0` and give `occlusion` a positive radius in model units. [Material depth](materials.html#choose-a-boundary) controls reflection and transmission independently. For a finite area source, `area_budget=0` uses the full set of light samples. A smaller positive budget rotates a subset across draws. Compare the resulting noise as well as runtime.

## Budget memory

Use 64-bit integers for byte counts. For valid dimensions, the base image reservation is

```fortran
pixels = int(width, int64) * height * settings%scale**2
image_bytes = pixels * settings%bytes_per_pixel()
```

At 1920 × 1080 with `scale=1`, fixed sampling and no guides, 16 bytes per pixel reserve about 31.6 MiB. Enabling variance, adaptive targets or reconstruction guides increases the reservation. Direct CAD also needs scratch space per worker. Leave room for it in the image budget.

| Query | What it measures |
| --- | --- |
| `model%storage(n, patch_count=m)` | Initial estimate for `n` native quads and `m` empty patch descriptors. Use `integer(int64)` for `n`. |
| `model%storage(n, patches)` | Peak index build storage including prepared patches and temporary sorting buffers. |
| `model%bytes()` | Retained geometry and index storage. Account separately for materials, images, environment and application state. |
| `model%workspace_bytes()` | CAD intersection scratch for one caller. A quad-only index needs no CAD scratch. |
| `job%image%workspace_bytes()` | Actual worker storage during the active trace. |

Use `threads=1` as a baseline. With OpenMP enabled compare several worker counts at a fixed packet size. Packets smaller than 128 pixels currently run serially. A packet ends at the next pass boundary even when its size exceeds the pixels left in that pass.

## Reuse work after an edit

Finish outstanding queries before replacing scene data. Restart image accumulation after changing geometry, camera, textures, materials or lights.

| Change | Reuse | Refresh |
| --- | --- | --- |
| Exposure or white balance | Linear image | [Display transform](output.html#redisplay-a-bright-surface) only. |
| Highlight or guide | Opaque depth and the shaded image while projection and occlusion stay fixed | Overlay tiles only. |
| Camera | World-space visibility index and decoded images | Projected grids, camera-dependent bindings and prepared lights. |
| A few quad coordinates | Tree topology and identifiers | `model%refit_range(first, replacements, ok)` with the one-based original array position and unchanged IDs. |
| All coordinates, same topology | Index partition | `model%refit(faces, ok, patches=patches)` with matching identities and span domains. Omit `patches=` when only quads changed. |
| New cells, changed connectivity or different span domains | Unchanged source assets | Build a new index. |

For an in-place edit, `model%take_faces(faces)` transfers the native quad buffer to the caller. Queries miss until refit or rebuild. Keep the original kind, object, part, face and cell identity in the same order. For a small edit prefer `%refit_range` on the attached index. The caller retains the replacement array.

### Reuse projected grids and depth

For banded rendering, prepare a shared `raster` workspace with `%prepare_batches(grids, mappings, edges)`. Bind textured slots with `%bind_grid`. Cache projected bounds with `%prepare_grid` or `%prepare_edges` before starting workers. Pass `workspace=work, batch=i` to `%draw_grid` or `%shaded_quad` and `workspace=work, part=i` to `%grid_edges`. Each worker writes its own raster.

Use `buffer%save_depth(depth)` after the opaque pass. Supply a real64 array shaped (sample count, band width, band height). On a new tile with the same sample count and a one-pixel step, call `tile%restore_depth(depth, origin)` with the source band’s top-left pixel. Only the overlap is copied. You can also draw occluders with `%flat_grid` and clear just the color with `%clear_ink()`. Use [scene queries](camera.html#pick-a-native-cell) for selection.

## Measure a change

Run the [Render benchmark](../benchmarks/render.html) to separate scene preparation, build, refit, queries, sampling and reconstruction. Compare [direct NURBS and native quads](../benchmarks/render.html#sampled-and-direct-cad) at a target accuracy. The [annulus test](../benchmarks/render.html#annulus-silhouette) checks geometric coverage independently of exposure and shading. Use the [Studio benchmark](../benchmarks/studio.html) for interactive redraws.

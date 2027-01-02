title: Render benchmark

Measure CPU rendering without Qt. The benchmark times geometry preparation, index changes, ray queries and sampling separately. Use the [comparison guide](index.html#comparing-builds) to keep runs comparable.

## Render

Begin with a native quad scene. Run from the checkout root with an empty `build/benchmark/render/` folder or keep each comparison’s CSVs separate.

```sh
pixi run -e gnu fpm run --features benchmark-render,release --example benchmark-render
pixi run -e gnu fpm run --features plot-benchmark,release --example plot-benchmark -- render
```

The default scene has a warped floor and two walls, each with a 64 × 64 grid of quads. The default frame is 320 × 180 pixels with four samples per pixel and one bounce. After one warm-up the benchmark measures five repetitions.

| Stage | What the timer includes |
| --- | --- |
| Build and refit | Build the visibility index and refit it after doubling the floor height. |
| Query | Test 4,096 rays against the changed floor. The program checks hit cell, UV coordinates and distance. |
| Sample | Render the original scene. Fixed sampling uses width × height × samples per pixel primary samples. Shadows and secondary rays add work. |
| Filter | Reconstruct the image when `--denoised FILE` is active. The CSV separates this cost from sampling. |

Choose the frame with `--width` and `--height`, mesh density with `--grid`, and query count with `--queries`. Set `--threads` to an available CPU count or use the OpenMP default. Hold `--seed`, `--samples`, `--bounces`, `--area-samples` and `--packet` fixed across builds. The packet size counts pixels.

Use `--counters FILE` for an extra untimed serial replay with fixed sampling. It counts rays, shadow queries, candidate faces, roots and material and light evaluations. Image export and validation run outside the sampling timer.

### Analytical checks

The benchmark checks the camera and shading independently of the timed scene.

| Check | Expected result | Absolute tolerance |
| --- | --- | --- |
| Perspective length | A two-unit segment at depth 8 spans 720 × 50 / 36 × 2 / 8 = 250 pixels. | 10⁻¹⁰ px |
| Finite shadow | A plane at distance 8 blocks a light at 9 and leaves one at 7 visible. | Exact ID and visibility |
| Emission | Switching on the emitter adds linear RGB (1, 0, 0) at three interior points. | 10⁻⁷ per channel |
| Background | A miss returns the linear decoding of sRGB (12, 20, 30). | 10⁻⁷ per channel |
| Exposure | After inverting highlight compression and the linear sRGB branch, one stop doubles the intensity. | 10⁻¹² |

### Image quality

Use two independent seeds. Save the first run with a high sample count as a candidate reference. Measure the second against that image, keeping dimensions, geometry, lighting and bounce count unchanged.

```sh
pixi run -e gnu fpm run --features benchmark-render,release --example benchmark-render -- --area-samples 16 --samples 96 --seed 125 --repeat 1 --raw build/reference.rgb --csv build/reference.csv
pixi run -e gnu fpm run --features benchmark-render,release --example benchmark-render -- --area-samples 16 --samples 16 --seed 77 --reference build/reference.rgb --denoised build/clean.rgb --csv build/quality.csv
pixi run -e gnu fpm run --features plot-benchmark,release --example plot-benchmark -- render build/quality.csv -o build/quality
```

Raw images store linear RGB triplets in native float32 format with X increasing first. Keep the matching CSV because the file contains no scene metadata. The benchmark checks the reference byte count and rejects nonfinite values. The plotter checks the recorded `reference_id` across builds.

The CSV gives root mean square error, maximum absolute error and signed mean difference (output minus reference) over all channels. Filtering adds a second set of metrics. `--raw FILE` keeps the original image, while `--hdr FILE` saves the filtered result when filtering is active.

For a convergence study, double the reference sample count with independent seeds until the difference between two references is small compared with the target error. At each test sample count, use several other seeds and report the mean and standard deviation of RMS error. Compare `sampling_s` at the first sample count that meets the target. A single high-sample frame cannot establish convergence.

To isolate sampling policy, try `--area-samples 16 --area-budget 4 --stratified 1` for stratified light sampling. For adaptive tiles, use `--pilot 4 --error-ppm 50000` and at least four samples. The primary sample count includes pilot work.

### Sampled and direct CAD

Choose `--geometry quads` and `--geometry nurbs` to compare two representations of the same rational canopy over a mesh floor. Both differ from the default floor and two walls. The plot command selects just this pair, even if other timings exist.

```sh
export OMP_NUM_THREADS=4
pixi run -e gnu fpm run --features benchmark-render,release --example benchmark-render -- --geometry quads --grid 32 --repeat 5
pixi run -e gnu fpm run --features benchmark-render,release --example benchmark-render -- --geometry nurbs --grid 32 --repeat 5
pixi run -e gnu fpm run --features plot-benchmark,release --example plot-benchmark -- render build/benchmark/render/gnu-quads.csv build/benchmark/render/gnu-nurbs.csv
```

Compare preparation, build and refit, nearest and shadow queries, sampling, persistent bytes and analytical errors. Depth uses model units. Normal angles use degrees. A mask mismatch means two representations disagree about coverage. An unresolved query means the solver could not decide the intersection.

Change `--grid` in a separate pair to compare the cost at a target accuracy. When measuring image error, give both runs the same linear reference.

### Annulus silhouette

Use the [Core annulus dimensions](index.html#geometry-and-analysis-references) to check coverage against a known orthographic projection. The solid has inner and outer radii of 1 and 2 m. The sampled representation has four physical sides with N angular cells each. Choose N ≥ 8 with `--grid`. The direct case uses the original boundaries.

```sh
pixi run -e gnu fpm run --features benchmark-render,release --example benchmark-render -- --geometry annulus-quads --grid 64 --threads 4
pixi run -e gnu fpm run --features benchmark-render,release --example benchmark-render -- --geometry annulus-nurbs --grid 64 --threads 4
pixi run -e gnu fpm run --features plot-benchmark,release --example plot-benchmark -- render build/benchmark/render/gnu-annulus-quads.csv build/benchmark/render/gnu-annulus-nurbs.csv
```

During warm-up the benchmark tests every pixel center before and after refitting. The solid grows from 2.5 to 3 m in height. The part and camera rotate together by 90° about X and translate by (5, −4, 2) m. The distance from the camera to the top changes from 2.5 to 2 m. Each hit must retain face 6 of volume 1 with distance error at most 10⁻⁹ m.

At a scale of `s = min(width, height) / (2 + √6)` pixels per metre, the continuous area is 3πs² square pixels. The discrete mask includes every center at distance s through 2s from the image center. At 320 × 180 the continuous area is 15,423.954 square pixels and the mask includes 15,456 centers.

Read `mask_errors` before shading and antialiasing. Direct NURBS must match every center. Quad errors must stay within the circular chord error bound at each rim. Use increasing grid counts and fresh filenames to check convergence. Separate direct rays probe the seam and the repeated root at an outer tangent. Timed nearest and shadow queries target radius 1.5 m.

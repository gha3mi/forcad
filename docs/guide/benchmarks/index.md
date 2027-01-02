title: Benchmarks
ordered_subpage: render.md
ordered_subpage: studio.md

Choose the component that owns the work you want to measure.

| Component | Input | Main measurements |
| --- | --- | --- |
| [Core](#core) | Generated spline geometry | Operation time, throughput, numerical error |
| [Render](render.html#render) | Native quads or direct NURBS boundaries | Index construction, queries, CPU sampling, image error |
| [Studio](studio.html#studio) | Your project or a generated plate | Navigation, picking, playback, interaction latency, memory, Trace |

Use [release builds](../getting-started/build.html#build-and-run) from the checkout root. Append `-- --help` to any benchmark command for supported options. Shell examples use Bash. In PowerShell, set the thread count with `$env:OMP_NUM_THREADS = "8"`.

## Comparing builds

Keep the machine, source revision, workload, OpenMP settings and repeat count fixed. Run builds one at a time. Record the CPU, revision and compiler options alongside the CSVs, especially any machine-specific flags.

The default location is `build/benchmark/<component>/<compiler>.csv`. Some geometry choices add a suffix. The benchmarks refuse to overwrite a CSV. Use `--csv FILE` for another run or move old timings elsewhere before repeating a comparison.

The shared Fortran plotter uses [fplotlib](https://github.com/fortran-lang/fplotlib). Give it the component and the CSVs to compare. When you omit the paths, it reads that component’s default folder and writes one `comparison.svg` there. Keep only matching timing files together. Use `--format png` for PNG and `-o DIR` to choose another folder.

## Core

This example compares GNU and Intel on Linux. Use the environments available on your platform. Any one compiler can run the plotter.

```sh
export OMP_NUM_THREADS=8
pixi run -e gnu fpm run --features benchmark-core,release --example benchmark-core
pixi run -e intel fpm run --features benchmark-core,release --example benchmark-core
pixi run -e gnu fpm run --features plot-benchmark,release --example plot-benchmark -- core
```

The default run warms up and measures all in-memory cases at the small size with five repeats. Short operations run in batches. The CSV records seconds per workload, throughput and accuracy checks. The figure shows the median in milliseconds and whiskers spanning the fastest and slowest repeats. Compare throughput within a case because work units differ.

| Option | Use |
| --- | --- |
| `--case mesh-volume` | Measure one workload. |
| `--case mesh` | Measure a group. Use `--help` for all case names, groups and work units. |
| `--case fields` | Time nodal interpolation at hex centers (`field-fem`) and rational volume sampling (`field-iga`). Both check the exact field *x + 2y − 3z* on a unit cube. `field-series` interpolates a three-component nodal history at *t = 1* between 0.5 and 2 s and checks *u(x,t) = (1 + t)x*. Mesh and field setup stay outside the timed region. |
| `--case field-record` | Measure one append to a full two-frame ring on the same hex mesh. Verify the retained time and the newest vector at every node. The numeric payload includes the active field, two retained frames and their timestamps. |
| `--case field-solver` | Also in `fields`. Time one `simulation%poll` that publishes a precomputed vector into an existing nodal field. The check compares all three components with *2x* on the unit cube. The timer excludes host setup, numerical solution and the reference comparison. |
| `--case rays` | Compare span preparation, ordinary and prepared differential evaluation, and nearest, early-exit and miss queries on a rational canopy. |
| `--case projection` | Compare nearest grid search, surface projection and volume location. |
| `--case exchange` | Time IGES and VTK output using temporary files in the working directory. |
| `--size medium` | Choose `small`, `medium` or `large`. |
| `--repeat 7` | Change the number of measured repeats after warm-up. |

With multiple builds, the first CSV sets the speedup baseline. To select the baseline explicitly and save a PNG, run the following after both benchmarks.

```sh
pixi run -e gnu fpm run --features plot-benchmark,release --example plot-benchmark -- core build/benchmark/core/gnu.csv build/benchmark/core/intel.csv --format png -o build/benchmark/core
```

### Geometry and analysis references

**Annular extrusion.** The `annulus-height` case uses the same dimensions as the [Render silhouette check](render.html#annulus-silhouette). For inner and outer radii of 1 and 2 m, the section area is 3π m². Increasing the height from 2.5 to 3 m increases the volume from 7.5π to 9π m³. At the final height, integrate the elements in the original pose and again after rotation and translation.

The sum of the top control derivatives along the extrusion direction must give `dV/dh = 3π` m² in both poses. The relative error limit is 10⁻¹⁰. Work counts Gauss points at order 12 × 4 × 3.

**Poisson convergence.** Run `--case iga-sine` at each size, using separate CSVs. Two quadratic patches meet at x = 1 on [0, 3] × [0, 1]². The exact solution has zero boundary values.

\[
u = \sin(\pi x/3)\sin(\pi y)\sin(\pi z),
\qquad -\Delta u = \frac{19\pi^2}{9}u.
\]

The timer covers the linear solve. Work counts free degrees of freedom. The maximum absolute residual must be at most 10⁻¹⁰. A separate six-point Gauss rule in each direction integrates the squared field error. Divide by the exact squared norm 3/8 before taking the square root.

The relative L² error should decrease with refinement and stay below 1/n³ for n = 2, 3 and 5 spans per patch direction. Use `iga-solve` for the exactly representable polynomial case.

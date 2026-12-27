title: Build environments

Use Pixi to choose a compiler and run fpm. Studio is the default target. The `core` feature builds the Fortran library without linking Qt.

## Platform prerequisites

Install [Pixi](https://pixi.sh/) on all platforms.

- **Linux x86-64** — Pixi supplies the GNU, Intel and LLVM toolchains. For NVIDIA, install the [26.11ng-beta HPC SDK](https://developer.nvidia.com/hpc-sdk/releases/ngbeta) and put its `compilers/bin` directory on your `PATH` before running Pixi.
- **macOS** — Install the Xcode Command Line Tools with `xcode-select --install` to provide the macOS SDK.
- **Windows x64** — Install Visual Studio Build Tools with **Desktop development with C++**, including the Windows SDK. Pixi activates these tools for both Intel and Flang.

## Prepare a checkout

Clone the repository and select the release tag.

```sh
git clone https://github.com/gha3mi/forcad.git
cd forcad
git switch --detach v1.2.0
```

Run the Pixi commands below from this folder. The first build fetches the dependencies.

## Supported compilers

CI runs the debug and release tests and checks Studio on the platforms below. The GNU, Intel and LLVM versions are pinned in [pixi.lock](https://github.com/gha3mi/forcad/blob/v1.2.0/pixi.lock). The NVIDIA toolchain comes from the HPC SDK.

| Fortran compiler | Version | Pixi environment | Supported platforms |
| --- | --- | --- | --- |
| GNU Fortran (`gfortran`) | 16.2.0 | `gnu` | Linux x86-64, macOS Intel and Apple silicon |
| Intel Fortran (`ifx`) | 2026.2.1 | `intel` | Linux x86-64, Windows x64 |
| LLVM Flang (`flang`) | 23.1.6 | `flang` | Linux x86-64, Windows x64 |
| NVIDIA Fortran (`nvfortran`) | 26.11ng-beta | `nvhpc` | Linux x86-64 |

The `lfortran` environment is experimental. CI tests it on Linux, macOS and Windows. The version in `pixi.lock` does not yet pass the full test suite.

On macOS, GNU Fortran builds the Fortran code and Clang++ builds the Qt bindings against libc++.

On Linux, `nvhpc` selects `nvfortran`, `nvc` and `nvc++` from the installed SDK. Both Fortran profiles use `-Kieee` to preserve subnormal values and IEEE floating-point behavior.

## Build and run

Run these commands from the checkout root. Replace `gnu` with the compiler environment for your platform. On Windows, Pixi prepares the Qt bindings for Studio, its tests and its viewport benchmark.

| Goal | Command |
| --- | --- |
| Launch Studio | `pixi run -e gnu fpm run --profile release` |
| Test Studio | `pixi run -e gnu fpm test --features studio-tests,debug` |
| Build Core | `pixi run -e gnu fpm build --features core,release` |
| Test Core | `pixi run -e gnu fpm test --features core-tests,debug` |
| Run a geometry example | `pixi run -e gnu fpm run --features examples,release --example demo_curve` |
| Benchmark Core | `pixi run -e gnu fpm run --features benchmark,release --example forcad_benchmark` |
| Benchmark Studio | `pixi run -e gnu fpm run --features studio-benchmark,release --example studio_benchmark -- --project examples/studio/chess.fcad` |

See [Benchmarks](examples.html#benchmarks) for project selection, timings and compiler comparisons.

Use `debug` for development or `release` for optimized builds. With `--features`, include the build mode in the feature list and omit `--profile`. For example, `pixi run -e gnu fpm test --features core-tests,release` runs the optimized Core tests.

The compiler flags for each platform and build mode are in [fpm.toml](https://github.com/gha3mi/forcad/blob/v1.2.0/fpm.toml). [pixi.toml](https://github.com/gha3mi/forcad/blob/v1.2.0/pixi.toml) defines the tool versions and Qt environment.

## Working precision

ForCAD requests 15 decimal digits by default. Use the library's `rk` kind in
your code. Set at most one macro for a build.

| Macro | Kind selection |
| --- | --- |
| `REAL32` | `selected_real_kind(6)` |
| `REAL64` (default) | `selected_real_kind(15)` |
| `REALXDP` | `selected_real_kind(18)` |
| `REAL128` | `selected_real_kind(33)` |

These switches select the core library’s working kind. Use the default for the Studio build and the bundled color-map examples. Declare your own data and real literals with `rk` so the compiler checks calls against the library you built.

## Dependencies by purpose

| To build or run | What it uses |
| --- | --- |
| Core | fpm 0.14, a Fortran compiler, [forIGES](https://github.com/rweed/forIGES) for IGES exchange and [fordebug](https://github.com/gha3mi/fordebug) for diagnostics. |
| Studio | Core, OpenMP, C/C++ compilers, Qt 6 and [qt-fortran](https://github.com/jacobwilliams/qt-fortran). Pixi supplies pkg-config on Unix and Python for the Windows Qt setup. |
| Tests | Both suites use [forunittest](https://github.com/gha3mi/forunittest) and OpenMP. Only the Studio suite needs Qt. |
| Examples and benchmarks | Image examples use [forimage](https://github.com/gha3mi/forimage) and [forcolormap](https://github.com/vmagnin/forcolormap). Image examples, Poisson solvers and the nearest-point benchmark use [fortime](https://github.com/gha3mi/fortime). The Studio benchmark also needs Qt. |
| Optional Assistant | [Connect an installed agent](../assistant/connect-agent.html) to use the Assistant in Studio. |
| Documentation and lint | Pixi provides FORD for `pixi run docs` and Fortitude for `pixi run lint`. |

## Generate documentation locally

Run `pixi run docs` from the checkout root. FORD generates the handbook, public API reference and their search index in `docs/ford`. Open `docs/ford/index.html` or serve the site locally:

```sh
pixi run -e docs python -m http.server 8000 --bind 127.0.0.1 --directory docs/ford
```

Open <http://127.0.0.1:8000/>, enter a term in **Search docs**, and press Enter. The browser loads Lunr for search, MathJax for equations and Bootstrap for API navigation from a CDN. You can also browse [all guides](../index.html) and the [public API](api.html) directly from disk.

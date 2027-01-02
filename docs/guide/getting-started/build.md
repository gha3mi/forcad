title: Build environments

Choose a toolchain with Pixi and a component with fpm. The default application is ForCAD Studio. Core and Render can run without Qt.

## Platform prerequisites

Install [Pixi](https://pixi.sh/) and Git. Then prepare the tools for your platform.

- **Linux x86-64** — Pixi supplies GNU, Intel and LLVM compilers. For NVIDIA, install the [HPC SDK](https://developer.nvidia.com/hpc-sdk/releases/ngbeta) and add its `compilers/bin` to `PATH`. The repository’s Linux workflow uses 26.11ng-beta.
- **macOS** — Run `xcode-select --install` for the SDK and Command Line Tools. The GNU environment pairs GNU Fortran with Clang++ for Qt.
- **Windows x64** — Install Visual Studio Build Tools with **Desktop development with C++** and the Windows SDK. The Pixi task prepares the Qt bindings for Studio targets.

## Prepare a checkout

```sh
git clone https://github.com/gha3mi/forcad.git
cd forcad
```

Run the commands below from the checkout root. Use the handbook from the same revision as the checkout. The first run downloads dependencies and compiles the chosen target.

## Supported compilers

| Pixi environment | Compiler | Linux x86-64 | macOS Intel and Apple silicon | Windows x64 |
| --- | --- | :---: | :---: | :---: |
| `gnu` | GNU Fortran | Yes | Yes | — |
| `intel` | Intel ifx | Yes | — | Yes |
| `flang` | LLVM Flang | Yes | — | Yes |
| `nvhpc` | NVIDIA Fortran | Yes | — | — |

The `lfortran` environment is experimental. Check [pixi.toml](https://github.com/gha3mi/forcad/blob/main/pixi.toml) for compiler constraints and [pixi.lock](https://github.com/gha3mi/forcad/blob/main/pixi.lock) for resolved versions. NVIDIA uses the SDK installed on the host.

## Build and run

Replace `gnu` with the environment above. For Studio, select a profile. For an explicit component, put the build mode in the feature list. Use `release` for optimized builds and `debug` for development checks.

```sh
pixi run -e gnu fpm run --profile release
pixi run -e gnu fpm build --features core,release
pixi run -e gnu fpm build --features render,release
```

Run the linter before the debug suites. Each test target builds the component it exercises. Replace `debug` with `release` to test an optimized build.

```sh
pixi run lint
pixi run -e gnu fpm test --features test-core,debug
pixi run -e gnu fpm test --features test-render,debug
pixi run -e gnu fpm test --features test-studio,debug
```

See the [example catalog](../examples/index.html#fortran-examples) for runnable programs, [benchmarks](../benchmarks/index.html) for performance measurements and [library setup](build-library.html) to use ForCAD as a dependency.

## Working precision

Declare model data with `real(rk)` and real literals with the `_rk` suffix. Import `rk` from `forcad_core`. Keep the default for Studio.

| Core macro | Minimum decimal digits requested |
| --- | ---: |
| `REAL32` | 6 |
| `REAL64` (default) | 15 |
| `REALXDP` | 18 |
| `REAL128` | 33 |

Core uses `selected_real_kind`. A compiler may lack a kind with the requested precision. Select at most one macro and rebuild dependent code with the same choice.

## Dependencies by purpose

| Component | Dependencies |
| --- | --- |
| Core | fpm 0.14, a Fortran compiler, [forIGES](https://github.com/rweed/forIGES) for IGES exchange and [fordebug](https://github.com/gha3mi/fordebug) for diagnostics |
| Render | Core, OpenMP and [ForColormap](https://github.com/vmagnin/forcolormap) for scalar result colors |
| Studio | Render, C and C++ compilers, Qt 6 and [qt-fortran](https://github.com/jacobwilliams/qt-fortran) |
| Tests | The chosen component, OpenMP and [forunittest](https://github.com/gha3mi/forunittest) |
| Examples and benchmarks | The chosen component and OpenMP |
| Benchmark plots | [fplotlib](https://github.com/fortran-lang/fplotlib) |
| Assistant | An optional [installed agent](../assistant/connect-agent.html) |

[fpm.toml](https://github.com/gha3mi/forcad/blob/main/fpm.toml) records the exact dependencies, build flags and available targets.

## Generate documentation locally

```sh
pixi run docs
pixi run -e docs python -m http.server 8000 --bind 127.0.0.1 --directory docs/ford
```

Open [the local handbook](http://127.0.0.1:8000/) to check navigation, search and the [public API](../api/operations.html). Edit the Markdown or Fortran source and rebuild. FORD replaces generated files under `docs/ford/`.

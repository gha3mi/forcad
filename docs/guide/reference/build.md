title: Build environments

The root `fpm.toml` builds one ForCAD library from `src/`, the Studio executable from `app/`, tests from `test/` and examples from `example/`. Pixi supplies fpm, the compiler toolchain and Qt for all builds.

## Platform prerequisites

Install [Pixi](https://pixi.sh/) on all platforms.

- **Linux x86-64** — Pixi supplies the build tools.
- **macOS** — Install the Xcode Command Line Tools with `xcode-select --install` to provide the macOS SDK.
- **Windows x64** — Install Visual Studio Build Tools with **Desktop development with C++**, including the Windows SDK. Pixi activates these tools for both Intel and Flang.

## Prepare a checkout

Clone ForCAD v1.0.0 with Git.

```sh
git clone --branch v1.0.0 https://github.com/gha3mi/forcad.git
cd forcad
```

Run the Pixi commands below from this folder. The first build fetches the dependencies.

## Supported compilers

CI builds and tests the debug and release profiles on each listed platform. Versions are taken from [pixi.lock](https://github.com/gha3mi/forcad/blob/v1.0.0/pixi.lock).

| Fortran compiler | Locked version | Pixi environment | Supported platforms |
| --- | --- | --- | --- |
| GNU Fortran (`gfortran`) | 16.2.0 | `gnu` | Linux x86-64, macOS Intel and Apple silicon |
| Intel Fortran (`ifx`) | 2026.2.1 | `intel` | Linux x86-64, Windows x64 |
| LLVM Flang (`flang`) | 23.1.6 | `flang` | Linux x86-64, Windows x64 |

On macOS, GNU Fortran builds the Fortran code and Clang++ builds the Qt bindings against libc++.

For a manually installed NVIDIA HPC SDK on Linux, `fpm.toml` also provides `nvfortran` flags. This configuration is outside the Pixi and CI matrix.

## Build and run

On Windows, run fpm through Pixi from the checkout root. Pixi prepares the Qt bindings with the selected compiler before calling fpm. Use `intel` in place of `flang` for Intel.

```sh
pixi run -e flang fpm build --profile release
pixi run -e flang fpm test --profile debug
pixi run -e flang fpm run --profile release
```

On Linux or macOS, enter a compiler shell and run fpm directly.

```sh
pixi shell -e gnu
fpm build --profile release
fpm test --profile debug
fpm run --profile release
```

On Windows, after the first build through Pixi, you can also run fpm directly in `pixi shell -e flang` or `pixi shell -e intel`. Use the same environment for the build and the shell. To build a separate project that depends on ForCAD, enter the compiler shell from the ForCAD checkout before changing to your project directory.

Debug and Release flags are specified per compiler and operating system in [fpm.toml](https://github.com/gha3mi/forcad/blob/v1.0.0/fpm.toml). [pixi.toml](https://github.com/gha3mi/forcad/blob/v1.0.0/pixi.toml) defines the tool versions and Qt environment.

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
| Library and Studio | fpm, Fortran and C/C++ compilers, OpenMP, Qt 6 and [qt-fortran](https://github.com/jacobwilliams/qt-fortran). [forIGES](https://github.com/rweed/forIGES) writes IGES geometry and [fordebug](https://github.com/gha3mi/fordebug) supplies diagnostics. Pixi supplies pkg-config on Unix and Python for the Windows Qt setup. |
| Tests and examples | [forunittest](https://github.com/gha3mi/forunittest) runs assertions. The image examples use [forimage](https://github.com/gha3mi/forimage) and [forcolormap](https://github.com/vmagnin/forcolormap). Timed examples use [fortime](https://github.com/gha3mi/fortime). fpm fetches their Fortran dependencies. |
| Optional Assistant | [Connect an installed agent](../assistant/connect-agent.html) to use the Assistant in Studio. |
| Documentation and lint | Pixi provides FORD for `pixi run docs` and Fortitude for `pixi run lint`. |

## Generate documentation locally

Run `pixi run docs` from the checkout root. FORD generates the handbook, public API reference and their search index in `docs/ford`. Open `docs/ford/index.html` or serve the site locally:

```sh
pixi run -e docs python -m http.server 8000 --bind 127.0.0.1 --directory docs/ford
```

Open <http://127.0.0.1:8000/>, enter a term in **Search docs**, and press Enter. The browser loads Lunr for search, MathJax for equations and Bootstrap for API navigation from a CDN. You can also browse [all guides](../index.html) and the [public API](api.html) directly from disk.

title: Build environments

The root `fpm.toml` builds one ForCAD library from `src/`, the Studio executable from `app/`, tests from `test/` and examples from `example/`. Pixi supplies fpm, the compiler toolchain and Qt for all builds.

| Pixi environment | Fortran compiler | Platforms |
| --- | --- | --- |
| `gnu` | GNU Fortran | Linux, macOS (Apple Silicon and Intel) |
| `intel` | Intel ifx from Intel’s oneAPI channel | Linux, Windows |
| `flang` | LLVM Flang | Linux, Windows |

## Build and run

Follow the [platform prerequisites](../how-to/install.html). On Windows, run fpm through Pixi from the checkout root. Pixi prepares the Qt bindings with the selected compiler before calling fpm. Use `intel` in place of `flang` for Intel.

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

Debug and Release flags are specified per compiler and operating system in [fpm.toml](https://github.com/gha3mi/forcad/blob/dev/fpm.toml). [pixi.toml](https://github.com/gha3mi/forcad/blob/dev/pixi.toml) defines the tool versions and Qt environment.

## Working precision

ForCAD requests 15 decimal digits by default. Use the library's `rk` kind in
your code. Set at most one macro for a build.

| Macro | Kind selection |
| --- | --- |
| `REAL32` | `selected_real_kind(6)` |
| `REAL64` (default) | `selected_real_kind(15)` |
| `REALXDP` | `selected_real_kind(18)` |
| `REAL128` | `selected_real_kind(33)` |

The compiler must support the requested precision.

## Generate documentation locally

Run `pixi run docs` from the checkout root. FORD generates the handbook, public API reference and their search index in `docs/ford`. Open `docs/ford/index.html` or serve the site locally:

```sh
pixi run -e docs python -m http.server 8000 --bind 127.0.0.1 --directory docs/ford
```

Open <http://127.0.0.1:8000/>, enter a term in **Search docs**, and press Enter. The browser loads Lunr for search, MathJax for equations and Bootstrap for API navigation from a CDN. You can also browse [all guides](../index.html) and the [public API](api.html) directly from disk.

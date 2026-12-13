title: Build the Fortran library
category: Setup

[Prepare a ForCAD checkout](../reference/build.html#prepare-a-checkout) and choose a [supported compiler](../reference/build.html#supported-compilers). Run the following command from the checkout root.

```sh
pixi run -e gnu fpm build --features core,release
```

Replace `gnu` with `intel` or `flang` on Windows. The `core` feature builds only `source/core/` and skips Qt setup. Use `debug` instead of `release` for runtime checks.

[Run the bundled curve example](run-curve-example.html) or [use ForCAD in your own program](../tutorials/first-curve.html). The [build reference](../reference/build.html#build-and-run) lists the available targets.

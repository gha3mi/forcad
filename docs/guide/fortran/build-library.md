title: Build the Fortran library
category: Setup

[Prepare the ForCAD checkout](../reference/build.html#prepare-a-checkout). From its root folder, choose the build command for your platform.

| Platform | Release build |
| --- | --- |
| Linux or macOS with GNU Fortran | `pixi run -e gnu fpm build --profile release` |
| Windows with LLVM Flang | `pixi run -e flang fpm build --profile release` |

A successful build creates the library and Studio executable under `build/`. To run the core tests, use `fpm test` in place of `fpm build` in the same command. For other compilers or a debug build, see [Build environments](../reference/build.html#supported-compilers).

Next, [run the bundled curve example](run-curve-example.html) or [use ForCAD as a dependency in your own program](../tutorials/first-curve.html).

title: Build the Fortran library
category: Setup

[Prepare a ForCAD checkout](../reference/build.html#prepare-a-checkout) and choose a [supported compiler](../reference/build.html#supported-compilers). From the checkout root, build and test with its Pixi environment. For GNU Fortran, run

```sh
pixi run -e gnu fpm build --profile release
pixi run -e gnu fpm test --profile release
```

Use `-e intel` for Intel Fortran or `-e flang` for LLVM Flang. A successful build creates the library and Studio executable under `build/`.

To run the examples that use plain `fpm` commands, [enter the corresponding compiler shell](../reference/build.html#build-and-run). Then [run the bundled curve example](run-curve-example.html) or [use ForCAD in your own program](../tutorials/first-curve.html).

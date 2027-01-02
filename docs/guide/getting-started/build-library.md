title: Use Core or Render in an fpm project
category: Setup

ForCAD exposes geometry through `forcad_core` and CPU rendering through `forcad_render`. Both work without Qt. For interactive windows and editable project files, use the [Studio API](../api/document.html).

## Model with Core

[Prepare a checkout](build.html#prepare-a-checkout). Build Core and check it with the bundled curve example. Substitute your [compiler environment](build.html#supported-compilers) for `gnu`.

```sh
pixi run -e gnu fpm build --features core,release
pixi run -e gnu fpm run --features example-core,release --example example-curve
```

The example checks the two-inch radius and prints the midpoint error after an IGES round trip. To use the library in an adjacent project, add this dependency to its `fpm.toml`. The path is relative to that manifest.

```toml
[dependencies]
forcad = { path = "../forcad", features = ["core"] }
```

Import the objects you need with `use forcad_core, only: rk, curve`. Follow [Evaluate your first curve](first-curve.html) for a complete application.

## Headless rendering

For a project that also renders images, replace the dependency block with the following. The `render` feature includes Core. Declare OpenMP in the application so fpm links its runtime.

```toml
[dependencies]
forcad = { path = "../forcad", features = ["render"] }
openmp = "*"
```

Run the [native quad example](https://github.com/gha3mi/forcad/blob/main/examples/render/example_render.f90) from the ForCAD checkout.

```sh
pixi run -e gnu fpm run --features example-render,release --example example-render
```

The example constructs a mesh, builds a scene, picks the center of the quad and saves `build/quad.hdr` and `build/quad.png`. For larger images, see the [progressive example](https://github.com/gha3mi/forcad/blob/main/examples/render/example_progressive.f90) and [rendering guide](../render/camera.html). Keep the scene alive and unchanged while a render job uses it.

## Scalar fields and textures

Choose `core` to evaluate a formula numerically. Prepare the expression once with `scalar_field%prepare`, then reuse the evaluator at each sample. Give concurrent callers separate evaluators.

Choose `render` to turn a field into an image with `texture%sample_field`. See [textures and mapping](../render/textures.html) for coordinate systems and channels.

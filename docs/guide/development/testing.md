title: Test the three components

Run from the checkout root with the [compiler environment](../getting-started/build.html#supported-compilers) you want to test. Start with lint.

```sh
pixi run lint
```

## Debug

```sh
pixi run -e gnu fpm test --features test-core,debug
pixi run -e gnu fpm test --features test-render,debug
pixi run -e gnu fpm test --features test-studio,debug
```

## Release

```sh
pixi run -e gnu fpm test --features test-core,release
pixi run -e gnu fpm test --features test-render,release
pixi run -e gnu fpm test --features test-studio,release
```

Use `intel`, `flang` or `nvhpc` in place of `gnu` where supported. For a headless Qt run, set `QT_QPA_PLATFORM=offscreen`. The same test programs run in both profiles. Require zero failures and check the number of registered assertions as well as the rounded percentage.

## Choose a test

| Change | Evidence |
| --- | --- |
| Geometry, fitting or derivatives | Compare against an analytical value or independent numerical estimate with an explicit tolerance. Test valid and rejected input. |
| Rendering or picking | Hold the camera, light and sample settings fixed. Check cell identity, visibility and the expected pixel or hit position. |
| Solver connection | [Check analytical results](../examples/simulation.html), input invalidation, bounded histories and one acceptance. Verify that changing the view preserves the run. |
| Project edit | Verify the intended geometry, one Undo and a save/reopen round trip when persistence changes. |
| Assistant command | Check required permissions, stale targets and errors as well as the successful path. |
| Native widget | Exercise signals, keyboard access and interaction with the document. |

Use `forunittest` and small deterministic fixtures. Temporary exports belong to the suite's isolated directory in `build/test/`. Keep timing comparisons in [benchmarks](../benchmarks/index.html).

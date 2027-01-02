title: Launch ForCAD Studio
category: Getting started

<span id="launch-studio"></span>

Follow the [platform setup](build.html#platform-prerequisites) and [get the source](build.html#prepare-a-checkout). Run one command from the checkout root. Choose the row for your compiler.

| Platform | Launch Studio |
| --- | --- |
| Linux or macOS | `pixi run -e gnu fpm run --profile release` |
| Linux or Windows | `pixi run -e intel fpm run --profile release` |
| Linux or Windows | `pixi run -e flang fpm run --profile release` |
| Linux with NVIDIA HPC SDK | `pixi run -e nvhpc fpm run --profile release` |

The first run installs dependencies and compiles Studio. When **Home** appears, open a sample to [explore Chess](explore-studio.html) or select **New project** to [build a conforming mesh](first-mesh.html).

## Open a project directly

Append `--` before the Studio arguments. This command opens a copy of the Robotic Arm sample viewed from the front.

```sh
pixi run -e gnu fpm run --profile release -- --sample robot --view front
```

See [Studio command line](../studio/cli.html) for camera settings, multiple project tabs and screenshots.

<span id="build-and-test-the-fortran-library"></span><span id="run-the-bundled-curve-example"></span>
For a Fortran application, [build the library](build-library.html) or [run the curve example](run-curve-example.html).

title: Launch ForCAD Studio
category: Getting started

<span id="launch-studio"></span>

[Prepare the ForCAD checkout](../reference/build.html#prepare-a-checkout) and open a terminal in its root folder. Run the command for your compiler.

| Compiler | Platform | Launch command |
| --- | --- | --- |
| GNU Fortran | Linux, macOS | `pixi run -e gnu fpm run --profile release` |
| Intel ifx | Linux, Windows | `pixi run -e intel fpm run --profile release` |
| LLVM Flang | Linux, Windows | `pixi run -e flang fpm run --profile release` |
| NVIDIA HPC SDK (beta) | Linux | `pixi run -e nvhpc fpm run --profile release` |

For NVIDIA, [install the HPC SDK](../reference/build.html#platform-prerequisites) before launching Studio. The first run installs the dependencies and builds the application. On Home, choose **New project** to [create a box](create-a-box.html), or choose a thumbnail under **Samples** to [explore a bundled model](../reference/examples.html#studio-projects).

<span id="build-and-test-the-fortran-library"></span><span id="run-the-bundled-curve-example"></span>
For library development, see [Build the Fortran library](../fortran/build-library.html) or [Run the bundled curve example](../fortran/run-curve-example.html).

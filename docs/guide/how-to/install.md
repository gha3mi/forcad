title: Launch ForCAD Studio
category: Getting started

<span id="launch-studio"></span>

Install [Pixi](https://pixi.sh/) and Git. On macOS, install the Xcode command-line tools. On Windows, install the Visual Studio Build Tools C++ workload and open its x64 developer terminal.

```sh
git clone --branch dev https://github.com/gha3mi/forcad.git
cd forcad
```

On Linux or macOS, launch Studio with GNU.

```sh
pixi run -e gnu fpm run --profile release
```

On Windows, launch Studio with Flang. Pixi prepares the Qt bindings automatically. Replace `flang` with `intel` to use Intel.

```sh
pixi run -e flang fpm run --profile release
```

The first run installs dependencies and builds the application. On Home, choose **New project** to [create your first box](create-a-box.html), or open **Chess** to [inspect an existing model](../tutorials/explore-studio.html).

<span id="build-and-test-the-fortran-library"></span><span id="run-the-bundled-curve-example"></span>
For library development, see [Build the Fortran library](../fortran/build-library.html) or [Run the bundled curve example](../fortran/run-curve-example.html).

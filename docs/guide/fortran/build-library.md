title: Build the Fortran library
category: Setup

Install [Pixi](https://pixi.sh/) and Git and follow the [platform prerequisites](../how-to/install.html). If you already have the checkout, start in its root folder.

```sh
git clone --branch dev https://github.com/gha3mi/forcad.git
cd forcad
```

Build with `pixi run -e gnu fpm build --profile release` on Linux or macOS, or `pixi run -e flang fpm build --profile release` on Windows. The Windows command also prepares the Qt bindings. The [build reference](../reference/build.html) lists the compiler environments and shows how to use a compiler shell.

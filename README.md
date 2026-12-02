<h1><img src="logo/logo.png" alt="ForCAD" width="320"></h1>

[![ForCAD v1.0.0](https://img.shields.io/badge/ForCAD-v1.0.0-336d91)](https://github.com/gha3mi/forcad/releases/tag/v1.0.0)
[![Build and tests](https://github.com/gha3mi/forcad/actions/workflows/CI-CD.yml/badge.svg)](https://github.com/gha3mi/forcad/actions/workflows/CI-CD.yml)
[![Documentation](https://img.shields.io/badge/docs-FORD-336d91)](https://gha3mi.github.io/forcad/)
[![License](https://img.shields.io/badge/license-BSD--3--Clause-blue)](LICENSE)
[![DOI](https://zenodo.org/badge/778032800.svg)](https://doi.org/10.5281/zenodo.10904447)

**Model NURBS geometry, generate structured meshes, and use the same spline basis for analysis.** Build curves, surfaces, and volumes with the Fortran library or work interactively in ForCAD Studio. Studio can export an editable project as a Fortran program that rebuilds its geometry, patch connections, and meshes.

[Documentation](https://gha3mi.github.io/forcad/) · [First Fortran curve](https://gha3mi.github.io/forcad/page/tutorials/first-curve.html) · [First Studio mesh](https://gha3mi.github.io/forcad/page/tutorials/first-mesh.html) · [API reference](https://gha3mi.github.io/forcad/page/reference/api.html)

[<img src="docs/images/chess-viewport.webp" alt="Chessboard and pieces built from NURBS volumes" width="48%">](example/studio/chess.fcad)
[<img src="docs/images/head-viewport.webp" alt="Two portraits constructed from freeform surface patches" width="48%">](example/studio/head.fcad)

*Open Chess on the Studio Home screen to inspect connected volumes and their meshes. Open Head to explore freeform surfaces.*

## Start ForCAD Studio

Install Git and [Pixi](https://pixi.sh/). On macOS, install the Xcode Command Line Tools. On Windows, install the Visual Studio Build Tools with the Desktop development with C++ workload. Clone ForCAD v1.0.0.

```sh
git clone --branch v1.0.0 https://github.com/gha3mi/forcad.git
cd forcad
```

To start ForCAD Studio, run the command for a compiler supported on your platform.

| Pixi compiler | Linux x86-64 | macOS Intel / Apple silicon | Windows x64 | Launch ForCAD Studio |
| --- | :---: | :---: | :---: | --- |
| GNU Fortran | ✓ | ✓ | — | `pixi run -e gnu fpm run --profile release` |
| Intel ifx | ✓ | — | ✓ | `pixi run -e intel fpm run --profile release` |
| LLVM Flang | ✓ | — | ✓ | `pixi run -e flang fpm run --profile release` |

The first launch installs the environment and builds Studio. The [build reference](https://gha3mi.github.io/forcad/page/reference/build.html) lists tested combinations, locked compiler versions, and debug commands.

## Use ForCAD in Fortran

Add ForCAD v1.0.0 to your project's `fpm.toml`.

```toml
[dependencies]
forcad = { git = "https://github.com/gha3mi/forcad.git", tag = "v1.0.0" }
```

To evaluate a NURBS curve from your own data, supply a knot vector, one row of coordinates per control point, and one weight per row. This function returns the coordinates at parameter `u`.

```fortran
function point_on_curve(knots, control_points, weights, u) result(point)
    use forcad, only: nurbs_curve, rk
    implicit none
    real(rk), intent(in) :: knots(:), control_points(:,:), weights(:), u
    real(rk), allocatable :: point(:)
    type(nurbs_curve) :: curve

    call curve%set(knots, control_points, weights)
    if (.not. curve%err%ok) error stop "Invalid curve data"
    point = curve%cmp_Xg(u)
end function point_on_curve
```

Place the function inside a program or module. For a runnable program with example inputs, see [Evaluate your first NURBS curve](https://gha3mi.github.io/forcad/page/tutorials/first-curve.html).

**Dependencies.** ForCAD uses OpenMP, [forIGES](https://github.com/rweed/forIGES) for IGES exchange, and [fordebug](https://github.com/gha3mi/fordebug) for diagnostics. ForCAD Studio uses Qt 6 and [qt-fortran](https://github.com/jacobwilliams/qt-fortran).

## Precision configuration

ForCAD's geometry routines use the public kind `rk`. The default is double precision (`selected_real_kind(15)`). Declare coordinates and weights as `real(rk)` and use literals such as `0.5_rk`.

| Preprocessor flag | Fortran kind | Precision |
| --- | --- | --- |
| `REAL32` | `selected_real_kind(6)` | Single |
| `REAL64` (default) | `selected_real_kind(15)` | Double |
| `REALXDP` | `selected_real_kind(18)` | Extended |
| `REAL128` | `selected_real_kind(33)` | Quadruple |

For a single-precision library, add `preprocess.cpp.macros = ["REAL32"]` inside the braces of the fpm dependency above, or pass `-DREAL32` when compiling the core directly. Choose at most one flag. The compiler must provide the requested precision. Build ForCAD Studio with the default double precision.

## Explore the features

| Task | What you can do |
| --- | --- |
| [Construct and fit geometry](https://gha3mi.github.io/forcad/page/fortran/index.html) | Build Bézier, B-spline, and NURBS patches from control points or fit them to data. Extrude, revolve, sweep, loft, and transform profiles. |
| [Edit and inspect patches](https://gha3mi.github.io/forcad/page/reference/studio-fortran.html) | Change weights, controls, knots, and degree. Refine, split, or extract patches. Probe basis functions, find closest points, and measure geometry. |
| [Assemble and mesh](https://gha3mi.github.io/forcad/page/how-to/mesh-a-multipatch.html) | Join patches, check continuity, and generate line, quadrilateral, or hexahedral cells. Share nodes across joined volume faces. |
| [Analyze geometry and fields](https://gha3mi.github.io/forcad/page/iga/index.html) | Evaluate derivatives and sensitivities. Assemble isogeometric systems with shared degrees of freedom across patches. |
| [Exchange models](https://gha3mi.github.io/forcad/page/reference/file-formats.html) | Save an editable FCAD project, exchange IGES curves and surfaces, export VTK cells, or generate Fortran source. |

The optional [AI Assistant](https://gha3mi.github.io/forcad/page/assistant/index.html) can generate geometry from dimensions or reference images, edit the open model, and request a mesh. Choose a tool-capable agent and enable **Ask for approval** to review its edits.

To read the handbook locally, run `pixi run docs` and open `docs/ford/index.html`.

[Report an issue](https://github.com/gha3mi/forcad/issues) · [Cite ForCAD](https://doi.org/10.5281/zenodo.10904447) · [BSD 3-Clause License](LICENSE)

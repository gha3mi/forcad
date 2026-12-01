<h1><img src="logo/logo.png" alt="ForCAD" width="320"></h1>

[![Latest release](https://img.shields.io/github/v/release/gha3mi/forcad)](https://github.com/gha3mi/forcad/releases/latest)
[![Build and tests](https://github.com/gha3mi/forcad/actions/workflows/CI-CD.yml/badge.svg?branch=dev)](https://github.com/gha3mi/forcad/actions/workflows/CI-CD.yml?query=branch%3Adev)
[![Documentation](https://img.shields.io/badge/docs-FORD-336d91)](https://gha3mi.github.io/forcad/)
[![License](https://img.shields.io/badge/license-BSD--3--Clause-blue)](LICENSE)
[![DOI](https://zenodo.org/badge/778032800.svg)](https://doi.org/10.5281/zenodo.10904447)

**Model NURBS geometry, generate structured meshes, and use the same spline basis for analysis.** Build curves, surfaces, and volumes with the Fortran library or work interactively in ForCAD Studio. Studio can export an editable project as a Fortran program that rebuilds its geometry, patch connections, and meshes.

[Documentation](https://gha3mi.github.io/forcad/) · [First Fortran curve](https://gha3mi.github.io/forcad/page/tutorials/first-curve.html) · [First Studio mesh](https://gha3mi.github.io/forcad/page/tutorials/first-mesh.html) · [API reference](https://gha3mi.github.io/forcad/page/reference/api.html)

[<img src="docs/images/chess-viewport.webp" alt="Chessboard and pieces built from NURBS volumes" width="48%">](example/studio/chess.fcad)
[<img src="docs/images/head-viewport.webp" alt="Two portraits constructed from freeform surface patches" width="48%">](example/studio/head.fcad)

*Open Chess on the Studio Home screen to inspect connected volumes and their meshes. Open Head to explore freeform surfaces.*

## Start ForCAD Studio

Install Git and [Pixi](https://pixi.sh/). On macOS, install the Xcode Command Line Tools. On Windows, use an x64 Visual Studio developer terminal with the C++ build tools installed. Clone the development version.

```sh
git clone --branch dev https://github.com/gha3mi/forcad.git
cd forcad
```

| Platform | Launch Studio | Available Pixi compilers |
| --- | --- | --- |
| Linux x86-64 | `pixi run -e gnu fpm run --profile release` | GNU Fortran, Intel ifx, LLVM Flang |
| macOS, Intel or Apple silicon | `pixi run -e gnu fpm run --profile release` | GNU Fortran |
| Windows x64 | `pixi run -e flang fpm run --profile release` | Intel ifx, LLVM Flang |

The first launch installs the environment and builds Studio. The [build reference](https://gha3mi.github.io/forcad/page/reference/build.html) lists tested combinations, locked compiler versions, and debug commands.

## Use ForCAD in Fortran

Add ForCAD to your project's `fpm.toml`.

```toml
[dependencies]
forcad = { git = "https://github.com/gha3mi/forcad.git", branch = "dev" }
```

This program builds a hollow cylinder and measures its volume. With radii 1 and 2 and a length of 4, the result is 12π cubic units.

```fortran
program measure_tube
    use forcad, only: nurbs_volume, rk
    implicit none
    type(nurbs_volume) :: tube
    real(rk) :: volume

    call tube%set_ring(center=[0._rk, 0._rk, 0._rk], &
                       radius1=1._rk, radius2=2._rk, length=4._rk)
    if (.not. tube%err%ok) error stop "Could not construct the tube"
    call tube%cmp_volume(volume, ngauss=[10, 2, 2])
    if (.not. tube%err%ok) error stop "Could not measure the tube"
    print '(f8.4)', volume   ! 37.6991
end program
```

Save it as `app/main.f90` and run `fpm run --profile release` in the [compiler shell](https://gha3mi.github.io/forcad/page/reference/build.html#build-and-run). The unified build uses OpenMP, [forIGES](https://github.com/rweed/forIGES), [fordebug](https://github.com/gha3mi/fordebug), Qt 6, and [qt-fortran](https://github.com/jacobwilliams/qt-fortran).

## Explore the features

| Task | What you can do |
| --- | --- |
| [Construct and fit geometry](https://gha3mi.github.io/forcad/page/fortran/index.html) | Build Bézier, B-spline, and NURBS patches from control points or fit them to data. Extrude, revolve, sweep, loft, and transform profiles. |
| [Edit and inspect patches](https://gha3mi.github.io/forcad/page/reference/studio-fortran.html) | Change weights, controls, knots, and degree. Refine, split, or extract patches. Probe basis functions, find closest points, and measure geometry. |
| [Assemble and mesh](https://gha3mi.github.io/forcad/page/how-to/mesh-a-multipatch.html) | Join patches, check continuity, and generate line, quadrilateral, or hexahedral cells. Share nodes across joined volume faces. |
| [Analyze geometry and fields](https://gha3mi.github.io/forcad/page/iga/index.html) | Evaluate derivatives and sensitivities. Assemble isogeometric systems with shared degrees of freedom across patches. |
| [Exchange models](https://gha3mi.github.io/forcad/page/reference/file-formats.html) | Save an editable FCAD project, exchange IGES curves and surfaces, export VTK cells, or generate Fortran source. |

The optional [AI Assistant](https://gha3mi.github.io/forcad/page/assistant/index.html) can generate geometry from dimensions or reference images, edit the open model, and request a mesh. Choose a tool-capable agent and enable **Ask for approval** to review its edits.

The published handbook follows `main`. To read the version for this checkout, run `pixi run docs` and open `docs/ford/index.html`.

[Report an issue](https://github.com/gha3mi/forcad/issues) · [Cite ForCAD](https://doi.org/10.5281/zenodo.10904447) · [BSD 3-Clause License](LICENSE)

Copyright © 2026 Seyed Ali Ghasemi

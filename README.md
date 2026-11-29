<h1><a href="logo/logo.png"><img src="logo/logo.png" alt="ForCAD" width="400"></a></h1>

[![Latest release](https://img.shields.io/github/v/release/gha3mi/forcad)](https://github.com/gha3mi/forcad/releases/latest)
[![CI on dev](https://github.com/gha3mi/forcad/actions/workflows/CI-CD.yml/badge.svg?branch=dev)](https://github.com/gha3mi/forcad/actions/workflows/CI-CD.yml?query=branch%3Adev)
[![Documentation](https://img.shields.io/badge/docs-FORD-336d91)](https://gha3mi.github.io/forcad/)
[![License](https://img.shields.io/badge/license-BSD--3--Clause-blue)](LICENSE)
[![DOI](https://zenodo.org/badge/778032800.svg)](https://doi.org/10.5281/zenodo.10904447)

ForCAD models curves, surfaces, and volumes with non-uniform rational B-splines (NURBS). Use the **Fortran library** to build and analyze geometry in a program, or **ForCAD Studio** to edit patches, inspect their basis functions, and mesh them interactively. Studio can export a model as a Fortran program.

[Start Studio](#start-forcad-studio) · [Use ForCAD in Fortran](#use-the-fortran-library) · [Read the handbook](#read-the-handbook)

[<img src="docs/images/chess-viewport.webp" alt="Chess project with solid multipatch pieces" width="48%">](samples/chess.fcad)
[<img src="docs/images/head-viewport.webp" alt="Two heads modeled with freeform surface patches" width="48%">](samples/head.fcad)

*Chess and Head are editable projects. Open either one from Studio Home.*

## Start ForCAD Studio

Install Git and [Pixi](https://pixi.sh/). On macOS, install the Xcode Command Line Tools. On Windows, use an x64 Visual Studio developer terminal with the C++ build tools installed.

```sh
git clone --branch dev https://github.com/gha3mi/forcad.git
cd forcad
```

### Platforms and compilers

Each entry gives the Pixi environment for that platform and Fortran compiler. CI tests these combinations in both debug and release.

| Platform | GNU Fortran 16.2.0 | Intel ifx 2026.2.1 | LLVM Flang 23.1.6 |
| --- | --- | --- | --- |
| Linux x86-64 | `gnu` | `intel` | `flang` |
| macOS (Intel and Apple silicon) | `gnu` | — | — |
| Windows x64 | — | `intel` | `flang` |

On Linux or macOS, launch with `pixi run -e gnu fpm run --profile release`. On Windows, use `pixi run -e flang fpm run --profile release`.

The first launch builds the application. Open **Chess** and follow [Explore a project in Studio](docs/guide/tutorials/explore-studio.md), or [create your first box](docs/guide/how-to/create-a-box.md).

### AI Assistant

The optional **Assistant** can build NURBS curves, surfaces, and volumes from a description or reference file, connect patches, and generate meshes. It can also inspect, measure, and edit an existing model. For example, attach a dimensioned drawing and ask, “Build this tube from four quarter-ring volumes, join their faces, and generate a conforming hex mesh.”

Choose Codex CLI, OpenCode, Claude Code, or Ollama and enable **Tools: Live**. Use a model that supports tool calls and, for drawings, image input. **Ask for approval** lets you review changes before they run. **Undo** reverses a change. [AI Assistant guide](docs/guide/assistant/index.md).

## Use the Fortran library

Add ForCAD to your project's `fpm.toml`.

```toml
[dependencies]
forcad = { git = "https://github.com/gha3mi/forcad.git", branch = "dev" }
```

Save this as `app/main.f90` and run `fpm run --profile release` in a [Qt-enabled compiler shell](docs/guide/reference/build.md#build-and-run). The program measures a tube with inner radius 1, outer radius 2, and length 4. Its volume is 12π cubic units. For a complete project setup, follow [your first NURBS curve](docs/guide/tutorials/first-curve.md).

```fortran
program measure_tube
    use forcad, only: nurbs_volume, rk
    implicit none
    type(nurbs_volume) :: tube
    real(rk) :: volume

    call tube%set_ring(center=[0.0_rk, 0.0_rk, 0.0_rk], &
                       radius1=1.0_rk, radius2=2.0_rk, length=4.0_rk)
    if (.not. tube%err%ok) error stop "Could not construct the tube"
    call tube%cmp_volume(volume, ngauss=[10, 2, 2])
    if (.not. tube%err%ok) error stop "Could not measure the tube"
    print '(f8.4)', volume   ! 37.6991
end program measure_tube
```

## What you can do

| Task | Features |
| --- | --- |
| [Construct geometry](docs/guide/fortran/index.md) | Define Bézier, B-spline, and rational patches from controls, weights and knots. Start from primitives, extrude, revolve, sweep, loft, or transform a patch. |
| [Edit and connect patches](docs/guide/reference/studio-fortran.md) | Edit controls and weights, insert or remove knots, change degree, refine, split, or extract a face or section. Join patches and inspect interface continuity. |
| [Generate meshes](docs/guide/how-to/mesh-a-multipatch.md) | Sample curves, surfaces, and volumes into line, quad, or hex cells. Control resolution by count or size and match nodes across connected volume faces. |
| [Fit and measure](docs/guide/reference/api.md) | Fit curves, surfaces, and volumes to point data, find a closest point, and compute length, area, or volume. |
| [Analyze geometry and fields](docs/guide/iga/index.md) | Evaluate basis functions and derivatives, compute sensitivities to control positions and weights, and assemble IGA systems with shared degrees of freedom. |
| [Work in Studio](docs/guide/how-to/index.md) | Select and inspect objects or mesh cells, probe parameter space, view basis functions, and undo or redo edits. |
| [Exchange files](docs/guide/reference/file-formats.md) | Save editable FCAD projects, exchange IGES curves and surfaces, export VTK geometry or mesh data, and generate Fortran source. |

## Tools and dependencies

Pixi provides fpm, the compiler environment, and Qt. The library uses OpenMP, [forIGES](https://github.com/rweed/forIGES), and [fordebug](https://github.com/gha3mi/fordebug). The unified build includes Studio and its [qt-fortran](https://github.com/jacobwilliams/qt-fortran) bindings. See the [build reference](docs/guide/reference/build.md) for supported platforms, compiler versions, and tools used by tests and examples.

## Read the handbook

Read the [published documentation](https://gha3mi.github.io/forcad/), or run `pixi run docs` and open `docs/ford/index.html` for the version in this checkout. The handbook includes [runnable examples](docs/guide/reference/examples.md), illustrated Studio tasks, and a [table matching Studio tools to Fortran calls](docs/guide/reference/studio-fortran.md).

[Contribute](CONTRIBUTING.md) · [Report an issue](https://github.com/gha3mi/forcad/issues)

To cite ForCAD, use its [Zenodo record](https://doi.org/10.5281/zenodo.10904447), which provides a formatted citation and BibTeX.

Copyright © 2026 Seyed Ali Ghasemi. [BSD 3-Clause License](LICENSE)

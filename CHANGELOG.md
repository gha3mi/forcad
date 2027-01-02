## Unreleased

### Breaking changes

- Studio requires **FCAD format 20**. It cannot open projects from v1.3.0 or earlier. Project views are saved in `.fcad` files and personal preferences in `studio.ini`.
- Replace `use forcad` with imports from `forcad_core`, `forcad_render` or `forcad_studio`. All three use type-bound procedures.
- In Fortran, `set_camera(fov=...)` takes radians. Studio and the Assistant use degrees.
- Semicircles and half-rings now use the specified radii. Halve the old radius arguments to reproduce v1.3.0 geometry.
- Update fpm commands to use names such as `test-core`, `example-render`, `benchmark-studio` and `plot-benchmark`.

### Geometry and meshing

- Link sketches, sweeps and lofts to parameters. Vary multiple dimensions in one study.
- Generate conforming meshes with shared nodes across joined curves, surfaces and volumes.
- Compute lengths, areas and volumes more accurately for rational geometry.

### FEM and IGA

- Connect external solvers to existing meshes and splines. Name regions and exchange fields through Fortran.
- Stream results into Studio, probe values over time and save recordings for playback.
- Studio flags outdated results. Rerun simulations manually, automatically or after editing pauses.

### Rendering and performance

- Use the CPU renderer without Qt. Trace rays and pick faces directly on NURBS surfaces. Export transparent PNGs.
- Geometry construction uses fewer allocations and copies. CPU ray tracing and viewport navigation are faster.
- Update selections and guides without restarting progressive rendering.

### Studio and AI Assistant

- Fit B-splines and NURBS, extract Bézier elements and build radial solids in Studio or through the Assistant.
- Ask the Assistant to run design studies, inspect mesh quality and explore simulation results.
- Studio saves screenshots in the background and protects existing source files from incomplete Fortran exports.

### Examples, documentation and benchmarks

- Explore six editable Home projects and standalone examples in the searchable handbook. Run `forcad_logo` to generate both new logos.
- Compare Core, Render and Studio benchmarks with one Fortran plotter.

## [v1.3.0](https://github.com/gha3mi/forcad/compare/v1.2.0...v1.3.0)

### ForCAD Studio

- Apply a material to multiple patches and multipatches under **View → Material**. Shared patches update once, and one **Undo** restores the whole selection.
- Track long operations in a single status bar progress indicator. Guidance and warnings stay visible, and you can cancel supported tasks.

### AI Assistant

- Keep conversations separate by project and provider. Team reviewers receive only the current message and their role instructions.
- Inspect large selections and assemblies in pages. Studio checks that edits still target the intended objects before applying them.
- See **Recovered** when the Assistant corrects a failed request in the same turn. The original explanation stays available.

### Performance and fixes

- Speed up perspective rendering when surfaces cross the camera’s near plane. Keep Studio responsive while screenshots wait for the final frame.
- Prevent roundoff from stalling closest-point searches on splines without relaxing the convergence tolerance.

### Benchmarks and builds

- Select a project with the required `--project FILE` option in `studio_benchmark`. Use `--suite all` to run the applicable display, sampling, texture, lighting, ray tracing and thread scaling tests.
- Compare frame times, FPS, peak memory and OpenMP scaling in one SVG or PNG. By default, `studio_plot` reads compiler CSVs from `build/benchmark/` and writes `comparison.svg` there.
- GNU Fortran release builds use `-march=native`. Rebuild on the target machine if its CPU lacks instructions used by the build machine.

## [v1.2.0](https://github.com/gha3mi/forcad/compare/v1.1.0...v1.2.0)

### ForCAD Studio

- Link dimensions with formulas such as `Height = 2 * Width`. Edit driving values under **Model → Design → Parameters** or double-click a feature in the Scene tree. One Undo restores the whole edit.
- Drive patterns, mesh sizing and material settings from project parameters. Export linked designs as Fortran programs with editable formulas.
- Choose manual, automatic or deferred mesh updates under **Mesh → Updates**. Outdated cells stay hidden until rebuilt.
- Edit geometry in compact bars below the ribbon. Controls adapt to narrow windows.

### Viewport and rendering

- Toggle **Geometry**, **Meshes** and **Render** independently. Adjust sampling directly or use **Auto FPS** to reduce detail while navigating and restore it at rest.
- Share materials across patches and faces. Set metallic and roughness values, import images or define procedural textures.
- Set up a perspective camera, lights, cast shadows and sky lighting. Trace reflections, transmission and indirect light, then save a PNG or HDR image.

### AI Assistant

- Inspect dependencies and change driving values without replacing formulas. Adjust materials, textures, lighting and camera settings.
- Get the same error details and suggested fixes as Studio. Stale approvals cannot overwrite newer edits.

### Fortran library

- Build linked features, multipatches and conforming meshes with `parametric_model`. Only affected features rebuild.
- Constrain planar and 3D sketches in working frames. Run design sweeps and compute sensitivities.
- Move interior knots with `modify_knots`. Combine degree elevation and span subdivision with `refine`.
- Check joins with `check_connection` and synchronize cell counts with `resolve_mesh_cells`.
- Project, pick and render native quads with the same camera. Read and write Radiance HDR images.

### Performance and fixes

- Compare Studio benchmarks with the new [Fortran plotter](https://github.com/gha3mi/forcad/pull/99). It uses fplotlib to generate PNG and SVG charts without Python or Matplotlib.
- Speed up NURBS sampling, lattice deformation, pattern placement and navigation in dense scenes.
- Keep Studio responsive when the camera moves through geometry. Skip offscreen faces and let Qt handle input during long redraws.
- Keep geometry, meshes and Undo history intact after rejected or unchanged edits.

### Compatibility

- Studio opens `.fcad` formats 1–19 and saves the oldest format that preserves the project. Format 1 opens as independent patches. Use **Save as** to keep the original file.
- ForCAD now uses ForDebug v0.3.0. If you check error numbers, see the [diagnostic code changes](https://gha3mi.github.io/forcad/page/development/migration.html#updating-code-that-used-earlier-diagnostics).
- The experimental LFortran environment accepts newer compiler versions on Linux, macOS and Windows.

## [v1.1.0](https://github.com/gha3mi/forcad/compare/v1.0.0...v1.1.0)

### ForCAD Studio

- Define a working frame from a face and an edge or from three vertices. Save named frames in the project and align geometry between frames.
- Use local coordinates for construction, transforms, control point snapping, deformation, measurements, camera views and mesh sections.
- Enter exact dimensions in the toolbar or drag handles in the viewport. Edit control points and weights directly on the model.
- Color multipatch interfaces by continuity, inspect a shared boundary and edit its constraint. Refine or coarsen a mesh for one patch or the whole assembly.

### AI Assistant

- Follow tool activity in the conversation. Locate or select the affected geometry from a result, inspect a mesh or undo the latest edit.
- Studio and the Assistant share a command registry and input checks. The Assistant can use named frames for construction, edits and queries.

### Fortran library

- Construct and align local coordinate frames with `coordinate_frame`, `make_coordinate_frame` and `align_frames`. Create mirror copies and linear or circular patterns with `geometry_pattern`.
- Extend extrusion, revolution, sweep and loft to oriented profiles and paths. Add minimum-twist sweeps, multi-corner fillets and chamfers, and boundary matching for fills.
- Build block and radial volume assemblies in Core. Check interfaces and assemble conforming hexahedral meshes with shared node IDs.

### Performance and fixes

- Speed up close-up orbit and zoom with native quad rendering and picking, parallel shading and occlusion checks. Customize viewport quality and monitor frame rate and viewport cache usage in the status bar.
- Load large projects in the background with progress feedback. Improve window snapping and compact layouts.
- Fix box and lasso selection on sectioned meshes, Qt callback lifetimes, Windows toolchain selection and export verification.

### Build and benchmarks

- Studio remains the default fpm target. Use `features = ["core"]` in a Fortran dependency to build without Qt.
- Update build scripts for the new `source/`, `examples/` and `benchmark/` directories. Select `core-tests` or `studio-tests` when running `fpm test`. See the [build commands](https://gha3mi.github.io/forcad/page/getting-started/build.html#build-and-run).
- Compare Studio builds using frame times, peak memory, projected points and display quads for overview and close-up navigation.
- Add experimental LFortran 0.70 configurations for Linux, macOS and Windows. These builds do not yet pass the full test suite.

## [v1.0.0](https://github.com/gha3mi/forcad/compare/v0.16.1...v1.0.0)

### ForCAD Studio

- Build and edit NURBS curves, surfaces, and volumes in a shared 3D viewport. Inspect knots and basis functions in parameter space, or deform connected patches with an editable NURBS control lattice.
- Fill a surface from four boundary curves or a volume from six faces. Fillet or chamfer an interior corner on a planar polyline, mirror geometry, or repeat it in a linear or circular pattern.
- Propagate a split across connected patches and extend a free volume face.
- Choose Fast, Balanced, Fine or Presentation viewport quality and reduce detail while navigating.
- Generate conforming structured meshes by cell count or target size. Select individual cells and inspect the interior of a volume mesh.
- Save geometry, assemblies, and meshes in the first FCAD project format (version 1). Open projects in tabs, exchange geometry through IGES, export meshes to VTK, or generate a Fortran program that rebuilds a project.
- Explore ten bundled projects, including Chess and Head. The command-line interface can open projects or samples and capture the viewport.

### AI Assistant

- Use Codex CLI, OpenCode, Claude Code, or Ollama to create geometry from a description, edit a selection, and generate meshes. Attach files or provide reference images to a vision-capable model.
- Preview new construction or review joins on existing patches. Inspect orientation, continuity and ambiguous matches. Apply the complete reviewed plan in one Undo step.
- Preview per-patch mesh sizing, interface conflicts and synchronized cell totals. Inspect cell-quality findings in the viewport.
- Query closest points and probe derivatives. Inspect large assemblies and deformation lattices a page at a time.
- Follow tool calls and results in Studio, choose when edits need approval, and undo committed changes. Agent teams can plan and review work in parallel.

### Fortran library

- Construct patches with `extrude`, `revolve`, `sweep`, and `loft`. Connect curve ends, surface edges, and volume faces into multipatches.
- Match loft sections, sweep a profile along the path tangent, and construct planar profile corners with `loft_matched`, `sweep_follow`, `fillet_corner` and `chamfer_corner`.
- Preserve rational weights during element integration and stabilize curve and surface derivative evaluation in optimized builds.
- Assemble shared degrees of freedom for isogeometric analysis. Evaluate shape sensitivities with respect to control positions and weights, including controls shared across an interface.

### Upgrading from v0.16.1

- Build with fpm and use Pixi to set up the compiler and Qt 6. This replaces the CMake build and the Conda `environment.yml` workflow. Use double precision when building Studio.
- If your code imports `use forcad_interface, only: solve`, change it to `use forcad, only: solve`.

## [v0.16.1](https://github.com/gha3mi/forcad/compare/v0.16.0...v0.16.1) - 2025-09-16


### Fixes

* fix: make Tgci local in compute_Tgc_nurbs_1d_vector ([f73d9c05d](https://github.com/gha3mi/forcad/commit/f73d9c05d5f2dcefe37c78b2bbbc74710554f799)) by [@gha3mi](https://github.com/gha3mi)
* fix: update cmake flags ([a13fcfd99](https://github.com/gha3mi/forcad/commit/a13fcfd993a8fe4391d44c87b84c7ebd77845466)) by [@gha3mi](https://github.com/gha3mi)

### Others

* chore: fix cmake ([c38b9c89d](https://github.com/gha3mi/forcad/commit/c38b9c89dfbdf8c141f63686760ca9328d121d76)) by [@gha3mi](https://github.com/gha3mi)
* Update README.md status table [ci skip] (#75) ([6c277d299](https://github.com/gha3mi/forcad/commit/6c277d299d071430f717b2562fd7c1cce86fe237)) by [@gha3mi](https://github.com/gha3mi)
* chore: fix cmake issues with flang on win ([dab6c80fd](https://github.com/gha3mi/forcad/commit/dab6c80fd1868f30452b4332ef2d2f6c64cb8a7d)) by [@gha3mi](https://github.com/gha3mi)
* Update README.md status table [ci skip] (#76) ([82736d6f3](https://github.com/gha3mi/forcad/commit/82736d6f37b6e9a7a68b9037f377ecea49238f4e)) by [@gha3mi](https://github.com/gha3mi)
* docs: update compiler flags for flang in README.md ([63aad37ce](https://github.com/gha3mi/forcad/commit/63aad37ce930b997f0d7a135f1522608a01cb611)) by [@gha3mi](https://github.com/gha3mi)
* docs: update README ([ad6954319](https://github.com/gha3mi/forcad/commit/ad69543194e01e35a58d76bf5cdeabf6ef54e275)) by [@gha3mi](https://github.com/gha3mi)
* chore: remove lfortran from CI/CD compiler matrix ([de70dca1c](https://github.com/gha3mi/forcad/commit/de70dca1ca69e810cede642edeceb778c6ce4981)) by [@gha3mi](https://github.com/gha3mi)
* Update README.md status table [ci skip] (#77) ([4c9e5d37f](https://github.com/gha3mi/forcad/commit/4c9e5d37fe19ea0d9bd3026436253e5aaa623334)) by [@gha3mi](https://github.com/gha3mi)
* chore: remove master references (CI/CD) ([2ecad4165](https://github.com/gha3mi/forcad/commit/2ecad4165af935500e0a02a8835f6e7e29e9d365)) by [@gha3mi](https://github.com/gha3mi)
* chore: update fortitude-pre-commit version to v0.7.5 ([96cc2f8e0](https://github.com/gha3mi/forcad/commit/96cc2f8e00663593c9894cf8473068dd4397b29a)) by [@gha3mi](https://github.com/gha3mi)
* chore: update release flags for nvfortran ([78fc484d0](https://github.com/gha3mi/forcad/commit/78fc484d08f5aa33f8c6986fe188a7e8d68d83de)) by [@gha3mi](https://github.com/gha3mi)


### Contributors
- [@gha3mi](https://github.com/gha3mi)



Full Changelog: [v0.16.0...v0.16.1](https://github.com/gha3mi/forcad/compare/v0.16.0...v0.16.1)

## [v0.16.0](https://github.com/gha3mi/forcad/compare/v0.15.0...v0.16.0) - 2025-09-15


### Features

* feat: add optional analytic maps to insert_knots and elevate_degree (#69) ([7a4a4f371](https://github.com/gha3mi/forcad/commit/7a4a4f3719e8b1db5473fc80f5a820221c6ac9fb)) by [@gha3mi](https://github.com/gha3mi)
* feat: show NURBS parameter space for surfaces/volumes (#70) ([1beea995b](https://github.com/gha3mi/forcad/commit/1beea995bb33b3b964d0ee9d7380297744a91c4f)) by [@gha3mi](https://github.com/gha3mi)
* feat: add NURBS least-squares fitting (1D, 2D, 3D) with examples ([cdf98857c](https://github.com/gha3mi/forcad/commit/cdf98857c1ec443af713931729797ea0b6c7519f)) by [@gha3mi](https://github.com/gha3mi)
* feat: make finalize subroutines elemental ([3fbe9dd7e](https://github.com/gha3mi/forcad/commit/3fbe9dd7ef3d2e4c715d8d7dbe3616be437aa570)) by [@gha3mi](https://github.com/gha3mi)

### Fixes

* fix: add mesh cleaning and smooth shading for PyVista ([67b102ac6](https://github.com/gha3mi/forcad/commit/67b102ac6619601349af6a094626dcb0759bc98b)) by [@gha3mi](https://github.com/gha3mi)
* fix: resolve regression causing incorrect degree elevation with nvfortran ([c05d1c341](https://github.com/gha3mi/forcad/commit/c05d1c341abc8f83f02e9b343cb3e42e940a7f7f)) by [@gha3mi](https://github.com/gha3mi)
* fix: correct index check in lsq_fit_bspline (nurbs_surface) ([337dd6cfb](https://github.com/gha3mi/forcad/commit/337dd6cfbca8d40ce72dcade24f456da011443c4)) by [@gha3mi](https://github.com/gha3mi)
* fix: correct variable from Xc to Xg in set_elem_Xg_vis (nurbs_surface) ([968b6890f](https://github.com/gha3mi/forcad/commit/968b6890f217587e60f441b0b0e36fc5bd86a533)) by [@gha3mi](https://github.com/gha3mi)

### Others

* chore: fix comments and variable naming ([591c46ed6](https://github.com/gha3mi/forcad/commit/591c46ed6121e07c3f8e38f6826a6e0ac97cfa1e)) by [@gha3mi](https://github.com/gha3mi)
* chore: update unit tests ([ad51a61cb](https://github.com/gha3mi/forcad/commit/ad51a61cbb8e732924a42bd1e3f0cb5f4107f377)) by [@gha3mi](https://github.com/gha3mi)
* chore: add example_bend_pipe.f90 ([797a22fa3](https://github.com/gha3mi/forcad/commit/797a22fa3ff442782422b46ed7d7cd0553c40ae3)) by [@gha3mi](https://github.com/gha3mi)
* chore: add test dir to ignore list of codecov.yml ([e37bb244a](https://github.com/gha3mi/forcad/commit/e37bb244aac42762c6b811150873328c51027e2c)) by [@gha3mi](https://github.com/gha3mi)
* chore: add example_helix_pipe.f90, example_twist_taper.f90, example_toroidal_pipe.f90 ([fde234ec6](https://github.com/gha3mi/forcad/commit/fde234ec64efade0ab35971a08b56e85cfaebfbf)) by [@gha3mi](https://github.com/gha3mi)
* chore: add examples for plate with circular/elliptical hole (2D/3D) ([b7ccf1532](https://github.com/gha3mi/forcad/commit/b7ccf1532b10d836b299085ede8b6c7df1d98745)) by [@gha3mi](https://github.com/gha3mi)
* chore: remove unused variable ([597cda12d](https://github.com/gha3mi/forcad/commit/597cda12dd9a47457416f0b61e35291c19ddbd23)) by [@gha3mi](https://github.com/gha3mi)
* chore: remove unused variables ([b1a7f7375](https://github.com/gha3mi/forcad/commit/b1a7f73753865a642cd34eb48a244fb0a197eda8)) by [@gha3mi](https://github.com/gha3mi)
* docs: update README ([b6d7de47d](https://github.com/gha3mi/forcad/commit/b6d7de47dbb1fb2f1ad950bdc3673691711819fb)) by [@gha3mi](https://github.com/gha3mi)
* chore: rename variable 'type' to 'tp' ([c72a06782](https://github.com/gha3mi/forcad/commit/c72a067824bd794ce848b34baa60957111f059be)) by [@gha3mi](https://github.com/gha3mi)
* chore: update optimization flag for nvfortran release profile ([151ff52e9](https://github.com/gha3mi/forcad/commit/151ff52e92e5fbfdb6651f308fc6ccfbc46de9f0)) by [@gha3mi](https://github.com/gha3mi)
* chore: rename variable 'Length' to 'L' and add 'shape=' and 'order=' to reshape calls ([b734b7b34](https://github.com/gha3mi/forcad/commit/b734b7b344bff6bb60bcb4d485e287632785a50d)) by [@gha3mi](https://github.com/gha3mi)
* chore: rename variables and add order to reshape calls ([e69a548f0](https://github.com/gha3mi/forcad/commit/e69a548f0a97229946b3ff44bd2bbced4ff29e99)) by [@gha3mi](https://github.com/gha3mi)
* perf: improve performance of cmp_elemConn_* and  kron_eye subroutines (#73) ([f5c6f40f9](https://github.com/gha3mi/forcad/commit/f5c6f40f9b9b986fa19e5d1682792fb879468693)) by [@gha3mi](https://github.com/gha3mi)
* perf: use do concurrent for control point generation in demo_curve, demo_surface and example_surface_1 ([3d12e2162](https://github.com/gha3mi/forcad/commit/3d12e216277fc543e09358b04a2ac8aee4b0d118)) by [@gha3mi](https://github.com/gha3mi)
* perf: use idx variable in do concurrent loops in hexahedron_Xc and tetragon_Xc ([d9f3481c5](https://github.com/gha3mi/forcad/commit/d9f3481c5dd2a60c8f699bed394fa208d96b09ee)) by [@gha3mi](https://github.com/gha3mi)
* docs: add dependencies section in README.md ([3edd632a5](https://github.com/gha3mi/forcad/commit/3edd632a5d9be30640d4bf2c498f869b5d78277b)) by [@gha3mi](https://github.com/gha3mi)


### Contributors
- [@gha3mi](https://github.com/gha3mi)



Full Changelog: [v0.15.0...v0.16.0](https://github.com/gha3mi/forcad/compare/v0.15.0...v0.16.0)

## [v0.15.0](https://github.com/gha3mi/forcad/compare/v0.14.0...v0.15.0) - 2025-08-16


### Features

* feat: use ForDebug for error handling #22 (#68) ([4259e1848](https://github.com/gha3mi/forcad/commit/4259e1848dc16236aaef9c72aa3f2d63bfa4057f)) by [@gha3mi](https://github.com/gha3mi)
* feat: improve put_to_nurbs ([7d7db4b07](https://github.com/gha3mi/forcad/commit/7d7db4b072ff8f0a16c6bc618bb78f379d7a1aeb)) by [@gha3mi](https://github.com/gha3mi)

### Fixes

* fix: correct allocation size for Xg in forcad_nurbs_curve module ([c8d050207](https://github.com/gha3mi/forcad/commit/c8d05020727e95d03daae3743a6961838daedf06)) by [@gha3mi](https://github.com/gha3mi)
* fix: add block structure to pyvista script execution ([9d11e5027](https://github.com/gha3mi/forcad/commit/9d11e50272de57f5e63faaa01f28f1bfb032f3b0)) by [@gha3mi](https://github.com/gha3mi)
* fix: correct loop index in translate_Xg ([e494b9942](https://github.com/gha3mi/forcad/commit/e494b99423339e150d5b47fb2bb897c229428c43)) by [@gha3mi](https://github.com/gha3mi)
* fix: avoid temporary array creation ([1437e6f63](https://github.com/gha3mi/forcad/commit/1437e6f63a2c45210577521d8995b3a49cc20181)) by [@gha3mi](https://github.com/gha3mi)

### Others

* refactor: change set* procedures to private ([17bebde77](https://github.com/gha3mi/forcad/commit/17bebde779d15b675737ddacb604897386d9832d)) by [@gha3mi](https://github.com/gha3mi)
* refactor: replace allocatable Xg with fixed-size array ([b0f61a618](https://github.com/gha3mi/forcad/commit/b0f61a618ef4c10afaacd27097e69dde95224cbc)) by [@gha3mi](https://github.com/gha3mi)
* refactor: make number of geometry points ng optional ([b8596b530](https://github.com/gha3mi/forcad/commit/b8596b53063e2d375a67ba8ad68245c5a55afe66)) by [@gha3mi](https://github.com/gha3mi)
* refactor: add contiguous attribute ([7eb72b924](https://github.com/gha3mi/forcad/commit/7eb72b924be1bf10de99f0c59b40245e6184c20e)) by [@gha3mi](https://github.com/gha3mi)


### Contributors
- [@gha3mi](https://github.com/gha3mi)



Full Changelog: [v0.14.0...v0.15.0](https://github.com/gha3mi/forcad/compare/v0.14.0...v0.15.0)

## [v0.14.0](https://github.com/gha3mi/forcad/compare/v0.13.0...v0.14.0) - 2025-08-11


### Features

* [#67] feat: add kron, linspace and eye ([b91d98082](https://github.com/gha3mi/forcad/commit/b91d980828dc2cbba0cb1e92d68f85dc1e0b9db1)) by [@gha3mi](https://github.com/gha3mi)
* [#67] feat: add default case for matrix inversion ([5bad62d05](https://github.com/gha3mi/forcad/commit/5bad62d05174cd354ac0108f880e494484b38944)) by [@gha3mi](https://github.com/gha3mi)
* [#67] feat: add option to disable PyVista visualization via preprocessor flag ([c381bace3](https://github.com/gha3mi/forcad/commit/c381bace392b32ef7c0008ea1443f7b543b5aa9a)) by [@gha3mi](https://github.com/gha3mi)
* [#67] feat: add unit tests for forcad_utils module ([e78f50091](https://github.com/gha3mi/forcad/commit/e78f500912239ace0d25d7c84e636384e7fbd9b8)) by [@gha3mi](https://github.com/gha3mi)
* [#67] feat: add optional number of Gauss points ([3538af3ad](https://github.com/gha3mi/forcad/commit/3538af3ad6c720aeb2f5d70a9912119ee8e316e1)) by [@gha3mi](https://github.com/gha3mi)
* [#67] feat: update compute_dTgc calls to handle optional elem parameter ([ee9126887](https://github.com/gha3mi/forcad/commit/ee91268870a84274a94988fc5d047bf3d6bffa5d)) by [@gha3mi](https://github.com/gha3mi)
* [#67] feat: make compute_Tgc, compute_dTgc public ([a899fcb34](https://github.com/gha3mi/forcad/commit/a899fcb34b47ecbbfeee33ca0785be7b65f3336f)) by [@gha3mi](https://github.com/gha3mi)
* [#67] feat: add cmp_elem_Xth to NURBS objects ([8e84ac22e](https://github.com/gha3mi/forcad/commit/8e84ac22e6520c6d664928f07ac347ac3f0872cf)) by [@gha3mi](https://github.com/gha3mi)
* [#67] feat: replace local element connection handling with cmp_elem_Xth ([d2e2147fe](https://github.com/gha3mi/forcad/commit/d2e2147fec7ab26806753d7553ab8880d2d024f3)) by [@gha3mi](https://github.com/gha3mi)
* [#67] feat: add export_Xth_in_Xg for surface and volume ([859791c42](https://github.com/gha3mi/forcad/commit/859791c4276594f6b374f840f840cc788efc5dc8)) by [@gha3mi](https://github.com/gha3mi)

### Fixes

* [#67] fix: condition in knot multiplicity calculation ([6bf3cb8eb](https://github.com/gha3mi/forcad/commit/6bf3cb8ebd613424f43ef0bdbc626a469bf6c42a)) by [@gha3mi](https://github.com/gha3mi)
* [#67] fix: test30, 40, 42 ([0de619e68](https://github.com/gha3mi/forcad/commit/0de619e68e3ad1a4efd7b7781ff67eb70618791d)) by [@gha3mi](https://github.com/gha3mi)
* [#67] fix: use do loops for nvcompiler ([0bd396e9e](https://github.com/gha3mi/forcad/commit/0bd396e9e143355379403c1d9001fd83fb28e076)) by [@gha3mi](https://github.com/gha3mi)
* [#67] fix: NOSHOW_PYVISTA preprocessor ([6ba5e6770](https://github.com/gha3mi/forcad/commit/6ba5e67708277bd84ecb316adbfcefca58124a24)) by [@gha3mi](https://github.com/gha3mi)
* [#67] fix: warnings for temporary arrays ([9e18ca99d](https://github.com/gha3mi/forcad/commit/9e18ca99ddd1b4a83d53685fb658df43490b0ceb)) by [@gha3mi](https://github.com/gha3mi)
* [#67] fix: improve lsq_bspline_* ([3c69d15d1](https://github.com/gha3mi/forcad/commit/3c69d15d12ec79902f562c619671c9afd926f1b4)) by [@gha3mi](https://github.com/gha3mi)
* [#67] fix: remove unused variable ([963f6a1d6](https://github.com/gha3mi/forcad/commit/963f6a1d63d31f23d8b9889c75344902020b958e)) by [@gha3mi](https://github.com/gha3mi)
* [#67] fix: avoid temporary array ([baf3644cf](https://github.com/gha3mi/forcad/commit/baf3644cf2a2f2fa615878b5c2307277608aeb87)) by [@gha3mi](https://github.com/gha3mi)
* [#67] fix: cmp_volume add missing ngauss_ ([261ee14db](https://github.com/gha3mi/forcad/commit/261ee14db6a063e141109eba3c4f463796fb632b)) by [@gha3mi](https://github.com/gha3mi)
* [#67] fix: remove unused variables from test program ([e66b98579](https://github.com/gha3mi/forcad/commit/e66b98579e883d1b449ae03da65b658cb84730b8)) by [@gha3mi](https://github.com/gha3mi)
* [#67] fix: avoid temporary array warnings ([f82ebdb85](https://github.com/gha3mi/forcad/commit/f82ebdb8500cb07208da0e544687f27f0dbd1cfd)) by [@gha3mi](https://github.com/gha3mi)
* [#67] fix: print format for L2 error norm ([4b2012f70](https://github.com/gha3mi/forcad/commit/4b2012f70a3a31209f4bcc79006583c5aaa72d7d)) by [@gha3mi](https://github.com/gha3mi)
* [#67] fix: update preprocessor condition ([a2f8b7e20](https://github.com/gha3mi/forcad/commit/a2f8b7e20e12c339197d08ee786452dfe1ecbcc4)) by [@gha3mi](https://github.com/gha3mi)
* [#67] fix: change output array declarations to use explicit size ([660445ad0](https://github.com/gha3mi/forcad/commit/660445ad0aebaaf08290442d8542c2cfe1a12f73)) by [@gha3mi](https://github.com/gha3mi)
* [#67] fix: update preprocessor condition for gfortran ([23686d9ec](https://github.com/gha3mi/forcad/commit/23686d9ec1174b8b7c8864d401f2ba8d77943833)) by [@gha3mi](https://github.com/gha3mi)
* [#67] fix: correct error message ([05ea02219](https://github.com/gha3mi/forcad/commit/05ea02219f331332aad0637373eeb250aa033704)) by [@gha3mi](https://github.com/gha3mi)
* [#67] fix: add local variables to do concurrent loops ([19e4d95e1](https://github.com/gha3mi/forcad/commit/19e4d95e19447f5eeaa550250711c78f6f73c4f7)) by [@gha3mi](https://github.com/gha3mi)
* [#67] fix: improve nearest_point* methods ([2223670ca](https://github.com/gha3mi/forcad/commit/2223670cae35ba30e03985529a70808238f952bd)) by [@gha3mi](https://github.com/gha3mi)
* fix: remove unused variables ([b612525d3](https://github.com/gha3mi/forcad/commit/b612525d32f48bc00b61b9204964fbfe65dbf5a1)) by [@gha3mi](https://github.com/gha3mi)
* fix: replace minloc with manual implementation due to nvfoortran bug ([393623c88](https://github.com/gha3mi/forcad/commit/393623c88f101a634a4c3b7a1d07ee3052d8f0c5)) by [@gha3mi](https://github.com/gha3mi)

### Others

* Feature Additions, Bug Fixes, and Compiler Compatibility Improvements ([#67](https://github.com/gha3mi/forcad/pull/67)) by [@gha3mi](https://github.com/gha3mi)
* [#67] refactor: do concurrent for connectivity/coordinates ([e6dddd778](https://github.com/gha3mi/forcad/commit/e6dddd7780a58be027f917fbf990ffd91d39a260)) by [@gha3mi](https://github.com/gha3mi)
* [#67] refactor: remove test for remove_knots ([2e84096c4](https://github.com/gha3mi/forcad/commit/2e84096c45777f94874153c1d8daf71231e465cc)) by [@gha3mi](https://github.com/gha3mi)
* chore(vscode): exclude vtk, iges, ppm from fortls ([1f510d18f](https://github.com/gha3mi/forcad/commit/1f510d18fafbccfefee277361143abe815138dd0)) by [@gha3mi](https://github.com/gha3mi)
* refactor: update module usage in lsqe_* and poisson_* examples ([8dc8d51ba](https://github.com/gha3mi/forcad/commit/8dc8d51bac2d539602d887f8cc047e2af159f46c)) by [@gha3mi](https://github.com/gha3mi)
* chore: migrate ROADMAP.md to issues [skip ci] ([ca550e2c7](https://github.com/gha3mi/forcad/commit/ca550e2c7a9c2e5dfa93add3d601e1a18deab8b8)) by [@gha3mi](https://github.com/gha3mi)
* chore: clean up conda environment file [skip ci] ([18486abad](https://github.com/gha3mi/forcad/commit/18486abad0a49fae9851455f9c8831ef85a0bb54)) by [@gha3mi](https://github.com/gha3mi)
* chore: update release.sh [skip ci] ([020962ee3](https://github.com/gha3mi/forcad/commit/020962ee34709802241d6ed9018d931d355fec6c)) by [@gha3mi](https://github.com/gha3mi)


### Contributors
- [@gha3mi](https://github.com/gha3mi)



Full Changelog: [v0.13.0...v0.14.0](https://github.com/gha3mi/forcad/compare/v0.13.0...v0.14.0)

## [v0.13.0](https://github.com/gha3mi/forcad/compare/v0.12.0...v0.13.0) - 2025-08-01


### Features

* feat: optimize memory management and enhance VTK export (#48) ([440022ead](https://github.com/gha3mi/forcad/commit/440022ead99b47e0510a4bc27a0ca4708c7fb3a7)) by [@gha3mi](https://github.com/gha3mi)
* feat: add 2D and 3D Poisson IGA solver examples and update README (#49) ([55652d145](https://github.com/gha3mi/forcad/commit/55652d1454d7e541724d720f0b6bcae40ff016dd)) by [@gha3mi](https://github.com/gha3mi)

### Fixes

* fix(ci): use separate build directories for test, static and shared builds ([b6e5e4d53](https://github.com/gha3mi/forcad/commit/b6e5e4d53e0a455917d07d2ce54e74ea348c3c6f)) by [@gha3mi](https://github.com/gha3mi)
* fix: update cmake compiler flags ([e571c0af9](https://github.com/gha3mi/forcad/commit/e571c0af9a11aec556ab3dc887da5f8aa9b4cf05)) by [@gha3mi](https://github.com/gha3mi)
* fix: ensure all fpm and cmake tests run regardless of previous failures ([2a6187e29](https://github.com/gha3mi/forcad/commit/2a6187e2925d17d542c5fe34bda9a846ce8b5f55)) by [@gha3mi](https://github.com/gha3mi)

### Others

* chore: add workflow_dispatch trigger to CI/CD configuration ([50e7b81b4](https://github.com/gha3mi/forcad/commit/50e7b81b4cbfdfef20f42bf99c726c101b42ae5f)) by [@gha3mi](https://github.com/gha3mi)
* chore: fix codecov workflow to trigger on pushes to main branch ([6354d885c](https://github.com/gha3mi/forcad/commit/6354d885c556834c216a67ac5a4b80691eae159d)) by [@gha3mi](https://github.com/gha3mi)
* Update README.md status table [ci skip] (#47) ([f219070fd](https://github.com/gha3mi/forcad/commit/f219070fd036a170ea8851bb8657ce2b47203863)) by [@gha3mi](https://github.com/gha3mi)


### Contributors
- [@gha3mi](https://github.com/gha3mi)



Full Changelog: [v0.12.0...v0.13.0](https://github.com/gha3mi/forcad/compare/v0.12.0...v0.13.0)

## [v0.12.0](https://github.com/gha3mi/forcad/compare/v0.11.0...v0.12.0) - 2025-07-29


### Features

* feat: enhance CMake configuration with install and uninstall targets ([391e2d03a](https://github.com/gha3mi/forcad/commit/391e2d03ab53743ae54f9009f00135b182828a88)) by [@gha3mi](https://github.com/gha3mi)
* feat: change functions to pure elemental in forcad_utils module ([cbd80377a](https://github.com/gha3mi/forcad/commit/cbd80377a43d6f3b07d1ef73ed3ab17a498f263f)) by [@gha3mi](https://github.com/gha3mi)

### Others

* docs: update README [skip ci] ([6c94b0b3c](https://github.com/gha3mi/forcad/commit/6c94b0b3c89d5dbacec6d0eec4f2c94682ad672f)) by [@gha3mi](https://github.com/gha3mi)


### Contributors
- [@gha3mi](https://github.com/gha3mi)



Full Changelog: [v0.11.0...v0.12.0](https://github.com/gha3mi/forcad/compare/v0.11.0...v0.12.0)

## [v0.11.0](https://github.com/gha3mi/forcad/compare/v0.10.1...v0.11.0) - 2025-07-28


### Features

* feat: B-spline fitting; ensure nvfortran multicore/gpu compat (#42) ([336b1d484](https://github.com/gha3mi/forcad/commit/336b1d4843d69b21f06d84af2afcdff010422340)) by [@gha3mi](https://github.com/gha3mi)

### Others

* chore: exclude examples and logo dirs, update README badges (#41) ([3e9bd91a3](https://github.com/gha3mi/forcad/commit/3e9bd91a3bd407e6855657e8310ead2c07184deb)) by [@gha3mi](https://github.com/gha3mi)
* docs: update README to include LLVM Flang as a supported Fortran compiler ([2f0a536c6](https://github.com/gha3mi/forcad/commit/2f0a536c6d34d668323e6fcc09a132a8eec96a7b)) by [@gha3mi](https://github.com/gha3mi)
* docs: correct typos and enhance clarity in CONTRIBUTING.md ([5ffb8b4c2](https://github.com/gha3mi/forcad/commit/5ffb8b4c22139110a4cea60b5bb77f71d460bd28)) by [@gha3mi](https://github.com/gha3mi)
* Update README.md status table [ci skip] (#43) ([289a72798](https://github.com/gha3mi/forcad/commit/289a727989489e7158655043dd6d62a261378a27)) by [@gha3mi](https://github.com/gha3mi)
* chore: add homepage field to fpm.toml [skip ci] ([2f8aec3e8](https://github.com/gha3mi/forcad/commit/2f8aec3e88c757a181d34722bf6888ad2db9a983)) by [@gha3mi](https://github.com/gha3mi)


### Contributors
- [@gha3mi](https://github.com/gha3mi)



Full Changelog: [v0.10.1...v0.11.0](https://github.com/gha3mi/forcad/compare/v0.10.1...v0.11.0)

## [v0.10.1](https://github.com/gha3mi/forcad/compare/v0.10.0...v0.10.1) - 2025-07-22


### Fixes

* fix: avoid real equality/inequality comparison (gfortran warning) ([60348eb43](https://github.com/gha3mi/forcad/commit/60348eb43a8c8faed58c8025f85b1d86de90e65a)) by [@gha3mi](https://github.com/gha3mi)

### Others

* refactor: restrict module usage to only necessary components ([33967129b](https://github.com/gha3mi/forcad/commit/33967129b50aa200f6e329185f461952321c96ae)) by [@gha3mi](https://github.com/gha3mi)
* refactor: add gfortran flag -Wno-maybe-uninitialized to fpm.rsp file ([4437f005f](https://github.com/gha3mi/forcad/commit/4437f005faa6e40c3d6f27e47124e1f3f9956f94)) by [@gha3mi](https://github.com/gha3mi)


### Contributors
- [@gha3mi](https://github.com/gha3mi)



Full Changelog: [v0.10.0...v0.10.1](https://github.com/gha3mi/forcad/compare/v0.10.0...v0.10.1)

## [v0.10.0](https://github.com/gha3mi/forcad/compare/v0.9.0...v0.10.0) - 2025-07-22


### Features

* feat: add CMake ([e38acd0b7](https://github.com/gha3mi/forcad/commit/e38acd0b7371897a2fdbd1e96d5702e8c9b25f4f)) by [@gha3mi](https://github.com/gha3mi)

### Fixes

* fix: use VERSION file and add description ([8bc700155](https://github.com/gha3mi/forcad/commit/8bc700155af83d8b8fde8657b6a9f64d15f36678)) by [@gha3mi](https://github.com/gha3mi)
* fix: update comments ([357d6b14f](https://github.com/gha3mi/forcad/commit/357d6b14fd351af2f91ae70bd594c2648382b6dc)) by [@gha3mi](https://github.com/gha3mi)

### Others

* Update README.md status table [ci skip] (#40) ([19349cccb](https://github.com/gha3mi/forcad/commit/19349cccb4002fc7e455c6a33d32be38d8a0b78c)) by [@gha3mi](https://github.com/gha3mi)


### Contributors
- [@gha3mi](https://github.com/gha3mi)



Full Changelog: [v0.9.0...v0.10.0](https://github.com/gha3mi/forcad/compare/v0.9.0...v0.10.0)

## [v0.9.0](https://github.com/gha3mi/forcad/compare/v0.8.0...v0.9.0) - 2025-07-21


### Features

* feat: implement new CI/CD workflow using setup-fortran-conda ([c97459817](https://github.com/gha3mi/forcad/commit/c97459817a647d5294cbb759de46d56362718ac8)) by [@gha3mi](https://github.com/gha3mi)
* feat: update CI/CD workflow and add fpm.rsp configuration for multiple platforms ([03c80752f](https://github.com/gha3mi/forcad/commit/03c80752f3603abb9e832201a6d8be57259c6fef)) by [@gha3mi](https://github.com/gha3mi)
* feat: add release.sh automation script ([9158e6f9b](https://github.com/gha3mi/forcad/commit/9158e6f9bc80157a7d93323cc880b5332f059fa5)) by [@gha3mi](https://github.com/gha3mi)
* feat: optimize B-spline basis and derivatives ([7c749cbd2](https://github.com/gha3mi/forcad/commit/7c749cbd29833ca2606ed7ffa9d09657ef12d091)) by [@gha3mi](https://github.com/gha3mi)

### Fixes

* fix: update condition for README.md status table update job ([ebd39f89c](https://github.com/gha3mi/forcad/commit/ebd39f89cec6df1d0dab781557614d0fa8791b1b)) by [@gha3mi](https://github.com/gha3mi)
* fix: remove extra-packages from CI/CD workflow for all platforms ([c153fe1f2](https://github.com/gha3mi/forcad/commit/c153fe1f236cb0026bdc88d03808d5d99d18c626)) by [@gha3mi](https://github.com/gha3mi)
* fix(CI): install llvm-openmp for flang compiler ([82db44e36](https://github.com/gha3mi/forcad/commit/82db44e36fd89e2ec7f066c422bd9df58bafcc36)) by [@gha3mi](https://github.com/gha3mi)
* fix: add optimization flags for gfortran ([14a6c7cbd](https://github.com/gha3mi/forcad/commit/14a6c7cbd7c00135d48e17fb554f406f0ae041ad)) by [@gha3mi](https://github.com/gha3mi)
* fix: use setup-fortran-conda for codecov workflow ([d12299fbb](https://github.com/gha3mi/forcad/commit/d12299fbbf5d68c01fe392fee386452aaeac9d46)) by [@gha3mi](https://github.com/gha3mi)
* fix: update citation year in README.md to 2025 ([8392b81f2](https://github.com/gha3mi/forcad/commit/8392b81f2c6a5e4bd57cb19510903ae27af13928)) by [@gha3mi](https://github.com/gha3mi)

### Others

* update README.md status table ([#36](https://github.com/gha3mi/forcad/pull/36)) by [@gha3mi](https://github.com/gha3mi)
* refactor: use setup-fortran-conda ([#34](https://github.com/gha3mi/forcad/pull/34)) by [@gha3mi](https://github.com/gha3mi)
* refactor: move dependencies to example sections in fpm.toml ([#33](https://github.com/gha3mi/forcad/pull/33)) by [@gha3mi](https://github.com/gha3mi)
* Update README.md status table [ci skip] (#37) ([60eef8c54](https://github.com/gha3mi/forcad/commit/60eef8c544838b9d97b8c133fd6267fe92549917)) by [@gha3mi](https://github.com/gha3mi)
* Update README.md status table [ci skip] (#38) ([f76e6d2dd](https://github.com/gha3mi/forcad/commit/f76e6d2ddefeaaf83846ba0e5e33ed48522f4a4b)) by [@gha3mi](https://github.com/gha3mi)


### Contributors
- [@gha3mi](https://github.com/gha3mi)



Full Changelog: [v0.8.0...v0.9.0](https://github.com/gha3mi/forcad/compare/v0.8.0...v0.9.0)

# Changelog

All notable changes to [ForCAD](https://github.com/gha3mi/forcad) will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),

## [0.8.0]

### Added

* New module procedure interfaces.

### Changed

* Replaced OpenMP loops with `do concurrent`.
* Moved external procedures into their corresponding modules.
* Replaced several allocatable arrays with fixed-size arrays.
* Updated the Fortitude ignore list.
* Renamed variable `dim` to `d`.

### Fixed

* Corrected variable usage in NURBS derivative calls.
* Removed unused procedures from module imports.
* Updated derivative calls in NURBS tests.
* Removed unused variable.
* Fixed line truncation issues.

## [0.7.0]

### Features

* Add initial environment configuration in `environment.yml`
* Add pre-commit configuration for Fortitude hooks
* Add `extra.fortitude.check` section to `fpm.toml` for improved static checks
* Add IGES export functionality for NURBS curves and surfaces
* Add VSCode configuration for running example programs
* Add type-bound procedure `export_Xth()`

### Bug Fixes

* Update ignore list in `extra.fortitude.check`
* Explicitly add `implicit none` to prevent implicit typing
* Correct filename of Dependabot configuration (`dependabot.yml`)
* Remove redundant `isinf/isnan` calls from `forcad_utils`
* Fix IGES file extensions
* Match evaluation points (`Xt`) to knot vector domain
* Resolve import conflict by importing only `timer` from `fortime`

### Documentation

* Update roadmap with GUI implementation suggestion using OpenGL
* Refactor and update Ford documentation
* Mark binary VTK support as completed in `ROADMAP.md`
* Replace outdated references (`ifx/ifort`) with `ifx` in `README.md`

### Chores (CI/CD & Dependency Improvements)

* Add Dependabot configuration for automatic GitHub Actions updates
* Update Codecov action to v5
* Update example PPM files to consistently use `wp` kind real numbers
* Improve the `export_vtk_legacy` function
* Exclude Intel-classic compilers from CI tests on Windows/macOS
* Include Intel compilers in GitHub Actions CI (`fpm.yml`)
* Explicitly update fpm dependencies
* Remove trailing whitespace from source files
* Include export functionality in unit tests

## [0.6.1]

### Changed
- Improved `nearest_point2()` procedures.
- Updated and improved unit tests.
- Fixed bugs in `set4` and `compute_dTgc_bspline_2d_vector` in `nurbs_surface`.

## [0.6.0]

### Added

- Added generic `get_nc()` method to `nurbs_surface` and `nurbs_volume` derived types.
- Added `det`, `inv`, `dyad` and `gauss_leg` procedures in the `forcad_utils` module.
- Added procedure `set1a` to the `nurbs_curve` derived type.
- Added procedure `set4` to `nurbs_curve`,  `nurbs_area` and `nurbs_volume` derived types.
- Added optional input variable `elem` to `derivative_scalar` procedures.
- Added `ansatz` procedures to compute shape functions, derivatives of shape functions and (dV, dA, dL).
- Added `cmp_length()` to compute the length of a NURBS curve.
- Added `cmp_area()` to compute the area of a NURBS surface.
- Added `cmp_volume()` to compute the volume of a NURBS volume.
- Added examples for `cmp_length()`, `cmp_area()`, and `cmp_volume()`.

## [0.5.1]

### Changed

- Fixed initial guess in `nearest_point2()` procedures

## [0.5.0]

### Added

- Added `CHANGELOG.md` file.
- Added `CONTRIBUTING.md` file.
- Add NURBS surface to PPM conversion examples.
- Utilized ForUnitTest for testing.
- Added Support for `OpenMP` and `do concurrent`.
- Implemented memory cleanup in the examples and tests.
- Added cleanup for colormap type in the ppm examples.
- Added screenshots to the README file.
- Included nvidia compiler in the CI.
- Added missing allocation for `Tgc` in the `compute_Xg_nurbs_1d` subroutine.
- Added `nearest_point()` procedures to the `nurbs_curve`, `nurbs_surface` and `nurbs_volume`.
- Added examples for the `nearest_point()` method.
- Added `Xt` to the `nurbs_surface` and `nurbs_volume` derived types.
- Added codecoverage to the CI.
- Added allocate(Tgci) and allocate(dTgci) to `compute_Tgc_nurbs_*d()` and `compute_dTgc_nurbs_*d()` subroutines.
- Added `cmp_elemFace_Xc_vis()` to extract element connectivity of the faces of control geometry.
- Added `cmp_elemFace_Xg_vis()` to extract element connectivity of the faces of visualization geometry points.
- Added `cmp_elemFace()` to extract element connectivity of faces.
- Added `cmp_degreeFace()` to extract the degrees of faces.
- Updated `example_volume_1` to use `cmp_elemFace()` and `cmp_degreeFace()`.
- Added `cmp_Xg()` to evaluate the geometry points.
- Added generic method `derivative2()` to compute the second derivative of a NURBS objects.
- Added `nearest_point2()` to compute the nearest point on a NURBS object using optimization.
- Added Interfaces.
- Added new tests: fdm_curve.f90, fdm_surface.f90, fdm_volume.f90.
- Updated nearest_point_* examples to use the new `nearest_point2()` method.

### Changed

- Updated `README.md` file.
- Updated tests to use ForUnitTest.
- Added ParaView to the list of References in the README file.
- Used `matmul` instead of `dot_product` in the `put_to_nurbs` subroutine.
- Removed unused variables in the `put_to_nurbs` subroutine.
- Removed unused variables in the `example_ppm3.f90` file.
- Renamed program name in the example `put_to_nurbs.f90` file.
- Parallelized calculation of distance in the `nearest_point()` method.
- Updated `ROADMAP.md` file.
- Updated unit tests for `nurbs_curve`.
- Improved `elemConn_C0` to support higher order elements and check for the number of elements.
- Renamed test files to match the module name.
- Used `do concurrent` within `kron` and `basis_bspline` functions.
- Converted the `basis_bspline_der` function to a subroutine.
- Fixed NURBS derivative calculations.
- Made `basis` and `derivative` generic methods.
- Fixed initial guess in `nearest_point2()` procedures

### Removed

- Excluded macOS from CI due to a problem with fpm.
- Removed `intel-classic` from CI (`ifort` is deprecated).

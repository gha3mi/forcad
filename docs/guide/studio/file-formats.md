title: File formats
category: Reference

Studio reads and writes **FCAD format 20**. Save the project as `.fcad` to keep it editable.

## Choose a representation

| Format | Public Fortran API | ForCAD Studio |
| --- | --- | --- |
| FCAD (`.fcad`) · editable project | A Studio `document` provides `open`, `save` and `import`. | **Project → Open** opens another tab. [Import FCAD](import-fcad.html) adds to the active project. [Save](save-project.html) writes linked dimensions and formulas, geometry, assemblies, meshes, [named sets](named-sets.html), [fields](display-fields.html), [recordings](playback.html) and project settings. |
| PNG or JPEG · material texture | `forcad_render` maps decoded RGB pixels to quad grids. | [View → Material → Texture](appearance.html#map-a-texture) imports an opaque image. FCAD embeds the pixels. Geometry and mesh exports omit textures. |
| Radiance RGBE (`.hdr`) · linear RGB | `image%read_hdr` reads a panorama. [`image%write_hdr`](../render/output.html#trace-a-still-image) writes a new image. | Use a panorama for [sky lighting](appearance.html#light-the-model-with-a-sky) or enable **HDR file** to [save a traced image](output.html#trace-a-still-image). |
| IGES (`.igs`, `.iges`) · NURBS geometry | [`export_iges` on a curve or surface](../core/export-curve-iges.html) writes one patch. The writer uses an inch unit header. | **Project → Import IGES** reads supported B-spline curves (entity 126) and surfaces (entity 128). **Export IGES** writes the selected patch and uses the project length unit when one is set. |
| Legacy VTK (`.vtk`) · sampled geometry or mesh | [`sample` and `export_samples`](../core/export-volume-vtk.html) write a sampled patch in physical coordinates. | [Project → Export VTK](export-geometry-vtk.html) samples geometry. [Mesh → Export VTK](export-mesh-vtk.html) writes the nodes and cells of a generated mesh. |
| Fortran (`.f90`) · reconstruction program | [`project%export_fortran`](export-fortran.html) generates a Core program. | **Project → Export Fortran** writes a program to rebuild supported geometry, multipatches, and meshes. |

## Check the result

- **Continue editing.** [Save the project](save-project.html) and reopen it in Studio. Check the linked parameters, mesh associations and camera. Personal navigation preferences and [Assistant chats](../assistant/project-data.html) are stored separately.
- **Exchange a mesh.** Compare the point and cell totals in the receiving program with those in **Scene → Meshes**. Use **Mesh → Export VTK** to preserve the [shared node IDs](mesh-a-multipatch.html#check-the-node-count) at explicit joins. **Project → Export VTK** creates a fresh sampling of geometry.
- **Rebuild with Core.** [Compile the exported program](export-fortran.html#run-the-program) in a clean output folder and check its mesh counts. Use the FCAD file for appearance, lighting and camera settings.

See [exchange workflows](exchange-files.html#choose-an-export) for the selection and destination required by each command.

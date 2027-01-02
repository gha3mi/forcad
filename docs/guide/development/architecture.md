title: Architecture and ownership

Three Fortran modules form the public interface. An application can use Core on its own. Render uses Core. Studio connects both libraries to Qt, the project document and the Assistant.

| Owner | Where to change it | What belongs there |
| --- | --- | --- |
| `forcad_core` | `source/library/core/` | Control nets, spline evaluation, topology, parameter dependencies, geometry queries and meshes |
| `forcad_render` | `source/library/render/` | Visibility, projection, lights, materials, texture sampling, image accumulation and picking |
| `forcad_studio` | `source/studio/` | Document identity, grouped edits, persistence, views and command delivery |

## Follow one edit

When someone changes a shared control point, the Studio document resolves the selection and working frame. Core updates the connected geometry. Studio records the edit for Undo, refreshes the affected display data and marks dependent meshes for regeneration. Render works with the resulting geometry. A view change alone leaves the control points intact.

For a new operation, first write a small [Core program](../getting-started/first-curve.html) that constructs its input and checks a numerical result. Add a document method if the operation edits a project. Register the Studio command once and use the same validation for interactive and Assistant requests. Add rendering work only if the visible representation changes.

## Follow a solver result

Core `analysis_data` stores numbering, sets and values. The mesh or spline retains its coordinates and connectivity. [Borrow these inputs](../api/document.html#read-solver-inputs) in place during synchronous preparation. A host [simulation](../core/simulation.html) owns its calculation. In Studio, workers update private field buffers and the document thread validates the inputs before publishing the result. Render [maps scalars to colors](../render/field-visualization.html) on the existing projected cells. A display edit alone leaves the calculation intact.

## Public types and ownership

Import the names listed in the [public API](../api/index.html) with `only:`. A name such as `curve` is the exported name of a type. Internal module and implementation names can change. Construct a result on its destination, for example `call wall%extrude(profile, displacement)`.

Keep repeated operations inexpensive. Use `%evaluate` for individual positions, `%sample` for reusable samples and caller-owned workspaces for concurrent queries. A borrowed scene must stay alive and unchanged until a render job finishes. Check [the performance guide](../render/performance.html) before changing caching or sample counts.

## Errors and recovery

Inspect the diagnostic immediately after the operation. Keep its code, severity, category, location, message and suggested correction together when reporting it to Studio. An expected failure in a test needs the same recovery as an application. Inspect the error, reset the diagnostic and then retry with corrected input. See [diagnostic codes](../api/diagnostics.html).

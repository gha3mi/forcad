title: ForCAD diagnostic codes

Find the code returned by the [public API](operations.html), then check the operation, location and suggested correction.

Check `patch%err%has_error()` before using a result. A warning can accompany a usable result. The ForDebug flag `%ok` is true only when the diagnostic is empty. Use `%has_warning()` or `%has_info()` to distinguish nonfatal notices. [Recover from a rejected edit](../core/handle-errors.html) shows how to reset an object before retrying.

Read the cause with `%get_code()`, `%get_category()`, `%get_location()`, `%get_message()`, `%get_suggestion()` and `%get_severity()`. Use `%format()` for plain text. A parametric model's `%message()` also includes the affected sample and feature when available.

The code identifies the cause across curves, surfaces and volumes. The location identifies the operation that detected it. For example, a failed design sweep can report a geometry or integration code directly.

| Range | Category | Covers |
| --- | --- | --- |
| 1000–1099 | `geometry` | Controls, weights, transformations and deformation |
| 1100–1199 | `parameterization` | Knots, degrees, parameter intervals and evaluation |
| 1200–1299 | `construction` | Profiles, fills and patterns |
| 1300–1399 | `analysis` | Closest points, fitting and integration |
| 1400–1499 | `multipatch` | Members, joins, continuity and shared controls |
| 1500–1599 | `mesh` | Resolution, connectivity and conformity |
| 1600–1699 | `design` | Expressions, feature dependencies and constraints |
| 1700–1799 | `exchange` | File formats and I/O |
| 1801–1815 | `analysis` | [Solver numbering, sets and fields](../core/analysis-fields.html#check-a-result) |
| 1816–1823 | `simulation` | [Solver lifecycle and publication](../core/simulation.html) |

Code **108** marks a failed quadrature contribution, **109** a nonlinear fit that did not converge, **110** an unsupported IGES volume and **205** incomplete or invalid assembly data. Use the ranges above for other causes. Studio also reports the underlying Core diagnostic when available.

| Studio code | Context |
| --- | --- |
| 2000–2099 | Workspace operations |
| 2100–2199 | Assistant requests |
| 2240–2249 | Viewport |
| 2250 | Document operation |
| 2260–2272 | Application and project lifecycle |
| 2273–2275 | Playback, live reader startup and sample times |
| 2276 | Solver connection, inputs and scheduling |

- <a id="constructor-dimensions"></a>[Constructor dimensions](diagnostics-geometry.html#constructor-dimensions)
- <a id="evaluation-and-sections"></a>[Evaluation and sections](diagnostics-geometry.html#evaluation-and-sections)
- <a id="profile-construction"></a>[Profile construction](diagnostics-geometry.html#profile-construction)
- <a id="corners-and-boundary-fills"></a>[Corners and boundary fills](diagnostics-geometry.html#corners-and-boundary-fills)
- <a id="mirror-and-patterns"></a>[Mirror and patterns](diagnostics-geometry.html#mirror-and-patterns)
- <a id="affine-transforms"></a>[Affine transforms](diagnostics-geometry.html#affine-transforms)
- <a id="free-form-deformation"></a>[Free-form deformation](diagnostics-geometry.html#free-form-deformation)
- <a id="control-edits"></a>[Control edits](diagnostics-geometry.html#control-edits)

- <a id="knot-values-and-parameter-intervals"></a>[Knot values and parameter intervals](diagnostics-refinement.html#knot-values-and-parameter-intervals)
- <a id="degree-changes-and-refinement"></a>[Degree changes and refinement](diagnostics-refinement.html#degree-changes-and-refinement)

- <a id="multipatch-interfaces"></a>[Multipatch interfaces](diagnostics-topology.html#multipatch-interfaces)
- <a id="mesh-sizing"></a>[Mesh sizing](diagnostics-topology.html#mesh-sizing)
- <a id="projection-fitting-and-integration"></a>[Projection, fitting and integration](diagnostics-topology.html#projection-fitting-and-integration)
- <a id="volume-orientation"></a>[Volume orientation](diagnostics-topology.html#volume-orientation)
- <a id="face-extension"></a>[Face extension](diagnostics-topology.html#face-extension)

- <a id="parametric-models"></a>[Parametric models](diagnostics-design.html#parametric-models)
- <a id="file-export"></a>[File export](diagnostics-design.html#file-export)

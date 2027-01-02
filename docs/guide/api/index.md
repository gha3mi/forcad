title: Public API
ordered_subpage: operations.md
ordered_subpage: document.md
ordered_subpage: viewport.md
ordered_subpage: studio-fortran.md
ordered_subpage: diagnostics.md
ordered_subpage: diagnostics-geometry.md
ordered_subpage: diagnostics-refinement.md
ordered_subpage: diagnostics-topology.md
ordered_subpage: diagnostics-design.md

Find the object that owns an operation. Each entry below uses the name exported by its public module and opens the generated binding reference. Start with [operations by task](operations.html) for argument conventions and [notation](../core/notation.html) for dimensions and units.

| Task | Reference |
| --- | --- |
| Construct a patch, sample a grid or connect an interface | [Core operations](operations.html#geometry-and-construction) |
| Exchange solver data | [Core numbering and field evaluation](../core/analysis-fields.html) and [Studio visitors](document.html#read-solver-inputs) |
| Use a host solver | [Core callbacks](../core/simulation.html), [Studio registration](document.html#register-a-simulation) or [live results](document.html#follow-a-live-producer) |
| Define linked parameters and constraints | [Parametric models](../core/parametric-models.html) |
| Build a scene and query its geometry | [Render](../render/index.html) |
| Save a project or operate a native window | [Studio document](document.html) and [viewport](viewport.html) |
| Translate a ribbon command into code | [Studio and Fortran equivalents](studio-fortran.html) |
| Interpret an operation failure | [Diagnostics](diagnostics.html) |

On a type page the object appears to the left of `%`. Use the argument table to check optional inputs and which values change.

Use [the build guide](../getting-started/build-library.html) to select the matching fpm feature. Import just the names your program needs.

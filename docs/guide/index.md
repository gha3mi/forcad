title: Documentation guide
ordered_subpage: tutorials
ordered_subpage: fortran
ordered_subpage: how-to
ordered_subpage: assistant
ordered_subpage: iga
ordered_subpage: explanation
ordered_subpage: reference

## Getting started

| If you want to… | Start here | Then try |
| --- | --- | --- |
| Write a Fortran program | [Evaluate your first NURBS curve](tutorials/first-curve.html) | [Construct, edit, or sample a patch](fortran/index.html) |
| Model interactively | [Launch ForCAD Studio](how-to/install.html) | [Explore the Chess project](tutorials/explore-studio.html) or [create a box](how-to/create-a-box.html) |
| Let an agent edit a model | [Connect an agent](assistant/connect-agent.html) | [Review and undo your first Assistant edit](assistant/first-edit.html) |
| Solve a field problem | [Assemble a one-element Poisson problem](iga/solve-poisson.html) | [Share degrees of freedom across patches](iga/share-interface-dofs.html) |

## Working on an existing model

- **Find a tool.** [Studio task guides](how-to/index.html) cover selection, construction, patch edits, meshing, and export. [Studio and Fortran equivalents](reference/studio-fortran.html) pairs a command with its public API call.
- **Find a program.** [Fortran task guides](fortran/index.html) include small programs with expected results. [Bundled examples](reference/examples.html) use larger models and datasets.
- **Understand a result.** Read about [parameter space and basis functions](explanation/spline-geometry.html) or [how multipatch interfaces share controls, mesh nodes, and field coefficients](explanation/multipatch.html).
- **Look up a detail.** Use the [public API](reference/api.html), [viewport shortcuts](reference/studio.html), [file formats](reference/file-formats.html), or [compiler and platform table](reference/build.html).

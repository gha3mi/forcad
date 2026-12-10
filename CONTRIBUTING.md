# Contributing to ForCAD

Contributions to ForCAD are welcome and thanks for taking the time to help improve the project!

## Table of Contents
- [Contributing to ForCAD](#contributing-to-forcad)
  - [Table of Contents](#table-of-contents)
  - [How to Contribute?](#how-to-contribute)
    - [Reporting Issues](#reporting-issues)
    - [Suggesting Enhancements](#suggesting-enhancements)
    - [Implementing Changes and Adding Features](#implementing-changes-and-adding-features)
    - [Sharing Examples](#sharing-examples)
    - [Release version](#release-version)
  - [Styleguides](#styleguides)
    - [Code Style](#code-style)
    - [Modern Fortran and performance](#modern-fortran-and-performance)
    - [Core/Studio boundary](#corestudio-boundary)
    - [Documentation](#documentation)
    - [Git Commit Messages](#git-commit-messages)

## How to Contribute?

### Reporting Issues

If you encounter any problems, please [open an issue](https://github.com/gha3mi/forcad/issues) on GitHub. Be sure to include detailed information about the issue.

### Suggesting Enhancements

Do you have ideas for improving ForCAD? Please [open an issue](https://github.com/gha3mi/forcad/issues) on GitHub and describe your proposed enhancements in detail.

### Implementing Changes and Adding Features

If you'd like to add new features, fix bugs, or enhance existing functionality, consider submitting a pull request (PR). Here's how to proceed:

1. **Fork** the repository and create a new branch from `main` to work on your changes.
2. Implement your modifications and enhancements.
3. Ensure that your code adheres to the project's coding style and guidelines.
4. Write clear and descriptive commit messages.
5. Submit your PR with an explanation of the changes introduced.

### Sharing Examples

Place Fortran examples in `example/core/` and Studio projects in `example/studio/`. Write example exports under `example/output/` and document how to run or open the example.

### Release version

The root [VERSION](VERSION) file supplies the package versions, the Studio About dialog, Assistant handshakes, and the documentation footer. To select a release number, edit that file once and rebuild. `bash release.sh --dry-run` previews the release notes. When the file still matches the last release tag, the helper proposes a version based on the intervening commits.

## Styleguides

### Code Style

- Maintain consistency with the existing code style and structure.
- Write clear, concise, and well-commented code.
- Thoroughly test your changes before submission.

### Modern Fortran and performance

- Start with the algorithm and the data layout. Evaluate only affected patches,
  reuse basis tables and scratch buffers where possible, and minimize copying.
  Keep numerical tolerances, exact geometry operations, and public array layouts.
- Use `pure` for kernels that do not need mutable shared state and `elemental`
  for genuinely elementwise operations. Use `do concurrent` for independent
  iterations, not as a guarantee of threading or vectorization. Measure before
  choosing it over a serial loop, explicit SIMD, or threaded execution.
- Traverse arrays in storage order in hot loops. Use `contiguous` only when
  callers can normally supply contiguous storage; retain strided public inputs
  where supported. Check for temporary arrays rather than assuming a slice is cheap.
- Use newer standard features such as Fortran 2023 `split` for parsing when the
  supported compilers accept them. Evaluate coarrays separately for coarse,
  distributed work such as headless partitioned analysis; do not make a
  distributed runtime a requirement for Studio.
- For a performance change, compare the same input, compiler, flags, thread
  count and machine before and after. Keep the correctness checks enabled.
  Use the benchmark's median and nearest-rank p95 per-operation times with at
  least 40 repeats for comparisons (each repeat can be a batch average).
  Measure drag-to-presented-frame separately in Studio; benchmark kernel
  timings do not establish interactive latency. Do not claim a speedup
  without timings.

### Core/Studio boundary

ForCAD has one modeling kernel. Dependencies run from Studio, command-line
clients, and Assistant tools toward the core, never the other way around.
The core owns authoritative NURBS operations, multipatch topology and
continuity, and reusable mesh generation and validation. It must not depend
on Qt, Studio document types, or Assistant transport. Studio owns document
history, selection, gestures, previews, viewport caches, and presentation.
A preview may use a cheaper representation; Apply must use the authoritative
operation. Assistant tools use the same validated operation and, when editing
a Studio document, the same transaction and Undo path as the user.

#### Studio roadmap: protect the boundary

1. Audit new Studio model code in each batch. Use the existing core API first.
   Record overlaps before moving code. Trace each candidate from both the
   canvas and Assistant paths.
2. Where a reusable operation is missing, add the smallest core API needed.
   First capture reference behavior, then migrate callers without changing
   project files or public API contracts. Keep examples and UI policy in
   Studio. Check numerical tolerances, invalid input, and allocations before
   deleting the old implementation.
3. Prove the boundary with a core-only build and tests without Qt, and Studio
   tests that exercise the shared operation through both manual and Assistant
   entry points. Keep the existing Studio launch and CI commands working
   during the transition. Verify that representative edits and mesh generation
   do not regress, and avoid copying whole models for previews.

The source dependency and the package dependency are separate milestones:
keeping Qt out of core modules is not proof that the root package builds
without Qt.

### Core unit tests

For a Qt-free build and core API smoke test, use fpm 0.14 and your Fortran compiler:

```sh
cd headless
fpm build --profile release
fpm test --profile debug
```

This package points at the same `src/core` and `VERSION` as Studio. If a
Fortran compiler is already on PATH, `pixi run build-core` and `pixi run test-core`
from the repository root run these commands from the headless directory. The
default Pixi environment supplies fpm and Git, not the compiler or Qt.

For the full core and Studio suite, run `pixi run -e gnu fpm test --profile debug` from the repository root.
Add assertions to the matching module in `test/core/check_*.f90`. The suites
share a ForUnitTest result and advance `ti` once per check. Update the expected
count in `test/check.f90` when adding checks. Core and Studio tests write to separate temporary
directories under `test/output/` and remove them when they finish.

### Documentation

- Choose the Diátaxis section under `docs/guide/` that matches the reader's goal. Use tutorials for guided learning, how-to guides for tasks, reference for lookup, and explanation for concepts. [Diátaxis](https://diataxis.fr/)
- Use sentence-case headings, exact Studio labels, runnable code, and expected results. Give screenshots meaningful alt text and keep them in `docs/images/`. [Google developer style guide](https://developers.google.com/style/)
- Document interfaces exported by `use forcad` in the Fortran source. Use LaTeX for mathematical expressions and code formatting for Fortran identifiers. Where applicable, include array shapes, parameter intervals, units, and error behavior. [FORD documentation syntax](https://forddocs.readthedocs.io/en/stable/user_guide/writing_documentation.html)
- Give each how-to guide one task and an outcome the reader can check. Put it under ForCAD Studio (`how-to/`), `fortran/`, or `assistant/`. Keep runnable public API examples in `fortran/` and link the equivalent Studio steps in both directions. In the comparison reference, use a dash for a Studio action without a direct public API.
- Capture the relevant control in a clean practice project. Exclude accounts, personal paths, and private chat content. When a model selector is relevant, show an OpenAI model. Keep the visible control labels in the instructions.
- Add each new guide to its section's `index.md` and link it from a related task. Keep published page paths and heading anchors usable when reorganizing topics.
- Run the steps or compile the examples you change. Build with `pixi run docs` and open `docs/ford/index.html`. Edit the landing page in `docs/index.md`, layouts in `docs/templates/`, and colors and spacing in `docs/ford.css`.
- For layout or theme changes, check a guide, a public API page, and search. Try the keyboard, Light and Dark, and a 320-pixel viewport. [WCAG reflow](https://www.w3.org/WAI/WCAG22/Understanding/reflow.html)

### Git Commit Messages

Use the [Conventional Commits](https://www.conventionalcommits.org/) specification to format your commit messages. This helps keep the project history readable and enables automatic changelog generation and versioning.

**Format:**

```
<type>(optional-scope): <description>

[optional body]
```
**Guidelines:**

* Keep the subject line **under 72 characters**.
* Use lowercase for `<type>` and `<scope>`.

**Common `<type>` values:**

  * **feat**: a new feature
  * **fix**: a bug fix
  * **refactor**: code change that neither fixes a bug nor adds a feature
  * **docs**: documentation only changes
  * **style**: changes that do not affect the meaning of the code (white-space, formatting, etc.)
  * **perf**: a code change that improves performance
  * **chore**: other changes that don't modify `src`, `example` or `test` files

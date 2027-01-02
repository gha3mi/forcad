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

Use the matching `core/`, `render/` or `studio/` directory under `examples/` and `benchmark/`. Keep geometry independent of rendering and both libraries independent of Qt. Declare any additional library on the program that uses it in `fpm.toml`.

Give each example one task with a result readers can check. Use `example_task.f90` for the file, `example_task` for the program and `example-task` for its target under `features.example-<layer>`. Use the public API of the selected layer and its dependencies. When a callback needs a module, declare `example_task_callbacks` in the same file as `program example_task`. Import it only in that file. Put editable dimensions and units near the top. Each target should run without arguments, shared example modules or output from another example.

Write uniquely named files under `build/`. Keep input data separate and protect editable projects from accidental replacement. Add the source link, a parameter to change and the expected result to the [example catalog](docs/guide/examples/index.md#fortran-examples). Check interactive examples on the desktop and with `QT_QPA_PLATFORM=offscreen`.

### Release version

The root [VERSION](VERSION) file supplies the package versions, the Studio About dialog, Assistant handshakes, and the handbook header. To select a release number, edit that file once and rebuild. `bash release.sh --dry-run` previews the release notes. When the file still matches the last release tag, the helper proposes a version based on the intervening commits.

## Styleguides

### Code Style

- Match each Fortran file stem to its module, submodule or program name. Use `forcad_core_*`, `forcad_render_*` or `forcad_studio_*` for implementation modules.
- Put the action first in fpm names. For example, `benchmark-studio` builds `benchmark_studio.f90`.
- Use four spaces, lowercase Fortran keywords and `snake_case` names. Aim for 120 columns and keep lines within 132. Use double quotes, `::` in declarations, one statement per line and named ends for modules, types and procedures.

#### Core and Render

- Start with a short `!>` description. Group `use, only:` imports by intrinsic, external and project modules. Import each module once per scope. Use `implicit none(type, external)` and make modules `private` by default.
- List exports, constants, types and interfaces before `contains`. Keep related bindings together in the same order as their implementations. Use a submodule for a large group of methods that requires private state.
- Expose types and constants through `forcad_core`, `forcad_render` and `forcad_studio`. Render uses the public Core API. Keep UI dependencies out of both libraries. Use `self` for the passed object in new code, verbs for actions and nouns for queries. Keep public keyword arguments stable.
- Bind directly to implementations. Use generics for genuine overloads and reserve wrappers for work such as validation, adapting arguments or managing ownership. Keep private helpers close to their caller. Give a shared kernel one owner.
- Use `rk` for Core geometry and `dp` for Render calculations. Document units, array order, ownership, failure results and any intentional precision changes. Reuse caller storage in hot loops. Check allocations, numerical errors and output pixels alongside timings.

Run `pixi run lint` before debug tests. Run the affected Core and Render suites in debug and release builds. Compare benchmarks on the same machine with the same compiler, thread count and inputs.

Register each Studio action in the [command registry](source/studio/shared/forcad_studio_command_registry.f90) with its ID, stable key, label, icon and availability rules. The ribbon, Find Command and Assistant share these definitions.

- Use `view_action` for direct view controls and `edit_action` for direct changes requiring review. Mark switches with `switch=.true.` and expose their state in `switch_enabled`.
- For actions with inputs, specify the tool and any fixed operation. Studio derives the named action’s schema from the tool. Use `activate_command` in the GUI and `execute(command, arguments)` through MCP.
- Keep local dialogs and window management in the GUI. A new tool needs an input schema and a handler that calls the existing Studio or ForCAD operation. Test validation, approval and Undo through the same path.

### Public API

Import modeling objects from `forcad_core` and rendering objects from `forcad_render` with `only:`.
Prefer the exported names. If a local object shares a type name, use a short alias such as `camera_t => camera`.
Reuse the immutable Render defaults. Keep borrowed references in the render context and pass angles in radians at the Fortran boundary.
Add operations to the owning type. Keep numerical kernels inside the library.
Studio, examples, benchmarks, generated Fortran and tests share the same bindings.
Core cannot import Render or Studio. Render may import Core and remains independent of Qt.

The [Studio entry module](docs/guide/api/document.md) exports `application`, `document`, `viewport`, `selection` and `target`.
Keep Qt callbacks and transport details internal. Use a document-owned catalog and the existing edit history for every project operation.
Exercise public behavior through the entry module. Integration tests can access internal bindings for native events, worker lifetimes and protocol checks.

Check imports against the public API before debug builds.
Keep one fixture per scenario and group independent assertions that share its setup.
Preserve separate checks for failure, rollback, precision and cache behavior.

### Core, Render and Studio unit tests

Run all three suites from the repository root. Replace `gnu` with your compiler environment and `debug` with `release` for optimized tests.

```sh
pixi run -e gnu fpm test --features test-core,debug
pixi run -e gnu fpm test --features test-render,debug
pixi run -e gnu fpm test --features test-studio,debug
```

- Put tests in the matching `test_<layer>_<topic>` module. Keep fixtures and scenario helpers private. Expose `run_<topic>_tests` and the module's `<topic>_checks` count to the suite runner.
- Register one ForUnitTest result per independent observation. Advance `ti` once per result. Use the existing check helpers where available. Give each check a short, distinct name and include context in the failure message.
- When adding a topic, include its count in the runner's `ntests` sum and call `finish_topic` after the topic runs. Keep the number of registered outcomes consistent across compilers and platforms. Report a failed prerequisite before returning from a case.
- Use the suite's temporary directory under `build/test/` for file tests. Check the content or read it back, and let the runner clean up the directory. Keep generated files out of Git.

### Documentation

- Follow the [handbook conventions](docs/guide/development/documentation.md) for section names, examples, notation and figures.
- Use sentence-case headings, exact Studio labels, runnable code, and expected results. Give screenshots meaningful alt text and keep them in `docs/images/`. [Google developer style guide](https://developers.google.com/style/)
- Document interfaces exported by Core, Render and Studio in the Fortran source. Use LaTeX for mathematical expressions and code formatting for Fortran identifiers. Where applicable, include array shapes, parameter intervals, units, and error behavior. [FORD documentation syntax](https://forddocs.readthedocs.io/en/stable/user_guide/writing_documentation.html)
- Capture the relevant control in a clean practice project. Exclude accounts, personal paths, and private chat content. Keep the visible control labels in the instructions.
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
  * **chore**: other changes that don't modify `source`, `examples` or `test` files

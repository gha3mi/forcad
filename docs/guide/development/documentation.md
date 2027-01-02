title: Write and check the handbook

Describe the behavior of the current checkout. Keep release history in the [changelog](https://github.com/gha3mi/forcad/blob/main/CHANGELOG.md).

Put a new task under the component that owns it. Write a sentence-case title, name the input and give the reader a result to check. Use lowercase filenames separated by hyphens, for example `mesh-a-multipatch.md`. Add the page to the section's `ordered_subpage` entries. Use a short `category` to group related work.

## One operation across interfaces

Explain the algorithm and mathematical assumptions once. Link to the exact Studio control, the Fortran binding and the Assistant workflow where each exists. Use the spelling from the ribbon and the names exported by the three entry modules. Keep examples small enough to run and compare their output with the stated result.

Use the [notation guide](../core/notation.html) for dimensions, arrays, directions and units. Document the type-bound procedure next to its declaration in the Fortran source. Include intent, shape, accepted range, modifications, diagnostics and any ownership requirements. FORD obtains type names from the public imports and resolves them to the defining source.

## Maintain an Assistant guide

Keep shared policies in `assistant/AGENTS.md` and team responsibilities in `assistant/agents/`. Put task-specific decisions in `assistant/skills/<id>/SKILL.md`. Start with a front matter block delimited by `---` containing `name: <id>` and one single-line `description`, in that order. Follow with a level-one heading, the procedure, a check and a small example. Name the live tools in backticks and follow the [notation guide](../core/notation.html).

Register the ID once in `forcad_studio_ai_guidance` and link it from [Agent roles and skills](../assistant/roles-and-skills.html). Studio advertises the same IDs in its tool schema. The Studio tests check the first JSON example in each workflow against the live tool schema and run the joined-panel example. The Fortran guide uses a compilable example and covers the public types in the generated reference.

## Generate figures with ForCAD

Use the current Studio build or a runnable ForCAD example. Include the command or link to the example, give the image meaningful alternative text and remove the file when its last reference goes away. For numerical results, prefer a value the reader can check. Keep personal data out of captures.

Studio, the README and the handbook share the artwork in `logo/`. To refresh it, run the [lettering example](../render/output.html#transparent-png) with `samples = 64`. Keep the horizontal PNG from a run with `long_edge = 1024` and the square PNG from a run with `long_edge = 256`. Move the generated files out of `build/` between runs.

Capture the [Studio workspace](../studio/workspace.html) and the [Chess tutorial](../getting-started/explore-studio.html) with the [Studio command line](../studio/cli.html). Run these commands in a scratch directory with `forcad-studio` on the path.

```sh
forcad-studio --sample robot --size 1380 880 --screenshot robot-workspace.png
forcad-studio --preview home --size 1280 800 --screenshot home.png
forcad-studio --preview chess-parameters --size 1500 940 --screenshot chess-parameters.png
```

Check each capture against the instructions before copying it into `docs/images/studio/`. The [gallery](../examples/index.html#studio-projects), README and Home screen share the same files in `examples/studio/previews/`. To refresh a thumbnail, capture the sample’s saved view. For example, with the standard panels and 1× scaling, this produces an 800 × 500 viewport on Linux.

```sh
forcad-studio --sample chess --size 1432 762 --viewport-only --screenshot chess.png
```

Check the output dimensions before replacing the thumbnail. Recapture Home after any thumbnail changes.

Run the seven [Render programs](../examples/index.html#render-programs) to regenerate the PNG files in `docs/images/render/`. For the four [field captures](../examples/simulation.html#try-a-larger-project) and the [application capture](../api/document.html#work-in-a-qt-window), use the Studio examples with `QT_QPA_PLATFORM=offscreen`. Review the PNGs in `build/` before copying them into `docs/images/studio/`.

## Verify the result

```sh
pixi run docs
pixi run -e docs python -m http.server 8000 --bind 127.0.0.1 --directory docs/ford
```

The build checks local links, heading anchors, missing images and unused files in `docs/images/`. Open [the local handbook](http://127.0.0.1:8000/). Test search by command and type, follow the example, and check light and dark themes. At 320 pixels the article should stay readable, with wide code and tables scrolling locally. Check keyboard navigation and a printed page. When moving an article, update the links to it and check the section navigation.

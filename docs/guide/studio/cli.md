title: Studio command line
category: Reference

Run `forcad-studio` without arguments to open Home. From the repository root, put Studio arguments after fpm's `--` separator. For example, open an editable copy of Chess from above.

```sh
pixi run -e gnu fpm run --profile release -- --sample chess --view top
```

## Open projects

```sh
forcad-studio --new
forcad-studio --list-samples
forcad-studio --sample robot --sample guitar
forcad-studio --project "My work/Housing.fcad" examples/studio/villa.fcad
```

- Use `--new` on its own for an empty project.
- `--list-samples` prints the [Home gallery](../examples/index.html#studio-projects). The names are `chess`, `robot`, `formula`, `villa`, `guitar` and `station`.
- `--sample NAME` opens an editable copy. Opening the corresponding `.fcad` path directly edits the file at that path.
- Pass paths directly or use `--project FILE`. Quote paths containing spaces. You can mix samples and paths. Studio activates the last tab and reuses an existing tab for a repeated file.

## Choose a camera and capture an image

```sh
forcad-studio --sample robot --view front --size 1600 900 --viewport-only --screenshot robot.png
```

| Option | Effect |
| --- | --- |
| `--view NAME` | Set the active tab to `isometric` (`iso`), `front`, `back`, `left`, `right`, `top` or `bottom`. |
| `--size WIDTH HEIGHT` | Set the whole window in logical pixels, at least 640 × 620. |
| `--preview NAME` | Open a built-in workspace for a [handbook capture](../development/documentation.html#generate-figures-with-forcad). Use `--help previews` to list the names. |
| `--screenshot FILE` | Save the window and exit. A full capture includes visible panels. |
| `--viewport-only` | With a project and `--screenshot`, capture the drawing area without the ribbon or panels. The resulting image is smaller than the window. |

For unattended captures, set `QT_QPA_PLATFORM=offscreen` in the environment. Compare captures at the same window size and orientation. For a sampled still with an explicit light path and sample budget, use [Trace](output.html#trace-a-still-image).

## Help and exit codes

Use `--version` for the installed version, `--help` for launch options, `--help previews` for documentation captures and `--help mcp` for local Assistant connections.

| Exit code | Meaning |
| ---: | --- |
| 0 | Success |
| 1 | Project load or screenshot write failed. A failed capture preserves an existing output file. |
| 2 | Invalid arguments |

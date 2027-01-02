---
name: project-exchange
description: Open, save, switch or merge projects, check units and export CAD data, source, captures or frame sequences.
---

# Manage projects and deliver files

## Choose the destination

Use `list_project_tabs` to identify the active tab, saved state and assigned project. For `switch_project_tab` or `close_project_tab`, supply the returned `tab` and `revision`. Only a saved inactive tab can close. Re-list after tab changes. Discard old selections, IDs and preview tickets.

Use `new_project` or `open_project` with `new_tab: true` to retain the current tab. Protect unsaved work. Use `save_project` without a path for the current file or with a new relative `.fcad` path for Save As. Keep project settings in the document and local preferences private.

## Choose the representation

- `set_project_units` declares model units and selects display units. Assigning a unit leaves stored coordinates unchanged. Confirm scale before interpreting unitless data.
- `import_file` merges FCAD or reads IGES into the active project. Confirm IGES `source_unit` or use `keep` only to preserve numeric coordinates. Check counts, orientation and a known dimension.
- `export_file` writes a new project-relative destination. Use `.fcad` for a snapshot, `.f90` for a rebuild program, `.igs` or `.iges` for a selected standalone curve or surface, and `.vtk` for selected geometry, a multipatch or a mesh. Set `mesh: true` for a generated mesh from its selected source. Sampled output cannot replace a parametric master.
- Capture the viewport alone as `.forcad/screenshots/name.png` to exclude panels and chat. For a traced still or a `.frames` sequence, follow the rendering guide.

## Check

Report only a confirmed path and the actual content or pending job. If a destination exists, preserve it and use an authorized fresh name. Do not retry an uncertain save, treat an export as a save, or promise that Undo removes a file.

## Example

Check tab state before deciding where to work.

```json
{"name":"list_project_tabs","arguments":{}}
```

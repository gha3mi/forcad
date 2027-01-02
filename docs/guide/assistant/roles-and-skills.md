title: Agent roles and skills
category: Team

Choose an **Agent** to answer your request. A role assigns responsibility within a team. A skill gives the agent a short guide to a particular task. You can use skills with one agent or a team.

## Who does what?

With **Studio tools** enabled, the active agent receives the [shared instructions](https://github.com/gha3mi/forcad/blob/main/assistant/AGENTS.md). They cover project scope, units, approvals, revision checks and recovery. The agent can request an individual guide when it needs details. Loading a guide leaves the model and its Undo history unchanged.

In [Team mode](configure-team.html), the two reviewers receive your current message and their role instructions. Only the lead receives the project context and can use live Studio tools. Keep private details out of the message you share with reviewers. See [where Assistant data goes](project-data.html).

| Role | Expected contribution |
| --- | --- |
| [Geometry reviewer](https://github.com/gha3mi/forcad/blob/main/assistant/agents/geometry-reviewer.md) | Identifies missing dimensions, critical interfaces and measurable checks. |
| [Modeling planner](https://github.com/gha3mi/forcad/blob/main/assistant/agents/modeling-planner.md) | Proposes drivers, part boundaries, dependencies and an order of construction. |
| [Lead](https://github.com/gha3mi/forcad/blob/main/assistant/agents/lead.md) | Verifies proposals against the project, makes authorized changes and reports results and Undo scope. |

## Which skill fits my task?

Ask in your own words. For example, “Check whether these two panels share an edge. If they do, generate a conforming mesh with four cells in U and eight in V on each panel. Report the node count.” The Assistant can combine the inspection, join and mesh guides for that request.

| Workflow | What to check | Studio tools |
| --- | --- | --- |
| [Scene inspection](https://github.com/gha3mi/forcad/blob/main/assistant/skills/scene-inspection/SKILL.md) | Active tab, kind, ID and selection scope | `inspect`, `select`, `set_selection`, `select_region`, `rename_patch`, `copy_patch`, `set_visibility`, `delete`, `undo`, `redo` |
| [Project exchange](https://github.com/gha3mi/forcad/blob/main/assistant/skills/project-exchange/SKILL.md) | Units, file contents and destination | `list_project_tabs`, `new_project`, `open_project`, `switch_project_tab`, `close_project_tab`, `set_project_units`, `import_file`, `save_project`, `export_file` |
| [Parametric design](https://github.com/gha3mi/forcad/blob/main/assistant/skills/parametric-design/SKILL.md) | [Expressions and dependent measurements](linked-dimensions.html) | `inspect_design`, `edit_patch` |
| [Geometry construction](https://github.com/gha3mi/forcad/blob/main/assistant/skills/geometry-construction/SKILL.md) | Profiles, orientations and retained outputs | `preview_model`, `build_model`, `build_curved_volume`, `construct` |
| [Patch editing](https://github.com/gha3mi/forcad/blob/main/assistant/skills/patch-editing/SKILL.md) | Propagation to neighbors and continued validity | `inspect_patch`, `edit_patch`, `preview_controls`, `preview_refinement`, `inspect_lattice`, `deform_selection` |
| [Transformations](https://github.com/gha3mi/forcad/blob/main/assistant/skills/transformations/SKILL.md) | [Working axes](../studio/working-frame.html), pivot and copies | `set_working_frame`, `transform_selection`, `transform_scene`, `pattern_selection` |
| [Multipatch](https://github.com/gha3mi/forcad/blob/main/assistant/skills/multipatch/SKILL.md) | [Orientation and continuity](review-assembly-joins.html) | `inspect_assembly`, `preview_interfaces`, `assemble` |
| [Structured meshing](https://github.com/gha3mi/forcad/blob/main/assistant/skills/structured-meshing/SKILL.md) | [Mesh quality](preview-mesh-sizing.html), [regions and solver results](simulation.html) | `preview_mesh`, `mesh`, `inspect_mesh_quality`, `pick_mesh_cell`, `set_mesh_view`, `inspect_sets`, `inspect_fields`, `inspect_simulation` |
| [Measurement](https://github.com/gha3mi/forcad/blob/main/assistant/skills/measurement/SKILL.md) | Physical units and native parameters | `measure`, `closest_point`, `set_probe` |
| [Visualization](https://github.com/gha3mi/forcad/blob/main/assistant/skills/visualization/SKILL.md) | Visible layers, active tool and picking | `inspect_view`, `set_workspace`, `set_parameter_view` |
| [Materials](https://github.com/gha3mi/forcad/blob/main/assistant/skills/materials/SKILL.md) | Shared users, bindings and texture placement | `set_material` |
| [Lighting](https://github.com/gha3mi/forcad/blob/main/assistant/skills/lighting/SKILL.md) | Direction, intensity units and shadow masks | `set_light_source`, `set_material` |
| [Rendering](https://github.com/gha3mi/forcad/blob/main/assistant/skills/rendering/SKILL.md) | [Trace completion, warnings and export](render-a-project.html) | `set_camera`, `export_file` |
| [Fortran API](https://github.com/gha3mi/forcad/blob/main/assistant/skills/fortran-api/SKILL.md) | [Public bindings](../api/index.html), array order and numerical checks | Fortran code only |

## What can the Assistant run?

Ask “Which skills are installed?” to get the available guides. The read-only `studio_skill` tool takes `{}` to list titles, descriptions and IDs. Pass `{"id":"structured-meshing"}` to read one. Each JSON example shows the `name` and `arguments` of an MCP tool call. Substitute IDs from the active project.

For a specific action, [look up the command](review-edits.html#check-an-available-command) with `list_commands` and use the returned name and input schema with `execute`. The live registry determines which commands are enabled, what inputs they accept and whether approval is required. A command that activates a tool may still need a user gesture.

Home, working-folder selection, interaction, appearance and snapping preference editors, About and Help are local controls. Import texture images and environment maps in Studio before asking the Assistant to use them. Fortran-only operations such as assembling an integration problem can be explained in code. Reading that code leaves the live project unchanged.

If the guides are unavailable, Studio supplies brief fallback instructions. The same [approval and recovery rules](review-edits.html) apply.

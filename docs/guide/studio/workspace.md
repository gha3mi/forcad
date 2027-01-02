title: Find your way around Studio
category: Workspace

Open **Home → Samples → Robotic Arm**. The project is an editable copy. Orbit around the gripper with the right mouse button, pan with the middle button and zoom with the wheel.

<figure class="doc-figure">
<a href="../../media/studio/robot-workspace.png"><img src="../../media/studio/robot-workspace.png" alt="Robotic Arm open in Studio with the Scene tree to the left of the viewport"></a>
<figcaption>Use Scene to locate a component, then the viewport to check how it connects to its neighbors.</figcaption>
</figure>

## Follow one edit

1. Choose **Model → Parameters** and find `JawGap`. Note the current value.
2. Enter **31 mm** in the project’s units. Watch the two pads move together. Inspect the edges from the side.
3. Use **Undo** to restore the previous opening. See [project parameters](project-parameters.html) for linked dimensions and expressions.

## Inspect the result

Toggle **Geometry**, **Meshes** and **Render** independently on the viewport toolbar. Use Geometry and Meshes together to check how cells meet a surface. If a geometric change leaves an existing mesh out of date, [update the mesh](mesh-a-volume.html#update-meshes-after-geometry-edits).

Use **Ctrl+K** to find a command. Its settings appear below the ribbon. The status bar shows guidance, progress and selection information. Open **Messages** for details if an operation fails.

See [controls and shortcuts](controls.html), [troubleshooting](troubleshooting.html) and [all six projects](../examples/index.html#studio-projects).

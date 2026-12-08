title: Edit a shared multipatch control
category: Patch editing

Use the assembly's control editor to change an interface point or weight across its connected patches.

1. Select the assembly row under **Scene → Multipatches**. Open **Multipatch → Points + weights**.
2. Locate the **Control ID** and double-click the coordinate or **Weight** you want to edit. Enter the new value.
3. If the assembly has a \(G^1\) join, choose **Preview**. The table identifies each dependent control, the affected field, and its **Before** and **After** values. Preview again if you edit a value.
4. Choose **Apply** and inspect the joined patches. **Undo** restores the edit and the dependent changes together.

See [Multipatch interfaces](../explanation/multipatch.html) for how the interface relates controls across the join.

## Try the Bow partition example

In a project, right-click empty space in the viewport and choose **Start Bow partition example**. Apply the preview to add two joined volumes. In **Points + weights**, look for the shared control at `(1, 0.5, 0.5)` and change its X coordinate to `1.09`. Both copies move together. The wall center moves to X = `1.0225`, its rim stays fixed, and the two volumes become `1.01` and `1.99` in cubic model units. Use [Measure](measure-geometry.html) to inspect each volume. **Undo** restores both sides together.

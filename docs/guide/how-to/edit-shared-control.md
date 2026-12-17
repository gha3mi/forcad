title: Edit a shared multipatch control
category: Patch editing

Select an assembly and choose **Multipatch → Pick points**. Drag a shared point to move it. Its incident patches follow the pointer. To place it exactly, edit X, Y, Z or weight in the viewport and press **Enter**. **Esc** cancels the gesture and **Undo** restores a completed edit.

For several values at once, use the control table.

1. Select the assembly row under **Scene → Multipatches**. Open **Multipatch → Points + weights**.
2. Locate the **Control ID** and double-click the coordinate or **Weight** you want to edit. Coordinates use the working frame shown in the dialog and the project display unit. Edit the shared ID once to update its copies across the interface.
3. If the assembly has a \(G^1\) join, the dependent controls update automatically. The table identifies each dependent control, the affected field, and its **Before** and **After** values.
4. Choose **Update points** and inspect the joined patches. **Undo** restores the edit and the dependent changes together.

See [Multipatch interfaces](../explanation/multipatch.html) for how the interface relates controls across the join.

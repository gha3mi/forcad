title: Remove a knot
category: Patch

1. Select a patch and choose **Patch → Remove knot**. **Parameter Space** opens on a direction with interior knots.
2. Choose the direction and an interior knot from the list. Set **×** to the number of copies to remove.
3. Leave **Tolerance** blank for the usual roundoff check, or enter a nonnegative error budget in model units for the entire edit.
4. Choose **Remove**. The status bar reports the accepted copies and a conservative geometric error bound. Fewer copies may pass than requested. If none pass, the patch and Undo history remain unchanged.

To remove a knot directly, click it on the active ruler. Press **Esc** to return to knot selection.

For document edits use `project%remove_knots` with optional `accepted=`, `tolerance=` and `error_bound=`. The Assistant command `knots.remove` accepts the same tolerance and reports `applied` and `error_bound`.

**In Fortran**

[Remove a knot from a curve and check how many copies were removed](../core/remove-a-knot.html).

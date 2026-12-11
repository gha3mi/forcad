title: Insert a knot across a multipatch join
category: Multipatch editing

Insert one knot along a joined face and check which neighboring patches need the same refinement. For a reproducible example, use the [two-patch block](../tutorials/first-mesh.html). Its U faces meet, and the two volumes have matching V and W directions.

1. Select **Block assembly** under **Scene → Multipatches**. Choose **Multipatch → Check interfaces** and resolve any reported issues.
2. Choose **Multipatch → Insert knot**. Under **Starting patch**, select **Block**. Choose **V**, set **Knot value** to **0.5** and **Insertions** to **1**.
3. The affected patch table updates automatically. The table should show V = 0.5 on both volumes. Visible affected patches are outlined in amber. For a differently oriented join, read the axis and knot value for each member in the table.
4. Choose **Insert**. The block keeps its shape. To inspect the added knot, select either volume and open **Patch → Parameter panels**. One **Undo** restores both members.

The refinement follows the directions along a joined face. In this example, inserting along U affects only the starting volume. To raise the degree across the same join, use **Multipatch → Elevate degree**, choose **V**, set **Increment**, and read the affected directions in the table.

To change the number of mesh cells, use [Mesh → Remesh](mesh-a-multipatch.html#replace-an-existing-mesh).

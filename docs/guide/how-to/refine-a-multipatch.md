title: Insert a knot across a multipatch join
category: Multipatch editing

Insert one knot along a joined face and check which neighboring patches need the same refinement. For a reproducible example, use the [two-patch block](../tutorials/first-mesh.html). Its U faces meet, and the two volumes have matching V and W directions.

1. Select **Block assembly** under **Scene → Multipatches**. Choose **Multipatch → Check** and resolve any reported issues.
2. Choose **Multipatch → Insert knot**. In the bar below the ribbon, select **Block** as the starting patch. Choose **V**, set **Copies** (× on narrow windows) to `1` and **Knot** to `0.5`.
3. Open **2 affected**. Both volumes should show V = 0.5. The viewport outlines visible affected patches in amber. For a differently oriented join, check the mapped axis and value for each member in the list.
4. Choose **Insert**. The block keeps its shape. To inspect the added knot, select either volume and open **Patch → Domain plots**. One **Undo** restores both members.

The refinement follows the directions along a joined face. In this example, inserting along U affects only the starting volume. To raise the degree across the same join, use **Multipatch → Elevate degree**, choose **V**, set the **Degree** increase and check the affected directions before choosing **Elevate**.

To change the number of mesh cells, use [Mesh → Remesh](mesh-a-multipatch.html#replace-an-existing-mesh).

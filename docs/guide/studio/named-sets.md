title: Name a mesh or spline region
category: Meshes

A named set groups IDs on the original mesh or spline. Your solver decides how to use it, for example to apply a load to a face or fix a row of controls.

## Select the owner

Open the [meshed plate](../api/document.html#create-and-save-a-plate), select its mesh in **Scene** and open **Mesh → Named sets**. Select **Base** to inspect the bottom nodes.

| Selected owner | Location | Membership |
| --- | --- | --- |
| Mesh | Node or cell | One mesh ID per member |
| Mesh | Side | A cell ID paired with a local side number |
| Patch or multipatch | Coefficient or element | A shared control ID or a knot-span element ID |

## Create and verify a region

1. On the plate mesh, choose a node set, enter a unique name and supply `1 2 3` as members. IDs start at one.
2. Choose **Create**. Select the new set and check that all three IDs appear.
3. Choose **Replace** to change the whole list. Each create, replacement, rename or removal is one edit. Use **Undo** to restore the previous record.

For side sets, enter one local side for every cell ID. Follow [Core numbering](../core/analysis-fields.html#choose-a-numbering) for each element type. Recheck membership after remeshing. Equal entity counts alone do not preserve identity.

Use [Probe field](display-fields.html) to inspect values by ID or [ask the Assistant](../assistant/simulation.html) to check a region.

title: Prepare sets and evaluate solver fields
category: Meshing

ForCAD keeps coordinates, connectivity and spline bases on their existing owners. A Core `analysis_data` holds named sets, result arrays and the numbering needed to interpret them. Your solver chooses the physics, equations and boundary conditions. It can run in the same process.

## Choose a numbering

| Owner | Set and field locations | Meaning of one row |
| --- | --- | --- |
| `mesh` | `node`, `cell` | A row of `points` or `cells` in the assembled mesh |
| `mesh` | `side` for sets only | A pair of cell ID and local side number |
| Curve, surface, volume or multipatch | `coefficient`, `element` | A spline coefficient or a nonempty knot-span element |

IDs start at one. Number sides by the low and high ends of each parameter axis, in U, V, W order. A set of faces can contain the same cell several times with distinct local sides. Names are case sensitive. Set and field names occupy separate lists.

For a connected mesh, request `node_map`, `node_offsets` and `cell_offsets` from `join` or the multipatch form of `from_samples`. Member `p` uses global node `node_map(node_offsets(p)+i)` for local node `i` and global cell `cell_offsets(p)+j` for local cell `j`. Two coincident coordinates only share a node when the mesh connectivity says they do.

## Use a mesh in memory

Given a populated hexahedral `grid`, a scalar array `temperature` with one value per node and a real `value(1)`, the following operations query the center of the first cell.

```fortran
type(analysis_data) :: data
logical :: ok

call grid%analysis(data)
if (.not. data%err%ok) error stop data%err%get_message()
call data%add_set("Support", "side", [1], sides=[5])
if (.not. data%err%ok) error stop data%err%get_message()
call data%add_field("Temperature", "node", temperature, "K")
if (.not. data%err%ok) error stop data%err%get_message()
call grid%evaluate_field(data, data%field_id("Temperature"), 1, &
    [0.5_rk, 0.5_rk, 0.5_rk], value, ok)
if (.not. ok) error stop "Invalid cell query"
```

Local cell coordinates run from zero to one. Use one coordinate for segments, two for quads and three for hexes. A nodal field interpolates with the cell shape functions. A cell field is constant within its cell. See the [mesh mapping example](map-mesh-nodes.html).

## Use spline coefficients

Call `patch%analysis(data)` to use stored controls. Pass `shared=.true.` for compact shared IDs, including periodic joins. For multipatches, choose the same `shared` and `active_only` options as the solver's element numbering. Query `data%global_id("coefficient",p,i)` for the global row of a local control. Zero indicates an unavailable row.

Attach the solver result with `data%add_field("u","coefficient",coefficients)`. Then call `patch%evaluate_field(data,id,parameters,value,ok)` at a point in the original knot domain. A curve uses one scalar parameter. A surface or volume uses a vector. For a multipatch, also pass `patch=p`. Rational evaluation uses the original weights.

For many display points, `patch%sample_field(data,id,counts,values,ok)` fills a caller-sized array with U varying fastest. The number of rows is the product of the sample counts. With `centers=.true.`, subtract one from each count before taking the product. The [surface](run-surface-poisson.html) and [volume](run-volume-poisson.html) examples demonstrate this workflow.

## Read data in place

For synchronous processing, call `data%visit_field("Temperature",reader,issue)` or `data%visit_set("Support",reader,issue)`. Check the optional `diagnostic` after the call. A missing name skips the reader.

| Reader | Read-only arguments |
| --- | --- |
| Field | `real(rk), intent(in) :: values(:,:)` in entity and component order |
| Set | `integer, intent(in) :: ids(:)` and `integer, optional, intent(in) :: sides(:)`. Only side sets supply the second array. |

Borrowed arrays are valid only inside the callback. Keep the owner unchanged until it returns.

Use `data%snapshot(frame,fields=["T","U"])` for independent current values in catalog order. This copies the owner numbering and the selected fields. An empty list selects only the numbering. Omitting `fields` copies all current fields and sets. Override set inclusion with `include_sets`. Snapshots always omit history.

Use `frame%copy_fields(data)` to refresh a matching catalog or `frame%exchange_fields(data)` to swap value arrays without copying them. Both check numbering, names, locations, units and component counts. Sets and time histories stay with their owners. Use `frame%exchange_fields(data, subset=.true.)` to swap only the fields in `frame` with their matches in a larger catalog. The entire subset must match before any array moves.

## Choose the next operation

To run your own code on this numbering, [connect a solver](simulation.html). To retain successive field values, [record a time series](time-series.html). Neither operation requires Qt.

## Check a result

Store one component per column of `values(entity,component)`. A scalar also accepts a vector. Use `data%value(id,row,c)` and `data%range(id,c,lo,hi)` on known IDs. Component zero requests the Euclidean magnitude. `get_field` returns an owned two-dimensional array. Query IDs again after removing a record. Reinitialize the collection after changing the owner's numbering.

| Diagnostic | Check |
| --- | --- |
| 1801 | Rank and entity counts |
| 1802–1804 | Blank, duplicate or missing name |
| 1805 | Matching owner dimensions for a move |
| 1806 | Membership bounds, local side numbers and duplicates |
| 1807–1809 | Field shape, finite values and single-line units |
| 1810 | Change the complete recording before editing a tracked field definition |
| 1811–1812 | Incompatible field selection, invalid time, step or capacity |
| 1813–1815 | Allocation failure, inaccessible recording or append to an indexed history |
| 1816–1818 | Solver connection or run state |
| 1819–1821 | Invalid progress or time, or completion without any sample |
| 1822–1823 | Incompatible input buffer or connection transfer |

Use [Studio's result tools](../studio/display-fields.html) to display a field on an existing mesh.

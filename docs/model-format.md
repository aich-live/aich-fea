# Frame JSON

Pass one object to the standard input of `aich-fea-cli`. Success writes a JSON array to standard
output. Failure returns a nonzero status and writes an error to standard error, for example
`{"Instability":{"node":1,"dof":"rz"}}` or `{"Invalid":"bad member index"}`.
The library entry point is `aich_fea::solve(&model)`. All handles are zero-based array indices.

## Example

```json
{
  "nodes": [
    {"xyz":[0,0,0],"fixed":[true,true,true,true,true,true]},
    {"xyz":[2,0,0],"springs":[0,100,0,0,0,0]}
  ],
  "materials": [{"e":210000000,"g":81000000,"nu":0.2963,"density":7850}],
  "sections": [{"a":0.01,"iy":0.00007,"iz":0.00009,"j":0.00005}],
  "members": [{"nodes":[0,1],"material":0,"section":0,"reference":[0,1,0]}],
  "cases": [
    {"name":"P","nodal":[[1,[0,-10,0,0,0,0]]]},
    {"name":"Q","loads":[
      {"member":0,"start":1,"force":[0,0,2]},
      {"member":0,"global":true,"start":0,"end":2,"force":[0,-2,0],"end_force":[0,-4,0]}
    ]}
  ],
  "combinations": [{"name":"U","factors":[[0,1.2],[1,1.5]]}],
  "stations": [0,0.25,0.5,0.75,1]
}
```

## Inputs

Use consistent units and finite numbers. Six-vectors follow x, y, z translations then right-handed
x, y, z rotations in radians, or their conjugate forces and moments. Use global axes at nodes.

- Each node has coordinates `xyz`. Optional `fixed` flags prescribe zero displacement. Optional
  `springs` give nonnegative diagonal stiffness to ground. Defaults are all false and all zero.
- Materials require positive Young's and shear moduli `e` and `g`, Poisson ratio `-1 < nu < 0.5`
  and nonnegative mass density. Supply consistent isotropic properties. The solver uses the two
  supplied moduli directly. Density generates no implicit load.
- Sections require positive area `a`, principal second moments `iy` and `iz`, and torsion constant `j`.
- Members run from the first to the second node along local x. Project `reference` onto the normal
  plane to obtain local y. Default to global Y, or Z when the absolute Y direction cosine exceeds
  0.999999. Local z is x cross y. Optional `roll` rotates y toward z about x, default zero.
  Optional `releases` has twelve booleans in local DOF order, first end then second, default false.
  A released end component carries zero force. Restrain unused nodal DOFs explicitly. Dependent
  release equations or a free mechanism produce an instability error. Release pivots use local DOF
  labels and assembled pivots use global labels.
- For statics supply at least one named case. Both nodal pairs and member loads default to empty lists.
  Member `start` and `end` are distances along the member. Supply a point force at `start`, or
  include both `end` and `end_force` for linearly interpolated force per unit member length on
  a positive interval. Directions are local unless `global` is true.
- Optional combinations sum the listed case indices times their factors in array order.
  Optional station positions are fractions in [0,1]. Empty or absent selects [0,0.5,1].

## Results

Cases precede combinations, each in input order. Each result contains `name`, nodal `displacements`
and `reactions` (including spring forces on the frame), and `members` in input order. The six
components of `residual` sum unbalanced nodal forces and moments about the global origin.

Each member returns two local `ends` vectors of actions on the member and a list of `stations`.
Each station reports physical distance `x`, local absolute translation `deflection`, and local
`forces` ordered N, Vy, Vz, T, My, Mz. Cut actions act on the left segment, positive along local axes.
Point loads at the cut are included. Positive N denotes tension.

## Reference comparison

Install `PyNiteFEA==3.2.0` in a virtual environment. Run
`python tools/parity/compare.py target/release/aich-fea-cli` after `cargo build --release`.
The generated models use projected global Y on skew members. Nodal result components and the two
local end actions have matching order and signs. No end sign reversal is applied. Local load
directions use lowercase axis letters in the reference API and global ones use uppercase.
The maximum is over individual absolute differences divided by absolute reference components.
Exact reference zeros require exact agreement.

## Analysis options

The default `--analysis linear` and `--analysis pdelta` require cases and share the result schema.
For second-order analysis the optional top-level object
`"pdelta":{"tolerance":1e-10,"max_iterations":30}` shows the iteration defaults. Both must be positive.
Set `"chord_only":true` inside `pdelta` to retain only chord geometric stiffness.
For each clear segment of a participating frame member, the two local transverse directions each
receive a two-node block `(N/L) [[1,-1],[-1,1]]` with tension positive. The solver updates
N from axial strain. Compression thus adds a destabilizing shear P times relative transverse
displacement divided by clear length. Intermediate joints define separate chords.
There are no geometric rotation, axial, torsion or shell terms in this mode. End shears
include the chord force. Station moments use elastic shears without local P-δ curvature.
Omitting the option or setting it to false keeps the full formulation.

The member field `geometric` defaults to true. Set it to false to omit geometric stiffness
on all segments of that member in either P-Δ formulation. Elastic stiffness, axial force
recovery and linear buckling remain unchanged. For example, leave the columns at their
defaults and specify beams as `{"nodes":[2,3],"material":0,"section":0,"geometric":false}`.
Python accepts `geometric=False` in both `Member` and `FEModel3D.add_member`.

The cap counts geometric updates after the initial linear solve. For each case and combination,
stop when the maximum absolute change in any displacement or rotation is at most the tolerance
times the maximum absolute current component. Use consistent units when choosing the tolerance.
A zero solution converges when unchanged. A failed updated pivot reports
`{"Buckling":{"name":"U","iteration":2}}`. Exhaustion reports
`{"NonConvergence":{"name":"U","iterations":30}}`. Initial mechanisms still report instability.

For `--analysis modal`, cases may be omitted. Loads, combinations and stations are ignored.
The top-level positive integer `modes` defaults to one. A node may specify
`"mass":[mx,my,mz,Ix,Iy,Iz]` with six nonnegative diagonal entries in global axes,
defaulting to zero. These masses and rotary inertias supplement consistent member mass.
The requested count must fit the independent inertial coordinates. Restrain rigid body motion.

Each result in increasing frequency order has `frequency` in cycles per time unit,
`period` in time units, and a `shape` array of nodal six-vectors with unit generalized mass.
The largest absolute component is positive, with ties resolved by the last index.
`participation` and `effective_mass` have three components for global X, Y and Z translation.
The modal iteration reports `NonConvergence` with name `modal` after 150 unsuccessful sweeps.

### Reference criteria

Version 3.2.0 performs one elastic solve and one geometric update for bilateral members.
Its iteration cap governs tension-only and compression-only switching. There is no displacement
tolerance in that two-step procedure. Further strain updates can change the converged result.
The harness compares full-load displacements after one update (cap one, tolerance one) and
checks converged displacements, reactions and end actions under nodal loads at 1% amplitude,
where the difference between stopping criteria is small. These checks use 24 seeded skew
frames each and a componentwise relative limit of 1e-6. The linear limit remains 1e-9.

The same frames exercise the four lowest frequencies. The reference mass combination contains
only member self-weight with unit gravity. This reproduces the input mass density without
converting applied forces into additional point masses. Frequency comparisons use 1e-6 relative.

## Building inputs

The following optional fields extend the model. Indices start at zero.

- A case can contain `"gravity":[0,-9.81,0]` and `"enforced":[[3,1,-0.01]]`.
  Gravity times mass density times area gives the global line load. Use unit acceleration
  with weight density for statics. Each prescribed triple gives node, fixed coordinate
  (0–5) and displacement or rotation. Unspecified restraints stay at zero. Case factors
  scale both terms, including in second-order analysis.
- Member `"offsets":[0.2,0.3]` gives rigid lengths at i and j. Their sum must be less
  than the node distance. The flexible span carries mass and distributed loads.
  Load distances and station fractions start at the i face and end at the j face.
  End actions and releases refer to those faces. Node reactions include the lever arms.
  Interior nodes on the axis create segments with continuous internal joints. A cut at
  an interior node uses the segment to its right. Keep joints outside rigid zones.
- `"diaphragms":[{"master":4,"slaves":[5,6],"normal":2,"lump":true}]` ties X, Y
  and rotation about Z on a constant-Z floor. Normal 0 or 1 selects X or Y instead.
  Leave slave coordinates in the plane and their normal rotation free. Restrain unused
  master coordinates. Nested constraints are unsupported. The optional lump flag gathers
  in-plane inertia forces and their moments at the master, preserving eccentric coupling.
- Buckling uses `"combination":0` by default, indexing combinations or, when absent,
  cases. The output contains positive critical multipliers `factor` in ascending order
  and nodal `shape` arrays scaled to unit maximum absolute component. `NoCompression`
  identifies a reference state without compressive axial strain. Refine columns with
  intermediate nodes for mesh convergence.
- For spectrum analysis supply an acceleration table with increasing nonnegative periods,
  global translation axes and a common damping ratio between zero and one, for example
  `"spectrum":{"table":[[0,2],[0.5,4],[3,0.5]],"directions":[0,2],"damping":0.05}`.
  Interpolation is linear with constant endpoint continuation. Use acceleration in model
  units at the chosen damping. Each direction returns signed modal participation factors,
  effective masses, and `srss` and `cqc` objects with peak displacements, reactions,
  local member `ends` and `base_shear`. Peaks are unsigned and need not occur together.
  Base shear combines signed modal reaction sums. Both analyses use `modes` (default 1).

## Static options

Linear and P-Δ solves start each case and combination fully active. An open member
contributes zero stiffness and actions. Use nodal loads on braces since member loads
and self-weight leave the system when their member opens. The axial test uses mean
elastic strain on each clear segment. Do not release axial translation on a brace.
Set exactly one of `tension_only` and `compression_only` to true for unilateral behavior.
An optional positive `axial_spring` replaces the frame by a two-node axial stiffness
(force per length). Keep valid material and section indices and omit member loads,
releases and shear areas on this link. It spans interior joints.

Node `support_sign` contains six integers in displacement order. Zero is bilateral.
+1 resists positive displacement and −1 resists negative displacement. Set either
a fixed restraint or a positive spring at each signed coordinate. Use zero support
motion there. A released support closes again if displacement crosses the seat.
`activation` accepts `max_iterations` (default 30) and absolute `tolerance` (default
1e-10 in force or moment units for active restraints and displacement or rotation
units for open restraints). The cap counts solved states including the first.
Exhaustion returns `{"ActivationLimit":{"name":"wind","iterations":30}}`.
An unstable remaining structure gives an instability error. Eigenvalue and spectrum
analyses assume all restraints and members engaged.

Member `shear_areas` is a pair of positive effective areas in local y, z order.
Include shear correction in the areas. The elastic stiffness, consistent force
loads and static deflections include shear. Geometric stiffness and consistent
mass retain the classical interpolation.

### Section names

Each entry of `sections` may be a property object or a string. Lookup ignores spaces
and case. Depth follows local y. Dimensions use mm, area mm², and Iy, Iz and J mm⁴.
For other units convert the lookup result before inserting its `section` object.

- W8X10, W10X12, W12X26, W14X90, HSS4X4X1/4, HSS6X6X1/4, PIPE2STD, PIPE4STD, PIPE6STD
- IPE100, IPE200, IPE300, HEA200, HEA300, HEB200, HEB300, UPN100, UPN200
- CHS60.3X4, CHS114.3X5, CHS168.3X6.3, RHS100X50X5, RHS150X100X5, SHS80X80X5, SHS100X100X5
- H200X100X5.5X8, H300X150X6.5X9

## Flat shells and rectangular plates

```json
{
  "nodes": [
    {"xyz":[0,0,0],"fixed":[true,true,true,true,true,true]},
    {"xyz":[2,0,0]},
    {"xyz":[2,1,0]},
    {"xyz":[0,1,0],"fixed":[true,true,true,true,true,true]}
  ],
  "materials":[{"e":30000000,"g":12500000,"nu":0.2,"density":2.4}],
  "members":[], "sections":[],
  "shells":[{"nodes":[0,1,2,3],"material":0,"thickness":0.1,"plate":true}],
  "cases":[{"name":"ramp","pressures":[[0,[0,-2,-2,0]]]}]
}
```

List four coplanar corners in perimeter order on a convex face. Local x follows edge 1–2,
local z follows the cross product of edges 1–2 and 1–4, and y completes the right-handed frame.
Set `plate` to true to require a rectangle. Both variants use the same mixed bending interpolation.
Positive `kx_mod` and `ky_mod` default to one. They scale normal membrane and bending stiffness
along the two axes. Their geometric mean scales coupling and shear stiffness stays unchanged.

Each pressure entry pairs the shell index with four corner pressures along local z. Repeat a value
four times for uniform pressure. Bilinear interpolation reproduces linear spatial gradients.
Case `gravity` applies global acceleration to both shells and members. Modal inertia includes
consistent translational mass and through-thickness rotary inertia about in-plane axes.

Static solutions with surfaces include `shells` in input order. Each entry contains five rows,
centre first and then the four corners. A row is `[Sx,Sy,Txy,Mx,My,Mxy,Qx,Qy]` in local axes.
Membrane and transverse forces are per unit length. Moments are stress integrals weighted
by local z, per unit length. Corner values are direct samples without nodal averaging.

## Surface generators

Optional `meshes` expand in order before member segmentation. Each record supplies `size`
(target spacing), `material`, `thickness`, and a tagged `shape`. Optional fields are `origin`
(default zero), `axis` (0, 1, 2 for X, Y, Z, default Y), `kx_mod`, `ky_mod` and `plate`.
Existing node and shell indices stay fixed. Coordinates rounded to the same multiple of
1e-10 times the spacing relative to the origin share a node. Check interfaces when adjoining
different grids. The mesh operation returns explicit nodes, shells, restraints, loads and
`queries`. Preserve those queries for recovery. A complete mat input follows.

```json
{
  "nodes": [], "members": [], "sections": [],
  "materials": [{"e":30000000,"g":12500000,"nu":0.2,"density":0}],
  "cases": [{"name":"vertical"}],
  "meshes": [{"size":1,"material":0,"thickness":0.3,
    "shape":{"kind":"mat","width":4,"depth":4,"ks":10000,"compression_only":true,
             "columns":[[[0.8,2],0,[0,-100,0,0,0,0]]]}}]
}
```

- `wall` takes `width` and `height` for a rectangular outline in XY (axis 0 selects ZY).
  Local elevations in `levels` and pairs `[elevation, diaphragm_index]` in `floors` insert
  horizontal lines. Floors tie all available joints there to the specified Y-normal diaphragm.
  Existing coplanar joints insert grid lines. Set `fixed_base` to clamp the bottom edge.
- `mat` spans X by Z with `width`, `depth` and subgrade stiffness per area `ks`.
  `columns` holds triples of local coordinates, case index and global six-component force.
  Grid lines pass through each load and one third spacing to either side within the mat.
  `controls` accepts two arrays of additional offsets. Each corner receives one quarter of
  each adjacent cell area. Vertical stiffness equals this area times the modulus.
  `compression_only` defaults to false in JSON. True activates the negative Y spring sign.
  By default one left node is fixed in X and Z and one right node in Z to remove rigid
  planar motion. Set `stabilize` false when connected structure supplies those restraints.
- `annulus` takes `inner` and `outer` radii. `cylinder` takes `radius` and positive `height`.
  Both accept a circumferential `segments` count and close the seam with shared nodes.
  Positive pressure acts along the axis on rings and radially outward on cylinders.
- `polygon` takes counterclockwise convex `vertices` in the plane normal to the axis
  (YZ, ZX, XY respectively). Clipped cells split into quads around their centroids.
  The spacing controls the background grid. Inspect narrow cells near sloped edges.
- Walls, mats and polygons accept `openings` as local `[left,bottom,width,height]` rectangles.

Static `surfaces` follow query order. A `soil` report contains `pressures` as node index and
upward reaction per tributary area. Slab moments remain in shell sample components 3–5
(zero-based). A `cut` report gives its local `level`, a `storey` total and contiguous `piers`
at the base, each intermediate level and each opening sill. A roof level ends the last storey.
The cut uses the lower edge actions of elements immediately above it, including consistent
body load. Loads on the cut nodes themselves belong below the cut. Each `span` gives global
horizontal endpoints. Compression and shear toward increasing horizontal coordinate are
positive. Overturning `moment` includes nodal couples and axial forces about the span midpoint.
Transfer pier moments to the same reference before summing.

### Support and stability assumptions

A soft simple edge restrains transverse translation with both bending rotations free.
A hard simple edge also fixes rotation about the in-plane edge normal, suppressing tangential
slope. The hard support test compares centre deflection against the thin square plate table.
At finite thickness the soft Mindlin solution can converge to a slightly different value.
Use the same edge constraints when comparing meshes.

P-Δ and linear buckling include shell membrane forces in the transverse tangent.
The reference normal stays fixed. The initial stress contribution integrates gradients
of the bilinear normal displacement at four quadrature points. Large rotations, contact
between faces and post-buckling paths are outside this formulation.

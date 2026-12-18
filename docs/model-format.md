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
- Supply at least one named case. Both nodal pairs and member loads default to empty lists.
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

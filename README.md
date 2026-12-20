# aich-fea

Deterministic linear, second-order and modal analysis of three-dimensional frames in Rust.

Licensed under either of MIT (LICENSE-MIT) or Apache-2.0 (LICENSE-APACHE) at your option.

## Linear static analysis

Build with `cargo build --release`. Run `target/release/aich-fea-cli < model.json > results.json`
or pass an owned model by reference to `aich_fea::solve`.

See the [model format](docs/model-format.md), [formulation notes](PROVENANCE.md) and
[building timings](docs/benchmarks.md).

## Second-order and modal analysis

Select an analysis on the command line. Linear statics remains the default.

```sh
aich-fea-cli --analysis linear < model.json
aich-fea-cli --analysis pdelta < model.json
aich-fea-cli --analysis modal < model.json
aich-fea-cli --analysis buckling < model.json
aich-fea-cli --analysis spectrum < model.json
```

Use `aich_fea::pdelta(&model)` for independent geometric iterations per case and combination.
Set `model.pdelta.tolerance` and `model.pdelta.max_iterations` to control convergence.
Set `model.pdelta.chord_only = true` or call Python `pdelta(model, chord_only=True)`
for storey sway without member P-δ. The default includes member P-δ.
For columns-only P-Δ, set `"geometric":false` on each beam (`geometric=False` in Python).
Beams still carry axial force and retain their elastic stiffness.
Use `aich_fea::modal(&model, n)` for the lowest n mass-normalized modes of the unstressed
structure. The CLI reads n from the optional `modes` field. Use consistent mass and time units.

The library's default `parallel` feature distributes element construction and recovery for
64 or more members. Set `RAYON_NUM_THREADS` to size the pool. Input order determines every
accumulation and error selection. Disable default features on the library for serial execution.

## Directional restraints and section options

For static cases and combinations, mark a brace with `"tension_only":true` or
`"compression_only":true`. Set `"support_sign":[0,-1,0,0,0,0]` on a node with a Y spring
to allow uplift. A member with `"shear_areas":[800,500]` includes shear flexibility in
both planes. Omit the field for classical bending.

Use `"sections":["IPE200","W12X26"]` for a model in millimetres. To inspect dimensions
and elastic properties, run `echo '"IPE200"' | aich-fea-cli --analysis steel`.
Rust, Python and WebAssembly expose `steel("IPE200")`.
See [units, supported sizes and convergence](docs/model-format.md#static-options).

## Building analysis

Collinear interior nodes split a physical member automatically. Results retain the input
member order. Use member `offsets` for rigid end zones, case `gravity` for self-weight and
`enforced` for support motion. Model `diaphragms` tie floor translations and rotation
to master nodes by exact elimination.

Call `buckling(&model, n)` for critical factors and shapes or `spectrum(&model, n)` for
directional SRSS and CQC peaks. Python uses the same function names with dictionary inputs.
In WebAssembly set `analysis` to `"buckling"` or `"spectrum"` and specify `modes`.
See [building inputs and results](docs/model-format.md#building-inputs).

## Rust

From a sibling crate, run `cargo add aich-fea --path ../aich-fea/crates/aich-fea`
and `cargo add serde_json`. For example, with the [sample input](docs/model-format.md) in
`model.json`, read the first case's tip displacement in global Y.

```rust
fn main() {
    let m: aich_fea::Model = serde_json::from_str(include_str!("../model.json")).unwrap();
    let cases = aich_fea::solve(&m).unwrap();
    println!("{}", cases[0].displacements[1][1]);
}
```

## Python 3.10+

Install with `python -m pip install aich-fea` or build from this checkout with
`python -m pip install ./crates/aich-fea-py`. The stable ABI extension accepts dictionaries.
The dictionary functions `solve`, `pdelta`, `modal`, `spectrum`, `buckling`, `steel` and `mesh`
work without NumPy as of 0.6.0.
Typed constructors include Model, Node, Material, Section, Member, Case, Load and Combination.

```python
import json
from pathlib import Path
from aich_fea import Model, solve, pdelta, modal

model = Model(**json.loads(Path("model.json").read_text()))
print(solve(model)[0]["displacements"][1][1])
print(pdelta(model)[0]["reactions"])
print(modal(model, 2)[0]["frequency"])
```

### PyNite-compatible API

Install the NumPy-backed adapters with `python -m pip install 'aich-fea[numpy]'`
(or `python -m pip install './crates/aich-fea-py[numpy]'` from this checkout).
This extra includes NumPy 1.23 or newer.

Replace `from Pynite import FEModel3D` in [the timed example](examples/cantilever.py)
with the import below. The facade runs without PyNite.

```python
from aich_fea.compat import FEModel3D

frame = FEModel3D()
frame.add_node("a", 0, 0, 0)
frame.add_node("b", 2, 0, 0)
frame.def_support("a", *([True] * 6))
frame.add_material("m", 210e6, 81e6, .2963, 78)
frame.add_section("s", .01, 7e-5, 9e-5, 5e-5)
frame.add_member("beam", "a", "b", "m", "s", rotation=15)
frame.add_node_load("b", "FY", -10)
frame.analyze_linear()
print(frame.nodes["b"].DY["Combo 1"], frame.members["beam"].moment("Mz", 1))
```

See the [compatibility matrix](docs/compatibility.md) for coverage and test results and
[binding contracts](docs/bindings.md) for sign conventions.

## JavaScript and TypeScript

Install with `npm install aich-fea`. Import the ES module in Node 22+ or in a browser with
a module resolver. The module initializes once at import. Each solve is synchronous.

```js
import {solve} from 'aich-fea'
import {readFile} from 'node:fs/promises'

const text = await readFile('model.json', 'utf8')
console.log(solve(text)[0].displacements[1][1])
console.log(solve({...JSON.parse(text), analysis: 'modal', modes: 2})[0].frequency)
```

Pass the [frame JSON](docs/model-format.md) as an object or string. The optional top-level
`analysis` selects `linear` (default), `pdelta` or `modal`. Results are arrays of Solution
or Mode records. Invalid inputs throw. For a browser example, build the package, serve the
repository root over HTTP and open [examples/web/](examples/web/index.html). A module worker
keeps the single-threaded solve off the page's UI thread.

## Linear building timings

Seconds per generated five-by-five building, one observation per entry, single numerical thread.
Python includes construction and analysis. WASM starts with the generated object and includes
JSON conversion and result recovery. Imports, module initialization and model generation are
excluded. First calls include lazy setup. Run `python tools/parity/bindings.py` with the wheel,
PyNiteFEA 3.2.0 and built WASM module. See [grid details and CLI timings](docs/benchmarks.md).

| Storeys | PyNite 3.2.0 | Python facade | WASM |
| ---: | ---: | ---: | ---: |
| 1 | 0.1542 | 0.0057 | 0.0084 |
| 5 | 0.1813 | 0.0233 | 0.0306 |
| 10 | 0.3806 | 0.0429 | 0.0421 |
| 20 | 0.9190 | 0.1296 | 0.0794 |
| 40 | 2.4712 | 0.1899 | 0.1322 |
| 80 | 8.0417 | 0.4073 | 0.3477 |

## Plates and shells

Use the [surface example](docs/model-format.md#flat-shells-and-rectangular-plates) with the CLI,
native dictionaries or WebAssembly. Linear and P-Δ analyses share the elastic shell stiffness.
P-Δ and buckling also include the transverse geometric stiffness from membrane forces.
The reference surface normal stays fixed.

The named Python interface accepts `add_quad` and `add_plate` with a name, four node names,
thickness, material name and optional `kx_mod` and `ky_mod`. For example, after defining material
`M` on model `m`, create a perforated panel and apply a case load as follows.

```python
key = m.add_rectangle_mesh("panel", 0.5, 6, 4, 0.12, "M", plane="XY", element_type="Quad")
mesh = m.meshes[key]
mesh.add_rect_opening("opening", 2, 1, 1, 2)
mesh.generate()
for name in mesh.elements:
    m.add_quad_surface_pressure(name, -2, case="live")
```

Set supports and combinations before solving. Mesh generation inserts control lines at opening
boundaries. Use `Rect` for rectangles and `add_plate_surface_pressure` for their loads.
Both pressure methods accept a scalar or four corner values. Mesh nodes are newly allocated.
Connect frame members using those same node names. Use `moment`, `shear` and `membrane` with
natural coordinates on quads and length coordinates on rectangles. Values away from the
centre use bilinear corner interpolation. Pass `local=False` for global components.
The named shell interface derives shear modulus from E and Poisson ratio.
The facade returns membrane stress, while `results[combo]` stores all five
rows of force and moment resultants. Facade modal analysis uses surface density divided by gravity.

Run `python tools/parity/surfaces.py` with the comparison environment to time the 100×100 plate
and a 12×12 slab on columns. The rectangular comparison uses different bending interpolations,
so displacement agreement depends on mesh size and thickness.

## Building surfaces

Use [surface generators](docs/model-format.md#surface-generators) directly in JSON or expand with
`--analysis mesh`, Python `mesh(model)` or WebAssembly `mesh(model)` to inspect node indices and
assign supports or pressure. The named interface also provides `add_annulus_mesh`,
`add_cylinder_mesh` and `add_polygon_mesh`. For a wall on a fixed base with a door, use

```python
m.add_shear_wall("W", 0.5, 4, 6, 0.2, "M", ky_mod=1.0)
wall = m.shear_walls["W"]
wall.add_support()
wall.add_opening("door", 1, 0, 2, 2)
wall.add_story("first", 3)
wall.add_story("roof", 6)
wall.add_shear("roof", 10)
wall.add_axial("first", 30)
m.analyze()
base, first = wall.results["Combo 1"]
print(base["piers"], first["storey"])
```

Define existing frame joints before generating the wall. Call `wall.connect_floor("roof", master)`
with a master node name at the same elevation to tie the wall to a horizontal diaphragm.
This generates the mesh, so define openings and levels first. Positive axial loading acts down.
The wall defaults to a vertical stiffness multiplier of 0.35. For a separate mat model use

```python
m.add_mat_foundation("A", 1, 4, 4, 0.3, "M", 10000, compression_only=True)
mat = m.mats["A"]
mat.add_mat_pt_load((0.8, 2), "FY", -100)
m.analyze()
print(mat.soil_pressure(0.8, 2))
moments = {key: e.moment() for key, e in mat.elements.items()}
```

Use local X and Z for pressure interpolation. The facade defaults to compression-only springs.
See [surface benchmarks](docs/benchmarks.md#building-surfaces) for displacement comparisons.

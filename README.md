# aich-fea

Compute displacements, reactions, member forces and vibration modes of spatial frames and shells.

[![CI](https://github.com/aich-live/aich-fea/actions/workflows/ci.yml/badge.svg)](https://github.com/aich-live/aich-fea/actions/workflows/ci.yml)
[![PyPI](https://img.shields.io/pypi/v/aich-fea)](https://pypi.org/project/aich-fea/)
[![License](https://img.shields.io/badge/license-MIT_OR_Apache--2.0-blue)](https://fea.aich.live/api#sources)

[![Two-storey steel frame deformed by wind and coloured by axial force](https://raw.githubusercontent.com/aich-live/aich-fea/main/docs/demo.webp)](https://fea.aich.live)

**[Live demo](https://fea.aich.live)** · [Guide](https://fea.aich.live/guide) · [Examples](https://fea.aich.live/examples) · [API](https://fea.aich.live/api) · [Validation](https://fea.aich.live/validation)

**Speed:** a 96-member frame solved in 2.4 ms, with three vibration modes in 8.2 ms. [Conditions and more figures](#performance)

## Why use it

<!-- #region why -->
- Check equilibrium with support reactions, member end actions, span forces and the global residual.
- Compare linear and second-order sway on the same frame with releases and springs.
- Combine floor and member mass to recover frequencies, mode shapes and effective mass by direction.
- Generate surface meshes and recover plate and shell resultants alongside frame actions.
- Use the same model schema with the Rust solver in Python, Node.js and the browser.

Check member capacity and code compliance separately.
<!-- #endregion why -->

## Performance

<!-- #region performance -->
For the 96-member frame, “Both” includes a gravity and wind solve followed by the first three modes.

| Analysis | Median (ms) | Median runs/s |
| --- | ---: | ---: |
| Linear | 2.43 | 411 |
| Three modes | 5.69 | 176 |
| Both | 8.16 | 123 |

Intel Xeon Platinum 8255C at 2.50 GHz (Linux x64), Node.js v22.23.3. Serial WebAssembly, 6,022 pairs after one warm-up pair.
Times include input and output conversion and exclude model construction, startup and drawing.

| Check | Reference | WebAssembly |
| --- | ---: | ---: |
| Cantilever tip (mm) | −0.6667 | −0.6667 |
| Tie extension (mm) | 0.150 | 0.150 |
| IPE200 stress (MPa) | 35.11 | 35.11 |
| AISC Example 1 sway (in) | 0.815026 | 0.815026 |

The first three checks use the cantilever, tie and section examples. The
[stability example](https://github.com/aich-live/aich-fea/blob/main/docs/benchmarks.md#chord-only-sway)
compares chord-only sway with the displacement from the amplified first-order solution.
<!-- #endregion performance -->

## Install

<!-- #region install -->
| Runtime | Command |
| --- | --- |
| Python 3.10+ on Linux, macOS or Windows | `python -m pip install aich-fea` |
| Python with NumPy adapters | `python -m pip install "aich-fea[numpy]"` |
| Node.js 22+ or a browser with ES modules and WebAssembly | Build the package as below |

The JavaScript package is not on npm yet. With stable Rust, the `wasm32-unknown-unknown` target and
`cargo install wasm-bindgen-cli --version 0.2.105 --locked`:

```sh
git clone https://github.com/aich-live/aich-fea && cd aich-fea
npm ci && npm run build && npm pack
```

Then run `npm install <path>/aich-fea-<version>.tgz` in your project.

Serve the browser module with its adjacent `pkg/` directory. Use MIME type `application/wasm`.
<!-- #endregion install -->

## Quick start

<!-- #region quick -->
A 2 m cantilever carries 1 kN downward at its free end. Print the vertical tip displacement in mm.

```python
from aich_fea import solve
model = dict(
    nodes=[dict(xyz=[0,0,0], fixed=[True]*6), dict(xyz=[2000,0,0])],
    materials=[dict(e=200000, g=80000, nu=0.25, density=0)],
    sections=[dict(a=4000, iy=1e7, iz=2e7, j=1e5)],
    members=[dict(nodes=[0,1], material=0, section=0)],
    cases=[dict(name="tip", nodal=[[1,[0,-1000,0,0,0,0]]])]
)
result = solve(model)[0]
print(round(result["displacements"][1][1], 4))
```

```text
-0.6667
```

The Euler–Bernoulli tip displacement is −PL³/(3EIz).
<!-- #endregion quick -->

## API

<!-- #region api -->
Import from `aich_fea` in Python or `aich-fea` in JavaScript. JavaScript selects the analysis
with `model.analysis` and the mode count with `model.modes`. Omit both for linear statics.
Python takes dictionaries. Native failures raise Python `ValueError` or throw JavaScript errors.

### solve

    solve(model: Model | dict) -> list[dict]
    solve(model: Model | string): Solution[] | Mode[] | BucklingMode[] | Directional[]

| Parameter | Unit | Meaning |
| --- | --- | --- |
| model | consistent | Geometry, properties, loads and restraints. JS also accepts JSON text. |

Linear analysis returns one Solution per combination with global displacements, reactions,
residual and local member end actions. Invalid references and unstable systems fail.
Malformed JSON throws SyntaxError. A non-string analysis throws TypeError.

### pdelta

    pdelta(model: Model | dict, *, chord_only: bool | None = None) -> list[dict]

| Parameter | Unit | Meaning |
| --- | --- | --- |
| model | consistent | Loaded frame. JS uses `analysis: 'pdelta'`. |
| chord_only | boolean | Override the model's chord-only option. |

Returns updated static solutions. Instability or failure to converge stops the solve.

### modal

    modal(model: Model | dict, n: int = 1) -> list[dict]

| Parameter | Unit | Meaning |
| --- | --- | --- |
| model | consistent | Restrained system with mass. JS uses `analysis: 'modal'`. |
| n | count | Requested modes. |

Returns Mode records in increasing frequency order. A system without usable mass fails.

### buckling

    buckling(model: Model | dict, n: int = 1) -> list[dict]

| Parameter | Unit | Meaning |
| --- | --- | --- |
| model | consistent | Reference loading and frame. JS uses `analysis: 'buckling'`. |
| n | count | Requested modes. |

Returns BucklingMode records with load multipliers and shapes. A lack of compression can fail.

### spectrum

    spectrum(model: Model | dict, n: int = 1) -> list[dict]

| Parameter | Unit | Meaning |
| --- | --- | --- |
| model | consistent | Include period and acceleration pairs and directions. JS uses `analysis: 'spectrum'`. |
| n | count | Modes to combine. |

Returns Directional records with SRSS and CQC peaks. Invalid spectrum tables fail.

### mesh

    mesh(model: Model | dict) -> dict
    mesh(model: Model): Model

| Parameter | Unit | Meaning |
| --- | --- | --- |
| model | consistent | Surface generators with size and thickness in length units. |

Returns an expanded model with explicit nodes and elements. Invalid geometry fails.

### steel

    steel(name: str) -> dict
    steel(name: string): {depth: number, width: number, section: Section}

| Parameter | Unit | Meaning |
| --- | --- | --- |
| name | identifier | Catalog designation such as IPE200. Spaces and case are ignored. |

Returns dimensions in mm and Section properties in mm² and mm⁴. Unknown names fail.

### Model and result types

| Type | Fields and units |
| --- | --- |
| Three, Six | XYZ triple or two triples, translations then rotations or forces then moments |
| Model | Arrays of nodes, materials, sections and members with zero-based indices |
| Node | xyz in mm, six fixed flags, optional masses and springs |
| Material | e and g in N/mm², nu dimensionless, density in tonne/mm³ |
| Section, Shape | Area a in mm², iy, iz and j in mm⁴. Shape adds depth and width. |
| Member | Two node indices, material and section indices, optional roll in radians |
| Shell | Four node indices, material and thickness in mm |
| Case, Load | Named nodal forces and moments, member point or distributed loads in N or N/mm |
| Combination | Case indices and dimensionless factors |
| Iteration, PDelta | Iteration limit and tolerance for activation or geometric updates |
| Diaphragm | Master, slaves and normal axis |
| Spectrum | Periods in s, accelerations in mm/s², directions and damping ratio |
| Generator, ShapeSpec | Surface size, material, thickness and geometry |
| Query, Report, Resultant | Surface request, response and span with axial force, shear and moment |
| Solution, Response, Station | Static result, member end actions and section values at distance x |
| Mode | Frequency in Hz, period in s, shape and participation |
| BucklingMode | Dimensionless factor and normalized shape |
| Directional, Peak | Direction and participation with combined base shear, motions and actions |
| Error | Rust failure with invalid input, instability or analysis details |

See the [model schema](https://github.com/aich-live/aich-fea/blob/main/docs/model-format.md)
and [TypeScript declarations](https://github.com/aich-live/aich-fea/blob/main/crates/aich-fea-wasm/index.d.ts).
Python exports typed dictionary constructors for inputs. The optional
[FEModel3D adapter](https://github.com/aich-live/aich-fea/blob/main/docs/bindings.md)
uses named objects and degrees for member rotation.

### Rust entry points

    solve(&Model), pdelta(&Model) -> Result<Vec<Solution>, Error>
    modal(&Model, usize) -> Result<Vec<Mode>, Error>
    buckling(&Model, usize) -> Result<Vec<BucklingMode>, Error>
    spectrum(&Model, usize) -> Result<Vec<Directional>, Error>
    steel(&str) -> Result<Shape, Error>
    surface::expand(Model) -> Result<Model, Error>

Arguments and units follow the tables above. The second argument counts modes.
`surface::expand` implements mesh. The CLI reads one JSON model from standard input.
<!-- #endregion api -->

## Worked examples

<!-- #region worked -->
### Tie extension in Node.js

A 3 m tie carries 20 kN in tension. Its extension PL/(EA) is 0.15 mm.

```js
import { solve } from 'aich-fea'
const [tie] = solve({
  nodes: [{xyz:[0,0,0], fixed:Array(6).fill(true)}, {xyz:[3000,0,0]}],
  materials: [{e:200000, g:80000, nu:0.25, density:0}],
  sections: [{a:2000, iy:1e6, iz:1e6, j:2e6}],
  members: [{nodes:[0,1], material:0, section:0}],
  cases: [{name:'pull', nodal:[[1,[20000,0,0,0,0,0]]]}]
})
console.log(tie.displacements[1][0].toFixed(3))
```

```text
0.150
```

### IPE200 axial stress

The [section table](https://github.com/aich-live/aich-fea/blob/main/crates/aich-fea/src/steel.rs)
gives 28.48 cm². Divide 100 kN by the gross area for the average stress in MPa.

```js
import { steel } from 'aich-fea'
const { section } = steel('IPE200')
console.log((100000 / section.a).toFixed(2))
```

```text
35.11
```
<!-- #endregion worked -->

## Validation

<!-- #region validation -->
The [Rust integration suite](https://github.com/aich-live/aich-fea/tree/main/crates/aich-fea/tests)
has 45 tests covering static equilibrium, eigenproblems, shells, generators and unilateral supports.
[Python tests](https://github.com/aich-live/aich-fea/tree/main/crates/aich-fea-py/tests)
compare the compatibility layer with PyNiteFEA 3.2.0.
[WASM tests](https://github.com/aich-live/aich-fea/blob/main/crates/aich-fea-wasm/test.js)
check a pinned native digest and worker reuse.
<!-- #endregion validation -->

## Limits

<!-- #region limits -->
- Use consistent units. Named sections assume mm. Density alone adds no gravity load.
- Restrain rigid body motion. The default beam omits shear deformation and warping.
- Elastic analysis supplies actions and displacements. Check capacity and code compliance separately.
- The [compatibility subset](https://github.com/aich-live/aich-fea/blob/main/docs/compatibility.md)
  covers only selected PyNite operations.
<!-- #endregion limits -->

## Determinism and platforms

CI compares pinned results on Linux x64 and ARM64, macOS and Windows with default and single-thread
execution. WebAssembly runs serially. Use a worker for large models.

## Development

Run `cargo test --release` and repeat with `RAYON_NUM_THREADS=1`.
Install the Python wheel with `python -m pip install ./crates/aich-fea-py`, then run
`python test/examples.py`. For adapter tests install the NumPy extra, PyNiteFEA 3.2.0 and pytest.
Run `python -m pytest crates/aich-fea-py/tests`.

Add the wasm32-unknown-unknown Rust target and install wasm-bindgen-cli 0.2.105.
Run `npm ci`, `npm run build` and `npm test` for WebAssembly and the JavaScript examples.
Use `npm run site:dev` for local documentation or `npm run site:build` for static output.

## License

<!-- #region sources -->
### Sources

MIT OR Apache-2.0. Copyright 2026 aich-live contributors.
The independent implementation follows *Matrix Structural Analysis*, second edition.
See [formulations and attribution](https://github.com/aich-live/aich-fea/blob/main/PROVENANCE.md).
<!-- #endregion sources -->

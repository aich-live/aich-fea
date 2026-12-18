# Binding contracts

Both packages call the same Rust entry points as the CLI. The Python compatibility layer
constructs native cases in combination order and integrates local section forces independently.
PyNiteFEA 3.2.0 is the test reference. The runtime has no dependency on it.

## Named frame subset

Use add_node, add_material, add_section and add_member in dependency order. Use distinct names
and place intermediate joints on the member axis for automatic subdivision.
Coordinates, loads, moduli and section properties must share a consistent system of units.
Member rotation is in degrees about local x. Local y follows projected global Y, or negative
global X for upward vertical members and positive global X for downward members.

- def_support sets six global restraints in DX, DY, DZ, RX, RY, RZ order. def_releases
  uses the same local ordering for the i end then the j end. Restrain unused degrees of freedom.
- def_node_disp(node_name, direction, magnitude, case="Case 1") restrains a coordinate and
  sets its case motion. add_member_self_weight("FY", -1, case="G") applies downward weight
  to existing members when density is weight per volume.
- add_node_load uses FX through MZ. add_member_pt_load and add_member_dist_load take
  local Fx, Fy, Fz or global FX, FY, FZ and physical distances from i. Distributed values
  are forces per length. Point moments accept Mx through Mz or MX through MZ.
  add_load_combo takes a case-to-factor mapping. The default is
  Combo 1 with unit factor on Case 1.
- analyze_linear and analyze_PDelta populate nodes by name with zero-based ID, DX through RZ
  and RxnFX through RxnMZ keyed by combination. The latter performs one geometric update
  and evaluates reactions and sections with the updated axial strain. Native pdelta iterates.
- Members expose L(), global elastic Ke(), axial, shear (Fy, Fz), torque, moment (My, Mz)
  and deflection (dx, dy, dz). At the i end axial is positive in compression. Shears,
  torque and Mz follow the i-end actions and My has the opposite sign. Section distances
  are absolute. Internal jumps use the right limit. Each scalar query has max_ and min_
  variants taking a combination name. Deflection extrema use 100 equally spaced samples.
- For analyze_modal, add_member_self_weight with a dedicated case and define a mass combination
  with self-weight and optional forces in the mass direction.
  Pass num_modes, mass_combo_name and positive gravity.
  Material density here is weight per volume. Frequencies are cycles per time unit.
  Mode shapes appear under Mode 1, Mode 2 and subsequent names. Eigenvector signs can vary.

Member arrays take a direction where applicable, a point count, a combination name and an
optional x_array. The two rows contain positions and values. For example,
`beam.moment_array("Mz", 21, "service")` samples 21 equally spaced stations. A list of tags
in an extrema query returns the governing value and combination name. Use `combo_tags` on
static analyses to select combinations. Both sparse settings use the same native solver.
See [compatibility](compatibility.md) for limits on diagnostics, edits and surface recovery.

## Verification

Use a virtual environment with Python 3.11 or later for the reference package.

```sh
python -m pip install maturin pytest PyNiteFEA==3.2.0
(cd crates/aich-fea-py && maturin develop --release)
python -m pytest -qs crates/aich-fea-py/tests
rustup target add wasm32-unknown-unknown
cargo install wasm-bindgen-cli --locked --version 0.2.105
(cd crates/aich-fea-wasm && npm run build && npm test)
```

The parity suite compares individual components for 24 seeded frames and dedicated fixtures.
It applies relative limits of 1e-9 for linear response and frequencies and 1e-6 for P-Δ.
For section values within 1e-12 of zero and stiffness entries within 1e-10 of zero it checks
absolute error at that scale. Node results and frequencies have no absolute allowance.
The Node digest hashes the serialized single solution before JavaScript number formatting.

The wheel matrix tests each built abi3 wheel. Version tags beginning with v enable release
checks. PyPI requires trusted publishing configured for the workflow and a nonempty
PYPI_PUBLISH_ENABLED secret. npm requires NPM_TOKEN and emits provenance.

## Elastic options

Use `analyze()` or `analyze_PDelta()` with `max_iter` for directional members and supports.
Pass `tension_only=True` or `comp_only=True` to `add_member` or `add_spring(name, i, j, ks)`.
For a seat use `def_support_spring("A", "DY", 1000, "-")`. A member can take
`shear_areas=(Asy, Asz)`. Use `add_steel_section("IPE200")` in millimetres or
`add_steel_section(name, A, Iy, Iz, J, Zy, Zz, material_name)` in consistent units.
Yield stress and plastic moduli have no effect on the elastic calculations.

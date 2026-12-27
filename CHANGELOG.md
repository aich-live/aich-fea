# Changelog

## 0.6.1 (2026-12-27)

- Align npm and Python versions and include the reference and licenses in npm packages.
- Add tested examples and an interactive portal frame. The example measures both column shears
  in the plane of the frame and checks their sum against the applied load.
- Build the WebAssembly module before running the JavaScript tests. Solver behavior is unchanged.

## 0.6.0 (2026-12-20)

- Python packaging change. The dictionary interface now installs without NumPy.
  Install `aich-fea[numpy]` for the PyNite-compatible API and other NumPy-backed adapters.
  Solver behavior is unchanged.

## 0.5.0 (2026-12-19)

- Set `geometric` to false on a frame member to keep it elastic in full and chord-only
  P-Δ analyses. The default is true. Rust struct literals that specify every field
  must add `geometric: true` to retain the previous behavior.

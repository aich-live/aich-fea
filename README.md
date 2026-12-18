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
```

Use `aich_fea::pdelta(&model)` for independent geometric iterations per case and combination.
Set `model.pdelta.tolerance` and `model.pdelta.max_iterations` to control convergence.
Use `aich_fea::modal(&model, n)` for the lowest n mass-normalized modes of the unstressed
structure. The CLI reads n from the optional `modes` field. Use consistent mass and time units.

The library's default `parallel` feature distributes element construction and recovery for
64 or more members. Set `RAYON_NUM_THREADS` to size the pool. Input order determines every
accumulation and error selection. Disable default features on the library for serial execution.

# aich-fea

Deterministic linear static analysis of three-dimensional frames in Rust.

Licensed under either of MIT (LICENSE-MIT) or Apache-2.0 (LICENSE-APACHE) at your option.

## Linear static analysis

Build with `cargo build --release`. Run `target/release/aich-fea-cli < model.json > results.json`
or pass an owned model by reference to `aich_fea::solve`.

See the [model format](docs/model-format.md), [formulation notes](PROVENANCE.md) and
[building timings](docs/benchmarks.md).

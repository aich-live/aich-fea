# Single-case spatial frame timings

The grid has five by five nodes on each level, including a fixed base. Each storey adds
25 columns and 40 beams, with bay dimensions of 4 by 5 and height 3. Every elevated node
carries the same three-component load. Total DOF includes 150 restrained base components.

| Storeys | Total DOF | Release CLI (s) | PyNite 3.2.0 (s) |
| ---: | ---: | ---: | ---: |
| 1 | 300 | 0.0039 | 0.113 |
| 5 | 900 | 0.0102 | 0.214 |
| 10 | 1,650 | 0.0231 | 0.330 |
| 20 | 3,150 | 0.0703 | 0.625 |
| 40 | 6,150 | 0.1023 | 1.567 |
| 80 | 12,150 | 0.1827 | 4.780 |
| 160 | 24,150 | 0.4339 | 18.929 |
| 240 | 36,150 | 0.6351 | 43.384 |
| 332 | 49,950 | 0.8937 | 90.543 |
| 360 | 54,150 | — | 101.461 |
| 400 | 60,150 | — | timeout |

## Method

Linux 6.12.115+, x86-64, 8 logical CPUs, 16,386,408 KiB RAM, glibc 2.41, rustc 1.100.1,
Python 3.13.5. Each cell records one wall-clock observation on a shared host. System load
can affect the results. Numerical worker counts were limited to one.

The CLI interval includes process startup, reading and parsing the model, assembly, factorization,
solution, end and station recovery, JSON serialization and pipe transfer. The reference interval
includes model construction through linear analysis, excluding imports and result extraction.
Both exclude grid generation. The 120-second deadline covers the entire reference child process,
including its startup and imports. The measurements cover each workflow end to end within these boundaries.

From the workspace root with the parity environment active, run the following commands.

```sh
cargo build --release
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python tools/parity/bench.py target/release/aich-fea-cli
python tools/parity/bench.py target/release/aich-fea-cli --extend
```

The extension samples only the reference solver, starting at 360 storeys with increments of 40
until the first timeout. A dash denotes an unmeasured cell.

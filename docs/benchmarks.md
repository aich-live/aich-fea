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

## Second-order, modal and thread scaling

Wall seconds for one release CLI process per cell on the same grid family. The modal run
requests the lowest three frequencies and shapes. Second-order runs use the default settings.
Dashes mark unmeasured runs. All-thread runs use eight workers.

| Total DOF | Linear 1 | Linear 8 | P-Δ 8 | Modal 8 |
| ---: | ---: | ---: | ---: | ---: |
| 300 | 0.0018 | 0.0117 | 0.0153 | 0.0121 |
| 900 | 0.0114 | 0.0147 | 0.0481 | 0.0486 |
| 3,150 | 0.0363 | 0.0295 | 0.1512 | 0.1351 |
| 12,150 | 0.2000 | 0.1766 | — | — |
| 49,950 | 0.5727 | 0.7113 | — | — |
| 199,950 | 2.1169 | 2.2131 | — | — |

Run `python tools/parity/scaling.py target/release/aich-fea-cli` on Linux. These observations
used Linux 6.12.115+, x86-64, eight logical CPUs, 16,386,408 KiB RAM and rustc 1.100.1.
The clock includes JSON input and serialization to a null sink, excluding model generation.
Temporary elapsed-time probes around symbolic construction, numeric factorization and
the complete library solve were active. Single observations include startup and scheduling
noise. The largest grid showed no parallel speedup. Assembly, factorization, back substitution,
ordered sums and JSON serialization remain serial.

At 49,950 DOF with eight workers the original scalar numeric factorization consumed
414 of 642 ms (64%). A node panel now advances up to six columns together, reading
each previous column suffix once per target node while preserving subtraction order.
The same case measured 240 of 569 ms (42%). At 199,950 DOF the panel factorization
took 660 of 1,765 ms on one worker and 677 of 1,813 ms on eight (37% each).

## Linear buckling and response spectra

Run `python tools/parity/dynamics.py target/release/aich-fea-cli` after a release build.
One wall-clock sample per size includes process startup, JSON parsing and output.
The connected 5 × 5 grids use the linear generator with 1, 5, 20, 80 and 332 storeys.
Counts include the fixed base. Both analyses request two modes with eight workers
(`RAYON_NUM_THREADS=8`). The spectrum applies unit acceleration along Z with 5% damping
and computes both combination rules. Model generation is excluded.

| Total DOF | Buckling (s) | Spectrum (s) |
| ---: | ---: | ---: |
| 300 | 0.0115 | 0.0105 |
| 900 | 0.1028 | 0.0419 |
| 3,150 | 0.7602 | 0.1971 |
| 12,150 | 8.6718 | 1.2096 |
| 49,950 | 71.5162 | 5.1326 |

## Retained Krylov spaces

Wall seconds for the same five grids on one eight-CPU allocation. Each cell includes one
release CLI process, input and captured JSON output. Model generation and output inspection
are excluded. The baseline is revision `9db6ade`. The default run leaves the worker count
unset. The single-worker run sets `RAYON_NUM_THREADS=1`. Startup and scheduling affect
these single observations, especially the smallest grid.

| DOF | Workers | Modal old | Modal new | Buckling old | Buckling new | Gain | Spectrum old | Spectrum new |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 300 | 1 | 0.00709 | 0.00488 | 0.00625 | 0.00380 | 1.64× | 0.00651 | 0.00394 |
| 900 | 1 | 0.03051 | 0.01303 | 0.07142 | 0.01519 | 4.70× | 0.02948 | 0.01208 |
| 3,150 | 1 | 0.13071 | 0.05597 | 0.56746 | 0.08064 | 7.04× | 0.13108 | 0.05048 |
| 12,150 | 1 | 0.63583 | 0.24128 | 3.47830 | 0.47834 | 7.27× | 0.53441 | 0.23399 |
| 49,950 | 1 | 3.70809 | 1.51317 | 46.64256 | 3.85300 | 12.11× | 3.08366 | 1.13085 |
| 300 | default | 0.00754 | 0.00528 | 0.00659 | 0.00405 | 1.63× | 0.00776 | 0.00431 |
| 900 | default | 0.03133 | 0.01351 | 0.07122 | 0.01352 | 5.27× | 0.02922 | 0.01136 |
| 3,150 | default | 0.12921 | 0.05706 | 0.57430 | 0.08056 | 7.13× | 0.13105 | 0.05041 |
| 12,150 | default | 0.61099 | 0.24132 | 3.44410 | 0.48048 | 7.17× | 0.53397 | 0.22465 |
| 49,950 | default | 3.76708 | 1.44603 | 43.37334 | 3.68476 | 11.77× | 2.89627 | 1.21669 |

Use the frames from `tools/parity/dynamics.py` with two modes for buckling and spectrum.
Run modal with three modes for timing and separately with two to check the spectrum inputs.
Across both worker settings the largest relative differences were 3.08e−14 for buckling
factors and 2.11e−14 for squared modal frequencies. Within each revision, the first 64 bits
of the SHA-256 output digest agreed across worker counts for all 20 cases.

## Building surfaces

Run `python tools/parity/building_surfaces.py` with the release wheel and the 3.2.0 reference.
Each entry is one observation in seconds. Build includes helper generation. Solve includes
result recovery. An explicit unit service combination excludes auxiliary stiffness cases.

| Model | Analysis | Facade build | Solve | Reference build | Solve | Relative difference |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Six storeys | linear | 0.00136 | 0.00645 | 0.00868 | 0.17704 | 0.0303% |
| 60 × 60 mat | linear | 0.02746 | 0.22803 | 0.96879 | 5.75135 | 2.9965% |
| 40 × 40 mat | contact | 0.01231 | 0.43365 | 0.19124 | 13.60255 | 2.8042% |

The 3-wide wall has 3-high storeys, half-unit quads, one beam per floor and a column line
4 units beyond the wall edge. Unit floor shears give roof centre drift 0.000372414 versus
0.000372301. The mats use unit cells, thickness 0.5, subgrade modulus 10000 and a unit load
at the centre joint. `analyze_linear` treats the compression-only soil springs as two-way in
both libraries; `analyze` iterates contact, and both libraries reach the same set of lifted
joints. The settlement difference is concentrated under the point load, where the two plate
formulations differ: on a 30 × 30 mat it is 3.00% at the loaded joint, 0.95% one cell away
and 0.24% five cells away, and the reaction sums agree within 0.11%.

Independent checks in `test_building_surfaces.py` give relative errors of 0.1591% for
cantilever drift including shear, 0.1128% for centre settlement of a long foundation strip,
and 0.0535% for radial expansion of a 96-facet pressurized ring.

## Named interface measurements

Run `python tools/parity/facade_bench.py` against the release wheel. The frame grid above
uses the dictionary solver and the named interface on identical input. The native interval
includes dictionary serialization and response decoding. Named solve also includes case
preparation and result storage. Input generation is excluded. One observation per size in
seconds on arm64 with Python 3.12. These intervals differ from the CLI timings above.

| Storeys | Native dictionary | Named build | Named solve |
| ---: | ---: | ---: | ---: |
| 1 | 0.00135 | 0.00071 | 0.00218 |
| 5 | 0.00613 | 0.00219 | 0.00714 |
| 10 | 0.01005 | 0.00427 | 0.01355 |
| 20 | 0.01674 | 0.01228 | 0.02359 |
| 40 | 0.04105 | 0.01317 | 0.06916 |
| 80 | 0.06816 | 0.03868 | 0.11810 |
| 160 | 0.14981 | 0.11152 | 0.27071 |
| 240 | 0.21550 | 0.17863 | 0.41333 |
| 332 | 0.29442 | 0.34247 | 0.58228 |

Simply supported square plates with unit pressure and a uniform grid follow.

| Cells per side | Named build | Named solve |
| ---: | ---: | ---: |
| 12 | 0.00147 | 0.00335 |
| 40 | 0.00516 | 0.04842 |
| 100 | 0.03266 | 0.62884 |

Repeating `tools/parity/building_surfaces.py` in this environment gave the following
observations. The three displacement comparisons retained the relative errors above.

| Model | Named build | Named solve | Reference build | Reference solve |
| --- | ---: | ---: | ---: | ---: |
| Six storeys | 0.00161 | 0.00589 | 0.00635 | 0.25941 |
| 60 × 60 mat | 0.02710 | 0.19560 | 0.86440 | 5.88615 |
| 40 × 40 mat | 0.01900 | 0.38991 | 0.14041 | 10.58198 |

In the separate paired run of `tools/parity/surfaces.py`, the 12 × 12 slab on columns took
0.00442 s to solve versus 0.11231 s with the reference, with 5.745% displacement difference.
The 100 × 100 plate took 0.62221 s versus 47.62201 s, with 0.756% displacement difference.

## Chord-only sway

The single-storey check uses Example 1 (LRFD) in AISC,
*Design for Stability using the 2010 AISC Specification*, p. 42, slides 83–84.
An equivalent cantilever has stiffness 195 kip / 0.703 in and height 162 in.
Apply 5,250 kip divided by the example's 0.85 factor as equivalent gravity.
With θ = 5,250 × 0.703 / (0.85 × 195 × 162), B2 = 1/(1−θ) = 1.159354.
The expected sway is 0.815026 in. This uses the unrounded story stiffness.

Run `RAYON_NUM_THREADS=1 python crates/aich-fea-py/tests/test_chord.py` with the
release extension installed. Both intervals include Python conversion and result
recovery, excluding model generation. The independent iteration starts with a linear
solve and updates equal and opposite transverse forces from the previous solution's
axial shortening and relative translations. Stop at a relative change below 1e−9.
Error is the maximum component difference divided by the maximum absolute reference
component. The test also checks both horizontal translations at every elevated node.

| Storeys | Load multiplier | Chord (s) | Iterative (s) | Linear solves | Relative error |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 0.02049 | 0.03894 | 4 | 2.91e−13 |
| 5 | 1 | 0.07382 | 0.16628 | 5 | 1.91e−12 |
| 20 | 1 | 0.22223 | 0.51008 | 7 | 4.73e−12 |
| 80 | 1 | 1.44133 | 6.47858 | 17 | 3.89e−10 |
| 332 | 2.18613e−4 | 3.52980 | 7.06633 | 5 | 5.54e−11 |
| 1,332 | 3.38515e−6 | 15.59652 | 29.42855 | 5 | 9.96e−9 |

One wall-clock observation per method on a shared Linux host. At the original loads,
the 332- and 1,332-storey linear scaling grids report buckling on the first geometric
update. For timing these two grids, multiply all nodal loads by (20/storeys)³ in both
methods, preserving the geometry, stiffness and ratio of lateral to vertical loads.

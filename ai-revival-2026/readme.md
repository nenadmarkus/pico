# pico — 2026 AI Revival Experiments

A systematic pure-C11 modernization of the 2013 **pico** face detector (arXiv:1305.4537) carried out in an interactive human + AI session—strictly zero SIMD/assembly, zero external runtime dependencies, zero hot-loop heap allocations, and **100% compatible with the 2013 `picornt.h` ABI and v3 binary cascade format**.

## Process & Experiment Links

1. **Architecture & Paper Baseline** — Audited `picornt.c`, `picolrn.c`, and `facefinder` (468 depth-6 trees, 24 stages), built zero-OpenCV Caltech and UMass FDDB harnesses, and reproduced the 2013 paper's FDDB curves.
   → [`docs/architecture.md`](docs/architecture.md) · [`docs/baseline.md`](docs/baseline.md)
2. **Pure-C Runtime Speedups (`v1`–`v10`, `v12`)** — Iterated through per-scale flat pixel offsets, branchless compaction, Tree-0 64-bit pass mask, two-tier L1 pooling, compact 8-wide ILP, intra-stage soft-cascade exits, and lazy 2×/4× stack box pyramids (**7.71×** bit-exact / **8.54×** approximate on FDDB; **6.65×–7.22×** on 640×480).
   → [`docs/speed_experiments.md`](docs/speed_experiments.md)
3. **FDDB Accuracy & Clustering (`v11`–`v12`)** — Replaced transitive DFS clustering with greedy peak-centered (`IoU>0.30`), `q`-weighted averaging and nested-box decay (`IoMin>0.75`), plus optional zero-copy horizontal flip (**+8.1% @ 25 FP / +3.7% @ 50 FP** single-view on full FDDB).
   → [`docs/accuracy_experiments.md`](docs/accuracy_experiments.md)
4. **Distillation & Cross-CPU Verification** — Distilled three drop-in `core/` runtimes and verified both speedups and cross-ISA bit-exactness across **Apple Silicon (`aarch64`)**, **AMD Ryzen 9 5900X (`x86_64`)**, and **Intel N97 (`x86_64`)**.
   → [`docs/core_comparison.md`](docs/core_comparison.md)
5. **Existing Cascade Recalibration** — Calibrated per-tree soft-cascade thresholds, intra-stage tree order, per-tree scalar weights, free leaf weights, and late-tree pruning on `caltech_train_5592` (blind FDDB test: up to **10.97×** vs 2013, **9,900 FPS** on 640×480).
   → [`docs/cascade_recalibration.md`](docs/cascade_recalibration.md)
6. **Modernized Fast Trainer & In-the-Wild Training** — Rewrote `picolrn` ([`trainer/picolrn_fast.c`](trainer/picolrn_fast.c), **13.64×** faster), ablated LogitBoost / shrinkage / L2 leaf smoothing / zero-RAM horizontal flip / soft calibration (+8.2% FDDB `D@400` on Caltech alone), and trained on `Caltech + WIDER_train` (**75.67% Disc@400 / 50.93% Cont@400 / 78.07% Disc@1000** single-view on blind FDDB).
   → [`docs/training_experiments.md`](docs/training_experiments.md)

## Subfolder Structure

- [`core/`](core/) — Production-ready drop-in runtimes sharing the exact 2013 [`picornt.h`](core/picornt.h) ABI (baseline reference is [`../rnt/picornt.c`](../rnt/picornt.c)):
  - [`picornt.c`](core/picornt.c) — Recommended default (fast + accurate; optional `-DPICO_FLIP_ENSEMBLE=1`).
  - [`picornt_exact.c`](core/picornt_exact.c) — 100% bit-exact pure-C11 speedup (`0.000000` max diff vs [`../rnt/picornt.c`](../rnt/picornt.c)).
- [`trainer/`](trainer/) — Recommended fast OpenMP trainer ([`picolrn_fast.c`](trainer/picolrn_fast.c)) and dataset helpers ([`make_rid.c`](trainer/make_rid.c), [`make_phase3_manifest.py`](trainer/make_phase3_manifest.py)).
- [`exp/`](exp/) — Preserved step-by-step experimental prototypes (`picornt_v1_precomp.c`–`picornt_v12_multiview.c`) and cascade recalibration tools (`recalib_collect.c`, `recalib_fit.c`).
- [`bench/`](bench/) — C11 Caltech & UMass FDDB evaluation harnesses (`bench_pico.c`, `bench_fddb.c`), deterministic dataset splits (`splits/`), and all raw verification logs (`results/`).
- [`tools/`](tools/) — Bit-exact detection diff checker (`compare_dets.py`) and split generator (`make_splits.py`).
- [`docs/`](docs/) — Detailed write-ups, ablation tables, and cross-CPU comparisons for each phase.

> **Note on cascade binaries:** Newly trained and recalibrated `.bin` cascades are intentionally omitted here and will be added separately once Git LFS is configured. All code works directly with the existing [`../rnt/cascades/facefinder`](../rnt/cascades/facefinder) binary.

## Quick Build

```sh
make all                                   # Builds bench_pico, bench_fddb (core/picornt.c), and picolrn_fast
make bench bench-fddb PICO_SRC=core/picornt_exact.c
```

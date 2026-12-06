# Documentation & Research Archive

This directory contains the architecture specification, interactive benchmark charts, and detailed experiment reports from the 2026 `pico` revival.

## Core References
- **[`benchmarks.html`](benchmarks.html)** — Self-contained interactive explorer of **FDDB** (Discrete & Continuous ROC) and **WIDER FACE `val`** (Easy / Medium / Hard PR) curves alongside official archived reference baselines. Regenerate via `make html` (`bench/build_benchmarks_html.py`).
- **[`architecture.md`](architecture.md)** — Unified v6 `int16` + `tau` binary format specification, pure-C11 runtime architecture, and exact training/refitting recipe for `core/facefinder`.

## Experiment Reports (`docs/experiments/`)

### 1. Speed & Runtime Engineering
- [`baseline.md`](experiments/baseline.md) — Original 2013 `pico` v3 baseline measurements (Caltech & FDDB).
- [`speed_experiments.md`](experiments/speed_experiments.md) — Pure-C runtime speedups (precomputed offsets, 2-tier rejection, image pyramid, 8-wide ILP).
- [`simd_experiments.md`](experiments/simd_experiments.md) — Guarded NEON (`aarch64`) & AVX2 (`x86_64`) runtime and trainer acceleration.
- [`core_comparison.md`](experiments/core_comparison.md) — Trade-off comparison across pure-C, exact, and SIMD runtime variants.
- [`exp22_fixed_point.md`](experiments/exp22_fixed_point.md) — `int16` (Q12) and `int8` fixed-point leaf LUT quantization (`0` hot-loop FP ops).

### 2. Pure-Tree Accuracy & Training
- [`training_experiments.md`](experiments/training_experiments.md) — Training pipeline, WIDER FACE alignment, and early-stage cascade design.
- [`accuracy_experiments.md`](experiments/accuracy_experiments.md) — Post-processing, clustering, and score calibration ablations.
- [`cascade_recalibration.md`](experiments/cascade_recalibration.md) — Soft-cascade per-tree threshold recalibration.
- [`exp13_adaptive_refit.md`](experiments/exp13_adaptive_refit.md) — Adaptive early stages & iterative L-BFGS hard-negative refitting (`tools/picorefit.c`).
- [`exp15_curriculum_profile.md`](experiments/exp15_curriculum_profile.md) — Curriculum training, WIDER native-res tiling, and profile refitting.
- [`multiview_experiments.md`](experiments/multiview_experiments.md) — Frontal + mirrored profile multi-view cascades.
- [`exp18_deeper_trees.md`](experiments/exp18_deeper_trees.md) — Depth-7 (`128`-leaf) vs depth-6 tree capacity study.
- [`exp21_thresholded.md`](experiments/exp21_thresholded.md) — Thresholded pixel comparisons (`I(p1) - I(p2) <= tau`), contrast-jitter augmentation, and unified v6 promotion.
- [`bbox_regression_experiments.md`](experiments/bbox_regression_experiments.md) — Standalone post-detection bounding-box/ellipse regression (`tools/picoreg.h`).

### 3. Distillation & Optional Stage-2 Micro-CNN
- [`exp19_distillation.md`](experiments/exp19_distillation.md) — Offline Teacher-CNN → tree soft-target & hard-negative purification distillation.
- [`exp110_vec_distill.md`](experiments/exp110_vec_distill.md) — 16-D penultimate feature-vector distillation (Mode A & Mode B MLP readout).
- [`exp41_micro_cnn.md`](experiments/exp41_micro_cnn.md) — Hybrid `pico` Stage-1 proposals + INT8 Stage-2 Micro-CNN (`tools/cnn/`), SIMD acceleration, Exp 4.4 RGB/WBF/tilt ablations, and official WIDER FACE `val` benchmarks.

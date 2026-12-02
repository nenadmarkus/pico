# Pico Architecture & Audit Notes

Reference: Nenad Markuš et al., *Object Detection with Pixel Intensity Comparisons Organized in Decision Trees* ([arXiv:1305.4537](https://arxiv.org/abs/1305.4537)), upstream [`nenadmarkus/pico`](https://github.com/nenadmarkus/pico).

## Core Design (`core/picornt.c`, `core/picornt.h`)
- **Zero dependencies, ~370 LOC C:** No integral images, no image pyramid, no preprocessing.
- **Sliding-window cascade:** `find_objects` scans square windows `s` from `minsize` to `maxsize` (`s *= scalefactor`), stepping `dr = dc = max(stridefactor * s, 1.0f)`.
- **Decision tree cascade (`run_cascade` / `run_rotated_cascade`):**
  - Each tree has depth `D` (`tdepth = 6` in `facefinder`), using binary pixel intensity comparisons `I(r1, c1) <= I(r2, c2)` at relative coordinates encoded as `int8_t` in `[-128, 127]` (scaled by `s / 256`).
  - Leaf values (`float lut[2^D]`) accumulate into confidence `*o` (GentleBoost soft cascade).
  - After each tree `i`, if `*o <= thr[i]` the window is rejected immediately. Non-stage-ending trees store `-15.0f` as a sentinel threshold.
- **Clustering (`cluster_detections`):** Builds an overlap graph (IoU > 0.3), finds connected components via DFS, averages `(r, c, s)`, and sums confidences `q`.
- **Temporal smoothing (`update_memory`):** Circular buffer of recent frame detections for video streams.

## Cascade Binary Layout (`bench/cascades/facefinder`)
- Total size: `239,632` bytes (`16 + 468 * 512`).
- Header (16 bytes): `int32 version (3)`, `int8 bbox[4]`, `int32 tdepth (6)`, `int32 ntrees (468)`.
- Per tree (512 bytes for `tdepth = 6`):
  - `63 * 4` `int8_t` node test coordinates `(r1, c1, r2, c2)` = 252 bytes (`1`-indexed via `tcodes = ptree - 4`).
  - `64` `float` leaf outputs (`lut`) = 256 bytes.
  - `1` `float` stage rejection threshold (`thr`) = 4 bytes.

## Dataset & Evaluation Note
- `datasets/caltechfaces` (7,092 images, 10,524 faces): useful for fast speed/regression checks and training experiments, **but** the shipped `facefinder` cascade may have included Caltech WebFaces in its training mix, so Caltech accuracy alone should not be treated as strictly unseen.
- `datasets/fddb` (FDDB: 2,845 images, 5,171 faces, elliptical ground truth): primary unbiased accuracy benchmark matching Figures 4 & 5 of the arXiv paper (official UMass discrete & continuous ROC protocol via `bench/bench_fddb.c`).

## Promising Speed & Accuracy Directions (for `exp/`)
Current constraints: pure portable C first (no NEON/assembly yet); focus on speed, accuracy, and minimal novelty rather than defensive/safety hardening.

### Speed (portable C, bit-exact or near-exact)
- **Precomputed scale-step pixel offsets:** For a fixed scale `s` (and `ldim`), every tree node's `(dr1*ldim + dc1, dr2*ldim + dc2)` is constant across the entire `(r, c)` grid! Precomputing flat `int32_t` byte offsets for the early rejection trees (e.g. trees 0..15, where >99% of windows die) eliminates 4 multiplies + 4 divides + 2 `ldim` multiplies per node.
- **Hoisting bounds checks & stage thresholds:** Checking window bounds once per scale (clamping loop bounds) removes per-window branch checks; skipping `-15.0f` sentinel threshold comparisons on non-stage-ending trees reduces branches.
- **Unrolled depth-6 traversal & early-stage fast path:** Specialize `tdepth == 6` with an unrolled branchless bit-index update and compact hot-stage structs.
- **Cache-friendly cascade layout:** Separate the first few hot trees (or pack node offsets for the current scale into a tiny L1-resident scratch buffer).

### Accuracy & Minimal Novelty
- **Clustering / NMS improvements:** Connected-components averaging can merge adjacent faces in crowds or dilute tight detections with weak outliers. Confidence-weighted averaging, Soft-NMS, or better IoU thresholds may improve FDDB discrete/continuous ROC.
- **Coarse-to-fine / multi-scale refinement:** Refining `(r, c, s)` around high-confidence peaks or testing finer scale/position steps only around surviving candidates.
- **Box-to-ellipse / aspect calibration:** Calibrating output geometry or multi-angle fusion for FDDB localization (continuous ROC).
- **Cascade tuning / retraining (`tools/picolrn.c`):** Stage threshold calibration or retraining on `caltech_train_5592` evaluated unbiasedly on FDDB.

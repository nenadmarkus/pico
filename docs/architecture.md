# Pico Architecture & Design Notes (2026 v6 Production Core)

Reference: Nenad Markuš et al., *Object Detection with Pixel Intensity Comparisons Organized in Decision Trees* ([arXiv:1305.4537](https://arxiv.org/abs/1305.4537)), upstream [`nenadmarkus/pico`](https://github.com/nenadmarkus/pico).

## Production Core (`core/`)
- **`core/picornt.h` / `core/picornt.c` (~745 LOC pure C11, zero deps, zero heap, zero SIMD):**
  - Preserves the exact 3-function upstream ABI: `find_objects`, `cluster_detections`, `update_memory`.
  - **Unified v6 `int16` format:** Every depth-6 decision tree stores 63 pixel-pair offsets (`tcodes`), 64 per-node thresholds `int8_t tau[64]` (`I(p1) - I(p2) <= tau[idx]`), 64 quantized `int16_t` leaves (`Q12`, `scale = 4096`), and an `int32_t` threshold (`448 B/tree`, `209.7 KB` for 468 trees, `-12.5%` smaller than 2013 v3).
  - **64-bit packed traversal:** Per scale, each tree's `(o0:28 | o1:28 | tau:8)` is precomputed into a 64-entry `uint64_t` scratch table (signed 28-bit offsets cover `±134M` pixels / `>100 MP` images) for single-load L1 node evaluation with 8-wide ILP.
  - **Pure-integer hot loop (`0` FP instructions):** Cumulative window scores and threshold comparisons run strictly in `int32_t` inside `apply_precomp_tree_q16`, converting to `float` only once per emitted detection.
  - **Lazy 2×/4× stack box pyramid:** Automatically downsamples for large windows (`s >= 96` → 2×, `s >= 192` → 4×) using fixed stack buffers (`160 KB` total, zero `malloc`), accelerating large-scale detection while keeping small faces at native resolution.
  - **Soft-cascade early exits (`PICO_SOFT_BIAS = 0.0f`):** Fills `V6_SENTINEL` (`-(1<<30)`) internal nodes in ported legacy cascades (`core/facefinder_2013`) with their stage threshold while leaving per-tree calibrated thresholds in newly trained cascades (`core/facefinder`) untouched.
  - **Peak-centered q-weighted + IoMin clustering (`cluster_detections`):** Replaces connected-components DFS averaging with descending-confidence peak seeding (`IoU > 0.30`) and nested-box suppression (`IoMin > 0.75`, `0.20×` score decay), boosting FDDB low-FP accuracy (`+8.1%` D@25 on `facefinder_2013`).
- **`core/picolrn.c` (C11 + OpenMP + guarded NEON/AVX2, scalar fallback via `-DPICO_NO_SIMD=1`):**
  - Fast sample-outer, feature-inner OpenMP split search with 512 B `diff_bin` exact multi-`tau` histograms, zero-RAM contrast-jitter augmentation (`--contrast-aug 1`), hybrid AdaBoost front-gate + adaptive early stages + LogitBoost late stages, symmetric pixel-pair proposals, zero-RAM horizontal flip (`--hflip 1`), reservoir hard-negative scan mining, post soft-cascade calibration, and direct v6 `int16` binary output.
- **Shipped Cascades:**
  - `core/facefinder` (`209.7 KB`): Contrast-robust frontal `tau` cascade (`rf_p8_tau_gentle_cj_tl_v6_q16`, `80.10%` FDDB D@1000, `71.71%` D@25, `5.24 s` PureC FDDB).
  - `core/facefinder_2013` (`209.7 KB`): Lossless v6 `int16` port of the original 2013 `facefinder` (`tau=0`, `72.29%` D@400 / `74.38%` D@1000, `3.80 s` PureC FDDB).

## Optional Tools (`tools/`)
- **`tools/pico_detect.c`:** Minimal end-to-end CLI supporting pure `core/` detection, optional `picoreg.h` box/ellipse refinement, and optional Stage-2 Micro-CNN rescoring.
- **`tools/picorefit.c`:** Multi-round full-dataset hard-negative mining + parallel L2-regularized L-BFGS (`--mode tree` / `--mode leaf`) reading and writing v6 `int16` directly (with `--contrast-aug 1`).
- **`tools/picoreg.h`, `tools/picoreg_train.c`, `tools/facefinder.reg` (`101.8 KB`):** Optional zero-dep post-detection cascaded tree regressor refining square detections into tight rectangles or FDDB equal-area ellipses (`+9.0%` Continuous@400 at `~0.007 ms/img`).
- **`tools/cnn/`:** Optional zero-dependency C11 INT8/FP32 Micro-CNN Stage-2 rescorer & box refiner (`picocnn.h`, `picopipe.h`, `micro32_s.pcnn`, `microv2_s.pcnn`, and exporter) with scalar fallback + guarded NEON/AVX2/WASM-SIMD128 kernels.
- **`tools/pico_v3_to_v6.py`:** Lossless converter from legacy 2013 v3 (or experimental v5) cascades to v6 `int16`.

## Samples (`samples/`)
- **`samples/wasm/`:** Standalone zero-import WebAssembly builds (`pico_core.wasm` `18 KB` and `pico_cnn.wasm` `59 KB` SIMD128) and a live webcam demo (`index.html`).
- **`samples/python/`:** Minimal OpenCV webcam demo (`demo.py`) calling `core/picornt.c` via `ctypes` by default, with an optional `--cnn` switch (`pico_cnn_py.c`).

## Historical Baseline (`bench/`)
- `bench/picornt_2013.c` + `bench/cascades/facefinder`: Exact unmodified 2013 upstream C runtime (`369 LOC`) and v3 binary (`239.6 KB`, `16 + 468 × 512` bytes) retained for reproducible baseline comparison.

## Evaluation Protocol (`bench/`)
- **`datasets/fddb`** (`2,845` images, `5,171` elliptical GT faces): Primary strictly blind accuracy benchmark via official UMass pixel-grid IoU + Hungarian matching (`bench/bench_fddb.c`).
- **`datasets/widerface`** (`3,226` `val` images, `39,708` faces): Official Easy / Medium / Hard AP evaluation (`bench/eval_wider_val.c`, `bench/parse_wider_mat.py`).
- **`datasets/caltechfaces`** (`bench/splits/caltech_test_1000.txt`): Held-out 1,000-image accuracy & low-contrast stress test (`bench/bench_pico.c`), disjoint from `caltech_train_5592.txt`.

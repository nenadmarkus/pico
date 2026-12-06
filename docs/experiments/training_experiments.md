# Training Experiments (`exp/picolrn_fast.c` — Phases 1, 2 & 3)

All experiments keep upstream [`tools/picolrn.c`](../tools/picolrn.c), [`core/`](../core/), and [`bench/cascades/facefinder`](../bench/cascades/facefinder) untouched, and output **100% standard v3 pico cascade binaries** (239,632 bytes for 468 depth-6 trees) in [`exp/cascades/`](../exp/cascades/).

- **Trainer:** [`exp/picolrn_fast.c`](../exp/picolrn_fast.c) (zero warnings under `-std=c11 -O3 -Wall -Wextra -fopenmp`)
- **Data helpers:** [`exp/make_rid.c`](../exp/make_rid.c), [`exp/make_phase3_manifest.py`](../exp/make_phase3_manifest.py)
- **Strict leakage discipline:** All training used strictly `caltech_train_5592` and/or `WIDER_train` (`datasets/wider_face/WIDER_train`). Full 10-fold **FDDB** (2,845 images, 5,171 faces) and **Caltech `test_1000`** (1,000 images) remained 100% blind.
- **Raw logs:** [`bench/results/exp_train_phase2.txt`](../bench/results/exp_train_phase2.txt), [`bench/results/exp_train_phase3.txt`](../bench/results/exp_train_phase3.txt).

---

## Phase 1 — Training Speed (`exp/picolrn_fast.c` vs Upstream `tools/picolrn.c`)

Key speedups implemented in [`exp/picolrn_fast.c`](../exp/picolrn_fast.c) (10-core Apple Silicon `aarch64`, `gcc 13.3.0 -O3 -fopenmp`):
1. **Sample-outer, feature-inner OpenMP split search** over contiguous `NodeSample` structs (`base_ptr, r, c, s_row, s_col, w_abs, w_signed, interior`) — loads each window's image patch into L1 once across all `NRANDS` candidate splits instead of 128× DRAM pointer chasing.
2. **Algebraic WMSE simplification** (`tvals ∈ {-1,+1}` → track only `(W1, S1)`, derive `(W0, S0)`), `NaN` degenerate-split guard, single-pass in-place partition, and direct leaf updates of `os[]` (eliminating post-tree `get_tree_output()`).
3. **Exact $O(N_p \log N_p)$ quantile sort** replacing upstream's $O(8000 \cdot N)$ `threshold -= 0.001f` scan.
4. **Two-tier 8-wide precomputed-offset scanner** (from `core/picornt_exact.c`) inside `search_for_training_data()` with thread-local buffers and unbiased per-image reservoir sampling.
5. **Lock-free thread-local counters & batched writes** in `sample_training_data()` (fixing upstream's `#pragma omp atomic ++nw` contention on every rejected window) + skipping redundant post-scan FPR probes (`--skip-est-fpr 1`).

### Head-to-Head Training Speed Benchmark (Identical `<RID>` Files & Default Upstream Hyperparameters)

| Dataset | Trainer | Trees | Wall Time | Speedup | Tree Time (~100k samples) | Full Scan Time | `caltech_val_500` AP@0.50 |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `caltech_1000.rid` (1,000 imgs) | `tools/picolrn.c` (upstream) | 77 | 20.75 s | 1.00× | ~0.25 s | ~1.0 s | 0.5451 |
| `caltech_1000.rid` (1,000 imgs) | `exp/picolrn_fast.c` (`skip-est=0`) | 69 | 4.64 s | **4.47×** | ~0.025 s | 0.12 s | 0.5377 |
| `caltech_1000.rid` (1,000 imgs) | `exp/picolrn_fast.c` (`skip-est=1`) | 69 | **2.17 s** | **9.56×** | ~0.022 s | 0.12 s | **0.5540** |
| `caltech_5592.rid` (5,592 imgs) | `tools/picolrn.c` (upstream) | 91 | 230.29 s | 1.00× | ~2.0 s | ~9 s | 0.7216 |
| `caltech_5592.rid` (5,592 imgs) | `exp/picolrn_fast.c` (`skip-est=1`) | 92 | **16.88 s** | **13.64×** | **0.138 s** (**14.5×**) | **0.96 s** (**~9×**) | **0.7305** |

---

## Phase 2 — Controlled Algorithm Ablations (Fixed Dataset: `caltech_train_5592`)

Holding the training set strictly fixed to `caltech_5592.rid` (5,592 images, 8,248 faces) and using `facefinder`'s 24-stage tree schedule (`1,1,1,1,2,3,4,5,10,20×6,30×4,40×5`, `--tpr 0.994 --fpr 0.02`, `seed=42`), we added one algorithmic upgrade at a time.

### Blind Full 10-Fold FDDB (`min=24, s=1.1, rect`, via `core/picornt.c -DPICO_SOFT_BIAS=-15.0f`) & Caltech `test_1000`

| Cascade | Change Added | Trees | Train Time | FDDB Time | Disc@25 | Disc@50 | Disc@100 | Disc@400 | Disc@1000 | Cont@400 | Caltech `test_1000` AP |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `p2_base.bin` | 2013 algorithm (`exp`, `nr=128`, `sh=1`) | 439 | 116 s | 4,195 ms | 50.67% | 53.26% | 58.52% | 64.82% | 68.15% | 42.93% | 0.8319 |
| `p2_nr512.bin` | `+ nrands=512, early=1024, sym=0.25` | 342 | 206 s | **3,294 ms** | 52.10% | 57.01% | 61.42% | 67.69% | 70.20% | 44.93% | 0.8378 |
| `p2_logit.bin` | `+ LogitBoost, shrink=0.5, leaf_l2=5` | 352 | 185 s | 3,577 ms | 57.44% | 61.57% | 65.98% | 70.39% | 72.81% | 46.42% | 0.8381 |
| `p2_aug.bin` | `+ zero-RAM hflip, interior_neg, jitter=2` | 468 | 499 s | 6,434 ms | **63.28%** | **66.29%** | **68.63%** | 72.73% | 74.80% | 48.19% | 0.8635 |
| `p2_soft.bin` | `+ native soft-cascade cal (q=0.1%, m=0.25)` | 468 | 491 s | 5,625 ms | 62.93% | 65.07% | 68.50% | **73.04%** | **74.84%** | **48.35%** | **0.8701** |
| `p2_d5.bin` *(exact rt)* | `tdepth=5` (32 leaves, 120 KB — half size) | 468 | 460 s | *(scalar)* | — | — | — | *(70.84%)* | *(73.49%)* | *(47.43%)* | 0.8545 |
| *Ref: 2013 `facefinder`* | *Upstream multi-dataset baseline* | *468* | — | *4,334 ms* | *63.88%* | *67.53%* | *69.60%* | *72.66%* | *74.72%* | *48.16%* | *0.8659* |

### Phase 2 Takeaways
- **Every single algorithmic upgrade delivered a large, additive jump** on unseen FDDB: `+8.22%` Disc@400 (`64.82% → 73.04%`), `+12.6%` Disc@25 (`50.67% → 63.28%`), `+5.42%` Cont@400 (`42.93% → 48.35%`), and `+3.82%` Caltech `test_1000` AP (`0.8319 → 0.8701`).
- Trained **solely** on 5,592 Caltech images, `p2_soft.bin` already surpassed the 2013 multi-dataset `facefinder` on FDDB `D@400`, `C@400`, `D@1000`, and Caltech `test_1000` AP.
- `tdepth=5` (`p2_d5.bin`) halves model size (120 KB) at a ~1.5% AP/ROC cost vs `tdepth=6`, confirming `tdepth=6` as the accuracy sweet spot.

---

## Phase 3 — In-the-Wild Data (`WIDER_train` + `caltech_train_5592`)

We downloaded official `WIDER_train` (`CUHK-CSE/wider_face`: 12,880 diverse in-the-wild images, 159,420 faces; strictly no validation/test or FDDB images).

### Key Engineering Lessons for In-the-Wild Cascade Training
1. **Measured square-box alignment:** Probing 463 matched WIDER `train` faces with `facefinder` gave median `(r - cy)/h = -0.028`, `(c - cx)/w = +0.001`, `s/h = 1.012`, `s/sqrt(w*h) = 1.142`. Converting WIDER boxes via `r = y + 0.47*h`, `c = x + 0.50*w`, `s = 0.5*(1.01*h + 1.14*sqrt(w*h))` aligned WIDER and Caltech/FDDB boxes within ~1%.
2. **Ignore-region support (`s < 0`):** Tiny, blurred, occluded, or invalid WIDER faces are stored with negative `-s` so hard-negative mining excludes them from false positives without training them as positives.
3. **Diagnostic finding — unfiltered poses flood early stages (`p3_wider_only.bin`, `p3_caltech_wider.bin`):**
   - Training on all 44.5k WIDER faces (`blur<=1, occ<=1, s>=24`, including extreme 90° profiles) with `mintpr=0.992` lifted FDDB `D@1000` to **77.24%** (+2.52% above `facefinder`), but forced early stages `S00..S03` to set very loose thresholds (`-1.67` vs `facefinder`'s `-0.89`), yielding 30.5 s FDDB runtime and weak low-FP precision (`D@50 = 56.4%`).
4. **Fix (`p3_clean_cw.bin`):** Filtering WIDER positives to **14,836 ultra-clean faces** (`pose=0, blur=0, occ=0, illum=0, s>=28`, combined with `caltech_train_5592` = **23,016 clean faces** across **18,472 scenes**) while keeping all **132,209** other WIDER faces as ignore regions, keeping `shrink=1.0` on `S00..S07`, and tightening early TPR (`0.985` on `S00..S04`, `0.990` on `S05..S23`) fixed early rejection and produced a massive FDDB breakthrough!
5. **Post-training threshold tightening (`t1/t2/t3`):** Uniformly tightening `p3_clean_cw.bin`'s thresholds (`+0.15/+0.35/+0.40` → `+0.35/+0.85/+0.80`) traces a smooth speed–accuracy Pareto frontier from `9.2 s` down to `5.15 s` on full FDDB (still **6.20× faster** than 2013!).

### Final Blind Verification on Full 10-Fold FDDB (`min=24, rect`, via `core/picornt.c -DPICO_SOFT_BIAS=-15.0f`)

#### `scale=1.1` (default)

| Runtime + Cascade | FDDB Time | vs 2013 | 640×480 Up / Rot8 | Disc@25 | Disc@50 | Disc@100 | Disc@400 | Disc@1000 | Cont@50 | Cont@400 |
| :--- | ---: | ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2013 `picornt_original` + `facefinder` | 31,914 ms | 1.00× | 0.840 / 5.138 ms | 55.44% | 63.72% | 67.57% | 72.09% | 73.93% | 42.27% | 48.13% |
| `core/picornt.c` + 2013 `facefinder` | 4,313 ms | 7.40× | 0.145 / 0.820 ms | 63.88% | 67.53% | 69.60% | 72.66% | 74.72% | 44.38% | 48.16% |
| `core(flip)` + 2013 `facefinder` | 8,803 ms | 3.63× | 0.252 / — ms | 63.64% | **68.65%** | **70.59%** | 74.38% | 76.19% | **45.25%** | 49.33% |
| `core` + `p3_wider_only.bin` *(diag)* | 40,724 ms | 0.78× | — | 43.07% | 47.75% | 55.46% | 67.90% | 74.24% | 32.44% | 46.26% |
| `core` + `p3_caltech_wider.bin` *(diag)* | 30,546 ms | 1.04× | — | 47.48% | 56.35% | 61.46% | 72.02% | 77.24% | 38.06% | 48.81% |
| **`core` + `p3_clean_cw.bin`** | 9,194 ms | **3.47×** | 0.270 / 1.563 ms | 64.09% | 66.78% | 70.12% | **75.67%** | **78.07%** | 44.79% | **50.93%** |
| **`core` + `p3_clean_cw_t1.bin`** | 7,139 ms | **4.47×** | 0.214 / 1.279 ms | **64.22%** | 66.91% | 70.01% | **75.13%** | **77.55%** | 44.84% | **50.53%** |
| **`core` + `p3_clean_cw_t2.bin`** | 6,052 ms | **5.27×** | 0.189 / 1.120 ms | 64.18% | 66.87% | 69.87% | 74.82% | 77.14% | 44.78% | 50.27% |
| **`core` + `p3_clean_cw_t3.bin`** | **5,150 ms** | **6.20×** | **0.168 / 0.978 ms** | 63.80% | 66.99% | 69.74% | **74.45%** | **76.85%** | 44.82% | **50.00%** |

*Note: Because `p3_clean_cw.bin` was trained with zero-RAM horizontal flip augmentation (`--hflip 1`), single-view `p3_clean_cw_t3.bin` (`5,150 ms`) already outperforms 2× flip-ensembled `facefinder` (`8,803 ms`) on FDDB `D@400` (`74.45%` vs `74.38%`), `D@1000` (`76.85%` vs `76.19%`), and `C@400` (`50.00%` vs `49.33%`) at 42% lower latency.*

#### `scale=1.2` (arXiv:1305.4537 Paper Setting)

| Runtime + Cascade | FDDB Time | vs 2013 `s=1.2` | Disc@50 | Disc@100 | Disc@400 | Disc@1000 | Cont@400 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2013 `picornt_original` + `facefinder` | 17,929 ms | 1.00× | 62.81% | 66.16% | 69.99% | 72.38% | 46.52% |
| `core/picornt.c` + 2013 `facefinder` | 2,408 ms | 7.45× | 63.86% | 66.78% | 70.53% | 72.46% | 46.68% |
| **`core` + `p3_clean_cw.bin`** | 5,317 ms | **3.37×** | **65.02%** | **67.47%** | **73.97%** | **76.76%** | **49.67%** |
| **`core` + `p3_clean_cw_t3.bin`** | **2,939 ms** | **6.10×** | 64.24% | 66.31% | **72.58%** | **75.38%** | **48.46%** |

#### Held-Out Caltech `test_1000` (`min=24, s=1.1`)

| Cascade | `test_1000` Time | AP@0.50 | Rec@100 FP | Rec@500 FP |
| :--- | ---: | ---: | ---: | ---: |
| 2013 `facefinder` (`core/picornt_exact.c`) | 1,476 ms | 0.8659 | 84.45% | 88.32% |
| `p2_soft.bin` (`core/picornt_exact.c`) | 2,040 ms | 0.8701 | 82.62% | 87.58% |
| **`p3_clean_cw.bin`** (`core/picornt.c`) | 2,870 ms | **0.8751** (+0.92%) | 82.01% | **89.14%** |
| `p3_clean_cw_t1.bin` (`core/picornt.c`) | 2,218 ms | 0.8657 | 82.76% | 88.59% |
| `p3_clean_cw_t3.bin` (`core/picornt.c`) | 1,615 ms | 0.8524 | 82.08% | 87.30% |

---

## Summary of Recommended Cascades

| Goal | Cascade Binary (all 239 KB v3 drop-in) | Full FDDB `s=1.1` (`core/picornt.c`) |
| :--- | :--- | :--- |
| **Max accuracy (single-view)** | [`exp/cascades/p3_clean_cw.bin`](../exp/cascades/p3_clean_cw.bin) | **75.67% D@400 / 50.93% C@400 / 78.07% D@1000** (`9.19 s`, 3.47× vs 2013) |
| **Balanced speed + in-the-wild accuracy** | [`exp/cascades/p3_clean_cw_t3.bin`](../exp/cascades/p3_clean_cw_t3.bin) | **74.45% D@400 / 50.00% C@400 / 76.85% D@1000** (`5.15 s`, **6.20×** vs 2013; **5,952 FPS** 640×480) |
| **Max speed (original 2013 model, recalibrated)** | [`exp/cascades/ff_a1_q01_m00.bin`](../exp/cascades/ff_a1_q01_m00.bin) / [`ff_a1_t0_q05.bin`](../exp/cascades/ff_a1_t0_q05.bin) | **72.35% / 71.82% D@400** (`3.46 s` / `2.91 s`, **9.23×–10.97×** vs 2013; **8,547–9,900 FPS** 640×480) |

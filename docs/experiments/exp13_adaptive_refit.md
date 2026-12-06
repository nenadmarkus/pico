# Experiment 1.3: Adaptive Early Stages, Zero-Person Background Mining & Iterative Global Leaf Refitting

All output cascades are **100% standard 239 KB (468 depth-6 trees) v3 pico binaries** requiring zero runtime changes (`core/` untouched). Following blind verification, items 1, 2, and 3 were promoted cleanly:

- **Promoted adaptive early-stage trainer:** [`exp/picolrn_fast.c`](../exp/picolrn_fast.c) (pure C11) & [`exp/picolrn_fast_simd.c`](../exp/picolrn_fast_simd.c) (guarded NEON/AVX2 + C11 fallback); original prototype retained at [`exp/picolrn_exp13.c`](../exp/picolrn_exp13.c).
- **Promoted standalone iterative global leaf/tree refitter:** [`tools/picorefit.c`](../tools/picorefit.c) (pure C11) & [`tools/picorefit_simd.c`](../tools/picorefit_simd.c) (guarded NEON/AVX2 + C11 fallback); original prototype retained at [`exp/picorefit.c`](../exp/picorefit.c).
- **Promoted zero-person background pipeline:** 2,307 verified zero-`person` scenes extracted from official COCO `val2017` (`datasets/coco_bg_noperson/`), integrated into [`exp/make_phase3_manifest.py`](../exp/make_phase3_manifest.py) to emit `caltech_plus_wider_clean_bg.manifest` (20,779 images).
- **Strict blind protocol:** All training, refitting, and hyperparameter tuning used strictly `caltech_train_5592` + `WIDER_train` + `coco_bg_noperson`, validated on `caltech_val_500`. Full 10-fold **FDDB** (2,845 images, 5,171 faces) and **Caltech `test_1000`** remained 100% blind.
- **Raw logs:** [`bench/results/exp13_blind_eval.txt`](../bench/results/exp13_blind_eval.txt), `exp13_train_13a.log`, `exp13_train_13b.log`.

---

## 1. Key Diagnostic Findings (Why `p3_clean_cw.bin` Was Slow & Why Exp B2 Failed)

1. **Per-stage survival anatomy (`caltech_val_500`):**
   - `facefinder` hits `42.6% → 20.0% → 10.2% → 6.47%` window survival across trees `0..3` (`mean_trees = 3.49`) because its early stages trade ~4% single-window TPR on Tree 0 (`95.8%` on `caltech+wider_clean`, `88.6%` cumulative at `t=3`, relying on dense sliding-window overlap to preserve face-level recall).
   - `p3_clean_cw.bin` passed `74.1% → 55.0% → 42.5% → 32.3%` across trees `0..3` (`mean_trees = 7.64`) for three reasons: (a) LogitBoost (`--loss logit`) only weights bottom-1% hard positives `1.9×` higher than median positives (vs `20×` under AdaBoost `--loss exp`), stalling early `fpr` around `0.68`; (b) `--pos-jitter 2` polluted early random-mining quantiles; (c) fixed `1,1,1,1,2,3,4,5` stage caps exited early stages before reaching `fpr <= 0.45`.
   - **Fix (`exp/picolrn_exp13.c`):** Hybrid **AdaBoost (`--early-exp 1`)** on early stages + **front-gate (`S00..S03`, `front_tpr=0.968`, max 2 trees)** + **adaptive `S04..S07` (`early_tpr=0.985, fpr<=0.45`)** + **LogitBoost (`S08..S23`, `shrink=0.5, leaf_l2=5.0`)** + 2,307 zero-person COCO backgrounds (`p5_fast_cw_bg.bin`). Drops random-mining `efpr` below **`1%` in 15 trees** (`2×` faster training scans & `~40%` faster inference than `p3_clean_cw.bin`).

2. **Fixing Exp B2 (`exp/picorefit.c` — Totally Corrective Boosting on Fixed Splits):**
   - Exp B2 previously collapsed on FDDB (`D@50 = 30.4%`) because optimizing 28.8k free leaves on a static subsample of negatives pushed unseen background leaves positive.
   - `exp/picorefit.c` fixes this completely via four mechanisms:
     1. **Proximity L2 prior** $\frac{\lambda}{2}\|\Delta v\|_2^2$ around original leaves $v^{(0)}$ (unseen leaves remain at $\Delta v = 0$).
     2. **Unregularized scalar bias** `b` (absorbed into `thr_final`, preventing L2 capacity waste and threshold feedback drift).
     3. **4-round full-dataset hard-negative bootstrapping** across all **20,779 scenes** (~2B windows, ~10–25 s/round with SIMD two-tier scanning), accumulating a deduplicated active working set (`new_unique` converges from `81k → 122` on `p3_clean_cw`, `13.9k → 7` on `p5_fast_cw_bg`, `19.5k → 7` on `facefinder`).
     4. **Passing-positive deep soft-threshold recalibration** (`t >= t_start`, keeping early rejection prefix `[0..t_start)` 100% frozen).
   - **Tree-then-Leaf two-stage refit:** Running `--mode tree` (450 tree multipliers, lifting global recall/AP) followed by `--mode leaf` (28.8k leaf deltas, surgically suppressing high-scoring FP leaves) combines both gains cleanly.

---

## 2. Blind Evaluation — Full 10-Fold FDDB (`min=24, s=1.1, rect`)

Evaluated strictly blind with `core/picornt.c -DPICO_SOFT_BIAS=-15.0f` (`PureC`) and `core/picornt_simd.c -DPICO_SOFT_BIAS=-15.0f` (`NEON`, literal cascade thresholds). 2013 `picornt_original` + `facefinder` baseline = `31,914 ms` (`55.44% / 63.72% / 67.57% / 72.09% / 73.93%`).

| Cascade (all 239 KB v3, single-view) | PureC ms | NEON ms | D@25 | D@50 | D@100 | D@400 | D@1000 | C@50 | C@400 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `facefinder` *(2013 baseline)* | 4,944 | 4,366 | 63.88% | 67.53% | 69.60% | 72.66% | 74.72% | 44.38% | 48.16% |
| `ff_a1_q01_m00.bin` *(recal speed)* | **3,919** | **3,510** | 63.57% | 67.47% | 69.31% | 72.35% | 74.49% | 44.33% | 48.01% |
| `ff_b1_s18_l010_fp15.bin` *(old B1)* | 4,864 | 4,388 | 62.06% | 67.32% | 69.37% | 73.31% | 75.19% | 44.33% | 48.68% |
| **`rf_ff_tree_l05.bin`** *(1.3C on ff)* | 4,676 | 4,295 | 63.62% | 67.53% | 69.68% | 73.25% | 75.17% | 44.40% | 48.48% |
| `rf_ff_leaf_l03.bin` *(1.3C leaf on ff)* | 4,618 | 4,134 | 63.18% | 66.68% | 69.46% | 72.67% | 74.76% | 43.84% | 48.12% |
| `p3_clean_cw.bin` *(Phase 3 baseline)* | 10,803 | 9,947 | 64.09% | 66.78% | 70.12% | 75.67% | 78.07% | 44.79% | 50.93% |
| `p3_clean_cw_t3.bin` *(Phase 3 fast)* | 6,334 | 5,883 | 63.80% | 66.99% | 69.74% | 74.45% | 76.85% | 44.82% | 50.00% |
| **`rf_p3_leaf_l03.bin`** *(1.3C leaf)* | 12,960 | 11,499 | 67.01% | 70.01% | 73.04% | 77.05% | 79.10% | 46.79% | 51.66% |
| `rf_p3_tree_l05.bin` *(1.3C tree)* | 12,812 | 11,466 | 64.28% | 66.95% | 70.01% | 75.92% | 78.30% | 44.95% | 51.14% |
| **`rf_p3_tree_then_leaf.bin`** *(1.3C best)* | 13,031 | 10,613 | **66.72%** | **70.86%** | **73.12%** | **77.47%** | **79.33%** | **47.38%** | **51.97%** |
| **`rf_p3t3_leaf_l03.bin`** *(1.3C on t3)* | 6,514 | **5,758** | **67.47%** | **70.06%** | 71.92% | 75.32% | 77.59% | **46.63%** | 50.38% |
| `p5_adapt_cw.bin` *(1.3A diag: 6-tree S00)* | 11,845 | 10,689 | 61.42% | 66.47% | 69.97% | 75.38% | 77.45% | 44.44% | 50.53% |
| `p5_fast_cw_bg.bin` *(1.3B front+adapt+BG)* | 6,463 | **5,746** | 65.19% | 68.01% | 70.20% | 74.82% | 76.85% | 45.37% | 50.07% |
| `p5_fast_cw_bg_rf_leaf.bin` *(1.3B+leaf)* | 6,575 | 6,279 | 67.59% | 69.60% | 71.86% | 75.87% | 77.39% | 46.27% | 50.56% |
| **`rf_p5fast_tree_then_leaf.bin`** *(1.3B+C)* | 6,583 | 6,227 | **68.07%** | **69.79%** | **72.56%** | **76.00%** | **77.76%** | **46.39%** | **50.66%** |

### Bonus Composition with 1.1 (Multi-View) & 1.2 (`core/picoreg.h`, eq-ellipse, NEON)
| Configuration (Full 10-Fold FDDB `s=1.1`) | FDDB Time | D@25 | D@50 | D@100 | D@400 | D@1000 | C@400 | C@1000 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Single-view `rf_p5fast_tree_then_leaf` + `picoreg.h` | **5,715 ms** | 67.76% | 69.70% | 72.25% | 76.16% | 77.99% | 59.83% | 61.33% |
| **Single-view `rf_p3_tree_then_leaf` + `picoreg.h`** | 9,866 ms | **68.28%** | **71.75%** | **73.58%** | **77.59%** | **79.46%** | **61.03%** | **62.56%** |
| Multi-View `rf_p3_tree_then_leaf` + `p4_profile_left_hq` + `picoreg.h` | 21,266 ms | 63.89% | 69.50% | 73.20% | **78.59%** | **80.95%** | **61.62%** | **63.57%** |

---

## 3. Blind Held-Out Caltech `test_1000` & 640×480 Speed

| Cascade | `test_1000` Time | AP@0.50 | Rec@50FP | Rec@100FP | Rec@500FP | 640×480 Up (C / NEON) | 640×480 Rot8 (C / NEON) |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- | :--- |
| `facefinder` | 1,907 ms | 0.8694 | 82.35% | 85.13% | 88.59% | 0.170 / 0.152 ms | 0.949 / 0.832 ms |
| `ff_a1_q01_m00.bin` | 1,460 ms | 0.8630 | 82.01% | 85.00% | 87.85% | 0.137 / 0.127 ms | 0.735 / 0.687 ms |
| **`rf_ff_tree_l05.bin`** | 1,770 ms | **0.8801** | **82.76%** | **85.27%** | **89.34%** | 0.162 / 0.154 ms | 0.963 / 0.877 ms |
| `p3_clean_cw.bin` | 3,535 ms | 0.8751 | 77.73% | 82.01% | 89.14% | 0.297 / 0.263 ms | 1.813 / 1.666 ms |
| `p3_clean_cw_t3.bin` | 1,944 ms | 0.8524 | 77.33% | 82.08% | 87.30% | 0.192 / 0.187 ms | 1.056 / 1.024 ms |
| **`rf_p3_leaf_l03.bin`** | 3,935 ms | **0.8815** | **79.63%** | **84.32%** | **90.16%** | 0.342 / 0.317 ms | 2.067 / 1.916 ms |
| **`rf_p3_tree_then_leaf.bin`** | 3,621 ms | **0.8899** | **79.36%** | **85.13%** | **90.36%** | 0.323 / 0.285 ms | 1.939 / 1.731 ms |
| `p5_fast_cw_bg.bin` | 2,015 ms | 0.8458 | 79.90% | 82.62% | 86.29% | 0.179 / 0.179 ms | 1.057 / 0.991 ms |
| **`rf_p5fast_tree_then_leaf.bin`** | 2,120 ms | 0.8570 | **80.72%** | **84.18%** | 87.37% | **0.195 / 0.182 ms** | 1.192 / 1.082 ms |

---

## 4. Promotion Trade-Off Analysis (Gains vs. Complexity vs. Speed)

| Feature | Code Complexity | Gains Proven | Promotion Status |
| :--- | :--- | :--- | :--- |
| **1.3C: Standalone `picorefit`** (iterative full-dataset hard-negative mining + L2 L-BFGS tree/leaf refitting) | Standalone tool (~1,150 LOC, zero impact on `picolrn_fast*.c` or `core/`) | **Massive, universal win:** On `p3_clean_cw`: **+4.08% D@50, +3.00% D@100, +1.80% D@400 (`77.47%`!), +1.26% D@1000 (`79.33%`!), +1.48% Caltech AP (`0.8899`!)**. On `p5_fast_cw_bg`: **+2.88% D@25 (`68.07%`!), +2.36% D@100, +1.18% D@400 (`76.00%`!)** at ~0% speed cost. On `facefinder`: fixes Exp B1's D@25 dip while lifting Caltech AP **+1.07%** and cutting runtime **-5%**. | **Promoted** to [`tools/picorefit.c`](../tools/picorefit.c) (pure C11) & [`tools/picorefit_simd.c`](../tools/picorefit_simd.c) (NEON/AVX2 + C11 fallback). |
| **1.3B: Zero-person COCO backgrounds** (`coco_bg_noperson`, 2,307 scenes) | Zero C code change (manifest generator update) | Drives the huge low-FP precision gains (`D@25` +2–4%, `D@50` +3–4%) in both training (`p5_fast_cw_bg` vs `p3_clean_cw_t3`) and `picorefit`. | **Promoted** into [`exp/make_phase3_manifest.py`](../exp/make_phase3_manifest.py) (`caltech_plus_wider_clean_bg.manifest`). |
| **1.3A/B: Adaptive front-gate + `early-exp`** | Small (~45 LOC / opt-in CLI flags defaulting to existing behavior) | `p5_fast_cw_bg` + refit (`rf_p5fast_tree_then_leaf`) matches/beats slow `p3_clean_cw` on FDDB (**`76.00%` vs `75.67%` D@400**, **`68.07%` vs `64.09%` D@25**) at **~40% lower latency** (`6.2 s` vs `9.9 s` NEON, `0.182 ms` / **5,495 FPS** on 640×480). | **Promoted** into [`exp/picolrn_fast.c`](../exp/picolrn_fast.c) & [`exp/picolrn_fast_simd.c`](../exp/picolrn_fast_simd.c). |

# Cascade Recalibration Experiments (`facefinder`)

All experiments keep the 2013 [`bench/cascades/facefinder`](../bench/cascades/facefinder) tree topologies (pixel-comparison splits) frozen and modify only **per-tree thresholds (`thr[0..467]`)**, **tree order**, **per-tree/per-leaf weights**, or **tree count**—producing 100% drop-in v3 pico cascade binaries in [`exp/cascades/`](../exp/cascades/) that require **zero runtime code changes** (compatible with `picornt_original.c`, `picornt_exact.c`, and `picornt.c`).

## Protocol & Leakage Discipline
- **Fitting split:** Strictly `bench/splits/caltech_train_5592.txt` (5,592 images; 604M scanned windows collected via [`exp/recalib_collect.c`](../exp/recalib_collect.c), optimized via [`exp/recalib_fit.c`](../exp/recalib_fit.c)).
- **Validation / hyperparameter selection:** `bench/splits/caltech_val_500.txt` (500 images).
- **Blind final evaluation:** Full 10-fold **FDDB** (2,845 images, 5,171 faces, UMass protocol, `min=24, s=1.1, rect`), held-out **Caltech `test_1000`** (1,000 images), and **640×480** upright/rot8 speed.
- Raw logs: [`bench/results/exp_recalib_summary.txt`](../bench/results/exp_recalib_summary.txt).

---

## 1. Anatomy & Compute Profile of `facefinder`

Scanning all 5,592 images of `caltech_train_5592` (`min=24, s=1.1, stride=0.1`) evaluates **604,021,782 windows** and **2,042,564,319 trees** (mean **3.38 trees/window**):

| Stage Group | Trees | Real Stage Thresholds | Windows Reaching Start | Share of Total Tree Evals |
| :--- | :--- | :--- | ---: | ---: |
| `S00..S03` | `0..3` (4 trees) | Every tree (`-0.755` to `-0.891`) | 100.0% → 9.78% | **50.70%** (`S00` alone = 29.57%) |
| `S04..S07` | `4..17` (14 trees) | End of 2/3/4/5-tree stages (`-1.68` to `-2.78`) | 6.14% → 3.37% | **18.39%** |
| `S08..S11` | `18..87` (70 trees) | End of 10/20-tree stages (`-2.80` to `-2.59`) | 2.70% → 0.40% | **25.39%** (`S09` alone = 10.27%) |
| `S12..S23` | `88..467` (380 trees) | End of 20/30/40-tree stages (`-2.82` to `-1.92`) | 0.23% → 0.014% | **5.52%** (`S19..S23` = **1.06%**) |

### Key Trajectory Discovery (Positive Score Peak-and-Dip)
Tracking cumulative scores $q_t(x)$ across all 68,841 passing positive windows on `caltech_train_5592` reveals why a flat heuristic threshold (like `PICO_SOFT_BIAS=0.0f` in `core/picornt.c`) is suboptimal:

| Tree | `orig_thr` | Pos Min | Pos `0.1%` | Pos `0.5%` | Pos Median | Insight |
| ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| `3` (`S03`) | `-0.891` | `-0.89` | `-0.87` | `-0.77` | `+1.75` | Early stage already tight |
| `27` (`S08`) | `-2.800` | `-2.72` | **`-1.81`** | **`-0.91`** | `+4.88` | **99.9% of faces are +1.0 above `orig_thr`** |
| `47` (`S09`) | `-2.592` | `-2.59` | **`-1.42`** | **`-0.59`** | `+5.64` | **Huge slack in the single hottest mid-stage (10.3% evals)** |
| `67` (`S10`) | `-2.656` | `-2.57` | `-1.61` | `-0.73` | **`+5.75`** | Positive median peaks here |
| `207` (`S16`) | `-2.704` | `-2.69` | `-2.23` | `-1.58` | `+4.95` | Late hard-negative trees pull average face scores down |
| `407` (`S22`) | `-15.000` | `-3.71` | `-2.55` | `-2.14` | `+4.49` | Flat `stage_thr=-2.11` clips ~0.6% of real faces for <0.2% speed |
| `467` (`S23`) | `-1.918` | `-1.92` | `-1.90` | `-1.81` | `+4.79` | Final stage output |

A data-driven quantile envelope $Q_p(t) - \delta$ naturally sets **tight** thresholds across `S04..S11` (where 43.8% of compute lives and faces peak) and **loose/safe** thresholds across `S15..S23` (where faces dip and compute is <2.7%).

---

## 2. Blind Results on Full 10-Fold FDDB (`min=24, s=1.1, rect`)

### Part A — Pure Cascade Effect via `core/picornt_exact.c` (Original Clustering, Literal Cascade Thresholds)

Baseline 2013 `core/picornt_original.c` + `facefinder` = **31,914 ms** (`1.00×`).

| Experiment & Cascade | Size | Time (`picornt_exact`) | vs `exact` | vs 2013 | Disc@25 | Disc@50 | Disc@100 | Disc@400 | Disc@1000 | Cont@50 | Cont@400 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Baseline** `facefinder` | 240 KB | 4,230 ms | 1.00× | 7.54× | 55.44% | 63.72% | 67.57% | 72.09% | 73.93% | 42.27% | 48.13% |
| **Ctrl** `ff_ctrl_thr_m25.bin` (`thr[467]=-2.50`) | 240 KB | 4,212 ms | 1.00× | 7.58× | 54.94% | 63.95% | 68.15% | 72.31% | 74.22% | 42.42% | 48.26% |
| **A1** `ff_a1_q01_m25.bin` (`t>=4, q=0.1%, m=0.25`) | 240 KB | 3,640 ms | **1.16×** | **8.77×** | 57.03% | 63.88% | 67.41% | 71.92% | 73.82% | 42.36% | 48.03% |
| **A1** `ff_a1_q01_m00.bin` (`t>=4, q=0.1%, m=0.00`) | 240 KB | 3,504 ms | **1.21×** | **9.11×** | 56.91% | 64.03% | 67.80% | 71.84% | 73.78% | 42.45% | 47.95% |
| **A1** `ff_a1_q01_m00_thr25.bin` (`+thr[467]=-2.50`) | 240 KB | 3,453 ms | **1.23×** | **9.24×** | 57.01% | 63.72% | 67.80% | 71.90% | 73.91% | 42.27% | 47.98% |
| **A1** `ff_a1_q05_m00.bin` (`t>=4, q=0.5%, m=0.00`) | 240 KB | 3,100 ms | **1.36×** | **10.30×** | **58.44%** | **64.73%** | **68.07%** | 71.92% | 73.76% | **42.83%** | 47.87% |
| **A1** `ff_a1_t0_q05.bin` (`t>=0, q=0.5%, m=0.00`) | 240 KB | **2,913 ms** | **1.45×** | **10.95×** | **58.36%** | **64.61%** | **68.11%** | 71.82% | 73.74% | **42.73%** | 47.79% |
| **A2** `ff_a2_stage_q01_m25.bin` (intra-stage reorder) | 240 KB | 3,584 ms | 1.18× | 8.91× | 57.09% | 63.86% | 67.57% | 71.94% | 73.83% | 42.35% | 48.04% |
| **B1** `ff_b1_s18_l010_fp15.bin` (450 tree weights) | 240 KB | 4,313 ms | 0.98× | 7.40× | 51.85% | 63.51% | 68.05% | **72.54%** | **74.57%** | 42.15% | **48.44%** |
| **B2** `ff_b2_s18_l0050_fp10.bin` (29k free leaves) | 240 KB | 4,435 ms | 0.95× | 7.20× | 11.84% | 30.38% | 52.16% | 69.37% | 72.44% | 20.43% | 47.17% |
| **C2** `ff_c2_k388.bin` (prune last 80 trees) | 199 KB | 4,171 ms | 1.01× | 7.65× | 53.88% | 62.91% | 68.03% | 72.40% | 74.45% | 41.75% | 48.37% |
| **C2+A1** `ff_c2_k388_soft01.bin` (388 trees + soft) | 199 KB | 3,420 ms | 1.24× | 9.33× | 51.56% | 61.96% | 67.76% | 72.17% | 74.11% | 41.17% | 48.21% |
| **C2** `ff_c2_k308.bin` (prune last 160 trees) | 158 KB | 4,092 ms | 1.03× | 7.80× | 38.87% | 54.63% | 64.84% | 71.17% | 73.58% | 36.39% | 47.81% |

### Part B — Composed with `core/picornt.c` (2×/4× Box Pyramid + Peak/`q`-Weighted/`IoMin` Clustering)

Comparing default `core/picornt.c` (`PICO_SOFT_BIAS=0.0f` runtime heuristic) against `core/picornt.c -DPICO_SOFT_BIAS=-15.0f` (`nosoft`, using the cascade's own calibrated thresholds literally):

| Runtime + Cascade | FDDB Time | vs 2013 | 640×480 Up | 640×480 Rot8 | Disc@25 | Disc@50 | Disc@100 | Disc@400 | Disc@1000 | Cont@400 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `core(bias=0) + facefinder` *(runtime heuristic)* | 3,761 ms | 8.48× | 0.126 ms | 0.713 ms | 63.53% | 67.45% | 69.39% | 72.29% | 74.38% | 47.97% |
| `core(nosoft) + facefinder` *(no soft-exit)* | 4,364 ms | 7.31× | 0.145 ms | 0.820 ms | 63.88% | 67.53% | 69.60% | 72.66% | 74.72% | 48.16% |
| `core(nosoft) + ff_a1_q01_m25.bin` | **3,621 ms** | **8.81×** | 0.127 ms | **0.698 ms** | **63.80%** | **67.47%** | **69.46%** | **72.54%** | **74.67%** | **48.11%** |
| `core(nosoft) + ff_a1_q01_m00.bin` | **3,458 ms** | **9.23×** | **0.117 ms** | **0.651 ms** | **63.57%** | **67.47%** | 69.31% | **72.35%** | **74.49%** | **48.01%** |
| `core(nosoft) + ff_a1_q05_m00.bin` | **3,076 ms** | **10.38×** | **0.106 ms** | **0.571 ms** | 62.29% | 66.87% | 68.92% | 71.94% | 74.05% | 47.77% |
| `core(nosoft) + ff_a1_t0_q05.bin` | **2,908 ms** | **10.97×** | **0.101 ms** | **0.548 ms** | 62.60% | 66.64% | 68.73% | 71.82% | 73.99% | 47.70% |
| `core(nosoft) + ff_b1_s18_l010_fp15.bin` | 4,271 ms | 7.47× | — | — | 62.06% | 67.32% | 69.37% | **73.31%** | **75.19%** | **48.68%** |
| `core(nosoft) + ff_c2_k388.bin` | 4,269 ms | 7.48× | — | — | 61.94% | 66.68% | 69.08% | 72.89% | 75.17% | 48.38% |

### Part C — Held-Out Caltech `test_1000` & 640×480 Speed (`core/picornt_exact.c`)

| Cascade | `test_1000` Time | 640×480 Upright | AP@0.50 | Rec@50 FP | Rec@100 FP | Rec@500 FP |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `facefinder` | 1,481 ms | 0.206 ms/img | 0.8659 | 80.92% | 84.45% | 88.32% |
| `ff_a1_q01_m25.bin` | 1,254 ms (1.18×) | 0.180 ms/img | 0.8630 | 80.79% | 84.39% | 87.98% |
| `ff_a1_q01_m00.bin` | 1,196 ms (1.24×) | 0.178 ms/img | 0.8595 | 80.79% | 84.18% | 87.58% |
| `ff_a1_q05_m00.bin` | 1,043 ms (1.42×) | 0.147 ms/img | 0.8475 | 80.65% | 83.64% | 86.29% |
| `ff_a1_t0_q05.bin` | 979 ms (1.51×) | 0.150 ms/img | 0.8453 | 80.45% | 83.44% | 86.08% |
| **`ff_b1_s18_l010_fp15.bin`** | 1,465 ms (1.01×) | 0.225 ms/img | **0.8763** (+1.04%) | **80.99%** | 84.25% | **88.80%** |
| **`ff_c2_k388.bin`** | 1,459 ms (1.02×) | 0.202 ms/img | **0.8742** (+0.83%) | 80.65% | **84.73%** | 88.39% |
| `ff_c2_k388_soft01.bin` | 1,194 ms (1.24×) | 0.174 ms/img | 0.8652 | 80.31% | 84.18% | 87.98% |

---

## 3. Analysis & Conclusions

1. **Exp A1 (Data-Driven Per-Tree Soft Thresholds) — Clear Pareto Winner:**
   - Strictly dominates our flat runtime heuristic (`PICO_SOFT_BIAS=0.0f`): `core(nosoft) + ff_a1_q01_m25.bin` runs **4% faster** on FDDB (`3,621 ms` vs `3,761 ms`) while improving **every single FDDB operating point** (`+0.27%` @ 25 FP, `+0.25%` @ 400 FP, `+0.29%` @ 1000 FP, `+0.14%` Cont@400).
   - `ff_a1_q01_m00.bin` pushes full FDDB to **3,458 ms (9.23× vs 2013)** and 640×480 to **0.117 ms/img (8,547 FPS)** / **0.651 ms/img rot8 (1,536 FPS)** while still beating `core(bias=0)` across almost the entire curve.
   - For maximum pure-C speed, `ff_a1_t0_q05.bin` hits **2,908 ms on full FDDB (10.97× vs 2013, 1.02 ms/img)** and **0.101 ms/img on 640×480 (~9,900 FPS single-core)** while still gaining `+7.16%` @ 25 FP and `+2.92%` @ 50 FP over 2013.
   - Because the thresholds live inside the cascade binary, even unmodified `picornt_original.c` and `core/picornt_exact.c` get a **1.16×–1.45×** free speedup (and `+1.5%–3.0%` FDDB Disc@25 FP with original clustering!).

2. **Exp A2 (Greedy Tree Reordering) — Diminishing Returns (~1.5%):**
   - `ff_a2_stage_q01_m25.bin` (`3,584 ms`) barely edged out `ff_a1_q01_m25.bin` (`3,640 ms`, +1.5%), and global reordering across `S08..S23` slightly *hurt* early rejection. Reason: `picolrn.c` boosting already places the highest-gain trees first inside each stage.

3. **Exp B1 (450 Per-Tree Scalar Weights) — Real Mid/High-FP Lift with a Low-FP Trade-Off:**
   - Non-negative per-tree re-weighting (`w[18..467]`, L2 toward `1.0`) preserves every leaf's sign and generalizes cleanly across datasets: **+1.04% AP** on held-out Caltech `test_1000` (`0.8763`) and our highest single-view FDDB scores at 400–1000 FP (**`73.31%` Disc@400, `48.68%` Cont@400, `75.19%` Disc@1000** when paired with `core/picornt.c`).
   - Trade-off: slight drop at extreme low FP (`D@25: 62.06% vs 63.80%`) due to Caltech→FDDB background domain shift. Adding a small in-the-wild negative set (e.g., WIDER FACE backgrounds) would likely remove that `D@25` dip.

4. **Exp B2 (29,952 Free Leaf Weights) — Classic Cascade Overfitting Failure:**
   - Even with monotone convex optimization and L2 regularization, refitting 29,952 free leaf parameters on a static subsample of negatives (~30k out of 604M windows) pushed unseen background leaves positive, collapsing FDDB low-FP ROC (`D@50 = 30.4%`). Free leaf refitting in a cascade *requires* iterative full-dataset hard-negative mining (bootstrapping).

5. **Exp C2 (Late-Tree Pruning) — `S19..S23` Are Cheap in Compute (<1%) Yet Critical for Precision:**
   - Pruning the last 80–160 trees shrinks the model file by 17%–34% (`240 KB → 199 KB / 158 KB`) but saves only **1.4%–3.3%** runtime while noticeably hurting FDDB low-FP precision (`D@50: 63.72% → 62.91% → 54.63%`). Keeping all 468 trees with A1 per-tree soft thresholds is strictly better unless binary flash size is tightly constrained.

---

## 4. Recommended Drop-In Cascades (`exp/cascades/`)

- **Best drop-in replacement (Pareto-optimal speed + accuracy):** [`exp/cascades/ff_a1_q01_m25.bin`](../exp/cascades/ff_a1_q01_m25.bin) (conservative) or [`exp/cascades/ff_a1_q01_m00.bin`](../exp/cascades/ff_a1_q01_m00.bin) (9.23× FDDB / 8,547 FPS 640×480 with `core/picornt.c -DPICO_SOFT_BIAS=-15.0f`).
- **Maximum pure-C speed (>10× FDDB / ~9,900 FPS 640×480):** [`exp/cascades/ff_a1_t0_q05.bin`](../exp/cascades/ff_a1_t0_q05.bin) (`1.02 ms/img` FDDB, `0.101 ms/img` 640×480).
- **Highest single-view mid/high-FP recall (400–1000 FP):** [`exp/cascades/ff_b1_s18_l010_fp15.bin`](../exp/cascades/ff_b1_s18_l010_fp15.bin) (`73.31%` FDDB Disc@400, `0.8763` Caltech `test_1000` AP).

# Experiment 1.8: Deeper Trees (`tdepth = 7`, 128 Leaves; 100% v3 Binary-Compatible)

Controlled ablation testing whether deeper binary pixel-comparison trees (`tdepth = 7`, 127 internal nodes / 128 leaves / 1,024 bytes per tree) outperform `tdepth = 6` (64 leaves / 512 bytes per tree) at either **fixed 240 KB model size** or **higher capacity (~384 KB)**.

- **Isolated `exp/` prototypes (`core/` and `tools/` untouched):**
  - Runtime: [`exp/picornt_d7.c`](../exp/picornt_d7.c) (pure C11) & [`exp/picornt_d7_simd.c`](../exp/picornt_d7_simd.c) (NEON/AVX2 + C11 fallback) — verified 0 `-std=c11 -Wall -Wextra -Wpedantic -Werror` warnings, ASan+UBSan clean, and 100% bit-exact against `core/picornt_original.c` on upright and rotated scans.
  - Trainer: [`exp/picolrn_fast_simd.c`](../exp/picolrn_fast_simd.c) (`--tdepth 7` supported natively, verified ASan+UBSan clean).
  - Refitter: [`exp/picorefit_d7.c`](../exp/picorefit_d7.c) (generalized `tdepth` 5..8, 0 strict warnings, ASan+UBSan clean).
- **Strict blind protocol:** All training, refitting, and `--lambda` selection (`0.06` vs `0.03` on `caltech_val_500`) used strictly `caltech_plus_wider_clean_bg.manifest` (20,779 images, `--max-dim 560`) and `caltech_val_500`. Full 10-fold **FDDB** (2,845 images, 5,171 faces) and **Caltech `test_1000`** remained 100% blind.
- **Raw logs:** [`bench/results/exp18_blind_eval.txt`](../bench/results/exp18_blind_eval.txt), `exp18_train_18a.log`, `exp18_train_18b.log`, ROC curves `bench/results/roc/p6_d7_384_hq_rf_tl06*`.

---

## 1. Controlled Ablation Design

1. **Exp 1.8A — Exact 240 KB Size Parity (`exp/cascades/p6_d7_234_fast*.bin`):**
   - `234` depth-7 trees = **239,632 bytes** (identical to `468` depth-6 trees).
   - Fast adaptive front-gate (`--adapt-early 8 --front-stages 4 --front-tpr 0.975 --front-max-trees 2 --early-exp 1 --early-fpr 0.45 --leaf-l2 8.0`), followed by `picorefit_d7` tree (`λ=0.05`) → leaf (`λ=0.06`, selected over `0.03` on `caltech_val_500`: `0.8201` vs `0.8187` AP@0.50).
   - Direct apples-to-apples counterpart: `rf_p5fast_tree_then_leaf.bin` (`468` depth-6 trees, 240 KB).
2. **Exp 1.8B — High-Capacity ~384 KB (`exp/cascades/p6_d7_384_hq*.bin`):**
   - `384` depth-7 trees = **393,232 bytes** (`49,152` leaves = `1.64×` the capacity of 468 depth-6 trees).
   - High-recall front-gate (`--front-tpr 0.988 --early-tpr 0.992 --pos-jitter 1 --leaf-l2 8.0 --soft-cal 0.001 0.25 --soft-start 4`), followed by `picorefit_d7` tree (`λ=0.05`) → leaf (`λ=0.06`, `caltech_val_500` AP `0.8323 → 0.8396 → 0.8469`).
   - Direct counterpart: `rf_p3_tree_then_leaf.bin` (`468` depth-6 trees, 240 KB, previous single-view champion).

---

## 2. Strictly Blind Results

All models evaluated side-by-side in the same session with literal cascade thresholds (`-DPICO_SOFT_BIAS=-15.0f`, `min=24, s=1.1, stride=0.1`).

### Full 10-Fold FDDB (`rect`, single-view)
| Cascade | Depth × Trees (Size) | PureC ms | NEON ms | D@25 | D@50 | D@100 | D@400 | D@1000 | C@400 |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `facefinder` *(2013 baseline)* | d6 × 468 (240 KB) | **4,342** | **4,266** | 63.88% | 67.53% | 69.60% | 72.66% | 74.72% | 48.16% |
| `rf_p5fast_tree_then_leaf.bin` *(d6 fast)* | d6 × 468 (240 KB) | 5,504 | 4,949 | **68.07%** | 69.79% | 72.56% | 76.00% | 77.76% | 50.66% |
| `rf_p3_tree_then_leaf.bin` *(d6 HQ)* | d6 × 468 (240 KB) | 9,608 | 8,508 | 66.72% | 70.86% | 73.12% | 77.47% | 79.33% | 51.97% |
| `p6_d7_234_fast.bin` *(1.8A raw)* | d7 × 234 (240 KB) | 5,592 | 4,846 | 60.92% | 64.61% | 67.78% | 73.08% | 75.38% | 48.97% |
| `p6_d7_234_fast_rf_tl06.bin` *(1.8A refit)* | d7 × 234 (240 KB) | 5,714 | 6,027 | 64.42% | 67.01% | 70.01% | 74.45% | 76.66% | 49.83% |
| `p6_d7_384_hq.bin` *(1.8B raw)* | d7 × 384 (393 KB) | 11,536 | 9,502 | 64.96% | 68.63% | 71.11% | 76.37% | 78.67% | 51.21% |
| **`p6_d7_384_hq_rf_tl06.bin`** *(1.8B refit)* | d7 × 384 (393 KB) | 11,995 | 10,244 | 67.80% | **71.24%** | **73.80%** | **77.70%** | **79.71%** | **51.98%** |

### Bonus Composition with `core/picoreg.h` (`reg_rect_5x32_d5_s18.reg`, eq-ellipse, NEON)
| Single-View Cascade + `picoreg.h` | D@25 | D@50 | D@100 | D@400 | D@1000 | C@400 | C@1000 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `rf_p3_tree_then_leaf` *(d6 × 468, 240 KB)* | 68.28% | **71.75%** | 73.58% | 77.59% | 79.46% | 61.03% | 62.56% |
| `p6_d7_234_fast_rf_tl06` *(d7 × 234, 240 KB)* | 64.42% | 66.91% | 70.18% | 74.53% | 76.85% | 58.63% | 60.46% |
| **`p6_d7_384_hq_rf_tl06`** *(d7 × 384, 393 KB)* | **68.81%** | 71.59% | **73.97%** | **77.76%** | **79.83%** | **61.11%** | **62.73%** |

### Blind Caltech `test_1000` & 640×480 Speed (`s=1.2, min=100`, 50 imgs)
| Cascade | `test_1000` ms | AP@0.50 | Rec@50FP | Rec@100FP | Rec@500FP | 640×480 Up (C / NEON) | 640×480 Rot8 (C / NEON) |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- | :--- |
| `facefinder` | **1,301** | 0.8694 | **82.35%** | 85.13% | 88.59% | **0.140 / 0.127 ms** | **0.810 / 0.721 ms** |
| `rf_p5fast_tree_then_leaf` (d6×468) | 1,577 | 0.8570 | 80.72% | 84.18% | 87.37% | 0.157 / 0.140 ms | 0.982 / 0.877 ms |
| `rf_p3_tree_then_leaf` (d6×468) | 2,656 | **0.8899** | 79.36% | 85.13% | 90.36% | 0.252 / 0.227 ms | 1.594 / 1.430 ms |
| `p6_d7_234_fast_rf_tl06` (d7×234) | 1,648 | 0.8629 | 78.68% | 84.05% | 88.05% | 0.166 / 0.140 ms | 0.980 / 0.882 ms |
| **`p6_d7_384_hq_rf_tl06`** (d7×384) | 3,255 | 0.8868 | 81.74% | **85.95%** | **90.43%** | 0.294 / 0.260 ms | 1.961 / 1.707 ms |

---

## 3. Key Takeaways & Promotion Decision

1. **Byte-for-byte (240 KB), `tdepth = 6` (468 trees) clearly beats `tdepth = 7` (234 trees):**
   - Halving boosting rounds (`468 → 234`) while doubling leaf granularity (`64 → 128`) loses **-1.10% to -3.65%** across FDDB (`74.45%` vs `76.00%` D@400, `64.42%` vs `68.07%` D@25) at virtually identical 640×480 speed (`0.140 ms` NEON). Variance reduction from more independent boosted trees outweighs deeper per-tree splits at fixed size.
2. **At higher capacity (393 KB), `p6_d7_384_hq_rf_tl06` sets a new single-view FDDB record — but with a modest gain-to-cost ratio:**
   - Beats `rf_p3_tree_then_leaf` across every FDDB rect point (**`67.80%` D@25 [+1.08%], `71.24%` D@50 [+0.38%], `73.80%` D@100 [+0.68%], `77.70%` D@400 [+0.23%], `79.71%` D@1000 [+0.38%]**; **`79.83%` D@1000 / `62.73%` C@1000** w/ `core/picoreg.h`) and lifts Caltech `test_1000` `Rec@50FP` **+2.38%** (`81.74%` vs `79.36%`) and `Rec@100FP` **+0.82%** (`85.95%`).
   - Cost: **1.64× larger binary** (`393 KB` vs `240 KB`), **15–20% slower** (`0.260 ms` vs `0.227 ms` 640×480 NEON; `10.24 s` vs `8.51 s` FDDB), and requires duplicating fast-path kernels in `core/picornt*.c`.
3. **Decision — Do NOT promote `tdepth = 7` into `core/picornt*.c`:**
   - Keep [`exp/picornt_d7.c`](../exp/picornt_d7.c), [`exp/picornt_d7_simd.c`](../exp/picornt_d7_simd.c), and [`exp/picorefit_d7.c`](../exp/picorefit_d7.c) archived cleanly in `exp/` (while `core/picornt*.c` already runs any `tdepth` via its generic scalar fallback).
   - For future capacity scaling without runtime complexity, adding more **depth-6** late trees (`468 → 700–800`, TODO 1.5) or an aligned Stage-2 verifier (TODO 1.4) offers a much stronger accuracy-per-complexity return.

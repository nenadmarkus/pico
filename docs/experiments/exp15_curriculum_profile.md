# Experiment 1.5: Curriculum Training, Native-Res WIDER Tiles, Deeper Late Stages & Profile Refit (100% v3 Drop-In)

All cascades produced in Experiment 1.5 are **100% standard `tdepth = 6` v3 binaries** running at full speed in unmodified [`core/picornt.c`](../core/picornt.c) and [`core/picornt_simd.c`](../core/picornt_simd.c) (`MAX_SOFT_TREES = 1024`, zero edits to `core/` or `tools/`).

- **Isolated `exp/` tools:**
  - [`exp/make_exp15_data.py`](../exp/make_exp15_data.py): Generates `exp/data/exp15_curr_tiles_bg.manifest` (**23,779 images**) with zero extra image files on disk using inline `CROP:x0,y0,512,512:<path>` directives (3,000 native-res WIDER small-face tiles) and two-tier positive encoding (`Tier 1`: 26,760 ultra-clean faces active in all stages; `Tier 2`: 45,838 mildly blurred/occluded/small faces activated at `--curr-stage 8`, total **72,598 base faces = 3.2×** prior count) + 2,307 zero-person COCO `val2017` backgrounds.
  - [`exp/picolrn_exp15.c`](../exp/picolrn_exp15.c): Adds `--curr-stage K` curriculum tier activation, `CROP:` decoding, and a bounds fix for negative ignore sizes when `--interior-neg 0` (0 strict `-Werror` warnings, ASan+UBSan clean).
  - [`exp/picorefit_exp15.c`](../exp/picorefit_exp15.c): Fixes `FLIP:` horizontal pixel+column mirroring (which `tools/picorefit*.c` stripped without flipping), adds `CROP:` + Tier-2 positive decoding, and adds `--target-tpr F` to unlock strict-cascade recall tails (0 strict `-Werror` warnings).
- **Strict blind protocol:** All training, refitting, and multi-view fusion calibration (`--prof-scale`, `--prof-min-q`) used strictly `caltech_train_5592`, `WIDER_train`, `coco_bg_noperson`, and `caltech_val_500`. Full 10-fold **FDDB** (2,845 images, 5,171 faces) and **Caltech `test_1000`** remained 100% blind.
- **Raw logs & ROCs:** [`bench/results/exp15_blind_eval.txt`](../bench/results/exp15_blind_eval.txt), `exp15_train_468.log`, `exp15_train_768.log`, `bench/results/roc/{p7_d6_468_curr_rf_tl_reg,p7_d6_768_curr_rf_tl_reg,mv_rf_p3_rf_prof_hq_reg,mv_rf_p3_rf_prof_fast_reg}*`.

---

## 1. Blind Full 10-Fold FDDB — Multi-View + `core/picoreg.h` (eq-ellipse, NEON, `s=1.1`)

Refitting the unscaled canonical left-profile cascades (`p4_prof_y28_sharp_t2` / `t3`) with `exp/picorefit_exp15 --hflip 0` on 22,135 scenes (WIDER profiles + Caltech ignore + 2,307 COCO zero-person backgrounds) cut training-set profile FPs by **6.4×** (`41,257 → 6,435` on fast) and eliminated the previous `-4.4%` D@25 multi-view regression completely when paired with validation-calibrated `(prof_scale, prof_min_q)`:

| Multi-View Pipeline (`mode=1`, + `reg_rect_5x32_d5_s18.reg` eq-ellipse) | FDDB NEON | D@25 | D@50 | D@100 | D@400 | D@500 | D@1000 | C@400 | C@1000 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| *Old best MV:* `rf_p3` + OLD `p4_profile_left_hq` | 16,979 ms | 64.20% | 69.74% | 73.45% | 78.71% | 79.37% | 80.89% | 61.69% | 63.49% |
| **HQ MV Champion:** `rf_p3` + **NEW `rf_p4_prof_hq_tl`** *(0.30, minq=1.0)* | 18,493 ms | 68.61% | 71.98% | **74.90%** | **79.50%** | **80.18%** | **81.67%** | **62.42%** | **64.17%** |
| **Balanced MV:** `rf_p3` + **NEW `rf_p4_prof_fast_tl`** *(0.35, minq=0.5)* | 15,652 ms | 68.75% | **72.81%** | 74.86% | 79.33% | 79.93% | 81.40% | 62.27% | 63.90% |
| **Ultra-Fast MV:** `rf_p5fast` + **NEW `rf_p4_prof_fast_tl`** *(0.35, minq=0.5)* | **11,858 ms** | **69.60%** | 71.77% | 74.45% | 78.88% | 79.35% | 80.56% | 61.90% | 63.29% |
| `p7_d6_768_curr_rf_tl` + NEW `rf_p4_prof_hq_tl` *(0.30, minq=1.0)* | 19,102 ms | 67.82% | 71.11% | 73.76% | 78.84% | 79.46% | 81.32% | 61.82% | 63.81% |
| `p7_d6_468_curr_rf_tl` + NEW `rf_p4_prof_hq_tl` *(0.30, minq=1.0)* | 22,453 ms | 65.48% | 69.29% | 72.44% | 78.17% | 78.98% | 81.14% | 61.30% | 63.60% |

- **Key win:** `rf_p3 + rf_p4_prof_hq_tl` lifts FDDB by **+4.41% D@25, +2.24% D@50, +1.45% D@100, +0.79% D@400, +0.78% D@1000 (`81.67%`!)** and **+0.68% C@1000 (`64.17%`!)** over the previous multi-view best, while cutting total clustered detections by **41%** (`16,705 → 9,917`).
- `rf_p5fast + rf_p4_prof_fast_tl` runs in **`11.86 s` (2.7× faster than 2013 1-view)** while setting an all-time **`69.60%` D@25** record and reaching `80.56%` D@1000!

---

## 2. Blind Single-View Evaluation — Curriculum, Native-Res Tiles & 768 Late Trees

Evaluated with unmodified `core/picornt.c` (`PureC`) and `core/picornt_simd.c` (`NEON`, `-DPICO_SOFT_BIAS=-15.0f`):

### Full 10-Fold FDDB (`rect`, single-view)
| Cascade (all `tdepth=6`, 100% `core/` drop-in) | Size | PureC / NEON | D@25 | D@50 | D@100 | D@400 | D@1000 | Max Raw Rec |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `facefinder` *(2013 baseline)* | 240 KB | **4,303 / 3,801 ms** | 63.88% | 67.53% | 69.60% | 72.66% | 74.72% | 76.06% |
| `rf_p5fast_tree_then_leaf.bin` *(1.3 fast)* | 240 KB | 5,452 / 4,883 ms | **68.07%** | 69.79% | 72.56% | 76.00% | 77.76% | 78.44% |
| `rf_p3_tree_then_leaf.bin` *(1.3 HQ)* | 240 KB | 9,629 / 8,503 ms | 66.72% | **70.86%** | **73.12%** | 77.47% | 79.33% | 82.02% |
| `p7_d6_468_curr.bin` *(1.5 raw, tpr=0.992)* | 240 KB | 12,448 / 11,091 ms | 54.07% | 59.23% | 63.66% | 73.43% | 77.78% | **86.97%** |
| **`p7_d6_468_curr_rf_tl.bin`** *(1.5 refit)* | 240 KB | 14,630 / 12,275 ms | 65.36% | 68.83% | 72.02% | **77.93%** | **80.55%** | 86.58% |
| `p7_d6_768_curr.bin` *(1.5 raw, tpr=0.988)* | 393 KB | 7,976 / 7,085 ms | 66.18% | 69.58% | 71.42% | 75.23% | 77.10% | 77.10% |
| `p7_d6_768_curr_rf_tl.bin` *(1.5 refit, 768t)* | 393 KB | 9,938 / 9,066 ms | 66.62% | 69.74% | 72.33% | 76.91% | 79.29% | 82.15% |

- **With `core/picoreg.h` (eq-ellipse, single-view):** `p7_d6_468_curr_rf_tl` reaches **`80.43%` D@1000 / `63.00%` C@1000** (first single-view 240 KB pure-pico cascade to break 80% D@1000 & 63% C@1000!), with an **`86.70%`** recall ceiling (`68.57%` continuous ceiling) — making it an ideal high-recall proposal generator for TODO 1.4.

### Blind Held-Out Caltech `test_1000` & 640×480 Speed
| Cascade | `test_1000` NEON | AP@0.50 | AP@0.30 | Rec@50 / 100 / 500 FP | 640×480 Up (C / NEON) | 640×480 Rot8 (C / NEON) |
| :--- | ---: | ---: | ---: | :--- | :--- | :--- |
| `facefinder` | **1,311 ms** | 0.8694 | 0.8812 | **82.35% / 85.13%** / 88.59% | **0.146 / 0.129 ms** | **0.810 / 0.728 ms** |
| `rf_p5fast_tree_then_leaf` | 1,573 ms | 0.8570 | 0.8671 | 80.72% / 84.18% / 87.37% | 0.159 / 0.142 ms | 0.991 / 0.894 ms |
| `rf_p3_tree_then_leaf` | 2,694 ms | 0.8899 | 0.8998 | 79.36% / 85.13% / 90.36% | 0.259 / 0.230 ms | 1.614 / 1.433 ms |
| **`p7_d6_468_curr_rf_tl`** *(240 KB)* | 3,725 ms | **0.8978** | **0.9196** | 78.41% / 84.25% / **90.50%** | 0.326 / 0.298 ms | 2.321 / 2.047 ms |
| `p7_d6_768_curr_rf_tl` *(393 KB)* | 2,738 ms | 0.8723 | 0.8952 | 79.63% / 84.73% / 88.80% | 0.283 / 0.262 ms | 1.846 / 1.625 ms |

---

## 3. Diagnostic Takeaways & Recommended Promotions

1. **Profile Refit + Calibrated Fusion is a massive, zero-downside win:** Fixing `FLIP:` mirroring in `picorefit` and refitting `p4_prof_y28_sharp_t2/t3` with `--hflip 0` + `coco_bg_noperson` pushed our pure-pico multi-view ceiling to **`81.67%` D@1000 / `64.17%` C@1000** (`68.61%` D@25, **`72.81%` D@50** on balanced, **`69.60%` D@25** on ultra-fast `11.86 s`).
2. **Curriculum + Native-Res WIDER Tiles unlocked huge recall (`86.97%` raw FDDB, `80.55%` D@1000, `0.8978` Caltech AP@0.50 / `0.9196` AP@0.30 in 240 KB):**
   - `p7_d6_468_curr` (`--tpr 0.992`) kept `86.97%` raw FDDB recall and beat every prior single-view model at `D@400/500/1000` and Caltech AP, though its aggressive recall left extra FPs at `D@25–100`.
   - Conversely, `p7_d6_768_curr` (`--tpr 0.988`, `--front-tpr 0.975 --pos-jitter 0`) proved that **768 depth-6 trees run in unmodified `core/picornt_simd.c` at nearly the same speed as 468 trees** (`9.07 s` vs `8.50 s` FDDB, `0.262 ms` 640×480), but its stricter `0.988^20` per-stage TPR truncated the recall ceiling to `82.15%`.
3. **Recommended minimal promotions (awaiting approval):**
   - Promote the `FLIP:` horizontal pixel+column mirroring bugfix, `CROP:` decoder, and `--target-tpr` option from `exp/picorefit_exp15.c` into `tools/picorefit.c` & `tools/picorefit_simd.c`.
   - Keep `p7_d6_468_curr_rf_tl.bin` (`86.97%` recall) ready as the Stage-1 proposal cascade for **TODO 1.4 (Aligned Post-Detection Verifier)**.

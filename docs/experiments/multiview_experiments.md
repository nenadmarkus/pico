# Experiment 1.1: Multi-View Frontal + Profile Cascade (100% v3-Compatible)

## Motivation & Diagnosis
Single-view frontal pico cascades plateau around `72–76%` FDDB Disc@400 primarily because recall collapses at steep yaw angles. Measuring frontal recall across nose-to-bbox-center yaw `yaw_box = (nose_x - (x + 0.5*w)) / w` on 1,293 `WIDER_train` images (using RetinaFace 5-point landmarks) confirms the exact drop-off:

| `\|yaw_box\|` Bin (Approx. Yaw) | `facefinder` (`q≥3`) | `p3_clean_cw.bin` (`q≥3`) |
| :--- | ---: | ---: |
| `[0.00, 0.08)` (0°–15° Frontal) | 83.5% | 86.9% |
| `[0.08, 0.16)` (15°–30°) | 79.5% | 81.1% |
| `[0.16, 0.24)` (~30°–40°) | 65.4% | 72.0% |
| `[0.24, 0.32)` (~45° 3/4) | 53.1% | 63.6% |
| `[0.32, 0.42)` (~60° Half-Profile) | **26.7%** | **44.5%** |
| `[0.42, 1.00)` (~75°–90° Full Profile) | **9.8%** | **29.1%** |

Mixing left and right profiles into a single symmetric cascade floods early stages (`S00..S03`). Instead, we train **one canonical left-facing profile v3 cascade** (`--hflip 0 --sym-frac 0.0`) and detect **right-facing profiles** at runtime via **zero-copy horizontal mirroring** (`flip_sign = -1`, negating horizontal tap offsets `-tc_c`), costing **zero extra model bytes** and **zero image copies** while sharing a single 2×/4× image pyramid across all three views.

---

## Strict Anti-Leakage Data & Training Protocol
- **100% blind to FDDB and Caltech `test_1000`.**
- **Training data ([`exp/make_profile_manifest.py`](../exp/make_profile_manifest.py)):**
  - Uses 90% of `WIDER_train` (`idx % 10 != 0`) joined with RetinaFace 5-point landmarks (`datasets/wider_face/retinaface_train_label.txt`), plus `caltech_train_5592` as background negative-mining images (all Caltech faces marked `-s` ignore).
  - Remaining 10% of `WIDER_train` (`idx % 10 == 0`, 1,037 images / 3,292 faces) is held out strictly as internal validation (`WIDER-Val10`) to select cascade schedule, threshold tightening, merge strategy, and score scale before touching FDDB.
  - **Canonical left-facing alignment:** Clean faces (`invalid==0`, `blur<=1`, `occlusion<=1`, `roll<=30°`, `s>=24`) with `yaw_box <= -0.28` (`yaw_eye <= 0.02`) are kept as left-facing positives (`L = 4,454`). Right-facing profiles (`yaw_box >= +0.28`, `yaw_eye >= -0.02`, `R = 4,621`) are emitted via `FLIP:<img_path>` entries in [`exp/picolrn_fast.c`](../exp/picolrn_fast.c), which flips pixels horizontally in memory and maps `c -> (w - 1) - c`, yielding **9,075 canonical left-facing positives** across 19,828 images.
  - All frontal, opposite-direction, tiny, blurred, or occluded faces are marked `s < 0` ignore (122,354 boxes) so hard-negative mining targets genuine background clutter instead of fighting 3/4 or frontal faces.
- **Training ([`exp/picolrn_fast.c`](../exp/picolrn_fast.c)):**
  - `p4_prof_y28.bin` (476 trees, 243 KB): facefinder 24-stage schedule, `--loss logit --shrink 0.5 --tpr 0.988 --early-nrands 2048 --nrands 512 --pos-jitter 3 --hflip 0 --sym-frac 0.0`.
  - `p4_prof_y28_sharp.bin` (507 trees, 259 KB): sharper rejection (`--tpr 0.982 --fpr 0.35 --shrink 0.75 --leaf-l2 4.0`, schedule `2,2,2,3,4,4,6,8,8,12,16,24,32,48,64,80,96,96`), restoring tree-0 (`-0.734`) and tree-2 (`-1.324`) thresholds so `core/picornt.c`'s 64-bit `pass_mask0` filter rejects background windows at tree 0 (`1.51×` free speedup).
  - **Drop-in self-calibrated v3 binaries:** On internal `WIDER-Val10`, unified raw pooling into `cluster_detections()` (`merge_mode=0`) with `prof_scale = 0.40` outperformed separate per-view clustering + cross-view NMS (`merge_mode=1`). Multiplying every leaf LUT and threshold in the v3 binary by `0.40` preserves bit-identical accept/reject decisions while scaling output confidence `q` natively (`prof_scale = 1.0`, zero runtime scaling code):
    - [`exp/cascades/p4_profile_left_fast.bin`](../exp/cascades/p4_profile_left_fast.bin) (259 KB, 507 trees — `t3`-tightened + `0.40×` baked)
    - [`exp/cascades/p4_profile_left_hq.bin`](../exp/cascades/p4_profile_left_hq.bin) (259 KB, 507 trees — `t2`-tightened + `0.40×` baked)

---

## Internal Validation (`WIDER-Val10`, 203-img slice, 830 faces, blind to FDDB)

| Configuration | Tot Time (`F + P_LR`) | Rec@FP=100 | Rec@FP=250 | Rec@FP=500 | Rec@FP=1000 | Half `[.28,.40)` @500 | Full `[.40+]` @500 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `p3_clean_cw_t3` (frontal only) | 3.53 s | 50.36% | 63.01% | 67.59% | 71.45% | 41.0% | 30.1% |
| `p4_prof_y28_sharp` (profile L+R only) | 13.39 s | 28.31% | 45.78% | 55.06% | 63.25% | **71.0%** | **64.5%** |
| `p3_clean_cw_t3 + p4_prof_y28_sharp_t2` (`ps=0.40`) | 9.31 s (`3.47+5.83`) | 49.52% | **66.14%** | **73.73%** | **78.19%** | 65.0% | 59.1% |
| `p3_clean_cw_t3 + p4_prof_y28_sharp_t3` (`ps=0.40`) | **7.43 s** (`3.45+3.97`) | **50.72%** | 65.90% | 72.89% | 77.23% | 59.0% | 53.8% |

---

## Blind Full 10-Fold FDDB Results (2,845 images, 5,171 faces)

Measured single-threaded on Apple Silicon `aarch64` (`gcc 13.3 -O3`) via [`exp/bench_fddb_multiview.c`](../exp/bench_fddb_multiview.c) and [`exp/picornt_mv.c`](../exp/picornt_mv.c) (reusing unmodified [`core/picornt.c`](../core/picornt.c)). Raw logs: [`bench/results/exp_multiview_fddb.txt`](../bench/results/exp_multiview_fddb.txt) and [`bench/results/exp_multiview_fddb_best.txt`](../bench/results/exp_multiview_fddb_best.txt).

### Standard Setting (`scale=1.1, min=24, stride=0.1`)

| Configuration (Frontal + Profile L/R + Optional `core/picoreg.h`) | FDDB Time | vs 2013 | Disc@25 | Disc@50 | Disc@100 | Disc@400 | Disc@1000 | Cont@400 | Cont@1000 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2013 `picornt_original` + `facefinder` *(1-view)* | 31,914 ms | 1.00× | 55.44% | 63.72% | 67.57% | 72.09% | 74.01% | 48.13% | 49.40% |
| `core/picornt.c` + `facefinder` *(1-view)* | 3,764 ms | 8.48× | 63.53% | 67.45% | 69.39% | 72.29% | 74.38% | 47.97% | 49.62% |
| `core/picornt.c` + `p3_clean_cw_t3` *(1-view)* | 5,492 ms | 5.81× | 63.80% | 66.99% | 69.74% | 74.45% | 76.85% | 50.00% | 51.84% |
| `core/picornt.c` + `p3_clean_cw` *(1-view)* | 9,296 ms | 3.43× | 64.09% | 66.78% | 70.12% | 75.67% | 78.09% | 50.93% | 52.74% |
| `p4_prof_y28_sharp_t2` *(profile L+R only, ablation)* | 8,574 ms | 3.72× | 19.45% | 26.94% | 31.66% | 44.50% | 51.79% | 30.02% | 35.35% |
| **`ff_a1_q01_m00` + `p4_profile_left_fast`** *(3-view)* | **9,439 ms** | **3.38×** | 67.32% | 71.75% | 74.22% | 78.19% | 80.02% | 52.27% | 53.68% |
| **`facefinder` + `p4_profile_left_fast`** *(3-view, baked)* | **9,646 ms** | **3.31×** | 67.32% | 71.80% | **74.42%** | 78.19% | 80.00% | 52.29% | 53.67% |
| **`ff_b1_s18_l010_fp15` + `p4_profile_left_fast`** *(3-view)* | **10,184 ms** | **3.13×** | **68.21%** | **71.82%** | 74.26% | **78.40%** | 80.10% | 52.44% | 53.80% |
| **`facefinder` + `p4_profile_left_hq`** *(3-view)* | 12,398 ms | 2.57× | 66.16% | 71.15% | 74.18% | **78.50%** | 80.16% | 52.64% | 53.94% |
| `p3_clean_cw_t3` + `p4_prof_y28_sharp_t3` *(3-view)* | 11,031 ms | 2.89× | 64.30% | 67.94% | 71.30% | 76.68% | 78.98% | 51.65% | 53.43% |
| `p3_clean_cw` + `p4_prof_y28_sharp_t2` *(3-view)* | 17,994 ms | 1.77× | 64.59% | 68.19% | 71.36% | 77.55% | 80.12% | 52.43% | 54.35% |
| **`facefinder` + `p4_profile_left_fast` + `reg_5x32` (rect)** | 9,740 ms | 3.28× | 65.52% | 69.58% | 73.24% | 77.72% | 79.52% | 58.00% | 59.46% |
| **`facefinder` + `p4_profile_left_fast` + `reg_5x32` (eq-ell)** | **9,693 ms** | **3.29×** | 65.52% | 69.70% | 73.49% | 77.86% | 79.73% | **61.04%** | **62.55%** |
| **`ff_b1_s18` + `p4_profile_left_hq` + `reg_5x32` (eq-ell)** | 12,808 ms | 2.49× | 64.77% | 69.87% | 73.78% | **78.36%** | **80.31%** | **61.36%** | **63.00%** |
| `p3_clean_cw` + `p4_prof_y28_sharp_t2` + `reg_5x32` (eq-ell) | 18,121 ms | 1.76× | 64.59% | 67.96% | 70.88% | 77.63% | 80.22% | 60.86% | 62.85% |

### Paper Setting (`scale=1.2, min=24, stride=0.1`)

| Configuration | FDDB Time | vs 2013 `s=1.2` | Disc@50 | Disc@100 | Disc@400 | Disc@1000 | Cont@400 | Cont@1000 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2013 `picornt_original` + `facefinder` *(1-view)* | 17,929 ms | 1.00× | 62.81% | 66.16% | 69.99% | 72.38% | 46.52% | 48.09% |
| `core/picornt.c` + `facefinder` *(1-view)* | 2,408 ms | 7.45× | 63.86% | 66.78% | 70.53% | 72.46% | 46.68% | 48.10% |
| **`facefinder` + `p4_profile_left_fast`** *(3-view)* | **5,529 ms** | **3.24×** | **68.81%** | **71.55%** | **75.30%** | **77.37%** | 50.18% | 51.93% |
| **`facefinder` + `p4_profile_left_fast` + `reg_5x32` (eq-ell)** | **5,516 ms** | **3.25×** | 68.21% | 70.82% | 74.96% | 77.05% | **58.93%** | **60.79%** |

---

## Blind Caltech `test_1000` & 640×480 Throughput

Raw logs: [`bench/results/exp_multiview_caltech.txt`](../bench/results/exp_multiview_caltech.txt) and [`bench/results/exp_multiview_fddb_best.txt`](../bench/results/exp_multiview_fddb_best.txt).

| Configuration | Caltech `test_1000` AP@0.50 | Caltech AP@0.30 | Rec@100FP / 500FP | 640×480 `s=1.2, min=100` (ms/img) | 640×480 FPS (1-thread) |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `facefinder` *(1-view)* | 0.8603 | 0.8719 | 84.86% / 87.51% | 0.133 ms | 7,524 FPS |
| **`facefinder` + `p4_profile_left_fast`** *(3-view)* | **0.8674** (+0.71%) | **0.8836** (+1.17%) | **85.06% / 88.53%** | **0.281 ms** (`0.132+0.149`) | **3,561 FPS** |
| **`ff_a1_q01_m00` + `p4_profile_left_fast`** *(3-view)* | — | — | — | **0.270 ms** (`0.122+0.148`) | **3,697 FPS** |
| `facefinder` + `p4_profile_left_hq` *(3-view)* | — | — | — | 0.341 ms (`0.132+0.209`) | 2,930 FPS |
| `p3_clean_cw` + `p4_prof_y28_sharp_t2` *(3-view)* | 0.8695 | 0.8901 | 81.13% / 88.39% | — | — |

---

## Key Takeaways
1. **Specialist complementarity beats generalist mixing:** Pairing an ultra-clean frontal specialist (`facefinder` or recalibrated `ff_b1_s18_l010_fp15.bin`) with the canonical left/right profile specialist (`p4_profile_left_fast.bin`) outperforms pairing `p3_clean_cw` + profile by **+1–4% at low FP (`FP=25..400`)** at almost **2× lower latency** (`9.65 s` vs `17.99 s`), because `facefinder` avoids WIDER frontal false positives while `p4_profile_left_fast` covers the 45°–90° yaw regime cleanly.
2. **All-3-views still >3× faster than 2013 single-view:** Running Frontal + Left-Profile + Right-Profile finishes all 2,845 FDDB images in **`9.65 s` (`3.39 ms/img`, 3.31× faster than 2013)** at `s=1.1` and **`5.53 s` (`1.94 ms/img`)** at `s=1.2`, while hitting **`3,561–3,697 FPS`** on 640×480 single-threaded CPU.
3. **100% v3-compatible & modular:** Zero modifications to `core/picornt.c` or the v3 cascade format. Baking `0.40×` into the profile binary lets standard `cluster_detections()` fuse all three views directly, and combining with optional `core/picoreg.h` (Experiment 1.2) pushes FDDB to **78.36% Disc@400 / 80.31% Disc@1000 / 61.36% Cont@400 / 63.00% Cont@1000** (`+13.23%` Cont@400 over 2013).

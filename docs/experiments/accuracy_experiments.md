# Accuracy & Clustering Experiments on FDDB (`exp/`)

Goal: Improve **FDDB** (2,845 images, 5,171 faces) Discrete & Continuous ROC using the existing 239 KB `facefinder` cascade (zero retraining, pure portable C11, zero heap allocations), keeping all changes minimal and general (cross-checked on held-out Caltech `test_1000`).

## 1. Error Analysis on FDDB Fold 1 (515 faces)
Running baseline `find_objects` (`min=24, s=1.1, t=0.1`) + original `cluster_detections`:
- **38 near-misses (`0.25 <= IoU < 0.50`, 7.4% of all faces):** Faces already detected by `facefinder` that barely missed the `0.50` IoU bar due to unweighted box averaging (`1/k` lets weak peripheral hits pull the box off-center) and single-linkage crowd chaining (`IoU > 0.3` connected components).
- **10/10 missed faces tilted > 20°** (100% miss rate for upright-only scans).
- **16/20 missed tiny faces (`2*rb < 24 px`)**.
- **Nested false positives:** Small detections on eyes/nose/mouth inside a larger face box have low IoU (`~0.10`) so IoU clustering never merges them, yet `IoMin = inter / min(area1, area2) > 0.75`.
- **Geometry vs. FDDB ellipses:** Median `(gt_cy - det_r)/s = -0.050`, `(2*ra)/s = 1.31`, `(2*rb)/s = 0.86` (tall vertical ellipse vs. square detection box).

## 2. Pure Clustering & Scoring Improvements (`exp/picornt_v11_cluster.c` / `exp/picornt_v12_multiview.c`)
Zero extra detection scan cost (`raw_dets = 46,521` identical to baseline; clustering is ~2.4–2.9 ms across all 2,845 FDDB images — faster than original `3.7 ms`!).

### Three Minimal Changes to `cluster_detections`
1. **Confidence-weighted box averaging (`w = q`):** Replaces `sumrs/k, sumcs/k, sumss/k` with `sum(q*r)/sum(q)` (~3 LOC). Pulls each clustered box onto the high-confidence center instead of letting weak peripheral hits drag it off-center.
2. **Peak-centered greedy clustering (`CLUST_MODE=1`, `IoU > 0.30`):** Sorts raw detections by descending `q` and clusters only direct neighbors of each peak (eliminating transitive single-linkage chaining in crowds and eliminating recursive `ccdfs` stack overflow).
3. **Nested-box containment suppression (`IoMin > 0.75`, `q *= 0.20`):** Demotes weaker detections mostly contained inside a stronger face box (~12 LOC).

### Full 10-Fold FDDB Ablation (`min=24, s=1.1, t=0.1, rect`, 2,845 imgs, 5,171 faces)

| Clustering Variant | FDDB Time | FP <= 25 (Disc/Cont) | FP <= 50 (Disc/Cont) | FP <= 100 (Disc/Cont) | FP <= 200 (Disc/Cont) | FP <= 400 (Disc/Cont) |
|---|---:|---:|---:|---:|---:|---:|
| Baseline `core/picornt.c` (`CC 0.30, W0`) | 31,914 ms | 55.44% / 36.71% | 63.72% / 42.27% | 67.57% / 44.88% | 70.53% / 46.94% | 72.09% / 48.13% |
| `CC 0.30 + q-weighted (W1)` | 4,202 ms (**7.6×**) | — | **66.35% / 43.71%** (+2.63%) | **69.10% / 45.56%** (+1.53%) | 71.30% / 47.12% | 72.62% / 48.13% |
| `CC 0.30 + W1 + IoMin=0.75` | 4,230 ms (**7.5×**) | 62.12% / 40.89% | **67.09% / 44.21%** (+3.37%) | **69.95% / 46.15%** (+2.38%) | 71.59% / 47.35% | 72.77% / 48.31% |
| **`PEAK 0.30 + W1 + IoMin=0.75`** | **4,265 ms (7.5×)** | **64.90% / 42.69%** (+9.46%) | **67.57% / 44.49%** (+3.85%) | **70.35% / 46.35%** (+2.78%) | **72.02% / 47.57%** (+1.49%) | **73.16% / 48.50%** (+1.07%) |

*Note on speed:* `exp/picornt_v12_multiview.c` (622 LOC) also ran **20% faster** than `v6` (`4,202 ms` vs. `5,030 ms`, **7.60×** over baseline) because using a compact `for(int lv=1; lv<6; ++lv)` loop inside `eval_tree6_8x` cut code size by 29% and stack spills by 36%.

### Generalization Cross-Check on Caltech `test_1000` (1,000 imgs, 1,473 faces)
- Baseline `core/picornt.c`: `10,508 ms`, `AP@0.50 = 0.8659`, `Rec@50FP = 80.92%`, `F1@q>=5 = 88.70%` (TP 1225, FP 64).
- `PEAK 0.30 + W1 + IoMin=0.75`: **`1,468 ms` (7.16×)**, **`AP@0.50 = 0.8710` (+0.51%)**, **`Rec@50FP = 82.28%` (+1.36%)**, **`F1@q>=5 = 89.20%` (+0.50%, TP 1231, FP 56)**.

*(Also tested on Fold 1: alternative score exponents `q^1.5`, `q^2`, `sum+2*max`, and higher `PEAK` IoU `0.40–0.50` — all slightly trailed `sum(q)` with `IoU = 0.30`.)*

## 3. Multi-View Accuracy Boosters (`exp/picornt_v12_multiview.c`, 622 LOC)
Leveraging our **7.5×** single-view speedup to run richer views while still staying **2×–4× faster than baseline `core/picornt.c`**:

1. **Zero-Copy Horizontal-Flip Cascade Ensemble (`USE_FLIP=1`, 2× views):**
   - Simply negates horizontal test offsets (`-tc[1], -tc[3]`) during per-scale offset precomputation (**zero image copy, zero extra memory**).
   - Cancels left-right cascade asymmetry, asymmetric lighting, and slight yaw while doubling raw evidence on real faces.
2. **Slight-Tilt Multi-Angle Ensemble (`TILT_STEP=1`, ±11.25° = `±1/32`):**
   - Adds `+11.25°` and `-11.25°` rotated views (outperformed `±22.5°` on Fold 1 because it bridges upright-to-tilted faces smoothly without adding excess background FPs).

### Full 10-Fold FDDB Multi-View Results (`min=24, s=1.1, t=0.1, rect`, 2,845 imgs, 5,171 faces)

| Variant | FDDB Time (vs Base) | FP <= 25 (Disc/Cont) | FP <= 50 (Disc/Cont) | FP <= 100 (Disc/Cont) | FP <= 200 (Disc/Cont) | FP <= 400 (Disc/Cont) |
|---|---:|---:|---:|---:|---:|---:|
| Baseline `core/picornt.c` | 31,914 ms (1.00×) | 55.44% / 36.71% | 63.72% / 42.27% | 67.57% / 44.88% | 70.53% / 46.94% | 72.09% / 48.13% |
| `PEAK 0.30 + W1 + IoMin` (1 view) | **4,265 ms (7.48×)** | 64.90% / 42.69% | 67.57% / 44.49% | 70.35% / 46.35% | 72.02% / 47.57% | 73.16% / 48.50% |
| **`FLIP (2x) + PEAK + W1 + IoMin`** | **8,745 ms (3.65×)** | **64.40% / 42.44%** | **69.85% / 46.03%** (+6.13%) | **71.36% / 47.09%** (+3.79%) | **73.47% / 48.61%** (+2.94%) | **74.92% / 49.71%** (+2.83%) |
| `FLIP (2x) + CC + W1 + IoMin, min=18` | 13,474 ms (2.37×) | — | 68.73% / 45.36% | 71.34% / 47.11% | 73.33% / 48.54% | 74.88% / 49.69% |
| **`FLIP + TILT ±11.25° (4x) + PEAK + W1 + IoMin`** | **16,826 ms (1.90×)** | **66.37% / 43.88%** (+10.93%) | **69.99% / 46.35%** (+6.27%) | **72.11% / 47.83%** (+4.54%) | **74.01% / 49.20%** (+3.48%) | **75.61% / 50.39%** (+3.52%) |

### Note on FDDB Ellipse Shape (`--det-shape ellipse`, `ra=0.60*s, rb=0.45*s`)
Under FDDB's elliptical detection protocol (`readme.txt` Sec. 3.4b), continuous ROC rises by **+8% absolute** (`flip_ellipse`: **53.18% Cont @ 50 FP, 57.89% Cont @ 400 FP** vs. `48.13%` square baseline) because FDDB ground truth is vertical ellipses rather than squares. All headline tables above keep strict `rect` evaluation for direct apples-to-apples comparison with arXiv:1305.4537 Figs. 4 & 5.

## Summary of Recommended Promotion Candidates
1. **Free accuracy upgrade (`cluster_detections` only, ~45 LOC, 0% runtime cost):** `PEAK 0.30 + q-weighted averaging + IoMin=0.75` gives **+9.5% @ 25 FP, +3.85% @ 50 FP, +2.78% @ 100 FP, +1.07% @ 400 FP** on full FDDB AND **+0.51% AP / +0.50% F1** on Caltech `test_1000`.
2. **High-accuracy zero-copy flip (`USE_FLIP=1` + improved clustering):** **+6.13% @ 50 FP, +3.79% @ 100 FP, +2.83% @ 400 FP** on full FDDB (74.92% @ 400 FP — surpassing Li et al.'s SURF cascade in Fig. 4 of the paper!) while still running **3.65× faster** than baseline `core/picornt.c`.
3. **Max accuracy (`FLIP + TILT ±11.25°` + improved clustering):** **75.61% Disc / 50.39% Cont @ 400 FP** (+6.27% @ 50 FP, +3.52% @ 400 FP) while still **1.90× faster** than baseline `core/picornt.c`.

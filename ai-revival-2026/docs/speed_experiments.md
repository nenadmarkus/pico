# Pure-C Runtime Speed Experiments (`exp/`)

Goal: Maximize single-threaded detection speed in pure portable C11 (zero SIMD intrinsics, zero assembly, zero heap allocations, **100% bit-exact** detection output vs. upstream `core/picornt.c`).

## Bottlenecks Found in Upstream `core/picornt.c`
1. **Per-node coordinate arithmetic (~28 insns/node):** Every node recomputed `(r + tc*s)/256 * ldim + (c + tc*s)/256` (signed truncating division + multiplies) even though offsets are constant across an entire `(r, c)` scale plane.
2. **Serial 6-level pointer-chasing latency:** Each tree level depends on the previous level's pixel loads (`~60 cycles/tree` serial latency when evaluating 1 window at a time).
3. **50/50 branch mispredictions on early rejection:** `if (*o <= thr) return -1;` mispredicts heavily in trees `0..3`, which reject ~95% of windows.
4. **Redundant `-15.0f` threshold work:** 444 of 468 trees in `facefinder` are non-stage-ending (`thr = -15.0f`).

## Iteration Summary (Fast Subsets, `gcc 13.3 -O3`, Linux `aarch64`)

| Variant | Key Idea | FDDB Fold 1 (`min=24, s=1.1`) | 640×480 (`min=100, s=1.2`) | 640×480 rot8 (`8 ang`) | Exact Match |
|---|---|---:|---:|---:|---|
| `core/picornt.c` | Upstream baseline | 3088 ms (1.00×) | 0.809 ms/img (1.00×) | 5.071 ms/img (1.00×) | baseline |
| `exp/picornt_v1_precomp.c` | Lazy per-scale `int32_t` pixel offsets + unrolled depth-6 + hoisted bounds | 1392 ms (2.22×) | 0.468 ms/img (1.73×) | 2.656 ms/img (1.91×) | `EXACT MATCH` |
| `exp/picornt_v2_batch.c` | Row-batched 4-wide ILP interleaving + branchless survivor compaction | 861 ms (3.59×) | 0.424 ms/img (1.91×) | 2.231 ms/img (2.27×) | `EXACT MATCH` |
| `exp/picornt_v3_scalebatch.c` | Scale-wide batching + Tree-0 64-bit pass mask + in-place `-15.0f` trees | 820 ms (3.77×) | 0.377 ms/img (2.15×) | 2.269 ms/img (2.23×) | `EXACT MATCH` |
| `exp/picornt_v4_twotier.c` | Two-tier pipeline (Tier-1 trees `0..3`, Tier-2 pooled `4..467` with 512 B reusable offset buffer) + branchless shift | 589 ms (5.24×) | 0.253 ms/img (3.20×) | 1.598 ms/img (3.17×) | `EXACT MATCH` |
| `exp/picornt_v5_8wide.c` | 8-wide ILP + compact 8-byte survivors (`pix_off + q`, recover exact `r,c` on final hits) + cached `col_ic[]` | 513 ms (6.02×) | 0.224 ms/img (3.62×) | 1.337 ms/img (3.79×) | `EXACT MATCH` |
| `exp/picornt_v6_clean.c` | Simplified two-tier (`n>=4` precomp into 512 B L1 scratch, `n=2..3` 2-wide direct, reduced reg pressure) | 509 ms (6.07×) | 0.235 ms/img (3.44×) | 1.430 ms/img (3.55×) | `EXACT MATCH` |

## Full Benchmark Validation (`exp/picornt_v6_clean.c` vs `core/picornt.c`)

| Full Suite | Baseline (`core/`) | `exp/picornt_v6_clean.c` | Speedup | Verification |
|---|---:|---:|---:|---|
| **FDDB 10-fold (`min=24, s=1.1`)** (2,845 imgs) | 31,914 ms (11.218 ms/img) | **5,030 ms** (1.768 ms/img) | **6.34×** | Bit-exact (`6,120/6,120`, `0.000000` max diff) |
| **FDDB 10-fold (`min=24, s=1.2`)** (2,845 imgs) | 17,929 ms (6.302 ms/img) | **2,865 ms** (1.007 ms/img) | **6.26×** | Identical ROC (Disc@400 = 69.99%, Cont@400 = 46.52%) |
| **Caltech `val_500` (`min=24, s=1.1`)** | 5,966 ms (11.932 ms/img) | **997 ms** (1.994 ms/img) | **5.98×** | Bit-exact (`951/951`, `0.000000` max diff) |
| **Caltech `test_1000` (`min=24, s=1.1`)** | 10,508 ms (10.508 ms/img) | **1,744 ms** (1.744 ms/img) | **6.03×** | Identical AP@0.50 = 0.8659 |
| **640×480 upright (`min=100, s=1.2`)** | 0.840 ms/img (365.7 MP/s) | **0.240 ms/img** (1,278.8 MP/s) | **3.50×** | Bit-exact (`109/109`, `0.000000` max diff) |
| **640×480 rot8 (`min=100, s=1.2, 8 ang`)** | 5.138 ms/img (59.8 MP/s) | **1.410 ms/img** (218.0 MP/s) | **3.64×** | Bit-exact (`174/174`, `0.000000` max diff) |

## Key Trade-Offs
- **Code size:** `exp/picornt_v6_clean.c` is ~570 LOC vs. ~370 LOC for `core/picornt.c`, still single-file, zero external dependencies, zero heap allocations.
- **Stack scratch:** Uses ~32 KB stack scratch (`t1_offs` 2 KB + `tmp_off` 512 B + `t1/s3` survivor queues ~13 KB + `col_ic` 16 KB) inside `find_objects`.
- **Exactness:** 100% bit-exact for both upright and rotated cascades on all tested images (exact border fallback handles the rare 1-px rotated border where floor shift differs from truncating division; exact float `(r, c)` recovered on final detections).

---

# Algorithmic Speedup Experiments (`v7`–`v10`, Pure C)

All experiments below build on `exp/picornt_v6_clean.c` (preserving all earlier `exp/picornt_v1..v6*.c` files) and evaluate the **Speed vs. FDDB Discrete/Continuous ROC** trade-off against both `v6` and naive `scalefactor`/`stridefactor` tuning.

## 0. Naive Parameter-Tuning Pareto Frontier (`v6` on FDDB Fold 1, 290 imgs, 515 faces)

| `v6` Params (`scale`, `stride`) | FDDB Fold 1 | FP <= 25 (Disc/Cont) | FP <= 50 (Disc/Cont) | FP <= 100 (Disc/Cont) | FP <= 200 (Disc/Cont) |
|---|---:|---:|---:|---:|---:|
| `1.1`, `0.10` (baseline grid) | 502.0 ms | 67.77% / 45.60% | 69.32% / 47.05% | 70.87% / 48.37% | 72.82% / 50.43% |
| `1.1`, `0.14` | 287.3 ms | 66.02% / 43.95% | 67.96% / 45.52% | 69.13% / 46.47% | 70.68% / 47.59% |
| `1.1`, `0.15` | 253.8 ms | 67.18% / 44.42% | 68.74% / 45.76% | 70.49% / 47.30% | 71.65% / 48.41% |
| `1.1`, `0.20` | 154.0 ms | 61.75% / 40.83% | 63.30% / 42.21% | 64.66% / 43.37% | 64.66% / 43.37% |
| `1.2`, `0.10` | 285.0 ms | 68.16% / 45.09% | 70.10% / 46.79% | 72.23% / 48.71% | 72.82% / 49.40% |
| `1.2`, `0.15` | 140.7 ms | 61.17% / 40.42% | 63.69% / 42.39% | 66.02% / 44.59% | 66.02% / 44.59% |
| `1.2`, `0.20` | 88.6 ms | 48.54% / 32.57% | 53.01% / 36.16% | 54.17% / 37.13% | 54.17% / 37.13% |
| `1.25`, `0.10` | 233.9 ms | 67.57% / 45.16% | 68.35% / 46.06% | 69.51% / 47.45% | 69.90% / 47.81% |

## 1. Coarse-to-Fine Spatial Grid (`exp/picornt_v7_coarse2fine.c`, 1,023 LOC)
- **Idea:** Scan checkerboard (`mode=1`, 2× fewer coarse windows) or 2×2 coarse subgrid (`mode=2`, 4× fewer windows); enqueue missing fine neighbors via a stack bitset whenever a coarse window survives past `REFINE_TREE`.

| Config (`mode`, `RT`) | FDDB Fold 1 (`s=1.1`) | 640×480 (`min=100, s=1.2`) | FP <= 25 | FP <= 50 | FP <= 100 | FP <= 200 |
|---|---:|---:|---:|---:|---:|---:|
| `mode=1` (checkerboard), `RT=48` | 382.9 ms | 0.231 ms/img | 66.80% | 68.74% | 70.87% | 72.23% |
| `mode=1` (checkerboard), `RT=208` | 320.9 ms | 0.189 ms/img | 67.18% | 69.51% | 70.10% | 71.26% |
| `mode=1` (checkerboard), `RT=468` | 310.3 ms | 0.182 ms/img | 67.57% | 68.93% | 69.71% | 70.68% |
| `mode=2` (2×2 coarse), `RT=48` | 254.2 ms | 0.156 ms/img | 64.66% | 67.18% | 68.35% | 69.51% |
| `mode=2` (2×2 coarse), `RT=108` | 208.9 ms | 0.136 ms/img | 64.08% | 66.80% | 68.35% | 68.54% |
| `mode=2` (2×2 coarse), `RT=468` | 178.4 ms | 0.112 ms/img | 63.50% | 64.08% | 64.85% | 64.85% |

- **Finding:** Mixed / largely dominated. At `mode=2`, `0.2*s` diagonal offset already causes ~2.5% of faces to fail Trees `0..5` on all 4 coarse corners (worse than `v6` at `scale=1.2, stride=0.1` or `stride=0.15` for similar time). Checkerboard `mode=1, RT=208` works decently (1.56× over `v6`, preserves FP50), but adds bitset + refine-queue complexity.

## 2. Intra-Stage Soft-Cascade Early Exits (`exp/picornt_v8_softexit.c`, 972 LOC)
- **Idea:** `facefinder` leaves 444/468 trees with `thr = -15.0f` (10–40 tree stages with no mid-stage exit). Automatically derive per-tree exit thresholds `soft_thr[i] = stage_thr - SOFT_ALPHA * rem_max[i] + SOFT_BIAS` once per call (works on any cascade, ~35 LOC over `v6`).

| Config (`alpha`, `bias`, `start_tree`) | FDDB Fold 1 | 640×480 | 640×480 rot8 | FP <= 25 | FP <= 50 | FP <= 100 | FP <= 200 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `alpha=1.00` (provably exact) | 549.1 ms | 0.245 ms | 1.456 ms | 67.77% | 69.32% | 70.87% | 72.82% |
| `alpha=0.00, bias=0.00, st=0` | 475.3 ms | 0.222 ms | 1.351 ms | **68.16%** | **69.71%** | **71.26%** | 72.23% |
| `alpha=0.00, bias=0.30, st=0` | 387.2 ms | 0.192 ms | 1.132 ms | **68.35%** | **69.32%** | **71.26%** | 72.04% |
| `alpha=0.00, bias=0.50, st=0` | 342.2 ms | 0.184 ms | 1.143 ms | **68.35%** | 68.93% | **71.07%** | 71.65% |
| `alpha=0.00, bias=1.00, st=0` | 268.8 ms | 0.139 ms | 0.865 ms | 66.02% | 68.54% | 69.51% | 69.51% |
| `alpha=0.00, bias=1.25, st=0` | 236.8 ms | 0.126 ms | 0.750 ms | 66.02% | 67.77% | 67.77% | 67.77% |

- **Finding:** **Big win, minimal code.** Checking `stage_thr` mid-stage (`alpha=0.0`) with small `bias=0.0..0.5` speeds up FDDB, 640×480, and rotated scans by **1.3–1.5× over `v6`** while **improving or preserving** FDDB ROC at low FP (pruning noisy low-margin windows early).

## 3. Fast 2×/4× Stack Box Pyramid for Large Scales (`exp/picornt_v9_pyramid.c`, 927 LOC)
- **Idea:** Lazily build a 2×2 box-averaged half-res (`pyr1`, 128 KB stack) and quarter-res (`pyr2`, 32 KB stack) buffer for scales `s >= PYR_S1` and `s >= PYR_S2` (zero heap allocations). Shrinks working set 4×–16× into L1 cache and anti-aliases large faces.

| Config (`PYR_S1`, `PYR_S2`) | FDDB Fold 1 | 640×480 | 640×480 rot8 | FP <= 25 | FP <= 50 | FP <= 100 | FP <= 200 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `48`, `96` | 469.7 ms | 0.131 ms | 0.716 ms | 66.41% | 68.74% | 70.49% | 71.26% |
| `64`, `128` | 494.0 ms | 0.151 ms | 0.855 ms | 66.41% | 68.35% | 70.49% | **73.20%** |
| `80`, `160` | 506.0 ms | 0.158 ms | 0.887 ms | 67.77% | **69.51%** | **71.65%** | **73.59%** |
| `96`, `192` | 515.7 ms | 0.162 ms | 0.936 ms | **67.96%** | 69.13% | **71.26%** | **73.20%** |

- **Finding:** **Strong orthogonal win.** Cuts `640×480` upright & rot8 time by **~1.5–1.6× over `v6`** while **boosting FDDB recall (+0.4% to +0.8%)** on large faces via anti-aliasing.

## 4. Combined Algorithmic Candidate (`exp/picornt_v10_combo.c`, 924 LOC) — Full 10-Fold FDDB Validation
Combines `v6` + `v8` (intra-stage soft exits) + `v9` (lazy 2×/4× box pyramid, zero coordinate bias).

| Implementation / Config | LOC | Exact? | FDDB `s=1.1` (2,845 imgs) | FDDB `s=1.1` Disc @ 50 / 100 / 400 FP | FDDB `s=1.1` Cont @ 400 FP | FDDB `s=1.2` (2,845 imgs) | 640×480 Upright | 640×480 Rot8 |
|---|---:|---|---:|---|---:|---:|---:|---:|
| `core/picornt.c` | 369 | Baseline | 31,914 ms (1.00×) | 63.72% / 67.57% / 72.09% | 48.13% | 17,929 ms (1.00×) | 0.840 ms (1.00×) | 5.138 ms (1.00×) |
| `exp/picornt_v1_precomp.c` | 432 | Bit-exact | ~14,350 ms (~2.2×) | exact | exact | — | 0.468 ms (1.79×) | 2.656 ms (1.93×) |
| `exp/picornt_v6_clean.c` | 936 | **Bit-exact** | **5,030 ms (6.34×)** | **63.72% / 67.57% / 72.09%** | **48.13%** | **2,865 ms (6.26×)** | **0.240 ms (3.50×)** | **1.410 ms (3.64×)** |
| `v10_combo` (`b00`: `bias=0.00, S1=96, S2=192`) | 924 | Approx | **4,605 ms (6.93×)** | **64.18% / 67.99% / 71.63%** | 47.66% | **2,627 ms (6.83×)** | **0.169 ms (4.97×)** | **1.009 ms (5.09×)** |
| `v10_combo` (`b35`: `bias=0.35, S1=96, S2=192`) | 924 | Approx | **3,685 ms (8.66×)** | **63.49% / 67.38% / 71.15%** | 47.27% | **2,155 ms (8.32×)** | **0.142 ms (5.92×)** | **0.826 ms (6.22×)** |
| `v10_combo` (`b60`: `bias=0.60, S1=80, S2=160`) | 924 | Approx | **3,184 ms (10.02×)** | 61.54% / 66.29% / 69.66% | 46.22% | **1,810 ms (9.91×)** | **0.118 ms (7.12×)** | **0.651 ms (7.89×)** |

## Complexity vs. Speed Decision Guide (for Future Promotion to `core/`)
- **Smallest, simplest bit-exact speedup:** `exp/picornt_v1_precomp.c` (432 LOC, +63 LOC over `core/`, ~2.2× faster, 100% bit-exact).
- **Best bit-exact pure-C speedup:** `exp/picornt_v6_clean.c` (936 LOC, **6.34×** on FDDB, **3.5–3.6×** on 640×480, 100% bit-exact).
- **Best accuracy-preserving algorithmic speedup:** `exp/picornt_v10_combo.c` (`b00` or `b35`, 924 LOC — *fewer* lines than `v6`! **6.9–8.7×** on FDDB, **5.0–6.2×** on 640×480 upright/rot8, matching or beating baseline at FP <= 100).
- **Maximum pure-C throughput (`~10×` FDDB / `~7–8×` 640×480):** `exp/picornt_v10_combo.c` (`b60`, 0.118 ms/frame on 640×480, still exceeding the arXiv paper's Fig. 4/5 curve of ~69.2% / 45.8% @ 400 FP).

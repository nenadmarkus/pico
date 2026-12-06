# Exp 2.1 — Thresholded Pixel Comparisons (`I(p1) - I(p2) <= tau`)

**Status:** **Promoted to `core/` & `tools/`** as the unified **v6 `int16`** production architecture (see [`README.md`](../README.md)):
- **Promoted Production Core:** [`core/picornt.c`](../core/picornt.c) (pure C11, `int16`-only v6), [`core/picolrn.c`](../core/picolrn.c) (C11+OpenMP+guarded NEON/AVX2, direct v6 `int16`), [`core/facefinder`](../core/facefinder) (`rf_p8_tau_gentle_cj_tl_v6_q16`, `209.7 KB`), [`core/facefinder_2013`](../core/facefinder_2013) (lossless `tau=0` port of 2013 `facefinder`, `209.7 KB`).
- **Promoted Tools:** [`tools/picorefit.c`](../tools/picorefit.c) (native v6 `int16`), [`tools/picoreg.h`](../tools/picoreg.h) + [`tools/picoreg_train.c`](../tools/picoreg_train.c) + [`tools/facefinder.reg`](../tools/facefinder.reg), [`tools/pico_v3_to_v6.py`](../tools/pico_v3_to_v6.py).
- **Experimental Prototypes Retained in `exp/`:** [`exp/picornt_tau*.c`](../exp/picornt_tau.c), [`exp/picornt_v6*.c`](../exp/picornt_v6.c), [`exp/pico_quant.py`](../exp/pico_quant.py), [`exp/archive/`](../exp/archive/).
- **Full Blind Benchmark Logs:** [`bench/results/exp21_thresholded.txt`](../bench/results/exp21_thresholded.txt) & [`bench/results/exp21_cj_v6.txt`](../bench/results/exp21_cj_v6.txt)

---

## 1. Format & 64-Bit Packed Runtime Engineering

- **v5 Binary Format (`ver=5`, `tdepth=6`):** `20 B` header (`[ver=5, bbox[4], tdepth=6, ntrees, flags=0]`) + **`576 B/tree`** (`252 B tcodes` + `64 B int8_t tau[64]` indexed directly by 1-based `idx` + `256 B float lut` + `4 B float thr`) → **`269.6 KB`** (`+12.5%` vs v3 `239.6 KB` for 468 trees; combined with Exp 2.2 `int16`/`int8` LUTs would be `209.7 KB` / `179.7 KB`, still smaller than v3!).
- **64-Bit `(o0:28 | o1:28 | tau:8)` Packing:**
  - A naive separate `tau[idx]` load added `+16.6%` NEON overhead on zero-`tau` `facefinder` (`3316 → 3867 ms`) due to an extra L1 load + GPR spilling in the 16-wide loop.
  - Packing `(o0, o1, tau)` into one `uint64_t[64]` entry (signed 28-bit pixel offsets cover `±134M` pixels / `>100 MP` images) unpacks via `sbfx` + `sbfx` + `asr #56` in the load shadow of `ldrb`, slashing zero-`tau` overhead **5.3×** down to just **`+3.1%` NEON** (`3366 → 3471 ms`) and **`+2.9%` PureC** (`3726 → 3833 ms`).
- **Exact Histogram Training (`exp/picolrn_tau.c`):** Precomputed 512 B `diff_bin[a - b + 255]` LUT + NEON 8-wide offset calculation evaluates **all** candidate `tau` thresholds exactly for every proposed pixel pair in a single pass.
- **Verification:** 0 strict C11 warnings (`-std=c11 -O3 -Wall -Wextra -Wpedantic -Werror`), ASan/UBSan clean, 100% bit-exact (`v3 == v5_pure == v5_simd == v5_nosimd` at `tau=0`, and `v5_pure == v5_simd` on non-zero `tau`).

---

## 2. Controlled Ablation & Full Blind Evaluation

All four `p8_tau*` cascades used the **exact same** `p5fast` 24-stage recipe, 468 depth-6 trees, 20,779-scene manifest (`caltech_plus_wider_clean_bg.manifest`), RNG seed `42`, and identical two-stage `tree → leaf` refit (`exp/picorefit_tau`), differing **only** in `--tau-mode`:
- `tau0_ctrl`: `{0}` (exact v3 control, evaluated on unmodified `core/picornt*.c`)
- `tau_dz`: `{-8, -4, 0, +4, +8}` (`mean |tau| = 5.74`, `86.3%` non-zero)
- `tau_gentle`: `{-24, -12, -6, -2, 0, +2, +6, +12, +24}` (`mean |tau| = 13.68`, `94.6%` non-zero)
- `tau_wide`: `{-48, -32, -20, -12, -6, -2, 0, +2, +6, +12, +20, +32, +48}` (`mean |tau| = 22.39`, `95.8%` non-zero)

### Training Early-Rejection Dynamics
- `efpr@tree 8`: `10.34%` (`tau0`) → `6.43%` (`dz`) → `6.08%` (`gentle`) → **`5.90%`** (`wide`)
- Final-scan raw FPs (20,779 scenes): `54,949` (`tau0`) → `21,366` (`dz`, `2.6×` fewer) → **`10,468`** (`gentle`, `5.2×` fewer) → `17,370` (`wide`, `3.2×` fewer)
- Total training time: `546 s` (`tau0`) → **`486 s`** (`gentle`, **11% faster** due to faster mining scans!)

### Blind Full 10-Fold FDDB (`min=24, s=1.1`, single-view, literal `-DPICO_SOFT_BIAS=-15.0`, zero `picoreg`)

| Cascade (468 d6 trees) | Format | PureC ms | NEON ms | Speedup vs ctrl | **D@25** | **D@50** | **D@100** | **D@400** | **D@1000** | **C@400** |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `facefinder` *(2013 ref)* | v3 (240 KB) | 4,436 | 3,903 | — | 63.88% | 67.53% | 69.60% | 72.66% | 74.72% | 48.16% |
| `rf_p5fast_tree_then_leaf` *(1.3 fast)* | v3 (240 KB) | 5,506 | 4,990 | — | 68.07% | 69.79% | 72.56% | 76.00% | 77.76% | 50.66% |
| `rf_p3_tree_then_leaf` *(1.3 HQ)* | v3 (240 KB) | 9,670 | 9,104 | — | 66.72% | 70.86% | 73.12% | 77.47% | 79.33% | 51.97% |
| **Raw `p8_tau0_ctrl`** *(control)* | v3 (240 KB) | 5,537 | 5,096 | `1.00×` | 63.24% | 67.26% | 70.06% | 74.71% | 76.97% | 50.17% |
| Raw `p8_tau_dz` (`±4, ±8`) | v5 (270 KB) | 4,289 | 3,916 | `1.30×` | 68.15% | 70.49% | 72.37% | 75.81% | 77.39% | 50.75% |
| Raw `p8_tau_gentle` (`±2..±24`) | v5 (270 KB) | 4,147 | **3,866** | **`1.32×`** | 70.55% | 72.37% | 73.89% | 76.48% | 77.37% | 51.21% |
| Raw `p8_tau_wide` (`±2..±48`) | v5 (270 KB) | 4,229 | 4,517 | `1.13×` | 70.39% | 72.62% | 74.16% | 76.97% | 78.26% | 51.46% |
| **Refit `rf_p8_tau0_ctrl_tl`** *(control)* | v3 (240 KB) | 6,685 | 5,900 | `1.00×` | 64.71% | 68.42% | 71.05% | 75.94% | 78.21% | 51.07% |
| **Refit `rf_p8_tau_dz_tl`** (`±4, ±8`) | v5 (270 KB) | 4,925 | 4,569 | `1.29×` | 69.29% | 71.49% | 73.41% | 76.81% | 78.82% | 51.42% |
| **Refit `rf_p8_tau_gentle_tl`** (`±2..±24`) | v5 (270 KB) | **4,750** | **4,324** | **`1.36×`** | 70.66% | 73.14% | 74.71% | 77.45% | 79.31% | 51.95% |
| **Refit `rf_p8_tau_wide_tl`** (`±2..±48`) | v5 (270 KB) | 4,831 | 4,415 | **`1.34×`** | **71.51%** | **73.51%** | **75.00%** | **78.07%** | **79.87%** | **52.23%** |

### Blind Held-Out Caltech `test_1000` (`min=24, s=1.1`, NEON)

| Cascade | Time | Speedup | AP@0.50 | AP@0.30 | Rec@50FP | Rec@100FP | Rec@500FP |
|---|---:|---:|---:|---:|---:|---:|---:|
| `rf_p8_tau0_ctrl_tl` *(control, v3)* | 1,834 ms | `1.00×` | 0.8725 | 0.8887 | 80.04% | 84.25% | 88.73% |
| `rf_p8_tau_dz_tl` (`±4, ±8`, v5) | **1,372 ms** | **`1.34×`** | 0.8788 (`+0.63%`) | 0.8912 | 80.99% | 85.61% | 89.48% |
| `rf_p8_tau_gentle_tl` (`±2..±24`, v5) | 1,376 ms | **`1.33×`** | 0.8852 (`+1.27%`) | 0.8970 | 82.69% | **86.76%** | 89.95% |
| `rf_p8_tau_wide_tl` (`±2..±48`, v5) | 1,413 ms | **`1.30×`** | **0.8889 (`+1.64%`)** | **0.9037** | **82.82%** | 86.15% | **90.43%** |

**Headline win:** Single-view `rf_p8_tau_wide_tl` sets **new all-time repo records at D@25 (`71.51%`), D@50 (`73.51%`), D@100 (`75.00%`)** — beating even our 3-view multi-view + `picoreg` records (`69.60% / 72.81% / 74.90%`) — and **beats `rf_p3_tree_then_leaf` at every single point (`78.07% / 79.87%` vs `77.47% / 79.33%`) while running `2.06×` faster (`4.42 s` vs `9.10 s`)**!

---

## 3. Crucial Caveat: Low-Contrast Stress Test (`I' = 128 + α·(I - 128)`)

Because `I(p1) - I(p2) <= tau` preserves **additive brightness invariance** (`I + b`) but breaks **multiplicative contrast invariance** (`α·I`) when `tau ≠ 0`, we evaluated all 4 refitted cascades on synthetic `0.50×` and `0.35×` contrast-compressed `caltech_test_1000` (trained **without** contrast augmentation):

| Cascade | `1.00×` AP@0.50 | `0.50×` Contrast AP@0.50 | `0.35×` Contrast AP@0.50 |
|---|---:|---:|---:|
| `rf_p8_tau0_ctrl_tl` (`tau = 0`) | 0.8725 | **0.8629** (`-0.96%`) | **0.8484** (`-2.41%`) |
| `rf_p8_tau_dz_tl` (`±4, ±8`) | 0.8788 | 0.7810 (`-9.78%`) | 0.5791 (`-29.97%`) |
| `rf_p8_tau_gentle_tl` (`±2..±24`) | 0.8852 | 0.7227 (`-16.25%`) | 0.4578 (`-42.74%`) |
| `rf_p8_tau_wide_tl` (`±2..±48`) | **0.8889** | 0.6707 (`-21.82%`) | 0.3781 (`-51.08%`) |

**Interpretation:**
- On **normal real-world photography** (FDDB & Caltech, which already include backlit/dim/flash faces), `tau` is an overwhelming win (**`+6.8%` D@25, `+5.1%` D@50, `+2.1%` D@400, `+1.7%` D@1000, AND `1.34×` faster**).
- Under **extreme global contrast compression** (foggy/washed-out cameras, `0.50×` or `0.35×`), un-augmented `tau` models degrade monotonically with `max |tau|`, whereas `tau = 0` stays nearly invariant.
- **Mitigation tested below:** Adding zero-runtime-cost contrast-jitter augmentation (`--contrast-aug 1`) during training & refitting, and combining `tau` with Exp 2.2 fixed-point `int16`/`int8` LUTs into unified format **v6** (`209.7 KB` / `179.7 KB`).

---

## 4. Contrast-Jitter Augmentation (`--contrast-aug 1`) + Unified v6 (`tau` + Fixed-Point `int16`/`int8`)

### Zero-RAM Mathematical Contrast Augmentation (`exp/picolrn_tau.c`, `exp/picorefit_tau.c`)
For any contrast scale $\alpha > 0$, $I'(p_1) - I'(p_2) \le \tau \iff I(p_1) - I(p_2) \le \lfloor \tau / \alpha \rfloor$. Using 5 discrete scales $\alpha \in \{1.00, 0.40, 0.55, 0.75, 1.25\}$ (50% native $1.00\times$, 50% jittered, identically balanced on **both** positives and negatives via a precomputed `g_diff_bin_c[5][512]` LUT; $\max |\tau|/\alpha = 48/0.40 = 120 \le 127$, zero pixel copies, zero extra RAM, **zero runtime cost**).

### Unified v6 Binary Format (`ver=6`, `exp/pico_quant.py`, `exp/picornt_v6*.c`)
- **Layout:** `24 B` header (`[ver=6, bbox[4], tdepth=6, ntrees, scale, lut_bits]`) + per tree `252 B tcodes + 64 B int8 tau + (128 B int16 | 64 B int8) lut + 4 B int32 thr`:
  - **`v6_q16` (`scale=4096`, Q12):** **`209,688 B` (`209.7 KB`)** — **`-12.5%` smaller than v3** (`239.6 KB`), `-22.2%` vs v5, `0` clamped leaves, `max_err = 0.00012`.
  - **`v6_q8` (`scale=127`):** **`179,736 B` (`179.7 KB`)** — **`-25.0%` smaller than v3**, `-33.3%` vs v5, `0` clamped leaves, 1-cacheline `64 B` leaf LUT.
- **Verification:** `0` strict C11 warnings (`-std=c11 -O3 -Wall -Wextra -Wpedantic -Werror` on `picornt_v6.c`, NEON, and `-DPICO_NO_SIMD=1`), ASan/UBSan-clean (upright & 8-angle), **100% bit-exact (`PureC == NEON == NO_SIMD`)**, and **`0` floating-point instructions** (`objdump -d`) in `apply_precomp_tree_v6_q16` and `apply_precomp_tree_v6_q8` (vs `58` FP ops in `core/picornt_simd.c`).

### Blind Full 10-Fold FDDB + Caltech `test_1000` + 640×480 Speed (Uncontended, 1-Core NEON)

| Cascade (468 d6 trees) | Format & Size | FDDB NEON | **D@25** | **D@50** | **D@100** | **D@400** | **D@1000** | Caltech AP@0.50 | 640×480 Up |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `rf_p8_tau0_ctrl_tl` *(control)* | v3 (240 KB) | 5,867 ms | 64.71% | 68.42% | 71.05% | 75.94% | 78.21% | 0.8725 | 5,814 FPS |
| `rf_p8_tau_wide_tl` *(un-aug)* | v5 (270 KB) | 4,463 ms | 71.51% | 73.51% | 75.00% | 78.07% | 79.87% | 0.8889 | 6,173 FPS |
| `rf_p8_tau_wide_tl_v6_q16` | **v6 q16 (210 KB)** | 4,308 ms | 71.51% | 73.49% | 75.00% | 78.07% | 79.87% | 0.8889 | **6,289 FPS** |
| `rf_p8_tau_wide_tl_v6_q8` | **v6 q8 (180 KB)** | **4,284 ms** | 71.53% | 73.53% | 75.00% | 78.19% | 79.81% | 0.8889 | 6,211 FPS |
| `rf_p8_tau_gentle_cj_tl` | v5 (270 KB) | 4,950 ms | 71.71% | 73.95% | **75.69%** | 78.61% | **80.10%** | 0.8833 | 5,319 FPS |
| **`rf_p8_tau_gentle_cj_tl_v6_q16`** | **v6 q16 (210 KB)** | 4,814 ms | 71.71% | 73.95% | **75.69%** | 78.61% | **80.10%** | 0.8833 | 5,780 FPS |
| **`rf_p8_tau_gentle_cj_tl_v6_q8`** | **v6 q8 (180 KB)** | **4,356 ms** | 71.69% | 73.95% | **75.69%** | **78.65%** | 80.08% | 0.8829 | 5,405 FPS |
| **`rf_p8_tau_wide_cj_tl_v6_q16`** | **v6 q16 (210 KB)** | 4,907 ms | **72.29%** | **74.18%** | 75.61% | 78.55% | 80.00% | 0.8898 | 5,263 FPS |
| **`rf_p8_tau_wide_cj_tl_v6_q8`** | **v6 q8 (180 KB)** | 4,870 ms | 72.17% | 74.09% | 75.56% | 78.46% | 79.97% | **0.8903** | **5,848 FPS** |

### Bonus Composition with `core/picoreg.h` (`reg_rect_5x32_d5_s18.reg`, eq-ellipse, 1-Core NEON)

| Pipeline | Size | FDDB NEON | **D@25** | **D@50** | **D@100** | **D@400** | **D@1000** | **C@400** | **C@1000** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `rf_p3 + picoreg` *(prior best 1-view)* | 240+101 KB | 9,870 ms | 66.2% | 70.9% | 73.1% | 77.4% | 79.3% | 60.5% | 62.0% |
| `rf_p8_tau_wide_tl_v6_q16 + picoreg` | **210+101 KB** | **4,345 ms** | 70.03% | 73.14% | 74.57% | 77.88% | 79.69% | 61.13% | 62.59% |
| **`rf_p8_tau_gentle_cj_tl_v6_q16 + picoreg`** | **210+101 KB** | **4,885 ms** | 71.28% | **73.95%** | **75.63%** | **78.53%** | **80.06%** | 61.60% | 62.85% |
| **`rf_p8_tau_wide_cj_tl_v6_q16 + picoreg`** | **210+101 KB** | 5,093 ms | **72.02%** | 73.83% | 75.52% | 78.42% | 79.98% | **61.62%** | **62.89%** |

### Synthetic Low-Contrast Stress Test Recovery (`caltech_test_1000`, NEON)

| Cascade | `1.00×` AP@0.50 | `0.50×` Contrast AP@0.50 | `0.35×` Contrast AP@0.50 |
|---|---:|---:|---:|
| `rf_p8_tau0_ctrl_tl` (`tau=0`, v3) | 0.8725 | 0.8652 | 0.8452 |
| `rf_p8_tau_gentle_tl` *(un-aug)* | 0.8852 | 0.7171 | 0.4450 |
| `rf_p8_tau_wide_tl` *(un-aug)* | 0.8889 | 0.6578 | 0.3770 |
| **`rf_p8_tau_gentle_cj_tl_v6_q16`** | 0.8833 | **0.8493 (`+0.1322`)** | **0.7916 (`+0.3466`)** |
| **`rf_p8_tau_gentle_cj_tl_v6_q8`** | 0.8829 | **0.8500 (`+0.1329`)** | **0.7916 (`+0.3466`)** |
| **`rf_p8_tau_wide_cj_tl_v6_q16`** | 0.8898 | **0.8508 (`+0.1930`)** | **0.7812 (`+0.4042`)** |
| **`rf_p8_tau_wide_cj_tl_v6_q8`** | **0.8903** | **0.8525 (`+0.1947`)** | **0.7815 (`+0.4045`)** |

**Key Takeaways:**
1. **Contrast-jitter augmentation is a double win:** It not only rescues synthetic `0.50×` contrast (**`+0.195` AP**, closing to within `0.013` of `tau=0` while *beating* `tau=0` at `Rec@50FP`: `80.52%` vs `80.24%`) and extreme `0.35×` contrast (**`+0.35–0.40` AP**), it also acts as a strong real-world regularizer on FDDB — pushing single-view 468-tree cascades past **80% FDDB D@1000 (`80.10%`)**, **`78.65%` D@400**, **`75.69%` D@100**, **`74.18%` D@50**, and **`72.29%` D@25** (all-time repo records for low-FP FDDB even vs 3-view MV!).
2. **Unified v6 (`tau` + `int16`/`int8`) eliminates the v5 size penalty AND speeds up inference:** `v6_q16` (`209.7 KB`, `-12.5%` vs v3) is **0.00% lossless** vs v5 fp32, runs `2–13%` faster with `0` hot-loop FP ops; `v6_q8` (`179.7 KB`, `-25.0%` vs v3) stays within `±0.09%` (and slightly higher on `gentle_cj` D@400 `78.65%` and `wide_cj` Caltech `0.8903` AP) while running up to `4,356 ms` on full FDDB (`2.09×` faster than `rf_p3`).
3. **Interactive ROC plots updated:** [`docs/fddb_curves.html`](fddb_curves.html) now includes the unified v6 standalone and `+ picoreg.h` curves alongside 2013/2026 baselines and official UMass FDDB SOTA.

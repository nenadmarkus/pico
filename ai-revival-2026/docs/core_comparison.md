# Core Runtime Comparison (`core/` vs `../../rnt/picornt.c`)

Drop-in, ABI-compatible implementations of [`core/picornt.h`](../core/picornt.h), all portable C11 with zero external runtime dependencies, zero heap allocations in hot loops, and zero SIMD/assembly intrinsics. All experimental prototypes in [`exp/`](../exp/) (`picornt_v1_precomp.c` through `picornt_v12_multiview.c`) are preserved untouched for provenance.

## Implementations & Provenance

| File | LOC | Exactness | Warnings (`-std=c11 -O3 -Wall -Wextra -Wpedantic`) | Origin & Key Ideas |
| :--- | ---: | :--- | :--- | :--- |
| [`rnt/picornt.c`](../../rnt/picornt.c) | 369 | Baseline | 2 (`-Wmaybe-uninitialized` on `thr`) | Unmodified 2013 upstream `picornt.c` (arXiv:1305.4537). |
| [`core/picornt_exact.c`](../core/picornt_exact.c) | 709 | **100% bit-exact** (`0.000000` max diff) | **0** | Per-scale flat pixel offsets (`exp/picornt_v1_precomp.c`), branchless compaction & Tree-0 64-bit pass mask (`v2`/`v3`), two-tier L1 survivor pooling (`v4`/`v6`), 8-byte survivors + cached `col_ic[]` (`v5`), and compact 8-wide ILP `for(lv=1; lv<6; ++lv)` loop (`v5`/`v12`). |
| [`core/picornt.c`](../core/picornt.c) | 774 | Approximate (faster + more accurate) | **0** | `picornt_exact.c` kernel + intra-stage soft-cascade early exits (`exp/picornt_v8_softexit.c`, `v10`; default `PICO_SOFT_BIAS=0.0f`) + lazy 2×/4× stack box pyramid for `s >= 96 / 192` (`exp/picornt_v9_pyramid.c`, `v10`) + greedy peak-centered (`IoU>0.30`), `q`-weighted, nested-box decay (`IoMin>0.75`) clustering (`exp/picornt_v11_cluster.c`, `v12`) + optional `-DPICO_FLIP_ENSEMBLE=1` zero-copy mirror (`v12`). |

### Bit-Exactness Verification (`core/picornt_exact.c` vs `core/picornt_original.c`)

Verified via `python3 tools/compare_dets.py` on dumped detections:

| Benchmark | Dets (Orig / Exact) | Image Mismatches | Max `r/c` Diff | Max `s` Diff | Max `q` Diff | Result |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| Full 10-fold FDDB (`s=1.1`, `min=24`) | 6,120 / 6,120 | 0 | `0.000000` | `0.000000` | `0.000000` | **EXACT MATCH** |
| Caltech `val_500` (`s=1.1`, `min=24`) | 951 / 951 | 0 | `0.000000` | `0.000000` | `0.000000` | **EXACT MATCH** |
| 640×480 upright (`min=100`, `s=1.2`) | 109 / 109 | 0 | `0.000000` | `0.000000` | `0.000000` | **EXACT MATCH** |
| 640×480 rot8 (`angles=8`, `min=100`, `s=1.2`) | 174 / 174 | 0 | `0.000000` | `0.000000` | `0.000000` | **EXACT MATCH** |

---

## Speed Verification (Single-Core `aarch64`, `gcc 13.3.0 -std=c11 -O3`)

| Variant | FDDB `s=1.1` (2,845 imgs) | Speedup | FDDB `s=1.2` (2,845 imgs) | Speedup | 640×480 Upright (`min=100, s=1.2`) | Speedup | 640×480 Rot8 (`angles=8`) | Speedup |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `core/picornt_original.c` | 31,914.3 ms (11.22 ms/img) | 1.00× | 17,929.2 ms (6.30 ms/img) | 1.00× | 0.840 ms/img (1,190 FPS) | 1.00× | 5.138 ms/img (195 FPS) | 1.00× |
| `core/picornt_exact.c` | 4,141.0 ms (1.46 ms/img) | **7.71×** | 2,282.9 ms (0.80 ms/img) | **7.85×** | 0.205 ms/img (4,880 FPS) | **4.10×** | 1.202 ms/img (832 FPS) | **4.27×** |
| `core/picornt.c` (default) | 3,736.6 ms (1.31 ms/img) | **8.54×** | 2,114.2 ms (0.74 ms/img) | **8.48×** | **0.126 ms/img (7,918 FPS)** | **6.65×** | **0.712 ms/img (1,405 FPS)** | **7.22×** |
| `core/picornt.c` (`FLIP=1`) | 7,591.5 ms (2.67 ms/img) | **4.20×** | 4,234.2 ms (1.49 ms/img) | **4.23×** | 0.252 ms/img (3,965 FPS) | **3.33×** | — | — |

Peak RSS is unchanged across all variants (~418 MB on full preloaded FDDB, ~34 MB on 640×480, ~138 MB on Caltech `test_1000`).

---

## Accuracy Verification

### Full 10-Fold FDDB (2,845 images, 5,171 faces, UMass Protocol, `min=24`, `rect`)

#### `scale=1.1` (default)

| Variant | Time | Disc@25 FP | Disc@50 FP | Disc@100 FP | Disc@200 FP | Disc@400 FP | Disc@1000 FP | Cont@50 FP | Cont@400 FP |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `core/picornt_original.c` | 31,914 ms | 55.44% | 63.72% | 67.57% | 70.53% | 72.09% | 73.93% | 42.27% | 48.13% |
| `core/picornt_exact.c` | 4,141 ms | 55.44% | 63.72% | 67.57% | 70.53% | 72.09% | 73.93% | 42.27% | 48.13% |
| `core/picornt.c` (default) | **3,737 ms** | **63.53%** (+8.08%) | **67.45%** (+3.73%) | **69.39%** (+1.82%) | **71.07%** (+0.54%) | **72.29%** (+0.19%) | **74.38%** (+0.44%) | **44.31%** (+2.04%) | 47.97% (-0.16%) |
| `core/picornt.c` (`FLIP=1`) | 7,592 ms | **64.03%** (+8.59%) | **68.73%** (+5.01%) | **70.43%** (+2.86%) | **72.60%** (+2.07%) | **74.32%** (+2.22%) | **75.96%** (+2.03%) | **45.25%** (+2.97%) | **49.28%** (+1.14%) |

#### `scale=1.2` (arXiv:1305.4537 paper setting)

| Variant | Time | Disc@25 FP | Disc@50 FP | Disc@100 FP | Disc@400 FP | Cont@50 FP | Cont@400 FP |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `core/picornt_original.c` | 17,929 ms | 57.94% | 62.81% | 66.16% | 69.99% | 41.43% | 46.52% |
| `core/picornt_exact.c` | 2,283 ms | 57.94% | 62.81% | 66.16% | 69.99% | 41.43% | 46.52% |
| `core/picornt.c` (default) | **2,114 ms** | **60.39%** (+2.46%) | **63.49%** (+0.68%) | **66.45%** (+0.29%) | **70.10%** (+0.12%) | **41.67%** (+0.25%) | 46.41% (-0.11%) |
| `core/picornt.c` (`FLIP=1`) | 4,234 ms | **64.96%** (+7.02%) | **66.85%** (+4.04%) | **69.04%** (+2.88%) | **72.46%** (+2.48%) | **43.90%** (+2.47%) | **47.94%** (+1.42%) |

> Note: `core/picornt.c` with `-DPICO_FLIP_ENSEMBLE=1` at `scale=1.2` (`4,234 ms`) beats `core/picornt_original.c` at `scale=1.1` (`31,914 ms`) at every discrete FP operating point from 25 to 1000 FP while running **7.54× faster**.

### Caltech WebFaces `test_1000` (1,000 held-out images, 1,473 faces, `s=1.1`, `min=24`)

| Variant | Time | Speedup | AP@0.50 | Best F1 (`q=5.0`) | Rec@50 FP | Rec@100 FP |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `core/picornt_original.c` | 10,508 ms | 1.00× | 0.8659 | 88.70% | 80.92% | 84.45% |
| `core/picornt_exact.c` | 1,442 ms | **7.29×** | 0.8659 | 88.70% | 80.92% | 84.45% |
| `core/picornt.c` (default) | **1,296 ms** | **8.11×** | 0.8603 | **88.86%** (+0.16%) | **82.08%** (+1.16%) | **84.86%** (+0.41%) |
| `core/picornt.c` (`FLIP=1`) | 2,613 ms | **4.02×** | **0.8835** (+0.0176) | **89.87%** (+1.17%) | **84.39%** (+3.47%) | **86.90%** (+2.45%) |

---

## Usage & Compile-Time Knobs

Select any implementation at build time via `PICO_SRC`:

```sh
make all                                   # Default: core/picornt.c
make all PICO_SRC=core/picornt_exact.c     # 100% bit-exact speedup
make all PICO_SRC=../rnt/picornt.c         # Unmodified 2013 upstream baseline
make all CFLAGS="-std=c11 -O3 -Wall -Wextra -DPICO_FLIP_ENSEMBLE=1"  # Max accuracy (+flip)
```

Additional compile-time knobs in [`core/picornt.c`](../core/picornt.c):
- `PICO_SOFT_BIAS` (default `0.0f`): increase (e.g., `0.35f` or `0.60f`) for extra speed at the expense of low-FP tail recall; set `-15.0f` to disable intra-stage soft exits.
- `PICO_PYR_S1` / `PICO_PYR_S2` (default `96.0f` / `192.0f`): scale thresholds for 2× / 4× stack box pyramid (set to `1e9f` to disable pyramid downsampling).
- `PICO_FLIP_ENSEMBLE` (default `0`): set to `1` for zero-copy horizontally mirrored cascade ensembling.

## Cross-Architecture Portability & Empirical Verification

Our primary benchmarks ran on **Apple Silicon (`aarch64`)** (31 GPRs, ~128 KB L1D, wide OoO). Before measuring on x86-64, we expected:
- **Fully portable:** Accuracy/clustering gains (identical math); flat pixel offsets, branchless compaction, two-tier 2 KB + 512 B L1 pooling, and soft-cascade early exits.
- **Cache-sensitive:** Lazy 2×/4× box pyramid (`v9`) should remain a large win on 32 KB L1D CPUs (x86-64, Raspberry Pi).
- **Register-pressure hypothesis (tested below):** `eval_tree6_8x` holds ~18 live integer values (`b0..b7`, `i0..i7`, `off`, `lv`), so `4-wide` might tie or beat `8-wide` on 16-GPR x86-64.
- **Stack footprint caveat:** `core/picornt.c` uses ~195 KB of stack scratch (`pyr1` 128 KB + `pyr2` 32 KB + scratch) vs ~32 KB in `core/picornt_exact.c`. Fine on desktop main threads, but watch small thread stacks (e.g., musl 128 KB default) or MCUs.

### Cross-CPU Comparison: Apple Silicon (`aarch64`) vs AMD Ryzen 9 5900X (`lambda.wg`) vs Intel N97 (`nucboxg5.wg`)

Matched single-core runs using identical pre-decoded raw grayscale packs (`-std=c11 -O3`, 1 warmup pass, average of 2–20 repeats; logs in `bench/results/xcpu_*.txt`):
- **Apple Silicon (`aarch64`):** 31 GPRs, ~128 KiB L1d, `gcc 13.3.0`
- **AMD Ryzen 9 5900X (`lambda.wg`, `x86_64` Zen 3):** 12C/24T up to 4.95 GHz, 16 GPRs, 32 KiB L1d / core, 64 MiB L3, `gcc 11.4.0`
- **Intel N97 (`nucboxg5.wg`, `x86_64` Gracemont E-core):** 4C up to 3.6 GHz, 16 GPRs, 32 KiB L1d / core, 6 MiB L3, `gcc 13.3.0`

| Workload | Variant | Apple Silicon (`aarch64`) | AMD Ryzen 9 5900X (`x86_64`) | Intel N97 (`x86_64`) | Cross-ISA Hash |
| :--- | :--- | ---: | ---: | ---: | :--- |
| **FDDB Fold 1**<br>(290 imgs, `min=24, s=1.1`) | `picornt_original.c` | 3,154.0 ms (1.00×) | 4,589.6 ms (1.00×) | 7,004.2 ms (1.00×) | `f33f548a7dfd2a7e` |
| | `picornt_exact.c` (`4-wide` ablation) | 508.9 ms (6.20×) | 897.0 ms (5.12×) | 1,439.7 ms (4.87×) | `f33f548a7dfd2a7e` |
| | `picornt_exact.c` (**8-wide**) | 425.6 ms (**7.41×**) | 745.4 ms (**6.16×**) | 1,086.0 ms (**6.45×**) | `f33f548a7dfd2a7e` |
| | `picornt.c` (no pyramid) | 383.8 ms (8.22×) | 663.9 ms (6.91×) | 968.5 ms (7.23×) | `630e74a3f111ba86` |
| | `picornt.c` (**default**) | **378.0 ms (8.34×)** | **645.9 ms (7.11×)** | **927.9 ms (7.55×)** | `1e8dec92ca49ed62` |
| | `picornt.c` (`FLIP=1`) | 768.7 ms (4.10×) | 1,325.4 ms (3.46×) | 1,891.8 ms (3.70×) | `80f878afbfbbc607` |
| **640×480 Upright**<br>(100 imgs, `min=100, s=1.2`) | `picornt_original.c` | 0.825 ms/img (1.00×) | 1.214 ms/img (1.00×) | 2.064 ms/img (1.00×) | `18b564191a475a9d` |
| | `picornt_exact.c` (`4-wide` ablation) | 0.235 ms/img (3.51×) | 0.407 ms/img (2.98×) | 0.701 ms/img (2.94×) | `18b564191a475a9d` |
| | `picornt_exact.c` (**8-wide**) | 0.201 ms/img (**4.10×**) | 0.350 ms/img (**3.47×**) | 0.604 ms/img (**3.42×**) | `18b564191a475a9d` |
| | `picornt.c` (no pyramid) | 0.176 ms/img (4.70×) | 0.306 ms/img (3.97×) | 0.507 ms/img (4.07×) | `7d9a0f32de358d43` |
| | `picornt.c` (**default**) | **0.125 ms/img (6.59×)** | **0.241 ms/img (5.04×)** | **0.394 ms/img (5.24×)** | `6ad8d41958effb06` |
| | `picornt.c` (`FLIP=1`) | 0.257 ms/img (3.21×) | 0.520 ms/img (2.33×) | 0.771 ms/img (2.68×) | `fe211478013bd0fb` |
| **640×480 Rot8**<br>(100 imgs, `min=100, s=1.2, 8 angles`) | `picornt_original.c` | 5.143 ms/img (1.00×) | 7.395 ms/img (1.00×) | 11.983 ms/img (1.00×) | `2bb1f98a95900b28` |
| | `picornt_exact.c` (`4-wide` ablation) | 1.335 ms/img (3.85×) | 2.445 ms/img (3.02×) | 4.163 ms/img (2.88×) | `2bb1f98a95900b28` |
| | `picornt_exact.c` (**8-wide**) | 1.234 ms/img (**4.17×**) | 2.102 ms/img (**3.52×**) | 3.622 ms/img (**3.31×**) | `2bb1f98a95900b28` |
| | `picornt.c` (no pyramid) | 0.926 ms/img (5.56×) | 1.721 ms/img (4.30×) | 2.835 ms/img (4.23×) | `a2915113449e5f37` |
| | `picornt.c` (**default**) | **0.716 ms/img (7.18×)** | **1.472 ms/img (5.02×)** | **2.278 ms/img (5.26×)** | `69cb37dfb2a16fd5` |

**Key Takeaways:**
1. **Cross-ISA & cross-compiler bit-exactness confirmed:** Every 64-bit IEEE-754 detection hash matched identically across Apple Silicon (`gcc 13.3`), AMD Ryzen 9 5900X (`gcc 11.4`), and Intel N97 (`gcc 13.3`), and `picornt_exact.c` matched `picornt_original.c` bit-for-bit on all three CPUs.
2. **Speedups hold consistently across all 3 vendors:** Across Apple, AMD Zen 3, and Intel Gracemont, `core/picornt_exact.c` delivers **6.16×–7.41×** on FDDB Fold 1 and **3.31×–4.17×** on 640×480; `core/picornt.c` delivers **7.11×–8.34×** on FDDB Fold 1 and **5.02×–7.18×** on 640×480 (**2,539–7,981 FPS** upright / **439–1,396 FPS** 8-angle rotated on 1 core).
3. **`8-wide` beats `4-wide` on all three CPUs (+19.5% Apple, +20.3% AMD Zen 3, +32.6% Intel N97 on FDDB Fold 1; +8% to +17% on 640×480):** Contrary to our 16-GPR register-spill concern, hiding 6-level pointer-chasing load latency across 8 windows outweighs L1 stack spills on both AMD and Intel x86-64—so keeping `8-wide` unconditionally is both simpler and faster everywhere.
4. **Pyramid remains a strong win on all three CPUs:** +17% to +40% on 640×480 upright/rot8 across all three microarchitectures.

---

## Saved Logs

All raw logs live in `bench/results/`:
- Baseline: `baseline_fddb_s11_rect.txt`, `baseline_fddb_s12_rect.txt`, `baseline_test1000.txt`, `baseline_speed_640x480.txt`, `baseline_speed_640x480_rot8.txt`
- Exact: `core_exact_fddb_s11_rect.txt`, `core_exact_fddb_s12_rect.txt`, `core_exact_val500.txt`, `core_exact_test1000.txt`, `core_exact_speed_640x480.txt`, `core_exact_speed_640x480_rot8.txt`
- Fast+Accurate: `core_fddb_s11_rect.txt`, `core_fddb_s12_rect.txt`, `core_val500.txt`, `core_test1000.txt`, `core_speed_640x480.txt`, `core_speed_640x480_rot8.txt`
- Flip Ensemble: `core_flip_fddb_s11_rect.txt`, `core_flip_fddb_s12_rect.txt`, `core_flip_test1000.txt`, `core_flip_speed_640x480.txt`
- Cross-CPU (`aarch64` vs AMD Ryzen 9 5900X vs Intel N97): `xcpu_apple_aarch64.txt`, `xcpu_amd_5900x_x86_64.txt`, `xcpu_intel_n97_x86_64.txt`

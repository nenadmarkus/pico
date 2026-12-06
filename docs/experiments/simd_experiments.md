# Experiment 3.1: Guarded SIMD Kernels (ARM64 NEON + x86_64 AVX2)

## Profiling First: Where Time Actually Goes
Profiling scalar [`core/picornt.c`](../core/picornt.c) across FDDB (`s=1.1, min=24`) and 640×480 (`s=1.2, min=100`) revealed three dominant bottlenecks:

| Workload | `downsample_2x` | Tree 0 | Tier 1 (`t1..3`) | Tier 2 (`t4+`) | Key Structural Finding |
| :--- | ---: | ---: | ---: | ---: | :--- |
| FDDB `facefinder` | 0.3% | 29.9% | 18.6% | 51.2% | 60% of 3.08M Tier-2 `precompute_tree6` calls run for `n < 16` |
| FDDB `p3_clean_cw_t3` | 0.2% | 21.9% | 17.8% | 60.0% | `eval_tree6_8x` already at ~10.5 cycles/tree (~60% of scalar load-port floor) |
| FDDB `p4_profile_left_fast` | 0.3% | 37.7% | 15.3% | 46.5% | `dc <= 4` accounts for 83.3% of FDDB Tree-0 windows |
| 640×480 upright | **5.7%** | 16.2% | 10.1% | **67.6%** | 75.4% of Tier-2 `precompute_tree6` calls run for `n < 16` |
| 640×480 rot8 | **7.8%** | 18.0% | 10.4% | **63.4%** | Rotated `precompute_tree6` + `downsample_2x` dominate overhead |

---

## Ablation: What Won vs. What Was Rejected (and Why)

Prototyped in [`exp/picornt_simd.c`](../exp/picornt_simd.c) and ablated on live **Apple Silicon `aarch64` (NEON)** and **Intel N97 `x86_64` (AVX2)**:

### Promoted to `core/picornt_simd.c`, `core/picornt_exact_simd.c`, and `exp/picolrn_fast_simd.c`
Pure-C11 [`core/picornt.c`](../core/picornt.c), [`core/picornt_exact.c`](../core/picornt_exact.c), and [`exp/picolrn_fast.c`](../exp/picolrn_fast.c) remain strictly intrinsics-free. The SIMD-accelerated drop-in counterparts live alongside them as [`core/picornt_simd.c`](../core/picornt_simd.c), [`core/picornt_exact_simd.c`](../core/picornt_exact_simd.c), and [`exp/picolrn_fast_simd.c`](../exp/picolrn_fast_simd.c). All intrinsics are cleanly guarded (`PICO_USE_NEON` / `PICO_USE_AVX2` / `PICO_LRN_NEON` / `PICO_LRN_AVX2`), automatically fall back to portable ISO C11 (or forced via `-DPICO_NO_SIMD=1`), compile with **0 warnings** under `-std=c11 -O3 -Wall -Wextra -Wpedantic`, and pass **ASan + UBSan** cleanly:
1. **Bit-exact SIMD `downsample_2x` (`core/picornt_simd.c`):**
   - **NEON:** `vpaddlq_u8` + `vaddq_u16` + `vrshrn_n_u16(..., 2)` (16 output px/iter; exact `(a+b+c+d+2)>>2`, avoiding nested `vrhadd` 1-bit drift).
   - **AVX2:** `_mm256_maddubs_epi16` + `_mm256_add_epi16(..., 2)` + `_mm256_srli_epi16(..., 2)` + `_mm_packus_epi16` (16 output px/iter).
2. **Vectorized `precompute_tree6_upright` & `precompute_tree6_rotated` (`core/picornt_simd.c`, `core/picornt_exact_simd.c`, `exp/picolrn_fast_simd.c`):**
   - **NEON:** `vld2q_s8` + `int16x8` fast path (`s <= 255`, since `|tc*s| <= 32,385`) storing 16 contiguous `int32` offsets via `vst1q_s32` (no `vld4`/`vst2` overhead); 32-bit NEON path for `s > 255` and rotated trees.
   - **AVX2:** `_mm256_cvtepi8_epi16` + `_mm256_mullo_epi16` + `_mm256_madd_epi16` computes `dr*ldim + dc` for 8 offsets/iter in 4 instructions (`s <= 255, ldim <= 32767`); `madd_epi16` also vectorizes rotated trees when `|qcos|, |qsin| <= 32767`.
3. **64-bit Paired Offset Loads (`TREE_STEP`) + 16-Wide ILP Batches:**
   - `memcpy(&pair, off + 2*idx, 8)` fetches `(off[2*idx], off[2*idx+1])` in one L1 load (zero strict-aliasing UB), cutting per-tree `off[]` loads in half and unlocking 16-wide ILP without load-port saturation on both Apple Silicon and Intel N97.
4. **AVX2 8-Wide Branchless Survivor Compaction (`kAvxPerm8[256]`):**
   - Compile-time `static const uint64_t kAvxPerm8[256]` + `kAvxPop8[256]` (thread-safe, zero mutable state, zero GNU extensions) drives `_mm256_movemask_ps` + `_mm256_permutevar8x32_epi32` / `_mm256_permutevar8x32_ps` inside `apply_precomp_tree` on `x86_64` AVX2.
5. **Trainer Feature-Inner SIMD (`exp/picolrn_fast_simd.c` `accum_interior_features`):**
   - Vectorizes 8 candidate splits' `(o0, o1)` offsets (`int16x8` NEON / `_mm_mullo_epi16` AVX2) and eliminates the 50%-entropy `if (base[o0] <= base[o1])` branch via **100% IEEE-754 double bit-exact** masked SIMD accumulation (`float64x2_t` `vandq_u64` on NEON; `__m256d` `_mm256_and_pd` on AVX2).

### Rejected Prototypes (Documented Negative Results)
- **AVX2 `vpgatherdd` tree traversal (`-DSIMD_AVX_GATHER=1`):** **3.3× slower** on Intel N97 (`2,601 ms` vs `782 ms` FDDB Fold 1) because `vpgatherdd` is microcoded and stall-heavy on x86_64.
- **NEON `vqtbl4q_u8` Tree 0 / Tier 1 + `while(mask)` compaction:** **15% slower** on Apple Silicon (`1,259–1,315 ms` vs `1,081 ms` FDDB 3-fold) due to 4-register table load pressure, NEON→GPR store-forwarding stalls, and unpredictable branch mispredictions on 41%-entropy masks.
- **NEON `vqtbl1q_u8` compress-store in `apply_precomp_tree`:** **6% slower** on Apple Silicon (`1,174 ms` vs `1,108 ms`) because scalar `lut[l]` → NEON lane inserts + `vaddvq_u32` cross-domain transfer + `if (m)` branches cost more than Apple Silicon's 3-wide scalar `fadd/fcmp/cinc`.
- **Raising `PRECOMP_MIN_N` (`16`/`24`) or hoisting Level-1 offsets:** Slower (`1,196–1,567 ms`) due to losing 4-wide ILP or spilling GPRs.

---

## Cross-CPU Verification & Benchmarks

Raw logs: [`bench/results/exp_simd_aarch64.txt`](../bench/results/exp_simd_aarch64.txt) and [`bench/results/exp_simd_x86_n97.txt`](../bench/results/exp_simd_x86_n97.txt).

### 1. Apple Silicon `aarch64` (`gcc 13.3 -O3`, Full 10-Fold FDDB 2,845 imgs + 640×480 `s=1.2, min=100`)

| Runtime + Cascade | Full FDDB (`s=1.1`) | vs 2013 (`31,914 ms`) | vs Prior Scalar | 640×480 Upright | 640×480 Rot8 |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 2013 `core/picornt_original.c` + `facefinder` | 31,914 ms | 1.00× | — | 0.838 ms | 5.140 ms |
| `core/picornt_exact_simd.c` (NEON) + `facefinder` | **3,859 ms** | **8.27×** | +7.3% *(vs `picornt_exact.c` 4,139 ms)* | **0.189 ms** (5,291 FPS) | **1.102 ms** |
| `core/picornt_simd.c` (`NO_SIMD`, PAIR64+16x) + `facefinder` | 3,416 ms | 9.34× | +9.4% *(vs `picornt.c` 3,737 ms)* | 0.125 ms (8,000 FPS) | 0.703 ms |
| **`core/picornt_simd.c` (NEON) + `facefinder`** | **3,320 ms** | **9.61×** | **+12.6%** *(vs `picornt.c` 3,737 ms)* | **0.117 ms** (**8,547 FPS**) | **0.644 ms** (+10.6%) |
| **`core/picornt_simd.c` (NEON) + `ff_a1_q01_m00.bin`** | **3,055 ms** | **10.45×** | **+13.2%** *(vs 3,458 ms)* | **0.108 ms** (**9,259 FPS**) | — |
| **`core/picornt_simd.c` (NEON) + `p3_clean_cw_t3.bin`** | **4,638 ms** | **6.88×** | **+11.0%** *(vs 5,150 ms)* | — | — |
| **Multi-View (NEON) `facefinder + p4_profile_left_fast`** | **8,731 ms** | **3.66×** *(3 views!)* | **+10.5%** *(vs 9,646 ms)* | — | — |

### 2. Intel N97 `x86_64` (`gcc 13.3 -O3 -mavx2`, FDDB Fold 1 290 imgs + 640×480 `s=1.2, min=100`)

| Runtime (`facefinder`) | FDDB Fold 1 | vs 2013 (`7,000 ms`) | vs Pure-C `picornt.c` (`929 ms`) | 640×480 Upright | 640×480 Rot8 |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 2013 `core/picornt_original.c` | 7,000 ms | 1.00× | — | — | — |
| Pure-C `core/picornt.c` (`-O3`, 8-wide) | 929.2 ms | 7.53× | 1.00× | 0.391 ms (2,558 FPS) | 2.233 ms |
| `core/picornt_exact_simd.c` (`NO_SIMD`) | 1,013.6 ms | 6.91× | — | 0.569 ms | 3.438 ms |
| **`core/picornt_exact_simd.c` (`-mavx2`)** | **906.7 ms** | **7.72×** | **+11.8%** *(vs `NO_SIMD`)* | **0.482 ms** (+18.0%) | **2.895 ms** (+18.7%) |
| `core/picornt_simd.c` (`NO_SIMD`, PAIR64+16x) | 855.1 ms | 8.19× | +8.7% | 0.376 ms | 2.159 ms |
| **`core/picornt_simd.c` (`-mavx2`)** | **745.1 ms** | **9.39×** | **+24.7%** | **0.292 ms** (**3,425 FPS**, **+33.9%**) | **1.527 ms** (**+46.2%**) |

### 3. Trainer Acceleration (`exp/picolrn_fast_simd.c` vs pure-C `exp/picolrn_fast.c`)

| Platform / Benchmark | Scalar (`-DPICO_NO_SIMD=1`) | SIMD (NEON / AVX2) | Speedup | Bit-Exactness |
| :--- | ---: | ---: | ---: | :---: |
| Apple Silicon `aarch64` (10 threads, `caltech_5592`, 60 trees, `nrands=512`) | `64.93 s` (`1.092 s/tree`) | **`32.44 s`** (**`0.477 s/tree`**) | **2.00× total / 2.29× per-tree** | — |
| Apple Silicon `aarch64` (1 thread, 300 imgs, `nrands=256`, deterministic) | `0.030 s/tree` (`0.23 s`) | **`0.007 s/tree`** (**`0.10 s`**) | **3.8×–4.1× per-tree** | **100% `cmp` identical** |
| Intel N97 `x86_64` (1 thread, `accum_interior_features`, `N=50k, nrands=512`) | `0.094 s` | **`0.053 s`** | **1.76×** | **100% `memcmp` identical** |

### 4. Bit-Exactness & Cross-ISA SHA-256 Verification
- `core/picornt_exact.c` (pure C11) and `core/picornt_exact_simd.c` (NEON & AVX2) vs 2013 `core/picornt_original.c` on FDDB Fold 1: **100% bit-exact** (`b4132ac50ad2e504fa833fe0425f698c9a9af01d8c8e739d0806d9cc552f91e6` on both `aarch64` and `x86_64`).
- `core/picornt_simd.c` (NEON & AVX2 & `NO_SIMD`) vs pure-C `core/picornt.c`: **100% bit-exact** on FDDB Fold 1, 640×480 upright, and 640×480 rot8.
- Cross-ISA `core/picornt_simd.c` (`aarch64` NEON with `-ffp-contract=off` vs `x86_64` AVX2): **100% identical SHA-256** across all three workloads (`afc2fe18...`, `5647bab6...`, `57aa8142...`).

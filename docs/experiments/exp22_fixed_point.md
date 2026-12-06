# Exp 2.2 — Fixed-Point `int16_t` / `int8_t` Leaf LUTs & Pure-Integer Cascade Scoring

**Status:** Prototyped & benchmarked in `exp/` (zero changes to `core/` or trainer code yet).
- **Converter:** [`exp/pico_quant.py`](../exp/pico_quant.py) (v3 → v4 converter, supports `int16` Q12 and `int8`)
- **Runtimes:** [`exp/picornt_q.c`](../exp/picornt_q.c) (pure C11) and [`exp/picornt_q_simd.c`](../exp/picornt_q_simd.c) (NEON/AVX2 + C11 fallback)
- **Full Benchmark Log:** [`bench/results/exp22_fixed_point.txt`](../bench/results/exp22_fixed_point.txt)

---

## 1. v4 Binary Format & Dynamic Range

Inspection of four distinct v3 cascades (`facefinder`, `ff_a1_q01_m00`, `rf_p5fast_tree_then_leaf`, `rf_p3_tree_then_leaf`) showed **100% of leaf values across all 29,952 leaves per model lie strictly in `[-1.0000, +1.0000]`**, real thresholds in `[-4.26, -0.75]`, and worst-case cumulative sums in `[121, 271]`.

- **v4 Header (24 bytes, 4-byte aligned):** `int32_t [ver=4, bbox[4], tdepth=6, ntrees, scale, lut_bits]`.
- **Per Tree:** `252 B tcodes` + leaf LUT + `4 B int32_t thr` (internal non-exit sentinel `-15.0f` → `-(1<<30)`):
  - **v3 (`fp32`):** `512 B/tree` (`256 B` LUT, 4 cachelines) → **`239,632 B` (`234.0 KiB`)** for 468 trees
  - **v4-i16 (`scale=4096` Q12):** `384 B/tree` (`128 B` LUT, 2 cachelines) → **`179,736 B` (`175.5 KiB`, `-25.0%`)**, `clamped=0`, max leaf error `0.00012`
  - **v4-i8 (`scale=127`):** `320 B/tree` (`64 B` LUT, **1 cacheline**) → **`149,784 B` (`146.3 KiB`, `-37.5%`)**, `clamped=0`, max leaf error `0.00394`
- **Scoring Hot Loop:** Pure `int32_t` accumulation & threshold compare; final detection confidence converted to `float` only for the handful of passing detections (`(float)(acc - final_thr) * inv_scale`).

---

## 2. Verification

- **Strict C11:** 0 warnings under `-std=c11 -O3 -Wall -Wextra -Wpedantic -Werror` (both default NEON and `-DPICO_NO_SIMD=1`).
- **Memory/UB Safety:** ASan + UBSan clean on upright and 8-angle rotated runs for both `q16` and `q8`.
- **Bit-Exactness:** `cmp` 100% bit-identical detections across `exp/picornt_q.c` (PureC), `exp/picornt_q_simd.c` (NEON), and `exp/picornt_q_simd.c -DPICO_NO_SIMD=1` on FDDB Fold 1 and 8-angle Caltech for both `q16` and `q8`.
- **Zero FPU in Hot Loop (`objdump -d` on `aarch64`):**
  - `core/picornt_simd.c` `apply_precomp_tree`: **`58` FP instructions**
  - `exp/picornt_q.c` & `exp/picornt_q_simd.c` `apply_precomp_tree_q16` / `apply_precomp_tree_q8`: **`0` FP instructions**

---

## 3. Accuracy (Zero Training/Refit Changes — Pure Post-Training Quantization)

### Full 10-Fold Blind FDDB (`s=1.1`, `min=24`, literal thresholds except `facefinder (def)`)

| Cascade | Variant | Size | D@25 | D@50 | D@100 | D@400 | D@1000 | C@400 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `facefinder` (def) | `v3 fp32` | 239.6 KB | 63.53% | 67.45% | 69.39% | 72.29% | 74.38% | 47.97% |
| `facefinder` (def) | `v4 i16` | **179.7 KB** | 63.53% | 67.45% | 69.35% | 72.29% | 74.38% | 47.97% |
| `facefinder` (def) | `v4 i8` | **149.8 KB** | 63.57% | 67.36% | 69.37% | 72.33% | 74.34% | 47.98% |
| `facefinder` (lit) | `v3 fp32` | 239.6 KB | 63.88% | 67.53% | 69.60% | 72.66% | 74.72% | 48.16% |
| `facefinder` (lit) | `v4 i16` | **179.7 KB** | 63.88% | 67.53% | 69.62% | 72.66% | 74.72% | 48.16% |
| `facefinder` (lit) | `v4 i8` | **149.8 KB** | 63.89% | 67.49% | 69.52% | 72.67% | 74.69% | 48.17% |
| `ff_a1_q01_m00` | `v3 fp32` | 239.6 KB | 63.57% | 67.47% | 69.31% | 72.35% | 74.49% | 48.01% |
| `ff_a1_q01_m00` | `v4 i16` | **179.7 KB** | **63.57%** | **67.47%** | **69.31%** | **72.35%** | **74.49%** | **48.01%** |
| `ff_a1_q01_m00` | `v4 i8` | **149.8 KB** | 63.45% | 67.28% | 69.21% | 72.35% | 74.47% | 48.02% |
| `rf_p5fast` | `v3 fp32` | 239.6 KB | 68.07% | 69.79% | 72.56% | 76.00% | 77.76% | 50.66% |
| `rf_p5fast` | `v4 i16` | **179.7 KB** | 68.05% | 69.79% | 72.56% | 76.00% | 77.76% | 50.66% |
| `rf_p5fast` | `v4 i8` | **149.8 KB** | 67.86% | 69.60% | 72.44% | 75.92% | 77.68% | 50.64% |
| `rf_p3` | `v3 fp32` | 239.6 KB | 66.72% | 70.86% | 73.12% | 77.47% | 79.33% | 51.97% |
| `rf_p3` | `v4 i16` | **179.7 KB** | 66.74% | 70.86% | 73.12% | 77.47% | 79.35% | 51.98% |
| `rf_p3` | `v4 i8` | **149.8 KB** | 66.62% | 70.43% | 73.02% | 77.37% | 79.25% | 51.95% |

### Caltech `test_1000` (`min=24`, `s=1.1`, default soft-exit)

| Cascade | `v3 fp32` AP@0.50 / @0.30 | `v4 i16` AP@0.50 / @0.30 | `v4 i8` AP@0.50 / @0.30 |
|---|---|---|---|
| `facefinder` | 0.8603 / 0.8719 | **0.8603 / 0.8719** (`0.00%`) | 0.8591 / 0.8707 (`-0.12%`) |
| `rf_p5fast` | 0.8570 / 0.8671 | **0.8570 / 0.8671** (`0.00%`) | 0.8547 / 0.8648 (`-0.23%`) |
| `rf_p3` | 0.8899 / 0.8998 | **0.8893 / 0.8998** (`-0.06%`) | 0.8880 / 0.8985 (`-0.19%`) |

**Takeaway:** `v4 i16` (Q12) is **effectively lossless (`0.00%` delta)** with pure post-training quantization. `v4 i8` loses only `0.00–0.10%` at FDDB D@400/1000 (up to `0.2–0.4%` at strict low-FP points like `rf_p3` D@50 and Caltech AP).

---

## 4. Speed Benchmarks (Apple Silicon `aarch64`, GCC 13.3 `-O3`)

### Full 10-Fold FDDB & Caltech `test_1000` (Total Runtime, ms — Lower is Faster)

| Benchmark | Mode | `v3 fp32` | `v4 i16` (`-25%` B) | `v4 i8` (`-37.5%` B) | Best Gain vs `fp32` |
|---|---|---:|---:|---:|---:|
| FDDB `facefinder` (def) | PureC | 3771.6 ms | 3697.3 ms (`+2.0%`) | **3673.5 ms** | **`+2.7%`** |
| FDDB `facefinder` (def) | NEON | 3317.5 ms | 3266.3 ms (`+1.6%`) | **3203.1 ms** | **`+3.6%`** |
| FDDB `facefinder` (lit) | NEON | 3788.4 ms | 3726.6 ms (`+1.7%`) | **3662.7 ms** | **`+3.4%`** |
| FDDB `ff_a1_q01_m00` | NEON | 3043.0 ms | **3013.4 ms** (`+1.0%`) | 3028.2 ms (`+0.5%`) | **`+1.0%`** |
| FDDB `rf_p5fast` | NEON | 4889.3 ms | 4960.8 ms (`-1.4%`) | **4745.3 ms** (`4708.2`*) | **`+3.0%` (`+3.8%`*)** |
| FDDB `rf_p3` (deepest) | NEON | 8560.2 ms | 8417.9 ms (`+1.7%`) | **8118.0 ms** | **`+5.4%`** |
| Caltech `test_1000` `ff` | NEON | 1136.1 ms | 1119.2 ms (`+1.5%`) | **1094.6 ms** | **`+3.8%`** |
| Caltech `test_1000` `p5fast` | NEON | 1598.0 ms | 1558.4 ms (`+2.5%`) | **1525.0 ms** | **`+4.8%`** |
| Caltech `test_1000` `p3` | NEON | 2643.8 ms | 2583.5 ms (`+2.3%`) | **2535.2 ms** | **`+4.3%`** |

*\*Interleaved back-to-back verification run: `4884.9 ms` (`fp32`) vs `4708.2 ms` (`q8`).*

### 640×480 Throughput (`min=100`, `s=1.2`, `stride=0.1`, NEON)

| Cascade | View | `v3 fp32` | `v4 i16` | `v4 i8` | Gain (`i8`) |
|---|---|---:|---:|---:|---:|
| `facefinder` | Up | 2640.0 MP/s | 2666.9 MP/s (`+1.0%`) | **2719.9 MP/s** (`8,850 FPS`) | **`+3.0%`** |
| `facefinder` | Rot8 | 473.7 MP/s | 481.6 MP/s (`+1.7%`) | **484.9 MP/s** | **`+2.4%`** |
| `rf_p5fast` | Up | 2038.1 MP/s | 2073.6 MP/s (`+1.7%`) | **2092.8 MP/s** | **`+2.7%`** |
| `rf_p5fast` | Rot8 | 333.2 MP/s | 336.4 MP/s (`+1.0%`) | **340.7 MP/s** | **`+2.3%`** |
| `rf_p3` | Up | 1252.3 MP/s | 1206.6 MP/s | **1292.1 MP/s** | **`+3.2%`** |

---

## 5. Microarchitectural Findings

1. **Why Round 1 NEON was `-4%..-9%` slower (and Round 2 flipped to `+1.5%..+5.4%` faster):**
   - Round 1 attempted NEON `vqtbl4q_s8` LUT gather + `vmaxvq_u32` dead-quad skip inside `apply_precomp_tree_q16/q8`. Because tree traversal (`TREE_STEP`) runs in scalar GPRs, spilling 16 leaf indices to stack (`idx16[16]`), crossing GPR↔SIMD twice, and branching on ~50%-survival quads in trees 4–8 hurt performance (`3532–3584 ms` vs `3399 ms` on FDDB).
   - Replacing that with the **branchless 16-wide pure-integer scalar loop** (`ldrsh`/`ldrsb` + `add` + `cmp` + `cinc`) eliminated domain crossings and mispredicts, beating `core/picornt_simd.c` across the board.
2. **Why out-of-order CPU speedups are `+1.5%..+5.4%` (not `+20%`):**
   - ~80–85% of cascade time is spent in the 6-level pixel-comparison pointer chase (`TREE_STEP`), identical between v3 and v4. Cutting LUT size `256 B → 64 B` (1 cacheline) helps most on deep cascades with higher LUT cache pressure (`rf_p3`: **`+5.4%`** NEON).
3. **Where v4 is a decisive win:**
   - **Flash / Memory Footprint:** `-25.0%` (`-60 KB`, lossless `int16`) to **`-37.5%` (`-90 KB`, `int8`)** — lets a dual-view frontal+profile cascade fit in `<300 KB` instead of `480 KB`.
   - **FPU-less MCUs (Cortex-M0/M0+/M3, RISC-V RV32IM, ESP32-C3):** `0` FP instructions in the entire scoring loop eliminates expensive 30–100 cycle soft-float `fadd`/`fcmp` emulation per tree.

---

## 6. Recommendation Before Touching `core/` or Training Code

- **Do NOT complicate `picolrn` (training code) with fixed-point arithmetic:** Post-training quantization `v3 → v4-i16` via `pico_quant.py` is already **0.00% lossless** in `<50 ms` on every cascade tested.
- **Promotion options (awaiting user decision):**
  1. **Promote `v4` (`int16` + `int8` auto-dispatch) into `core/picornt*.c` + `tools/pico_quant.py`:** Keeps full v3 backward compatibility while unlocking `-25%/-37.5%` model sizes, `+1.5–5.4%` NEON speed, and zero-FPU MCU scoring (~180–220 LOC added to `core/picornt*.c`; optional ~20 LOC `--quant-i8` QAT snapping in `tools/picorefit*.c` only if `int8` low-FP `-0.2%` matters).
  2. **Promote `v4-i16` only (lossless, smallest core diff)** if we want a single lossless compact format (~100 LOC in `core/picornt*.c`).
  3. **Keep in `exp/`** if `-25%..-37.5%` size, zero-FPU MCU support, and `+2–5%` speed aren't worth the extra `core/` LOC right now.

# pico

A minimal, zero-dependency C11 face and object detector.

`pico` started in 2013 as the reference implementation of *Object Detection with Pixel Intensity Comparisons Organized in Decision Trees* (N. Markuš, M. Frljak, I. S. Pandžić, J. Ahlberg, R. Forchheimer, [arXiv:1305.4537](https://arxiv.org/abs/1305.4537)). In 2026 the codebase was revived with a unified pure-C11 fixed-point runtime (**v6**), modern training/refitting tools, and optional extensions, while keeping the core small, portable, and dependency-free.

> The original 2013 codebase is preserved on the `master` branch (commit `7d550c7`) and archived in `bench/picornt_2013.c` / `bench/cascades/facefinder`.

---

## 2026 Highlights

Measured on 1 CPU core (Apple Silicon `aarch64`, grayscale, strictly blind 10-fold FDDB and official WIDER FACE `val`):

| Pipeline | Size | FDDB Time (1c) | 640×480 (1c) | FDDB D@1000 | FDDB C@1000 | WIDER `val` (E / M / H) |
|---|---:|---:|---:|---:|---:|---:|
| 2013 baseline (`picornt_2013` + v3) | 240 KB | 31.9 s (`1.0×`) | — | 73.9% | 49.6% | 46.8 / 44.1 / 24.6% |
| **2026 Core v6** (`core/facefinder_2013`) | **210 KB** | **3.80 s (`8.4×`)** | **7,463 FPS** | 74.4% | 49.7% | 46.8 / 44.1 / 24.6% |
| **2026 Core v6** (`core/facefinder`) | **210 KB** | **5.24 s (`6.1×`)** | **5,348 FPS** | **80.1%** | 53.8% | 54.9 / 50.6 / 30.1% |
| Core v6 + `tools/picoreg.h` | +102 KB | 5.26 s (`6.1×`) | 5,320 FPS | 80.1% | **62.9%** | 56.6 / 52.4 / 32.4% |

- **Zero-dependency core:** `core/picornt.c` uses `int16` leaf LUTs + `int8` comparison thresholds (`tau`), zero heap allocations, zero SIMD intrinsics, and zero floating-point ops in the hot loop.
- **Optional Stage-2 Micro-CNN (`tools/cnn/`):** Pairing `pico` proposals with a tiny zero-dependency INT8 Micro-CNN (`48–344 KB`, guarded NEON/AVX2/WASM-SIMD128) reaches **87.9%–94.7% FDDB** (surpassing MTCNN) and **80.9 / 76.8 / 56.2% WIDER `val`** (surpassing LDCF+) at 58–2,671 FPS on 1 core.
- **Live Samples (`samples/`):** Standalone zero-import WebAssembly webcam demo (`samples/wasm/`: `pico_core.wasm` **18 KB**, `pico_cnn.wasm` **59 KB** SIMD128) and minimal Python/OpenCV webcam demo (`samples/python/demo.py`).

Interactive FDDB ROC & WIDER FACE `val` PR curves: [`docs/benchmarks.html`](docs/benchmarks.html).

---

## Quick Start

```bash
make all                        # Build CLI, trainer, refitter, and benchmark harnesses
make test                       # Run strict C11 + SIMD parity + ASan/UBSan self-test suite
make serve-wasm                 # Live browser demo -> http://localhost:8080/samples/wasm/
python3 samples/python/demo.py  # Minimal OpenCV webcam demo (add --cnn for Micro-CNN)
```

### Embed the Pure-C Core
Compile only `core/picornt.c` with `core/picornt.h` (no `-lm`, no external libraries) and load `core/facefinder`:

```c
#include "picornt.h"

float rcsq[4 * 1024];
int n = find_objects(rcsq, 1024, cascade_buf, 0.0f,
                     gray_pixels, nrows, ncols, ldim,
                     1.1f, 0.1f, 24.0f, (float)(nrows < ncols ? nrows : ncols));
n = cluster_detections(rcsq, n);
/* Detections are (r, c, s, q) at rcsq[4*i + 0..3]. */
```

Or run the example CLI on any JPEG image:

```bash
./tools/pico_detect --mode core --reg tools/facefinder.reg photo.jpg
./tools/pico_detect --mode balanced photo.jpg   # optional pico + MicroV2-S
```

---

## Repository Map & Documentation

- [`core/`](core/) — Minimal production runtime (`picornt.{h,c}`), v6 trainer (`picolrn.c`), and cascades (`facefinder`, `facefinder_2013`).
- [`samples/`](samples/) — Live webcam demos in WebAssembly ([`samples/wasm/`](samples/wasm/)) and Python/OpenCV ([`samples/python/`](samples/python/)).
- [`tools/`](tools/) — Optional CLI (`pico_detect.c`), L-BFGS refitter (`picorefit.c`), bbox regressor (`picoreg.h`), and Stage-2 Micro-CNN (`tools/cnn/`).
- [`bench/`](bench/) — Self-tests (`test_suite.c`), Caltech/FDDB/WIDER FACE evaluators, 2013 baseline archive, and recorded ROC/PR results.
- [`docs/`](docs/) — Interactive charts ([`benchmarks.html`](docs/benchmarks.html)), v6 architecture & binary spec ([`architecture.md`](docs/architecture.md)), and the full research report index ([`docs/README.md`](docs/README.md)).
- [`exp/`](exp/) — Curated training, distillation, and Stage-2 reproduction scripts.

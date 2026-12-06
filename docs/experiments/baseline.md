# Baseline Measurements (Upstream `core/picornt.c`)

## Environment
- **Host:** Linux `aarch64` (10-core Apple Silicon, NEON `asimd`, `i8mm`, `dot`), single-threaded runtime
- **Compiler:** `gcc 13.3.0`, `-std=c11 -O3 -Wall -Wextra`
- **Cascade:** `bench/cascades/facefinder` (239,632 B, `version=3`, `tdepth=6`, `ntrees=468`)
- **Dataset:** `datasets/caltechfaces` (7,092 valid JPEGs, 10,524 faces, 998.7 MP total)
- **Deterministic Splits (`tools/make_splits.py`, seed `20130519`):**
  - `bench/splits/caltech_val_500.txt` — 500 images, 754 faces (695 with `s >= 24`)
  - `bench/splits/caltech_test_1000.txt` — 1,000 images, 1,473 faces (1,385 with `s >= 24`)
  - `bench/splits/caltech_train_5592.txt` — 5,592 images (reserved if retraining cascades)
  - `bench/splits/caltech_speed_100.txt` — 100 images for fixed-resolution speed benchmarks

## Speed & Accuracy Baselines

| Benchmark | Params | Speed (ms/img) | Throughput | AP@0.50 | AP@0.30 | F1 @ `q>=5.0` | Peak RSS |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `caltech_val_500` | `min=24, s=1.1, t=0.1, ang=1` | 11.932 | 13.00 MP/s (10.83 Mwin/s) | 0.8234 | 0.8431 | 85.41% (Rec 80.37%, Prec 91.13%) | 79.5 MB |
| `caltech_test_1000` | `min=24, s=1.1, t=0.1, ang=1` | 10.508 | 13.12 MP/s (10.82 Mwin/s) | 0.8659 | 0.8793 | 88.70% (Rec 83.16%, Prec 95.03%) | 138.4 MB |
| `speed_100` (640×480) | `min=100, s=1.2, t=0.1, ang=1` | 0.840 | 365.71 MP/s (6.28 Mwin/s) | — | — | — | 34.1 MB |
| `speed_100` (640×480 rot8) | `min=100, s=1.2, t=0.1, ang=8` | 5.138 | 59.79 MP/s (8.22 Mwin/s) | — | — | — | 34.2 MB |

Raw logs and golden regression detections live in `bench/results/`:
- `baseline_val500.txt` / `baseline_val500.dets`
- `baseline_test1000.txt`
- `baseline_speed_640x480.txt`
- `baseline_speed_640x480_rot8.txt`

## FDDB Accuracy Baseline (Primary Unbiased Benchmark — arXiv:1305.4537 Figs. 4 & 5)
Dataset: `datasets/fddb` (10 folds, **2,845 images, 5,171 faces**, 420.26 MP).
Evaluated with `bench/bench_fddb` implementing the official UMass FDDB protocol (pixel-grid region IoU clipped to image bounds + Kuhn-Munkres Hungarian bipartite matching + discrete & continuous ROC).

### Paper Reproduction (`minsize=24, scalefactor=1.2, stridefactor=0.1, shape=rect`)
Speed: **17.93 s** total (**6.302 ms/img**, 23.44 MP/s), eval: 237 ms.

| False Positives | Paper Fig. 4 (Disc, visual) | Reproduced Disc (`s=1.2`) | Paper Fig. 5 (Cont, visual) | Reproduced Cont (`s=1.2`) | Denser Scan (`s=1.1`) Disc / Cont |
|---:|---:|---:|---:|---:|---:|
| 50 | ~61.5% | **62.81%** | ~40.5% | **41.43%** | 63.72% / 42.27% |
| 100 | ~65.0% | **66.16%** | ~43.0% | **43.69%** | 67.57% / 44.88% |
| 200 | ~67.5% | **68.11%** | ~44.5% | **45.08%** | 70.53% / 46.94% |
| 300 | ~68.5% | **69.14%** | ~45.3% | **45.86%** | 71.46% / 47.67% |
| 400 | ~69.2% | **69.99%** | ~45.8% | **46.52%** | 72.09% / 48.13% |

- `scale=1.1` speed on FDDB: **31.91 s** total (**11.218 ms/img**, 13.17 MP/s).
- Matches the published Figures 4 & 5 curves within ~0.7–1.2% across the full `[0, 400]` FP range (small positive delta expected from the released GitHub `facefinder` cascade vs. the 2013 paper cascade).

## Reproducing & Testing Candidates
```bash
# Run fast Caltech + 640x480 speed suite against core/
make bench-fast

# Run full FDDB benchmark (paper scale=1.2 or dense scale=1.1)
make run-fddb-paper
make run-fddb

# Build and test an experimental implementation in exp/
make bench bench-fddb PICO_SRC=exp/picornt_opt.c
./bench/bench_fddb --minsize 24 --scalefactor 1.1 --dump-dets /tmp/cand_fddb.dets
python3 tools/compare_dets.py bench/results/baseline_fddb_s11.dets /tmp/cand_fddb.dets
```

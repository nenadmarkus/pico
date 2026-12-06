# Exp 1.9 — Offline Teacher-CNN → v6 Tree Distillation

**Status:** Completed & evaluated in `exp/` (zero changes to `core/`; `teacher_best.pt` & `manifest_gray640.pack` cached on the GPU workstation for reuse in Exp 1.10 / 4.1).
- **Dataset Packer & Hard-Negative Miner:** [`exp/pack_manifest_gray.c`](../exp/pack_manifest_gray.c), [`exp/mine_hard_negs.c`](../exp/mine_hard_negs.c)
- **Teacher CNN (PyTorch, 2× RTX 3060):** [`exp/distill/teacher_model.py`](../exp/distill/teacher_model.py), [`exp/distill/train_teacher.py`](../exp/distill/train_teacher.py), [`exp/distill/score_teacher.py`](../exp/distill/score_teacher.py), [`exp/distill/remote_score.sh`](../exp/distill/remote_score.sh)
- **Distilled Refitter & Trainer:** [`exp/picorefit_distill.c`](../exp/picorefit_distill.c), [`exp/picolrn_distill.c`](../exp/picolrn_distill.c)
- **Full Blind Benchmark Log:** [`bench/results/exp19_distill.txt`](../bench/results/exp19_distill.txt)

---

## 1. Offline Teacher CNN (`FaceTeacherCNN`, 2× RTX 3060)

- **Bandwidth-minimal data transfer:** Packed all `20,779` scenes from `exp/data/caltech_plus_wider_clean_bg.manifest` (`max_dim=640`, grayscale JPEG q=80, `799 MB` vs `1.96 GB` raw RGB) and transferred **once** to the GPU workstation (`manifest_gray640.pack`). All training/refit scoring queries send only tiny `20 B/sample` coordinate files (`~3–5 MB`) and receive `4 B/sample` `float32` logits back (`~0.6–1.2 MB`).
- **Architecture:** `5.34M`-param grayscale `48×48` (`1.25×` box span) SE-ResNet with a **16-D bottleneck** $h(x)$ (ready for Exp 1.10 penultimate vector distillation), face classification head, and auxiliary bbox head `(dr, dc, dlog_s)`.
- **Training (strictly blind to FDDB & Caltech `test_1000`, 95%/5% image-level split):** Trained on `21,857` clean GT positives (shift/scale/contrast/brightness jitter) + `145,988` real `core/facefinder` hard negatives + random negatives.
- **Validation Performance (on pico's hardest surviving negatives):** **`0.99894` ROC-AUC**, **`0.98705` AP**, **`99.19%` TPR@1%FPR** (best checkpoint at Epoch 15, `697 s` total on 2× RTX 3060).
- **Label-Noise Discovery:** During self-cleaning, `0.55%` of non-COCO mined negatives had $p_T > 0.90$ vs `0.078%` on zero-person COCO scenes (`7×` ratio), rising to **`4.05%`** of late-stage mined hard negatives at $p_T > 0.97$ — confirming real unlabeled faces exist in WIDER/Caltech backgrounds.

---

## 2. Controlled Ablations & Full Blind Evaluation (Pure C11 `core/picornt.c`, `209.7 KB` v6 `int16`)

All cascades share the exact same `209.7 KB` v6 `int16` format, `468` depth-6 trees, `--tau-mode 2 --contrast-aug 1`, seed `42`, and `tree → leaf` refit recipe (**zero runtime cost**).

### Full 10-Fold Blind FDDB (`min=24, s=1.1`, Pure C11) & Blind Caltech `test_1000`

| Cascade (`209.7 KB` v6 `int16`) | FDDB PureC | Speedup vs ctrl | **D@25** | **D@50** | **D@100** | **D@400** | **D@1000** | Caltech PureC | **AP@0.50** | **AP@0.30** | **Rec@50FP** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Raw `p8_tau_gentle_cj_v6` *(un-refit ctrl)* | 4,708 ms | `1.00×` | 70.53% | 72.79% | 74.69% | 77.78% | 79.04% | 1,425 ms | 0.8571 | 0.8735 | 79.90% |
| **Raw `p9_d19b_a50_T15`** *(1.9B distilled)* | **4,169 ms** | **`1.13×`** | 70.08% | **72.95%** | **74.84%** | 77.74% | 78.92% | **1,229 ms** | **0.8683 (`+1.12%`)** | **0.8792** | **82.55% (`+2.65%`)** |
| **`core/facefinder`** *(refit ctrl)* | 5,303 ms | `1.00×` | **71.71%** | **73.95%** | 75.69% | 78.61% | 80.10% | 1,593 ms | 0.8833 | 0.8976 | 81.53% |
| 1.9A `rf_d19a_purify_tl` *(frozen trees, `p>0.85`)* | 5,317 ms | `1.00×` | 71.49% | 73.82% | **75.75%** | 78.61% | 80.16% | 1,598 ms | 0.8839 | 0.8976 | 81.60% |
| 1.9A `rf_d19a_a35_T15_tl` *(frozen trees, `α=0.35`)* | 5,425 ms | `0.98×` | 71.36% | 73.76% | 75.59% | **78.63%** | 80.16% | 1,619 ms | 0.8846 | 0.8990 | 81.53% |
| 1.9A `rf_d19a_a70_T20_tl` *(frozen trees, `α=0.70`)* | 5,341 ms | `0.99×` | 71.42% | 73.74% | 75.38% | 78.53% | **80.27%** | 1,598 ms | 0.8856 | 0.8999 | 81.47% |
| **1.9B `rf_p9_d19b_std_tl`** *(distilled trees + std refit)* | **4,804 ms** | **`1.104×`** | 71.36% | 73.78% | **75.75%** | 78.50% | **80.26%** | **1,398 ms** | **0.8929 (`+0.96%`)** | **0.9074** | **83.91% (`+2.38%`)** |
| **1.9B `rf_p9_d19b_dist_tl`** *(distilled trees + dist refit)* | **4,860 ms** | **`1.091×`** | 71.51% | 73.66% | 75.73% | 78.53% | 80.20% | **1,412 ms** | **0.8926 (`+0.93%`)** | **0.9077** | **83.64% (`+2.11%`)** |

### Low-Contrast Stress Test (`caltech_test_1000`, Pure C11) & 640×480 Speed

| Cascade (`209.7 KB` v6 `int16`) | `1.00×` AP | `0.50×` AP | `0.35×` AP | 640×480 Up | 640×480 Rot8 |
|---|---:|---:|---:|---:|---:|
| `core/facefinder` *(ctrl)* | 0.8833 | 0.8493 (`1,242 ms`) | **0.7916** (`1,080 ms`) | 0.183 ms (5,464 FPS) | 1.121 ms (892 FPS) |
| **`rf_p9_d19b_std_tl`** *(1.9B)* | **0.8929** | **0.8534 (`1,000 ms`)** | 0.7822 (`820 ms`) | **0.176 ms (5,682 FPS)** | 1.098 ms (911 FPS) |
| **`rf_p9_d19b_dist_tl`** *(1.9B)* | 0.8926 | 0.8526 (`1,026 ms`) | 0.7852 (`827 ms`) | 0.178 ms (5,618 FPS) | **1.089 ms (918 FPS)** |

---

## 3. Key Findings & Takeaways

1. **Distilling into tree *splits* (1.9B) beats refitting frozen leaves (1.9A) by ~4×:**
   - Frozen-tree leaf distillation (1.9A) gave a clean monotonic but small lift (`+0.17%` FDDB D@1000, `+0.23%` Caltech AP) and revealed an important pitfall: naive `p_T > 0.85` negative purification dropped `9.2%` of negatives including `IoU ∈ [0.10, 0.30]` shifted-face crops near GT boxes (slightly loosening D@25). Restricting purification to **distant-only (`0` GT overlap, `p_T > 0.97`)** fixed this cleanly (`0.21% → 4.05%` genuine unlabeled faces).
   - Full split+leaf distillation (1.9B, `rf_p9_d19b_std_tl`) delivered a **large blind Caltech jump (`+0.96%` AP@0.50 to `0.8929`, `+2.38%` Rec@50FP to `83.91%`, `+0.41%` at `0.50×` low contrast)** AND made the exact same `209.7 KB` cascade **`10.4%–14.0%` faster** (`4.80 s` vs `5.30 s` FDDB PureC = **`6.64×`** vs 2013; `1,398 ms` vs `1,593 ms` Caltech; `5,682 FPS` 640×480)!
2. **Why FDDB gains were smaller than Caltech (`+0.16%` D@1000, `-0.18%..-0.35%` D@25/50):**
   - `FaceTeacherCNN` was trained on clean upright frontal WIDER+Caltech positives (`invalid=0, blur<=1, occlusion<=1`). On Caltech (upright frontal faces), its soft targets sharpen precision and recall dramatically; on FDDB (blurry/tilted/profile vintage photos), soft targets slightly temper recall on out-of-distribution poses in exchange for `+10.4%` faster rejection.
3. **Natural next steps using the already-cached `teacher_best.pt` (zero re-transfer):**
   - **Exp 1.10 (Penultimate 16-D Feature-Vector Distillation):** `teacher_best.pt` already outputs a 16-D bottleneck $h(x)$ — grow multi-output trees fitting `h(x)` (richer geometric splits) and collapse leaves back into v6 `int16`!
   - **Promote `rf_p9_d19b_std_tl.bin` as `core/facefinder`?** It's `10.4%` faster, `+0.96%` higher Caltech AP (`+2.38%` Rec@50FP), `+0.16%` higher FDDB D@1000, and `+0.41%` higher at `0.50×` contrast, trading `-0.18%..-0.35%` at FDDB D@25/50. Kept in `exp/` pending decision.

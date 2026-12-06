# Exp 1.10 — Penultimate 16-D Feature-Vector Distillation (Mode A & Mode B)

**Status:** Completed & evaluated in `exp/` — **definitively settles the offline CNN distillation direction (1.9 + 1.10)** (zero changes to `core/`).
- **Multi-Output 16-D NEON Trainer:** [`exp/picolrn_vec16.c`](../exp/picolrn_vec16.c)
- **Mode B Embedding Extractor, Pure-C MLP Trainer & FDDB Harness:** [`exp/modeb_extract.c`](../exp/modeb_extract.c), [`exp/train_modeb_mlp.c`](../exp/train_modeb_mlp.c), [`exp/bench_fddb_modeb.c`](../exp/bench_fddb_modeb.c)
- **Teacher 16-D Embedding Server (reused `teacher_best.pt`, zero re-transfer/retraining):** [`exp/distill/remote_score_emb.sh`](../exp/distill/remote_score_emb.sh)
- **Full Blind Benchmark Log:** [`bench/results/exp110_vec_distill.txt`](../bench/results/exp110_vec_distill.txt)

---

## 1. Method

Reusing the exact cached `5.34M`-param `FaceTeacherCNN` (`0.99894` val AUC, 16-D `neck` bottleneck $h(x) \in \mathbb{R}^{16}$ trained jointly for face classification + aux bbox regression on GPU), we tested both modes:

- **Mode A (100% `209.7 KB` v6 Drop-In, Zero Runtime Cost):**
  - Early front-gate stages (`S00..S07`, trees `0..17`) stay standard fast AdaBoost; scan stages (`S08..S23`, trees `18..467`) grow NEON-accelerated multi-output `tau` regression trees minimizing LogitBoost-weighted 16-D residual MSE $\sum_{k=0}^{15} \text{WMSE}(h_{T,k} - \hat{h}_k)$:
    - `p10_vec16_pure` (`--vec-weight 1.0`): **100% pure 16-D vector MSE splits** (zero 1-D label term in split search for trees `18..467`).
    - `p10_vec16_blend` (`--vec-weight 0.5`): 50/50 variance-normalized $R^2$ blend of 16-D vector MSE and 1-D classification WMSE.
  - Both cascades are then polished with standard `tools/picorefit` (`tree → leaf`) to isolate whether 16-D-grown tree topologies (`tcodes + tau`) beat 1-D scalar splits.
- **Mode B (Summed 16-D Tree Embedding + Tiny `2.6 KB` Pure-C MLP Readout):**
  - Keep the 16-D tree leaf vectors $\hat{v}_t(\ell) \in \mathbb{R}^{16}$ for trees `18..467`. For each surviving clustered detection (~`2–5`/image), sum $\hat{h}(x) = \sum_t \hat{v}_t(\ell_t(x))$, concatenate with $\log(1 + \max(0, q))$, and evaluate a tiny `17 → 32 → 1` SiLU MLP (`609` params, `<600` MACs, `2,580 B`, `<0.01 ms/img`, zero convolutions) trained strictly on the training manifest.

---

## 2. Full Blind Evaluation (Pure C11 `core/picornt.c`, 1 Core)

### Blind Full 10-Fold FDDB (`min=24, s=1.1`, zero `picoreg`) & Blind Caltech `test_1000`

| Model | Mode & Overhead | FDDB PureC | **D@25** | **D@50** | **D@100** | **D@400** | **D@1000** | **C@400** | **C@1000** | Caltech AP@0.50 / @0.30 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`core/facefinder`** *(1-D ctrl)* | v6 (`210 KB`, `0`) | 5,341 ms | **71.71%** | 73.95% | 75.69% | 78.61% | 80.10% | 52.61% | 53.77% | 0.8833 / 0.8976 |
| `rf_p10_vec16_pure_tl` | Mode A (`210 KB`, `0`) | **4,843 ms** | 68.09% | 71.24% | 73.60% | 78.09% | 80.20% | 52.40% | 53.92% | **0.8891 / 0.9093** |
| **`rf_p10_vec16_blend_tl`** | Mode A (`210 KB`, `0`) | 5,367 ms | 70.14% | 72.95% | 75.15% | **79.00%** | **80.51%** | **53.00%** | **54.15%** | 0.8879 / 0.9066 |
| `rf_p10_vec16_pure_tl + MLP` | Mode B (`+1.9 MB` + `2.6 KB`) | **4,835 ms** | 70.99% | 73.06% | 75.21% | 78.46% | 80.56% | 52.64% | 54.16% | — |
| **`rf_p10_vec16_blend_tl + MLP`** | Mode B (`+1.9 MB` + `2.6 KB`) | 5,350 ms | 70.93% | **74.03%** | **75.87%** | **79.10%** | **80.87%** | **53.05%** | **54.34%** | — |

*(Internal val AUC of clustered detections on training manifest: `pure` `0.96238 → 0.97091`, `blend` `0.96617 → 0.97142`. 640×480 PureC speed: `rf_p10_vec16_pure_tl` `0.179 ms` up / `1.053 ms` rot8; `rf_p10_vec16_blend_tl` `0.183 ms` up / `1.135 ms` rot8.)*

---

## 3. Verdict — Settling the Offline Distillation Research Direction (1.9 & 1.10)

1. **Penultimate 16-D vector distillation (1.10) clearly outperforms 1-D probability distillation (1.9) on FDDB:**
   - **Mode A (`rf_p10_vec16_blend_tl`, zero runtime cost)** lifts single-view `210 KB` FDDB D@400 to **`79.00%` (`+0.39%`)**, D@1000 to **`80.51%` (`+0.41%`)**, C@1000 to **`54.15%` (`+0.38%`)**, and Caltech `AP@0.30` to **`0.9066` (`+0.90%`)**, at the cost of `-1.0%..-1.6%` at strict low-FP (`D@25/50`).
   - **Mode B (`+ 2.6 KB` MLP, `<0.01 ms/img`)** proves nonlinear cross-tree interactions over the 16-D tree embedding carry real signal (`+2.90%` D@25 on `pure`, `+0.79%` D@25 / `+1.08%` D@50 on `blend`), setting **new all-time single-view FDDB records at D@50 (`74.03%`), D@100 (`75.87%`), D@400 (`79.10%`), and D@1000 (`80.87%`)** — `+0.77%` D@1000 over `core/facefinder` at the exact same `5.35 s` PureC latency.
2. **Practical conclusion (keep in `exp/`, do not complicate `core/`):**
   - Total end-to-end FDDB gain across both 1.9 and 1.10 is **`+0.4%` (Mode A, zero overhead) to `+0.8%` (Mode B, `+1.9 MB` embedding LUTs + GPU training pipeline)** — confirming that plain v6 `core/facefinder` (`80.10%` D@1000, `71.71%` D@25, `209.7 KB`, zero GPU dependency) is already near the representational ceiling of 468 binary pixel-comparison trees.
   - To make a large leap (`80% → 85–92%` FDDB), the next high-leverage lever is **Stage-2 verification with richer features** on the ~20–40 surviving crops per image: **1.4 Classical Verifier (`NPD + HOG`)** or **4.1 Tiny Pure-C Micro-CNN Verifier** (which can directly reuse the cached `799 MB` `manifest_gray640.pack`).

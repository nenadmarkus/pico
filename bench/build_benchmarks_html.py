#!/usr/bin/env python3
"""Build a self-contained, offline interactive HTML benchmark explorer (FDDB ROC & WIDER FACE val PR).

Reads exact DiscROC.txt / ContROC.txt and WIDER PR txt files from:
  - bench/results/roc/               (our 2013 baseline & 2026 revival models)
  - bench/results/roc/fddb_official/ (official UMass FDDB published leaderboard curves)
  - bench/results/wider_pr/          (WIDER FACE val Easy/Medium/Hard PR curves)

Outputs:
  - docs/benchmarks.html
"""
import json
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
ROC_DIR = os.path.join(ROOT, "bench/results/roc")
OFF_DIR = os.path.join(ROC_DIR, "fddb_official")
OUT_HTML = os.path.join(ROOT, "docs/benchmarks.html")


def load_roc(path, max_fp=1050):
    """Parse FDDB ROC txt (format: 'tpr fp [thr]') -> sorted list of (fp, tpr) pairs."""
    raw = []
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) < 2:
                continue
            try:
                tpr = float(parts[0])
                fp = float(parts[1])
            except ValueError:
                continue
            if 0.0 <= tpr <= 1.0001 and fp >= 0.0:
                raw.append((fp, min(1.0, tpr)))
    if not raw:
        return []
    # Sort ascending by fp; for duplicate fp keep max tpr (standard ROC upper envelope)
    raw.sort(key=lambda p: (p[0], p[1]))
    dedup = {}
    for fp, tpr in raw:
        if fp not in dedup or tpr > dedup[fp]:
            dedup[fp] = tpr
    pts = sorted(dedup.items())

    # Keep exact dense points up to max_fp, plus first point beyond max_fp for clean clipping
    kept = []
    # Build target sampling grid so the HTML stays lightweight (~180 pts/curve) yet exact
    grid = (
        list(range(0, 30, 1))
        + list(range(30, 100, 2))
        + list(range(100, 300, 5))
        + list(range(300, 1001, 10))
    )
    # Include actual endpoints and exact raw points in [0, 1000] interpolated smoothly
    max_curve_fp = pts[-1][0]
    min_curve_fp = pts[0][0]

    def interp(x):
        if x < min_curve_fp:
            return None
        if x > max_curve_fp:
            return None
        lo, hi = 0, len(pts) - 1
        while lo < hi:
            mid = (lo + hi) // 2
            if pts[mid][0] < x:
                lo = mid + 1
            else:
                hi = mid
        if pts[lo][0] == x or lo == 0:
            return pts[lo][1]
        x0, y0 = pts[lo - 1]
        x1, y1 = pts[lo]
        if x1 == x0:
            return max(y0, y1)
        t = (x - x0) / (x1 - x0)
        return y0 + t * (y1 - y0)

    # Always include first actual point if <= 1000
    if min_curve_fp <= 1000:
        kept.append((round(min_curve_fp, 1), round(pts[0][1], 5)))
    for gx in grid:
        if gx <= min_curve_fp or gx > min(1000, max_curve_fp):
            continue
        y = interp(gx)
        if y is not None:
            kept.append((gx, round(y, 5)))
    # Include exact last point if <= 1000
    if max_curve_fp <= 1000 and (not kept or kept[-1][0] < max_curve_fp):
        kept.append((round(max_curve_fp, 1), round(pts[-1][1], 5)))
    return kept


def tpr_at(pts, x):
    if not pts:
        return None
    if x < pts[0][0]:
        return None
    if x > pts[-1][0]:
        return pts[-1][1]  # plateau if curve ends before x
    for i in range(len(pts)):
        if pts[i][0] >= x:
            if i == 0 or pts[i][0] == x:
                return pts[i][1]
            x0, y0 = pts[i - 1]
            x1, y1 = pts[i]
            return y0 + (y1 - y0) * ((x - x0) / (x1 - x0))
    return pts[-1][1]


CURVE_SPECS = [
    # --- Official UMass FDDB SOTA & Historical References ---
    {
        "id": "asfd",
        "name": "ASFD (2020/21, FDDB Official SOTA)",
        "short": "ASFD (SOTA)",
        "group": "sota",
        "disc": os.path.join(OFF_DIR, "ASFD_DiscROC.txt"),
        "cont": os.path.join(OFF_DIR, "ASFD_ContROC.txt"),
        "color": "#111827",
        "dash": [6, 4],
        "width": 2.0,
        "default_on": True,
        "size": "~120 MB (CNN)",
        "speed_fddb": "GPU",
        "fps_640": "GPU",
        "note": "Official UMass FDDB #1 published CNN (Zhang et al., ACM MM 2021)",
    },
    {
        "id": "dsfd",
        "name": "DSFD (2019, CVPR)",
        "short": "DSFD (2019)",
        "group": "sota",
        "disc": os.path.join(OFF_DIR, "DSFD_DiscROC.txt"),
        "cont": os.path.join(OFF_DIR, "DSFD_ContROC.txt"),
        "color": "#4b5563",
        "dash": [4, 4],
        "width": 1.8,
        "default_on": False,
        "size": "~120 MB (ResNet152)",
        "speed_fddb": "GPU",
        "fps_640": "GPU",
        "note": "Dual Shot Face Detector (Li et al., CVPR 2019), official UMass FDDB curve",
    },
    {
        "id": "sfd",
        "name": "S3FD (2017, ICCV)",
        "short": "S3FD (2017)",
        "group": "sota",
        "disc": os.path.join(OFF_DIR, "SFDDiscROC.txt"),
        "cont": os.path.join(OFF_DIR, "SFDContROC.txt"),
        "color": "#6b7280",
        "dash": [2, 3],
        "width": 1.6,
        "default_on": False,
        "size": "~90 MB (VGG16)",
        "speed_fddb": "GPU",
        "fps_640": "GPU",
        "note": "Single Shot Scale-invariant Face Detector (Zhang et al., ICCV 2017)",
    },
    {
        "id": "mtcnn",
        "name": "MTCNN (2016, SPL)",
        "short": "MTCNN (2016)",
        "group": "sota",
        "disc": os.path.join(OFF_DIR, "MTCNN-DiscROC.txt"),
        "cont": os.path.join(OFF_DIR, "MTCNN-ContROC.txt"),
        "color": "#7c3aed",
        "dash": [5, 3],
        "width": 1.9,
        "default_on": True,
        "size": "~2 MB (3-stage CNN)",
        "speed_fddb": "~40–80 s CPU",
        "fps_640": "~15–30 FPS CPU",
        "note": "Joint Face Detection & Alignment (Zhang et al., 2016), official UMass FDDB curve",
    },
    {
        "id": "faceboxes",
        "name": "FaceBoxes (2017, CPU CNN)",
        "short": "FaceBoxes (2017)",
        "group": "sota",
        "disc": os.path.join(OFF_DIR, "FaceBoxesDiscROC.txt"),
        "cont": os.path.join(OFF_DIR, "FaceBoxesContROC.txt"),
        "color": "#0891b2",
        "dash": [5, 3],
        "width": 1.8,
        "default_on": False,
        "size": "~4 MB (CNN)",
        "speed_fddb": "CPU CNN",
        "fps_640": "~20–50 FPS CPU",
        "note": "CPU Real-Time Face Detector (Zhang et al., IJCB 2017), official UMass FDDB curve",
    },
    {
        "id": "headhunter",
        "name": "HeadHunter (2014, Pre-CNN SOTA)",
        "short": "HeadHunter (2014)",
        "group": "classic",
        "disc": os.path.join(OFF_DIR, "HeadHunter_DiscROC.txt"),
        "cont": os.path.join(OFF_DIR, "HeadHunter_ContROC.txt"),
        "color": "#a16207",
        "dash": [3, 3],
        "width": 1.7,
        "default_on": False,
        "size": "Multi-view ICF/DPM",
        "speed_fddb": "Slow CPU",
        "fps_640": "<5 FPS CPU",
        "note": "Mathias et al. (ECCV 2014), classic non-CNN benchmark, official UMass FDDB curve",
    },
    {
        "id": "violajones",
        "name": "Viola-Jones (OpenCV, 2001)",
        "short": "Viola-Jones (2001)",
        "group": "classic",
        "disc": os.path.join(OFF_DIR, "ViolaJonesScore_n0_DiscROC.txt"),
        "cont": os.path.join(OFF_DIR, "ViolaJonesScore_n0_ContROC.txt"),
        "color": "#9ca3af",
        "dash": [2, 2],
        "width": 1.7,
        "default_on": True,
        "size": "~930 KB (Haar)",
        "speed_fddb": "CPU",
        "fps_640": "~30–60 FPS CPU",
        "note": "OpenCV Viola-Jones Haar cascade baseline from official UMass FDDB website",
    },
    # --- Our 2013 Baseline & 2026 Revival Models ---
    {
        "id": "pico2013_pub",
        "name": "pico 2013 (Official FDDB Website)",
        "short": "pico 2013 (UMass)",
        "group": "baseline",
        "disc": os.path.join(OFF_DIR, "pico-DiscROC.txt"),
        "cont": os.path.join(OFF_DIR, "pico-ContROC.txt"),
        "color": "#f59e0b",
        "dash": [4, 3],
        "width": 1.8,
        "default_on": False,
        "size": "240 KB (v3)",
        "speed_fddb": "31.9 s (1.0x)",
        "fps_640": "1,193 FPS",
        "note": "Original Nenad Markus (2013) curve archived on official UMass FDDB website",
    },
    {
        "id": "pico2013_orig",
        "name": "pico 2013 Baseline (facefinder, local eval)",
        "short": "pico 2013 Baseline",
        "group": "baseline",
        "disc": os.path.join(ROC_DIR, "pico2013_orig_DiscROC.txt"),
        "cont": os.path.join(ROC_DIR, "pico2013_orig_ContROC.txt"),
        "color": "#dc2626",
        "dash": [],
        "width": 2.6,
        "default_on": True,
        "size": "240 KB (v3)",
        "speed_fddb": "31.91 s (1.00×)",
        "fps_640": "1,193 FPS",
        "note": "Unmodified 2013 core/picornt_original.c + facefinder (our exact baseline, s=1.1)",
    },
    {
        "id": "pico2026_ff_fast",
        "name": "2026 Fast Runtime + Recalib facefinder",
        "short": "2026 Fast Drop-In (10×)",
        "group": "revival",
        "disc": os.path.join(ROC_DIR, "pico2026_ff_fast_DiscROC.txt"),
        "cont": os.path.join(ROC_DIR, "pico2026_ff_fast_ContROC.txt"),
        "color": "#f97316",
        "dash": [],
        "width": 2.2,
        "default_on": False,
        "size": "240 KB (v3)",
        "speed_fddb": "3.06–3.51 s (9–10.5×)",
        "fps_640": "8,547–9,259 FPS",
        "note": "core/picornt_simd.c + ff_a1_q01_m00.bin (2013 splits, recalibrated soft thresholds)",
    },
    {
        "id": "pico2026_fast_sv",
        "name": "2026 Fast Single-View (1.3B+1.3C, 239 KB)",
        "short": "2026 Fast 1-View",
        "group": "revival",
        "disc": os.path.join(ROC_DIR, "pico2026_fast_sv_DiscROC.txt"),
        "cont": os.path.join(ROC_DIR, "pico2026_fast_sv_ContROC.txt"),
        "color": "#0284c7",
        "dash": [],
        "width": 2.2,
        "default_on": False,
        "size": "240 KB (v3)",
        "speed_fddb": "6.23 s (5.12×)",
        "fps_640": "5,495 FPS",
        "note": "rf_p5fast_tree_then_leaf.bin: adaptive front-gate + COCO BG + 4-rd L-BFGS refit (68.1% D@25!)",
    },
    {
        "id": "pico2026_best_sv",
        "name": "2026 Best Single-View Cascade (1.3C, 239 KB)",
        "short": "2026 Best 1-View",
        "group": "revival",
        "disc": os.path.join(ROC_DIR, "pico2026_best_sv_DiscROC.txt"),
        "cont": os.path.join(ROC_DIR, "pico2026_best_sv_ContROC.txt"),
        "color": "#3b82f6",
        "dash": [],
        "width": 2.2,
        "default_on": False,
        "size": "240 KB (v3)",
        "speed_fddb": "10.61 s (3.01×)",
        "fps_640": "3,509 FPS",
        "note": "rf_p3_tree_then_leaf.bin: pure 239 KB drop-in v3 cascade (77.5% D@400, 0.8899 Caltech AP)",
    },
    {
        "id": "pico2026_best_sv_reg",
        "name": "2026 Best Single-View + picoreg.h (Ellipse)",
        "short": "2026 1-View + picoreg",
        "group": "revival",
        "disc": os.path.join(ROC_DIR, "pico2026_best_sv_reg_DiscROC.txt"),
        "cont": os.path.join(ROC_DIR, "pico2026_best_sv_reg_ContROC.txt"),
        "color": "#14b8a6",
        "dash": [],
        "width": 2.2,
        "default_on": False,
        "size": "240 + 101 KB",
        "speed_fddb": "9.87 s (3.23×)",
        "fps_640": "~3,450 FPS",
        "note": "rf_p3_tree_then_leaf + optional core/picoreg.h eq-ellipse (+9% Cont ROC, 0.01 ms/img reg)",
    },
    {
        "id": "pico2026_curr_sv_reg",
        "name": "2026 Curriculum 1-View (1.5, 240 KB) + picoreg.h",
        "short": "2026 Curr 1-View + reg",
        "group": "revival",
        "disc": os.path.join(ROC_DIR, "p7_d6_468_curr_rf_tl_reg_DiscROC.txt"),
        "cont": os.path.join(ROC_DIR, "p7_d6_468_curr_rf_tl_reg_ContROC.txt"),
        "color": "#0d9488",
        "dash": [6, 3],
        "width": 2.4,
        "default_on": False,
        "size": "240 + 101 KB",
        "speed_fddb": "12.60 s (2.53×)",
        "fps_640": "3,356 FPS",
        "note": "p7_d6_468_curr_rf_tl + picoreg.h (80.4% D@1000 / 63.0% C@1000, 86.7% raw recall, 0.8978 Caltech AP)",
    },
    {
        "id": "pico2026_fast_mv_reg",
        "name": "2026 Balanced 3-View (1.5 Refit Profile) + picoreg.h",
        "short": "2026 Bal 3-View + reg",
        "group": "revival",
        "disc": os.path.join(ROC_DIR, "mv_rf_p3_rf_prof_fast_reg_DiscROC.txt"),
        "cont": os.path.join(ROC_DIR, "mv_rf_p3_rf_prof_fast_reg_ContROC.txt"),
        "color": "#14b8a6",
        "dash": [],
        "width": 2.4,
        "default_on": False,
        "size": "240+259+101 KB",
        "speed_fddb": "15.65 s (2.04×)",
        "fps_640": "~2,000 FPS",
        "note": "rf_p3_tree_then_leaf + rf_p4_prof_fast_tl (calibrated 0.35x, minq=0.5) + picoreg.h (72.8% D@50!)",
    },
    {
        "id": "pico2026_best_mv_reg",
        "name": "2026 Full Best Pipeline (1.5 3-View + picoreg.h)",
        "short": "2026 Full Pipeline (3-View + reg)",
        "group": "revival",
        "disc": os.path.join(ROC_DIR, "mv_rf_p3_rf_prof_hq_reg_DiscROC.txt"),
        "cont": os.path.join(ROC_DIR, "mv_rf_p3_rf_prof_hq_reg_ContROC.txt"),
        "color": "#10b981",
        "dash": [],
        "width": 2.4,
        "default_on": False,
        "size": "240+259+101 KB",
        "speed_fddb": "18.49 s (1.73×)",
        "fps_640": "~1,700 FPS",
        "note": "rf_p3_tree_then_leaf + rf_p4_prof_hq_tl (calibrated 0.30x, minq=1.0) + core/picoreg.h eq-ellipse",
    },
    {
        "id": "pico2026_tau_cj_v6_q16",
        "name": "2026 Core v6 1-View (210 KB, Pure C, 0 FP)",
        "short": "2026 Core v6 (210 KB)",
        "group": "revival",
        "disc": os.path.join(ROC_DIR, "tau_gentle_cj_v6_q16_DiscROC.txt"),
        "cont": os.path.join(ROC_DIR, "tau_gentle_cj_v6_q16_ContROC.txt"),
        "color": "#9333ea",
        "dash": [],
        "width": 2.5,
        "default_on": False,
        "size": "210 KB (v6 q16)",
        "speed_fddb": "5.24 s Pure C (6.1×)",
        "fps_640": "5,348 FPS",
        "note": "core/facefinder (rf_p8_tau_gentle_cj_tl_v6_q16): thresholded tau + contrast-jitter + int16 pure-int hot loop (80.1% D@1000!)",
    },
    {
        "id": "pico2026_tau_wide_cj_v6_q8",
        "name": "2026 v6 Wide-Tau+Int8 1-View (180 KB, Ultra-Compact)",
        "short": "2026 v6 Tau+Q8 (180 KB)",
        "group": "revival",
        "disc": os.path.join(ROC_DIR, "tau_wide_cj_v6_q8_DiscROC.txt"),
        "cont": os.path.join(ROC_DIR, "tau_wide_cj_v6_q8_ContROC.txt"),
        "color": "#c026d3",
        "dash": [6, 3],
        "width": 2.2,
        "default_on": False,
        "size": "180 KB (v6 q8)",
        "speed_fddb": "4.87 s (6.55×)",
        "fps_640": "5,848 FPS",
        "note": "rf_p8_tau_wide_cj_tl_v6_q8: 25% smaller than v3, 0 FP ops, 72.2% D@25 / 80.0% D@1000 / 0.8903 Caltech AP",
    },
    {
        "id": "pico2026_tau_cj_v6_reg",
        "name": "2026 Core v6 + picoreg.h (210+102 KB, Pure C)",
        "short": "2026 Core v6 + picoreg",
        "group": "revival",
        "disc": os.path.join(ROC_DIR, "tau_gentle_cj_v6_q16_reg_DiscROC.txt"),
        "cont": os.path.join(ROC_DIR, "tau_gentle_cj_v6_q16_reg_ContROC.txt"),
        "color": "#2563eb",
        "dash": [],
        "width": 3.0,
        "default_on": True,
        "size": "210 + 102 KB",
        "speed_fddb": "5.26 s Pure C (6.1×)",
        "fps_640": "5,348 FPS",
        "note": "core/facefinder + tools/picoreg.h eq-ellipse: our pure-tree production core (80.1% D@1000, 62.9% C@1000, 6.1x faster than 2013)",
    },
    {
        "id": "pico2026_tau_wide_cj_v6_reg",
        "name": "2026 v6 Wide-Tau+Int16 1-View + picoreg.h (210+101 KB)",
        "short": "2026 v6 Wide-Tau + reg",
        "group": "revival",
        "disc": os.path.join(ROC_DIR, "tau_wide_cj_v6_q16_reg_DiscROC.txt"),
        "cont": os.path.join(ROC_DIR, "tau_wide_cj_v6_q16_reg_ContROC.txt"),
        "color": "#db2777",
        "dash": [5, 3],
        "width": 2.4,
        "default_on": False,
        "size": "210 + 101 KB",
        "speed_fddb": "5.09 s (6.27×)",
        "fps_640": "~5,200 FPS",
        "note": "rf_p8_tau_wide_cj_tl_v6_q16 + core/picoreg.h eq-ellipse (72.0% D@25, 80.0% D@1000, 62.9% C@1000)",
    },
    # --- Exp 4.1: Stage-1 pico Proposals + Stage-2 ConvNet (4-D Tight Box / Eq-Ellipse) ---
    {
        "id": "pico_convnet_regB",
        "name": "pico + ConvNet (Unpadded Loose, 5.2 crops/img)",
        "short": "pico + ConvNet (5.2/img)",
        "group": "revival",
        "disc": os.path.join(ROC_DIR, "exp41_regB_s2r48_eqell_DiscROC.txt"),
        "cont": os.path.join(ROC_DIR, "exp41_regB_s2r48_eqell_ContROC.txt"),
        "color": "#0ea5e9",
        "dash": [6, 3],
        "width": 2.4,
        "default_on": False,
        "size": "210 KB + ResNet48",
        "speed_fddb": "8.5 s S1 + 5.7 s GPU",
        "fps_640": "2-stage",
        "note": "Unpadded loose core/facefinder (5.2 crops/img) + Stage2ResNet48 4-D eq-ellipse (87.1% D@1000, 70.7% C@1000)",
    },
    {
        "id": "pico_convnet_padB_p2",
        "name": "pico + ResNet48 Sparse (Teacher, 5.6+1.8 crops/img)",
        "short": "pico + ResNet48 Sparse",
        "group": "revival",
        "disc": os.path.join(ROC_DIR, "exp41_padB_p2_s2r48_eqell_DiscROC.txt"),
        "cont": os.path.join(ROC_DIR, "exp41_padB_p2_s2r48_eqell_ContROC.txt"),
        "color": "#06b6d4",
        "dash": [],
        "width": 2.4,
        "default_on": False,
        "size": "210 KB + 36 MB",
        "speed_fddb": "12.2 s S1 + 8.2 s GPU",
        "fps_640": "Teacher GPU",
        "note": "Border-padded loose core/facefinder (5.6 crops/img) + Stage2ResNet48 + Pass-2 refine (86.3% D@25, 89.6% D@1000, 72.6% C@1000)",
    },
    {
        "id": "pico_convnet_regC",
        "name": "pico + ResNet48 Dense Unpadded (89.2 crops/img)",
        "short": "pico + ResNet48 (Unpad)",
        "group": "revival",
        "disc": os.path.join(ROC_DIR, "exp41_regC_s2r48_eqell_DiscROC.txt"),
        "cont": os.path.join(ROC_DIR, "exp41_regC_s2r48_eqell_ContROC.txt"),
        "color": "#ec4899",
        "dash": [6, 3],
        "width": 2.2,
        "default_on": False,
        "size": "210 KB + 36 MB",
        "speed_fddb": "12.3 s S1 + 47 s GPU",
        "fps_640": "Teacher GPU",
        "note": "Unpadded core/facefinder nt=240 Peak-NMS (89.2 crops/img) + Stage2ResNet48 (89.6% D@100, 93.1% D@1000, 75.2% C@1000)",
    },
    {
        "id": "pico_convnet_padC_p2",
        "name": "pico + ResNet48 Ceiling (36 MB Teacher, Pad + Pass-2)",
        "short": "pico + ResNet48 Ceiling (95.4%)",
        "group": "revival",
        "disc": os.path.join(ROC_DIR, "exp41_padC250_p2_s2r48_eqell_DiscROC.txt"),
        "cont": os.path.join(ROC_DIR, "exp41_padC250_p2_s2r48_eqell_ContROC.txt"),
        "color": "#be123c",
        "dash": [6, 3],
        "width": 2.6,
        "default_on": False,
        "size": "210 KB + 36 MB",
        "speed_fddb": "17.8 s S1 + 63 s GPU",
        "fps_640": "Teacher GPU",
        "note": "Upper-bound GPU teacher: border-padded core/facefinder nt=240 Peak-NMS + Stage2ResNet48 + Pass-2 (95.4% D@1000, 76.8% C@1000, 96.8% Oracle)",
    },
    # --- Exp 4.1 v4: Pure-C-Ready BN-Folded INT8 Micro-CNN Pareto Frontier ---
    {
        "id": "pico_micro32s_padB",
        "name": "pico + Micro32S INT8 (48 KB Pure C11, 5.6 crops/img)",
        "short": "pico + Micro32S (48 KB INT8)",
        "group": "revival",
        "disc": os.path.join(ROC_DIR, "exp41_padB_micro32s_int8_eqell_DiscROC.txt"),
        "cont": os.path.join(ROC_DIR, "exp41_padB_micro32s_int8_eqell_ContROC.txt"),
        "color": "#d97706",
        "dash": [],
        "width": 3.0,
        "default_on": True,
        "size": "210 + 48 KB INT8",
        "speed_fddb": "3.61 ms/img SIMD",
        "fps_640": "2,671 FPS (1 core)",
        "note": "tools/picocnn.h + tools/micro32_s.pcnn (48 KB INT8, TTA=0): 84.6% D@100, 87.9% D@1000, 69.9% C@1000 (5.50 ms scalar, 3.61 ms NEON)",
    },
    {
        "id": "pico_micro48m_padB",
        "name": "pico + Micro48M INT8 (153 KB, Sparse)",
        "short": "pico + Micro48M (153 KB INT8)",
        "group": "revival",
        "disc": os.path.join(ROC_DIR, "exp41_padB_micro48m_int8_eqell_DiscROC.txt"),
        "cont": os.path.join(ROC_DIR, "exp41_padB_micro48m_int8_eqell_ContROC.txt"),
        "color": "#16a34a",
        "dash": [],
        "width": 2.9,
        "default_on": False,
        "size": "210 + 153 KB INT8",
        "speed_fddb": "4.6 ms/img SIMD",
        "fps_640": "1,384 FPS (1 core)",
        "note": "153 KB BN-folded INT8 48x48 micro-CNN on padB (5.6 crops/img): 84.2% D@25, 86.8% D@100, 88.8% D@1000, 70.7% C@1000",
    },
    {
        "id": "pico_cas32_48l_int8",
        "name": "pico + 2-Tier Micro32S->Micro48L INT8 (395 KB, 202M MAC/img)",
        "short": "pico + 2-Tier Micro (395 KB)",
        "group": "revival",
        "disc": os.path.join(ROC_DIR, "exp41_cas32_48l_int8_eqell_DiscROC.txt"),
        "cont": os.path.join(ROC_DIR, "exp41_cas32_48l_int8_eqell_ContROC.txt"),
        "color": "#ea580c",
        "dash": [5, 3],
        "width": 2.4,
        "default_on": False,
        "size": "210 + 395 KB INT8",
        "speed_fddb": "17.8 s S1 + 202M MAC",
        "fps_640": "Pure-C 2-tier",
        "note": "42 KB Micro32S prunes 108->14.3 crops + 353 KB Micro48L INT8 (TTA=0): 88.8% D@100, 92.4% D@1000, 73.5% C@1000",
    },
    {
        "id": "pico_micro48l_padC",
        "name": "pico + Micro48L INT8 Dense (353 KB, 108 crops/img)",
        "short": "pico + Micro48L Dense (353 KB)",
        "group": "revival",
        "disc": os.path.join(ROC_DIR, "exp41_padC250_micro48l_int8_eqell_DiscROC.txt"),
        "cont": os.path.join(ROC_DIR, "exp41_padC250_micro48l_int8_eqell_ContROC.txt"),
        "color": "#b45309",
        "dash": [5, 3],
        "width": 2.4,
        "default_on": False,
        "size": "210 + 353 KB INT8",
        "speed_fddb": "17.8 s S1 + 871M MAC",
        "fps_640": "Pure-C dense",
        "note": "353 KB BN-folded INT8 48x48 micro-CNN dense on padC250 (TTA=0): 88.9% D@100, 93.0% D@1000, 73.9% C@1000",
    },
    # --- Exp 4.1 v6: MicroV2-S (344 KB INT8 Pure C11, MBConv + Res3x3 + HardSE + Feature-Map KD + Pass-2) ---
    {
        "id": "pico_microv2s_padB_p2",
        "name": "pico + MicroV2-S INT8 Sparse (344 KB Pure C11, 5.6+1.9/img)",
        "short": "pico + MicroV2-S Sparse (344 KB)",
        "group": "revival",
        "disc": os.path.join(ROC_DIR, "exp41_padB_p2_microv2s_int8_eqell_DiscROC.txt"),
        "cont": os.path.join(ROC_DIR, "exp41_padB_p2_microv2s_int8_eqell_ContROC.txt"),
        "color": "#10b981",
        "dash": [6, 3],
        "width": 2.6,
        "default_on": False,
        "size": "210 + 344 KB INT8",
        "speed_fddb": "6.32 ms/img SIMD",
        "fps_640": "1,011 FPS (1 core)",
        "note": "tools/picocnn.h + tools/microv2_s.pcnn (344 KB INT8, TTA=0) on padB+Pass-2: 86.3% D@25, 89.5% D@1000, 72.0% C@1000 (31.8 ms scalar -> 6.32 ms NEON SDOT)",
    },
    {
        "id": "pico_cas32_v2s_p2",
        "name": "pico + 2-Tier Micro32S->MicroV2-S INT8 (392 KB Pure C11 + Pass-2)",
        "short": "pico + 2-Tier MicroV2-S (392 KB)",
        "group": "revival",
        "disc": os.path.join(ROC_DIR, "exp41_cas32_v2s_p2_int8_eqell_DiscROC.txt"),
        "cont": os.path.join(ROC_DIR, "exp41_cas32_v2s_p2_int8_eqell_ContROC.txt"),
        "color": "#ea580c",
        "dash": [],
        "width": 2.6,
        "default_on": False,
        "size": "210 + 392 KB INT8",
        "speed_fddb": "17.3 ms/img SIMD",
        "fps_640": "58 FPS FDDB (1c)",
        "note": "48 KB Micro32S prunes 108->13.7 crops + 344 KB MicroV2-S + Pass-2 (TTA=0): 86.5% D@25, 90.8% D@100, 93.9% D@1000, 75.1% C@1000 (101 ms scalar -> 17.3 ms NEON SDOT)",
    },
    {
        "id": "pico_microv2s_padC_p2",
        "name": "pico + MicroV2-S INT8 (344 KB Pure C11 + Pass-2)",
        "short": "pico + MicroV2-S (344 KB INT8)",
        "group": "revival",
        "disc": os.path.join(ROC_DIR, "exp41_padC_p2_microv2s_int8_eqell_DiscROC.txt"),
        "cont": os.path.join(ROC_DIR, "exp41_padC_p2_microv2s_int8_eqell_ContROC.txt"),
        "color": "#059669",
        "dash": [],
        "width": 3.4,
        "default_on": True,
        "size": "210 + 344 KB INT8",
        "speed_fddb": "48 ms/img SIMD",
        "fps_640": "1,011 FPS sparse",
        "note": "tools/picocnn.h + tools/microv2_s.pcnn (344 KB INT8, TTA=0, 105x smaller than ResNet48): 86.9% D@25, 89.3% D@50, 90.5% D@100, 94.7% D@1000, 75.7% C@1000 — beats MTCNN across entire ROC!",
    },
    {
        "id": "pico_microv2s_rgb_exp",
        "name": "pico + MicroV2-S RGB (exp/, 344 KB INT8 + Pass-2)",
        "short": "pico + MicroV2-S RGB (exp/)",
        "group": "revival",
        "disc": os.path.join(ROC_DIR, "exp44_padC_p2_microv2s_rgb_int8_eqell_DiscROC.txt"),
        "cont": os.path.join(ROC_DIR, "exp44_padC_p2_microv2s_rgb_int8_eqell_ContROC.txt"),
        "color": "#047857",
        "dash": [4, 2],
        "width": 2.8,
        "default_on": False,
        "size": "210 + 344 KB INT8",
        "speed_fddb": "48 ms/img SIMD",
        "fps_640": "exp/ only (RGB S2)",
        "note": "Exp 4.4A (strictly in exp/, RGB Stage-2 only, Stage-1 100% grayscale): 86.9% D@25, 91.2% D@100, 94.1% D@400, 95.2% D@1000 (95.3% w/ tilt) — matches 36 MB teacher!",
    },
]

payload = []
print(f"{'Curve':<36} | {'D@25':>6} | {'D@50':>6} | {'D@100':>6} | {'D@400':>6} | {'D@1000':>6} | {'C@400':>6} | {'C@1000':>6}")
print("-" * 100)
for sp in CURVE_SPECS:
    dpts = load_roc(sp["disc"])
    cpts = load_roc(sp["cont"])
    m = {
        "d25": tpr_at(dpts, 25),
        "d50": tpr_at(dpts, 50),
        "d100": tpr_at(dpts, 100),
        "d400": tpr_at(dpts, 400),
        "d1000": tpr_at(dpts, 1000),
        "c400": tpr_at(cpts, 400),
        "c1000": tpr_at(cpts, 1000),
    }
    fmt = lambda v: f"{100*v:5.1f}%" if v is not None else "   —  "
    print(f"{sp['short']:<36} | {fmt(m['d25'])} | {fmt(m['d50'])} | {fmt(m['d100'])} | {fmt(m['d400'])} | {fmt(m['d1000'])} | {fmt(m['c400'])} | {fmt(m['c1000'])}")
    entry = dict(sp)
    entry.pop("disc")
    entry.pop("cont")
    entry["discPts"] = dpts
    entry["contPts"] = cpts
    entry["metrics"] = {k: (round(v * 100, 2) if v is not None else None) for k, v in m.items()}
    payload.append(entry)

DATA_JSON = json.dumps(payload, separators=(",", ":"))

WIDER_PR_DIR = os.path.join(ROOT, "bench/results/wider_pr")
def load_pr(path):
    if not os.path.exists(path):
        return []
    pts = []
    with open(path) as f:
        for line in f:
            parts = line.split()
            if len(parts) >= 2:
                pts.append([round(float(parts[0]), 4), round(float(parts[1]), 4)])
    return pts

WIDER_SPECS = [
    {"id": "w_pico2013", "name": "pico 2013 Baseline (facefinder_2013)", "short": "pico 2013",
     "prefix": "pico2013", "color": "#dc2626", "dash": [], "width": 2.5, "plot": True,
     "size": "210 KB", "ms": "31.0 ms/img", "ap": [46.77, 44.14, 24.62], "hl": "hl-base", "ref": False},
    {"id": "w_v6_reg", "name": "2026 Core v6 + picoreg.h (Pure C11)", "short": "Core v6 + picoreg",
     "prefix": "core_v6_reg", "color": "#2563eb", "dash": [], "width": 2.7, "plot": True,
     "size": "210 + 102 KB", "ms": "42.5 ms/img", "ap": [56.59, 52.37, 32.43], "hl": "hl-revival", "ref": False},
    {"id": "w_m32s", "name": "pico + Micro32S INT8 (48 KB, Sparse)", "short": "pico + Micro32S",
     "prefix": "micro32s", "color": "#d97706", "dash": [], "width": 2.7, "plot": True,
     "size": "210 + 48 KB", "ms": "67.2 ms/img", "ap": [66.60, 62.89, 42.99], "hl": "hl-revival", "ref": False},
    {"id": "w_mv2s_2t", "name": "pico + 2-Tier Micro32S->MicroV2-S + Pass-2 (392 KB)", "short": "pico + 2-Tier MicroV2-S",
     "prefix": "microv2s_2tier", "color": "#ea580c", "dash": [], "width": 2.3, "plot": False,
     "size": "210 + 392 KB", "ms": "151.0 ms/img", "ap": [77.69, 73.57, 53.69], "hl": "", "ref": False},
    {"id": "w_mv2s_dn", "name": "pico + Dense MicroV2-S + Pass-2 (344 KB INT8)", "short": "pico + MicroV2-S",
     "prefix": "microv2s_dense", "color": "#059669", "dash": [], "width": 3.2, "plot": True,
     "size": "210 + 344 KB", "ms": "304.2 ms/img", "ap": [80.92, 76.80, 56.20], "hl": "hl-revival", "ref": False},
    # Official WIDER FACE archived reference PR curves (3 crisp landmarks: classic, non-neural SOTA, neural SOTA)
    {"id": "w_ref_vj", "name": "Viola-Jones (OpenCV, 2001 — WIDER ext)", "short": "Viola-Jones (2001)",
     "prefix": "ref_vj", "color": "#9ca3af", "dash": [2, 2], "width": 2.0, "plot": True,
     "size": "~930 KB", "ms": "CPU", "ap": [41.29, 33.35, 13.73], "hl": "", "ref": True},
    {"id": "w_ref_ldcfp", "name": "LDCF+ (2016 — Non-Neural SOTA, Boosted Trees)", "short": "LDCF+ (Non-Neural SOTA)",
     "prefix": "ref_ldcfp", "color": "#7c3aed", "dash": [5, 3], "width": 2.2, "plot": True,
     "size": "Trees", "ms": "CPU", "ap": [79.00, 76.91, 52.25], "hl": "", "ref": True},
    {"id": "w_ref_mtcnn", "name": "MTCNN (2016 — Classic 3-Stage RGB CNN)", "short": "MTCNN (2016)",
     "prefix": "ref_mtcnn", "color": "#a855f7", "dash": [4, 4], "width": 2.0, "plot": False,
     "size": "~2 MB", "ms": "GPU/CPU", "ap": [84.88, 82.58, 59.84], "hl": "", "ref": True},
    {"id": "w_ref_mogface", "name": "MogFace-E (2021 — Neural SOTA, WIDER val)", "short": "MogFace-E (Neural SOTA)",
     "prefix": "ref_mogface_e", "color": "#111827", "dash": [6, 4], "width": 2.2, "plot": True,
     "size": "Large CNN", "ms": "GPU", "ap": [97.70, 96.92, 91.99], "hl": "", "ref": True},
]
wider_payload = []
for ws in WIDER_SPECS:
    we = dict(ws)
    we["easy"]   = load_pr(os.path.join(WIDER_PR_DIR, ws["prefix"] + "_easy.txt"))
    we["medium"] = load_pr(os.path.join(WIDER_PR_DIR, ws["prefix"] + "_medium.txt"))
    we["hard"]   = load_pr(os.path.join(WIDER_PR_DIR, ws["prefix"] + "_hard.txt"))
    wider_payload.append(we)
WIDER_JSON = json.dumps(wider_payload, separators=(",", ":"))

HTML = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>pico 2026 Revival — FDDB &amp; WIDER FACE Benchmarks</title>
<style>
  :root {{
    --bg: #f8fafc;
    --card: #ffffff;
    --border: #e2e8f0;
    --text: #0f172a;
    --muted: #64748b;
    --accent: #2563eb;
    --green: #059669;
    --red: #dc2626;
  }}
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0;
    padding: 20px 24px 40px;
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Inter, Helvetica, Arial, sans-serif;
    background: var(--bg);
    color: var(--text);
    line-height: 1.45;
  }}
  .wrap {{ max-width: 1460px; margin: 0 auto; }}
  header {{
    display: flex;
    flex-wrap: wrap;
    justify-content: space-between;
    align-items: baseline;
    gap: 12px;
    margin-bottom: 16px;
  }}
  h1 {{ font-size: 1.45rem; margin: 0; letter-spacing: -0.02em; }}
  .subtitle {{ color: var(--muted); font-size: 0.9rem; margin: 4px 0 0; }}
  .kpis {{
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(230px, 1fr));
    gap: 12px;
    margin-bottom: 16px;
  }}
  .kpi {{
    background: var(--card);
    border: 1px solid var(--border);
    border-radius: 10px;
    padding: 12px 14px;
    box-shadow: 0 1px 2px rgba(15, 23, 42, 0.03);
  }}
  .kpi-label {{ font-size: 0.75rem; font-weight: 600; text-transform: uppercase; letter-spacing: 0.04em; color: var(--muted); }}
  .kpi-val {{ font-size: 1.32rem; font-weight: 700; margin: 3px 0 2px; }}
  .kpi-sub {{ font-size: 0.8rem; color: var(--muted); }}
  .pos {{ color: var(--green); font-weight: 600; }}
  .controls {{
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    gap: 8px;
    margin-bottom: 14px;
    background: var(--card);
    border: 1px solid var(--border);
    border-radius: 10px;
    padding: 10px 14px;
  }}
  .controls .group-lbl {{
    font-size: 0.76rem;
    font-weight: 600;
    color: var(--muted);
    text-transform: uppercase;
    letter-spacing: 0.04em;
    margin-right: 4px;
  }}
  .sep {{ width: 1px; height: 22px; background: var(--border); margin: 0 6px; }}
  button.btn {{
    appearance: none;
    border: 1px solid var(--border);
    background: #fff;
    color: var(--text);
    padding: 5px 11px;
    border-radius: 7px;
    font-size: 0.82rem;
    font-weight: 500;
    cursor: pointer;
    transition: all 0.12s;
  }}
  button.btn:hover {{ background: #f1f5f9; border-color: #cbd5e1; }}
  button.btn.active {{ background: var(--accent); color: #fff; border-color: var(--accent); }}
  .plots {{
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(560px, 1fr));
    gap: 16px;
    margin-bottom: 16px;
  }}
  .plot-card {{
    background: var(--card);
    border: 1px solid var(--border);
    border-radius: 10px;
    padding: 14px 16px 12px;
    position: relative;
    box-shadow: 0 1px 3px rgba(15, 23, 42, 0.04);
  }}
  .plot-title {{
    display: flex;
    justify-content: space-between;
    align-items: baseline;
    margin-bottom: 8px;
  }}
  .plot-title h2 {{ font-size: 1rem; margin: 0; }}
  .plot-title span {{ font-size: 0.78rem; color: var(--muted); }}
  canvas {{ width: 100%; height: 420px; display: block; cursor: crosshair; }}
  .tooltip {{
    position: fixed;
    pointer-events: none;
    background: rgba(15, 23, 42, 0.95);
    color: #f8fafc;
    border-radius: 8px;
    padding: 9px 11px;
    font-size: 0.78rem;
    box-shadow: 0 8px 24px rgba(15, 23, 42, 0.25);
    z-index: 100;
    display: none;
    min-width: 220px;
  }}
  .tooltip .tt-hdr {{
    font-weight: 700;
    margin-bottom: 5px;
    padding-bottom: 4px;
    border-bottom: 1px solid rgba(255,255,255,0.16);
    display: flex;
    justify-content: space-between;
  }}
  .tooltip .tt-row {{
    display: flex;
    align-items: center;
    justify-content: space-between;
    gap: 10px;
    margin: 2px 0;
  }}
  .tooltip .tt-name {{ display: flex; align-items: center; gap: 6px; }}
  .tooltip .swatch {{ width: 10px; height: 3px; border-radius: 2px; display: inline-block; }}
  .legend-card {{
    background: var(--card);
    border: 1px solid var(--border);
    border-radius: 10px;
    padding: 12px 14px;
    margin-bottom: 16px;
  }}
  .legend-grid {{
    display: grid;
    grid-template-columns: repeat(auto-fill, minmax(290px, 1fr));
    gap: 6px 12px;
  }}
  .leg-item {{
    display: flex;
    align-items: center;
    gap: 8px;
    padding: 4px 8px;
    border-radius: 6px;
    cursor: pointer;
    font-size: 0.82rem;
    border: 1px solid transparent;
    user-select: none;
  }}
  .leg-item:hover {{ background: #f1f5f9; border-color: var(--border); }}
  .leg-item.off {{ opacity: 0.38; }}
  .leg-line {{ width: 22px; height: 0; border-top: 3px solid #000; flex-shrink: 0; }}
  .leg-tag {{
    margin-left: auto;
    font-size: 0.7rem;
    padding: 1px 6px;
    border-radius: 99px;
    font-weight: 600;
    background: #f1f5f9;
    color: var(--muted);
  }}
  .leg-tag.revival {{ background: #dcfce7; color: #166534; }}
  .leg-tag.baseline {{ background: #fee2e2; color: #991b1b; }}
  .leg-tag.sota {{ background: #ede9fe; color: #5b21b6; }}
  .table-card {{
    background: var(--card);
    border: 1px solid var(--border);
    border-radius: 10px;
    padding: 14px 16px;
    overflow-x: auto;
  }}
  .table-card h2 {{ font-size: 1rem; margin: 0 0 10px; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 0.81rem; }}
  th, td {{ padding: 7px 9px; text-align: right; border-bottom: 1px solid var(--border); white-space: nowrap; }}
  th:first-child, td:first-child, th:nth-child(2), td:nth-child(2) {{ text-align: left; }}
  th {{ font-weight: 600; color: var(--muted); font-size: 0.75rem; text-transform: uppercase; letter-spacing: 0.03em; background: #f8fafc; }}
  tr.hl-revival {{ background: #f0fdf4; }}
  tr.hl-base {{ background: #fef2f2; }}
  tr:hover {{ background: #f1f5f9; }}
  .plots-3 {{
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(360px, 1fr));
    gap: 14px;
    margin-bottom: 16px;
  }}
  .plots-3 canvas {{ height: 300px; }}
  .sec-divider {{
    margin: 28px 0 14px;
    padding-top: 18px;
    border-top: 2px solid var(--border);
  }}
  .sec-divider h2 {{ font-size: 1.25rem; margin: 0 0 4px; letter-spacing: -0.015em; }}
  .sec-divider p {{ margin: 0; font-size: 0.86rem; color: var(--muted); }}
  .foot {{
    margin-top: 14px;
    font-size: 0.78rem;
    color: var(--muted);
  }}
</style>
</head>
<body>
<div class="wrap">
  <header>
    <div>
      <h1>pico 2026 Revival — FDDB &amp; WIDER FACE Benchmarks</h1>
      <p class="subtitle">Full 10-fold FDDB (2,845 images, 5,171 faces) — 2013 pure-C baseline vs. 2026 revival cascades &amp; pipeline vs. official UMass FDDB leaderboard SOTA.</p>
    </div>
  </header>

  <section class="kpis">
    <div class="kpi">
      <div class="kpi-label">2013 Baseline (Original pico v3)</div>
      <div class="kpi-val">73.9% Disc / 49.6% Cont</div>
      <div class="kpi-sub">@1000 FP (55.4% @25) &middot; 31.91 s FDDB (1.0&times;) &middot; 240 KB</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">2026 Core v6 + picoreg.h (Pure C11)</div>
      <div class="kpi-val">80.1% Disc / 62.9% Cont</div>
      <div class="kpi-sub">@1000 FP (<span class="pos">71.3% @25</span>) &middot; 5.26 s (<span class="pos">6.1&times; faster</span>) &middot; 5,348 FPS @ 640&times;480</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">pico + Micro32S INT8 (48 KB Pure C11)</div>
      <div class="kpi-val">87.9% Disc / 69.9% Cont</div>
      <div class="kpi-sub">@1000 FP (<span class="pos">84.6% @100</span>) &middot; 3.6 ms/img SIMD &middot; <span class="pos">2,671 FPS</span> @ 640&times;480</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">pico + MicroV2-S INT8 (344 KB Pure C11)</div>
      <div class="kpi-val">94.7% Disc / 75.7% Cont</div>
      <div class="kpi-sub">@1000 FP (<span class="pos">86.9% @25</span>) &middot; beats MTCNN &middot; <span class="pos">58 FPS</span> 2-tier / <span class="pos">1,011 FPS</span> 640&times;480</div>
    </div>
  </section>

  <section class="controls">
    <span class="group-lbl">Presets:</span>
    <button class="btn active" id="preset-default" onclick="applyPreset('default')">2013 vs 2026 + Key SOTA</button>
    <button class="btn" id="preset-revival" onclick="applyPreset('revival')">pico Revival Only</button>
    <button class="btn" id="preset-all" onclick="applyPreset('all')">Show All Curves</button>
    <div class="sep"></div>
    <span class="group-lbl">X-Axis:</span>
    <button class="btn active" id="xlim-1000" onclick="setXMax(1000)">0&ndash;1000 FP</button>
    <button class="btn" id="xlim-250" onclick="setXMax(250)">0&ndash;250 FP (Low-FP Zoom)</button>
    <button class="btn" id="scale-log" onclick="toggleLog()">Log X Scale</button>
    <div class="sep"></div>
    <span class="group-lbl">Y-Axis:</span>
    <button class="btn active" id="ylim-auto" onclick="toggleYZoom()">Zoom Y (0.40&ndash;1.00)</button>
  </section>

  <section class="plots">
    <div class="plot-card">
      <div class="plot-title">
        <h2>FDDB Discrete ROC (IoU &gt; 0.5)</h2>
        <span>Hover anywhere to compare exact TPR</span>
      </div>
      <canvas id="canvas-disc"></canvas>
    </div>
    <div class="plot-card">
      <div class="plot-title">
        <h2>FDDB Continuous ROC (IoU-Weighted)</h2>
        <span>Shows bbox regression (tools/picoreg.h &amp; Micro-CNN) jump</span>
      </div>
      <canvas id="canvas-cont"></canvas>
    </div>
  </section>

  <section class="legend-card">
    <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:8px;">
      <strong style="font-size:0.86rem;">Curves (click to toggle, hover to highlight)</strong>
      <span style="font-size:0.76rem;color:var(--muted);">Solid = our measured pico curves &middot; Dashed = official UMass FDDB archived curves</span>
    </div>
    <div class="legend-grid" id="legend"></div>
  </section>

  <section class="table-card">
    <h2>Exact Quantitative Summary (Blind 10-Fold FDDB)</h2>
    <table>
      <thead>
        <tr>
          <th>Method / Pipeline</th>
          <th>Model Size</th>
          <th>FDDB Time (1-core NEON)</th>
          <th>640&times;480 Up</th>
          <th>D@25</th>
          <th>D@50</th>
          <th>D@100</th>
          <th>D@400</th>
          <th>D@1000</th>
          <th>C@400</th>
          <th>C@1000</th>
        </tr>
      </thead>
      <tbody id="summary-tbody"></tbody>
    </table>
    <p class="foot">
      <strong>Data provenance:</strong> All <code>pico 2013 Baseline</code> and <code>2026</code> curves are exact, unsmoothed 10-fold FDDB UMass-protocol evaluations (strictly blind; trained/refitted only on Caltech train_5592, WIDER_train, and zero-person COCO val2017 scenes).
      Official reference &amp; SOTA curves (<code>Viola-Jones</code>, <code>pico 2013 pub</code>, <code>HeadHunter</code>, <code>MTCNN</code>, <code>FaceBoxes</code>, <code>S3FD</code>, <code>DSFD</code>, <code>ASFD</code>) are loaded verbatim from the official UMass FDDB <code>rocCurves/*.txt</code> archive (<code>vis-www.cs.umass.edu/fddb/results.html</code>).
    </p>
  </section>

  <section class="sec-divider">
    <h2>Official WIDER FACE <code>val</code> — Easy / Medium / Hard Precision-Recall</h2>
    <p>3,226 images, 39,708 faces (official ignore masks, IoU &ge; 0.50, grayscale Pure C11, <code>minsize=16</code>). Solid = our measured <code>pico</code> curves &middot; Dashed/dotted = official WIDER FACE archived reference curves.</p>
  </section>

  <section class="legend-card" style="padding:9px 14px;margin-bottom:14px;">
    <div id="wider-legend" style="display:flex;flex-wrap:wrap;gap:6px 16px;align-items:center;font-size:0.81rem;"></div>
  </section>

  <section class="plots-3">
    <div class="plot-card">
      <div class="plot-title"><h2>WIDER val — Easy</h2><span>7,211 valid faces</span></div>
      <canvas id="canvas-w-easy"></canvas>
    </div>
    <div class="plot-card">
      <div class="plot-title"><h2>WIDER val — Medium</h2><span>13,319 valid faces</span></div>
      <canvas id="canvas-w-med"></canvas>
    </div>
    <div class="plot-card">
      <div class="plot-title"><h2>WIDER val — Hard</h2><span>31,958 valid faces (tiny/crowds)</span></div>
      <canvas id="canvas-w-hard"></canvas>
    </div>
  </section>

  <section class="table-card">
    <h2>WIDER FACE <code>val</code> Quantitative Summary (Official AP@0.50)</h2>
    <table>
      <thead>
        <tr>
          <th>Method / Pipeline</th>
          <th>Model Size</th>
          <th>1-Core Latency (~1024&times;700)</th>
          <th>Easy AP</th>
          <th>Medium AP</th>
          <th>Hard AP</th>
        </tr>
      </thead>
      <tbody id="wider-tbody"></tbody>
    </table>
    <p class="foot">
      <strong>Data provenance:</strong> All <code>pico</code> rows are measured under the exact official WIDER FACE <code>val</code> ignore-mask protocol. Reference curves (<code>Viola-Jones</code> from official WIDER <code>setting_ext</code>; <code>LDCF+</code> non-neural SOTA, <code>MTCNN</code>, and <code>MogFace-E</code> neural SOTA from official WIDER <code>Val/setting_int</code>) are loaded verbatim from <code>shuoyang1213.me/WIDERFACE/WiderFace_Results.html</code>. On dense crowds, <code>pico + MicroV2-S</code> (<code>344 KB</code> grayscale C11) surpasses <strong>LDCF+</strong> (the non-neural SOTA) on Easy (<code>80.9%</code> vs <code>79.0%</code>) and Hard (<code>56.2%</code> vs <code>52.3%</code>) and nearly doubles 2013 <code>pico</code> / Viola-Jones.
    </p>
  </section>
</div>

<div class="tooltip" id="tooltip"></div>

<script>
const CURVES = {DATA_JSON};

const state = {{
  visible: {{}},
  highlight: null,
  xMax: 1000,
  logX: false,
  yZoom: true,
  hoverFP: null,
}};
CURVES.forEach(c => {{ state.visible[c.id] = !!c.default_on; }});

function interpTPR(pts, fp) {{
  if (!pts || !pts.length) return null;
  if (fp < pts[0][0]) return null;
  if (fp >= pts[pts.length - 1][0]) return pts[pts.length - 1][1];
  let lo = 0, hi = pts.length - 1;
  while (lo < hi) {{
    const mid = (lo + hi) >> 1;
    if (pts[mid][0] < fp) lo = mid + 1;
    else hi = mid;
  }}
  if (lo === 0 || pts[lo][0] === fp) return pts[lo][1];
  const [x0, y0] = pts[lo - 1];
  const [x1, y1] = pts[lo];
  return y0 + (y1 - y0) * ((fp - x0) / (x1 - x0));
}}

function mapX(fp, x0, w) {{
  if (state.logX) {{
    const lo = Math.log10(1), hi = Math.log10(Math.max(10, state.xMax));
    const v = Math.log10(Math.max(1, fp));
    return x0 + ((v - lo) / (hi - lo)) * w;
  }}
  return x0 + (fp / state.xMax) * w;
}}

function invMapX(px, x0, w) {{
  const t = Math.max(0, Math.min(1, (px - x0) / w));
  if (state.logX) {{
    const lo = Math.log10(1), hi = Math.log10(Math.max(10, state.xMax));
    return Math.pow(10, lo + t * (hi - lo));
  }}
  return t * state.xMax;
}}

function drawPlot(canvasId, key) {{
  const canvas = document.getElementById(canvasId);
  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  canvas.width = Math.round(rect.width * dpr);
  canvas.height = Math.round(rect.height * dpr);
  const ctx = canvas.getContext("2d");
  ctx.scale(dpr, dpr);

  const W = rect.width, H = rect.height;
  const pad = {{ l: 52, r: 16, t: 14, b: 40 }};
  const pw = W - pad.l - pad.r;
  const ph = H - pad.t - pad.b;

  const yMin = state.yZoom ? (key === "contPts" ? 0.30 : 0.40) : 0.0;
  const yMax = 1.00;
  const mapY = y => pad.t + (1 - (y - yMin) / (yMax - yMin)) * ph;

  // Background
  ctx.fillStyle = "#ffffff";
  ctx.fillRect(0, 0, W, H);

  // Grid lines
  ctx.strokeStyle = "#e2e8f0";
  ctx.lineWidth = 1;
  ctx.font = "11px -apple-system, BlinkMacSystemFont, Segoe UI, sans-serif";
  ctx.fillStyle = "#64748b";

  // Y grid
  const yStep = 0.1;
  ctx.textAlign = "right";
  ctx.textBaseline = "middle";
  for (let y = Math.ceil(yMin * 10) / 10; y <= 1.0001; y += yStep) {{
    const py = mapY(y);
    ctx.beginPath();
    ctx.moveTo(pad.l, py);
    ctx.lineTo(pad.l + pw, py);
    ctx.stroke();
    ctx.fillText((y * 100).toFixed(0) + "%", pad.l - 7, py);
  }}

  // X grid
  const xTicks = state.logX
    ? [1, 2, 5, 10, 25, 50, 100, 250, 500, 1000].filter(v => v <= state.xMax)
    : (state.xMax <= 250 ? [0, 25, 50, 100, 150, 200, 250] : [0, 100, 200, 300, 400, 500, 600, 700, 800, 900, 1000]);
  ctx.textAlign = "center";
  ctx.textBaseline = "top";
  for (const xv of xTicks) {{
    const px = mapX(xv, pad.l, pw);
    ctx.beginPath();
    ctx.moveTo(px, pad.t);
    ctx.lineTo(px, pad.t + ph);
    ctx.stroke();
    ctx.fillText(String(xv), px, pad.t + ph + 7);
  }}

  // Axes frame
  ctx.strokeStyle = "#94a3b8";
  ctx.lineWidth = 1.2;
  ctx.strokeRect(pad.l, pad.t, pw, ph);

  // Axis labels
  ctx.fillStyle = "#334155";
  ctx.font = "600 11.5px -apple-system, BlinkMacSystemFont, Segoe UI, sans-serif";
  ctx.textAlign = "center";
  ctx.fillText("False Positives (Total across 2,845 FDDB images)", pad.l + pw / 2, H - 14);
  ctx.save();
  ctx.translate(14, pad.t + ph / 2);
  ctx.rotate(-Math.PI / 2);
  ctx.fillText(key === "discPts" ? "Discrete True Positive Rate" : "Continuous True Positive Rate", 0, 0);
  ctx.restore();

  // Clip plot area
  ctx.save();
  ctx.beginPath();
  ctx.rect(pad.l, pad.t, pw, ph);
  ctx.clip();

  // Draw curves (dim non-highlighted if highlight active)
  for (const c of CURVES) {{
    if (!state.visible[c.id]) continue;
    const pts = c[key];
    if (!pts || pts.length < 2) continue;
    const isHL = state.highlight === c.id;
    const dim = state.highlight && !isHL;
    ctx.save();
    ctx.strokeStyle = c.color;
    ctx.globalAlpha = dim ? 0.16 : 1.0;
    ctx.lineWidth = isHL ? c.width + 1.6 : c.width;
    ctx.setLineDash(c.dash || []);
    ctx.beginPath();
    let started = false;
    for (let i = 0; i < pts.length; ++i) {{
      const [fp, tpr] = pts[i];
      if (state.logX && fp < 1) continue;
      const px = mapX(fp, pad.l, pw);
      const py = mapY(tpr);
      if (!started) {{ ctx.moveTo(px, py); started = true; }}
      else ctx.lineTo(px, py);
    }}
    ctx.stroke();
    ctx.restore();
  }}

  // Hover vertical crosshair + dots
  if (state.hoverFP !== null) {{
    const hx = mapX(state.hoverFP, pad.l, pw);
    ctx.save();
    ctx.strokeStyle = "rgba(15, 23, 42, 0.35)";
    ctx.lineWidth = 1;
    ctx.setLineDash([3, 3]);
    ctx.beginPath();
    ctx.moveTo(hx, pad.t);
    ctx.lineTo(hx, pad.t + ph);
    ctx.stroke();
    ctx.setLineDash([]);
    for (const c of CURVES) {{
      if (!state.visible[c.id]) continue;
      const y = interpTPR(c[key], state.hoverFP);
      if (y === null) continue;
      const py = mapY(y);
      ctx.fillStyle = c.color;
      ctx.beginPath();
      ctx.arc(hx, py, 3.6, 0, Math.PI * 2);
      ctx.fill();
      ctx.strokeStyle = "#fff";
      ctx.lineWidth = 1.2;
      ctx.stroke();
    }}
    ctx.restore();
  }}
  ctx.restore();
}}

function redraw() {{
  drawPlot("canvas-disc", "discPts");
  drawPlot("canvas-cont", "contPts");
}}

function bindHover(canvasId, key, title) {{
  const canvas = document.getElementById(canvasId);
  const tt = document.getElementById("tooltip");
  canvas.addEventListener("mousemove", e => {{
    const rect = canvas.getBoundingClientRect();
    const padL = 52, padR = 16;
    const pw = rect.width - padL - padR;
    const mx = e.clientX - rect.left;
    if (mx < padL || mx > padL + pw) {{
      state.hoverFP = null;
      tt.style.display = "none";
      redraw();
      return;
    }}
    const fp = invMapX(mx, padL, pw);
    state.hoverFP = fp;
    redraw();

    const rows = [];
    for (const c of CURVES) {{
      if (!state.visible[c.id]) continue;
      const d = interpTPR(c.discPts, fp);
      const co = interpTPR(c.contPts, fp);
      const primary = key === "discPts" ? d : co;
      if (primary === null) continue;
      rows.push({{ c, primary, d, co }});
    }}
    rows.sort((a, b) => b.primary - a.primary);
    let html = `<div class="tt-hdr"><span>${{title}}</span><span>FP = ${{Math.round(fp)}}</span></div>`;
    for (const r of rows) {{
      const pStr = (r.primary * 100).toFixed(2) + "%";
      const alt = key === "discPts" ? r.co : r.d;
      const altStr = alt !== null ? ` <span style="color:#94a3b8;font-size:0.72rem">(${{(alt*100).toFixed(1)}}%)</span>` : "";
      html += `<div class="tt-row"><span class="tt-name"><span class="swatch" style="background:${{r.c.color}}"></span>${{r.c.short}}</span><span><strong>${{pStr}}</strong>${{altStr}}</span></div>`;
    }}
    tt.innerHTML = html;
    tt.style.display = "block";
    const tx = Math.min(window.innerWidth - tt.offsetWidth - 14, e.clientX + 16);
    const ty = Math.min(window.innerHeight - tt.offsetHeight - 14, e.clientY + 14);
    tt.style.left = Math.max(8, tx) + "px";
    tt.style.top = Math.max(8, ty) + "px";
  }});
  canvas.addEventListener("mouseleave", () => {{
    state.hoverFP = null;
    tt.style.display = "none";
    redraw();
  }});
}}

function buildLegend() {{
  const el = document.getElementById("legend");
  el.innerHTML = "";
  for (const c of CURVES) {{
    const div = document.createElement("div");
    div.className = "leg-item" + (state.visible[c.id] ? "" : " off");
    div.title = c.note;
    const styleDash = (c.dash && c.dash.length) ? "dashed" : "solid";
    const tagCls = c.group === "revival" ? "revival" : (c.group === "baseline" ? "baseline" : (c.group === "sota" ? "sota" : ""));
    const tagTxt = c.group === "revival" ? "2026" : (c.group === "baseline" ? "2013" : (c.group === "sota" ? "FDDB SOTA" : "Classic"));
    div.innerHTML = `<span class="leg-line" style="border-top:3px ${{styleDash}} ${{c.color}}"></span><span>${{c.name}}</span><span class="leg-tag ${{tagCls}}">${{tagTxt}}</span>`;
    div.onclick = () => {{
      state.visible[c.id] = !state.visible[c.id];
      buildLegend();
      redraw();
    }};
    div.onmouseenter = () => {{ state.highlight = c.id; redraw(); }};
    div.onmouseleave = () => {{ state.highlight = null; redraw(); }};
    el.appendChild(div);
  }}
}}

function buildTable() {{
  const tb = document.getElementById("summary-tbody");
  tb.innerHTML = "";
  const fmt = v => v === null ? "&mdash;" : v.toFixed(2) + "%";
  for (const c of CURVES) {{
    const tr = document.createElement("tr");
    if (c.id === "pico2026_tau_cj_v6_reg" || c.id === "pico_micro32s_padB" || c.id === "pico_microv2s_padC_p2") tr.className = "hl-revival";
    if (c.id === "pico2013_orig") tr.className = "hl-base";
    const m = c.metrics;
    tr.innerHTML = `
      <td><span style="display:inline-block;width:10px;height:10px;border-radius:2px;background:${{c.color}};margin-right:7px;vertical-align:middle;"></span><strong>${{c.name}}</strong></td>
      <td>${{c.size}}</td>
      <td>${{c.speed_fddb}}</td>
      <td>${{c.fps_640}}</td>
      <td>${{fmt(m.d25)}}</td>
      <td>${{fmt(m.d50)}}</td>
      <td>${{fmt(m.d100)}}</td>
      <td><strong>${{fmt(m.d400)}}</strong></td>
      <td><strong>${{fmt(m.d1000)}}</strong></td>
      <td><strong>${{fmt(m.c400)}}</strong></td>
      <td><strong>${{fmt(m.c1000)}}</strong></td>`;
    tb.appendChild(tr);
  }}
}}

const KEY_PICO_IDS = new Set([
  "pico2013_orig", "pico2026_tau_cj_v6_reg", "pico_micro32s_padB",
  "pico_microv2s_padC_p2", "pico_convnet_padC_p2"
]);
function applyPreset(name) {{
  ["default", "revival", "all"].forEach(p => document.getElementById("preset-" + p).classList.toggle("active", p === name));
  for (const c of CURVES) {{
    if (name === "all") state.visible[c.id] = true;
    else if (name === "revival") state.visible[c.id] = KEY_PICO_IDS.has(c.id);
    else state.visible[c.id] = !!c.default_on;
  }}
  buildLegend();
  redraw();
}}

function setXMax(v) {{
  state.xMax = v;
  document.getElementById("xlim-1000").classList.toggle("active", v === 1000);
  document.getElementById("xlim-250").classList.toggle("active", v === 250);
  redraw();
}}

function toggleLog() {{
  state.logX = !state.logX;
  document.getElementById("scale-log").classList.toggle("active", state.logX);
  redraw();
}}

function toggleYZoom() {{
  state.yZoom = !state.yZoom;
  document.getElementById("ylim-auto").classList.toggle("active", state.yZoom);
  redraw();
}}

buildLegend();
buildTable();
bindHover("canvas-disc", "discPts", "Discrete ROC");
bindHover("canvas-cont", "contPts", "Continuous ROC");

const WIDER = {WIDER_JSON};

function buildWiderLegend() {{
  const el = document.getElementById("wider-legend");
  if (!el) return;
  el.innerHTML = "";
  for (const w of WIDER) {{
    if (!w.plot) continue;
    const item = document.createElement("span");
    item.style.cssText = "display:inline-flex;align-items:center;gap:6px;";
    const st = (w.dash && w.dash.length) ? (w.dash[0] <= 2 ? "dotted" : "dashed") : "solid";
    item.innerHTML = `<span style="width:18px;height:0;border-top:3px ${{st}} ${{w.color}};display:inline-block;"></span><span>${{w.ref ? "<em>" + w.short + "</em>" : "<strong>" + w.short + "</strong>"}}</span>`;
    el.appendChild(item);
  }}
}}

function drawWiderPlot(canvasId, key) {{
  const canvas = document.getElementById(canvasId);
  if (!canvas) return;
  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  canvas.width = Math.round(rect.width * dpr);
  canvas.height = Math.round(rect.height * dpr);
  const ctx = canvas.getContext("2d");
  ctx.scale(dpr, dpr);
  const W = rect.width, H = rect.height;
  const pad = {{ l: 44, r: 12, t: 10, b: 32 }};
  const pw = W - pad.l - pad.r, ph = H - pad.t - pad.b;
  const mx = r => pad.l + r * pw, my = p => pad.t + (1 - p) * ph;

  ctx.fillStyle = "#ffffff"; ctx.fillRect(0, 0, W, H);
  ctx.strokeStyle = "#e2e8f0"; ctx.lineWidth = 1;
  ctx.font = "10.5px -apple-system, BlinkMacSystemFont, Segoe UI, sans-serif";
  ctx.fillStyle = "#64748b";
  for (let t = 0; t <= 1.001; t += 0.2) {{
    ctx.beginPath(); ctx.moveTo(pad.l, my(t)); ctx.lineTo(pad.l + pw, my(t)); ctx.stroke();
    ctx.textAlign = "right"; ctx.textBaseline = "middle";
    ctx.fillText((t * 100).toFixed(0) + "%", pad.l - 5, my(t));
    ctx.beginPath(); ctx.moveTo(mx(t), pad.t); ctx.lineTo(mx(t), pad.t + ph); ctx.stroke();
    ctx.textAlign = "center"; ctx.textBaseline = "top";
    ctx.fillText((t * 100).toFixed(0) + "%", mx(t), pad.t + ph + 5);
  }}
  ctx.strokeStyle = "#94a3b8"; ctx.lineWidth = 1.1; ctx.strokeRect(pad.l, pad.t, pw, ph);
  ctx.fillStyle = "#334155"; ctx.font = "600 10.5px -apple-system, sans-serif";
  ctx.textAlign = "center"; ctx.fillText("Recall", pad.l + pw / 2, H - 11);

  /* Draw reference curves first, then solid pico curves on top */
  const ordered = WIDER.filter(w => w.plot && w.ref).concat(WIDER.filter(w => w.plot && !w.ref));
  for (const w of ordered) {{
    if (!w[key] || !w[key].length) continue;
    ctx.save();
    ctx.strokeStyle = w.color;
    ctx.lineWidth = w.width;
    if (w.dash && w.dash.length) ctx.setLineDash(w.dash);
    ctx.beginPath();
    w[key].forEach((pt, i) => {{
      const px = mx(pt[0]), py = my(pt[1]);
      if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
    }});
    ctx.stroke();
    ctx.restore();
  }}
}}

function buildWiderTable() {{
  const tb = document.getElementById("wider-tbody");
  if (!tb) return;
  tb.innerHTML = "";
  for (const w of WIDER) {{
    const tr = document.createElement("tr");
    if (w.hl) tr.className = w.hl;
    if (w.ref) tr.style.color = "#475569";
    const nm = w.ref ? `<em>${{w.name}}</em>` : `<strong>${{w.name}}</strong>`;
    tr.innerHTML = `<td><span style="display:inline-block;width:10px;height:10px;border-radius:2px;background:${{w.color}};margin-right:7px;vertical-align:middle;"></span>${{nm}}</td>
      <td>${{w.size}}</td><td>${{w.ms}}</td>
      <td><strong>${{w.ap[0].toFixed(2)}}%</strong></td>
      <td><strong>${{w.ap[1].toFixed(2)}}%</strong></td>
      <td><strong>${{w.ap[2].toFixed(2)}}%</strong></td>`;
    tb.appendChild(tr);
  }}
}}

function redrawAll() {{
  redraw();
  drawWiderPlot("canvas-w-easy", "easy");
  drawWiderPlot("canvas-w-med",  "medium");
  drawWiderPlot("canvas-w-hard", "hard");
}}
buildWiderLegend();
buildWiderTable();
window.addEventListener("resize", redrawAll);
redrawAll();
</script>
</body>
</html>
"""

with open(OUT_HTML, "w", encoding="utf-8") as f:
    f.write(HTML)
print(f"\nWrote {OUT_HTML} ({os.path.getsize(OUT_HTML) / 1024:.1f} KB)")

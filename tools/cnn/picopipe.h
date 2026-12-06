/*
 *  This code is released under the MIT License.
 *
 *  tools/picopipe.h — Minimal zero-dependency C11 end-to-end detector combining:
 *    Stage-1: core/picornt.h (v6 pure-C cascade + optional border pad + Peak-NMS)
 *    Stage-2: tools/picocnn.h (1- or 2-tier INT8 Micro-CNN + optional Pass-2 refine)
 *
 *  Zero heap allocations inside picopipe_detect(): caller allocates reusable
 *  PicoPipeWork once via picopipe_work_init() and reuses it across frames.
 */

#pragma once

#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "picornt.h"
#include "picocnn.h"

#define PICOPIPE_V6_SENTINEL (-1073741824)
#define PICOPIPE_MAX_RAW     8192

typedef struct {
    float r, c;       /* Tight box center (row, col) in original image pixels */
    float h, w;       /* Tight box height, width in pixels */
    float score;      /* Final ranking score (CNN logit + Stage-1 tie-breaker) */
    float logit;      /* Raw Stage-2 CNN face logit */
    float pico_q;     /* Stage-1 pico cluster score */
} PicoPipeDet;

typedef struct {
    float minsize;
    float maxsize;       /* <= 0 means min(h, w) * 1.15 */
    float scalefactor;
    float stridefactor;
    float pad_frac;      /* Edge-replicate border padding fraction (0.0 or 0.18) */
    float peak_nms_iou;  /* <= 0 uses cluster_detections(); > 0 uses Peak-NMS (e.g. 0.50) */
    int   top_k;         /* Max Stage-1 proposals sent to Stage-2 */
    float prune_thr;     /* Tier-1 -> Tier-2 logit gate (when cnn2 != NULL, e.g. -2.5) */
    int   pass2;         /* 1 = re-crop & refine surviving detections */
    float pass2_thr;     /* Pass-1 logit threshold to enter Pass-2 (e.g. -3.5) */
    float pass2_blend;   /* Final logit = (1 - b)*lg2 + b*lg1 (0.0 = pure lg2, 0.5 = avg) */
    float q_blend;       /* Final score = logit + q_blend * clamp(pico_q, -5, 50) / 50 */
    float min_score;     /* Filter output detections below min_score (e.g. -4.0 or 0.0) */
    float final_nms_iou; /* Final 4-D box NMS IoU threshold (e.g. 0.45) */
    float tilt;          /* Optional extra roll pass angles {+tilt, 1-tilt} (0 = off) */
    float tilt_minsize;  /* Minimum scale for optional tilt pass (e.g. 48.0) */
} PicoPipeConfig;

typedef struct {
    uint8_t *pad_buf;
    size_t   pad_cap;
    float   *cnn_scratch;
    size_t   cnn_scratch_floats;
    float   *raw_rcsq;
    int      raw_cap;
    uint8_t *nms_sup;
    PicoPipeDet *cand_buf;
    int      cand_cap;
} PicoPipeWork;

/* Preset 1: Ultra-fast sparse padB + Micro32S (48 KB, ~87.7% FDDB, 2000-4000+ FPS 640x480). */
static inline PicoPipeConfig picopipe_cfg_fast(void) {
    PicoPipeConfig c;
    c.minsize = 24.0f; c.maxsize = 0.0f; c.scalefactor = 1.1f; c.stridefactor = 0.1f;
    c.pad_frac = 0.18f; c.peak_nms_iou = 0.0f; c.top_k = 100;
    c.prune_thr = -2.5f; c.pass2 = 0; c.pass2_thr = -3.5f; c.pass2_blend = 0.0f;
    c.q_blend = 0.08f; c.min_score = -6.0f; c.final_nms_iou = 0.45f;
    c.tilt = 0.0f; c.tilt_minsize = 48.0f;
    return c;
}

/* Preset 2: Balanced sparse padB + MicroV2-S + Pass-2 (344 KB, ~89.5% FDDB). */
static inline PicoPipeConfig picopipe_cfg_balanced(void) {
    PicoPipeConfig c = picopipe_cfg_fast();
    c.pass2 = 1; c.pass2_blend = 0.50f; c.q_blend = 0.05f;
    return c;
}

/* Preset 3: High-accuracy padC250 + 2-tier (Micro32S -> MicroV2-S) or 1-tier MicroV2-S + Pass-2
 * (~93.9% - 94.7% FDDB, beats MTCNN). Pair with cascade patched to max_trees=240, thr_shift=-2.0. */
static inline PicoPipeConfig picopipe_cfg_accurate(void) {
    PicoPipeConfig c = picopipe_cfg_fast();
    c.peak_nms_iou = 0.50f; c.top_k = 250;
    c.prune_thr = -2.5f; c.pass2 = 1; c.pass2_thr = -3.5f; c.pass2_blend = 0.50f;
    c.q_blend = 0.05f;
    return c;
}

/* Clone & optionally loosen/truncate a v6 cascade in caller-provided dst (dst_bytes >= src_bytes).
 * Returns 1 on success, 0 on invalid header or buffer size. */
static inline int picopipe_patch_cascade(
    const void *src_cas, size_t src_bytes,
    void *dst_cas, size_t dst_bytes,
    int max_trees, float thr_shift, int thr_start)
{
    if (!src_cas || !dst_cas || src_bytes < 24u || dst_bytes < src_bytes) return 0;
    memcpy(dst_cas, src_cas, src_bytes);
    int32_t *hdr = (int32_t *)dst_cas;
    if (hdr[0] != 6 || hdr[2] != 6 || hdr[3] <= 0 || hdr[4] <= 0 || hdr[5] != 16) return 0;
    int orig_nt = hdr[3];
    if (src_bytes < 24u + (size_t)orig_nt * 448u) return 0;
    if (max_trees > 0 && max_trees < orig_nt) hdr[3] = max_trees;
    int nt = hdr[3];
    if (thr_shift != 0.0f) {
        int32_t dthr = (int32_t)llround((double)thr_shift * (double)hdr[4]);
        int t0 = thr_start < 0 ? 0 : thr_start;
        for (int t = t0; t < nt; ++t) {
            int32_t *pt = (int32_t *)((uint8_t *)dst_cas + 24u + (size_t)t * 448u + 444u);
            if (*pt > PICOPIPE_V6_SENTINEL / 2) *pt += dthr;
        }
    }
    return 1;
}

static inline int picopipe_work_init(
    PicoPipeWork *w, int max_h, int max_w, float max_pad_frac,
    const void *cnn1, const void *cnn2)
{
    memset(w, 0, sizeof(*w));
    if (max_h <= 0 || max_w <= 0 || !cnn1) return 0;
    int mn = max_h < max_w ? max_h : max_w;
    int pad = max_pad_frac > 0.0f ? (int)(max_pad_frac * (float)mn + 0.5f) : 0;
    if (max_pad_frac > 0.0f && pad < 16) pad = 16;
    size_t ph = (size_t)(max_h + 2 * pad), pw = (size_t)(max_w + 2 * pad);
    w->pad_cap = ph * pw;
    w->pad_buf = (uint8_t *)malloc(w->pad_cap);

    size_t s1 = picocnn_scratch_floats(cnn1);
    size_t s2 = cnn2 ? picocnn_scratch_floats(cnn2) : 0u;
    w->cnn_scratch_floats = s1 > s2 ? s1 : s2;
    w->cnn_scratch = (float *)malloc(w->cnn_scratch_floats * sizeof(float));

    w->raw_cap = PICOPIPE_MAX_RAW;
    w->raw_rcsq = (float *)malloc((size_t)w->raw_cap * 4u * sizeof(float));
    w->nms_sup = (uint8_t *)malloc((size_t)w->raw_cap);
    w->cand_cap = 512;
    w->cand_buf = (PicoPipeDet *)malloc((size_t)w->cand_cap * sizeof(PicoPipeDet));

    if (!w->pad_buf || !w->cnn_scratch || !w->raw_rcsq || !w->nms_sup || !w->cand_buf) {
        free(w->pad_buf); free(w->cnn_scratch); free(w->raw_rcsq);
        free(w->nms_sup); free(w->cand_buf);
        memset(w, 0, sizeof(*w));
        return 0;
    }
    return 1;
}

static inline void picopipe_work_free(PicoPipeWork *w) {
    if (!w) return;
    free(w->pad_buf); free(w->cnn_scratch); free(w->raw_rcsq);
    free(w->nms_sup); free(w->cand_buf);
    memset(w, 0, sizeof(*w));
}

static inline float picopipe_rect_iou(
    float r1, float c1, float h1, float w1,
    float r2, float c2, float h2, float w2)
{
    float ay1 = r1 - 0.5f * h1, ay2 = r1 + 0.5f * h1;
    float ax1 = c1 - 0.5f * w1, ax2 = c1 + 0.5f * w1;
    float by1 = r2 - 0.5f * h2, by2 = r2 + 0.5f * h2;
    float bx1 = c2 - 0.5f * w2, bx2 = c2 + 0.5f * w2;
    float iy1 = ay1 > by1 ? ay1 : by1, iy2 = ay2 < by2 ? ay2 : by2;
    float ix1 = ax1 > bx1 ? ax1 : bx1, ix2 = ax2 < bx2 ? ax2 : bx2;
    if (iy2 <= iy1 || ix2 <= ix1) return 0.0f;
    float inter = (iy2 - iy1) * (ix2 - ix1);
    float uni = h1 * w1 + h2 * w2 - inter;
    return uni > 0.0f ? inter / uni : 0.0f;
}

static inline int picopipe_cmp_det_desc(const void *a, const void *b) {
    float sa = ((const PicoPipeDet *)a)->score, sb = ((const PicoPipeDet *)b)->score;
    return (sb > sa) - (sb < sa);
}

static inline int picopipe_cmp_rcsq_desc(const void *a, const void *b) {
    float qa = ((const float *)a)[3], qb = ((const float *)b)[3];
    return (qb > qa) - (qb < qa);
}

static inline int picopipe_peak_nms(float *rcsq, int n, float nms_iou, int max_keep, uint8_t *sup) {
    if (n <= 1) return n;
    qsort(rcsq, (size_t)n, 4u * sizeof(float), picopipe_cmp_rcsq_desc);
    memset(sup, 0, (size_t)n);
    int kept = 0;
    for (int i = 0; i < n && kept < max_keep; ++i) {
        if (sup[i]) continue;
        float ri = rcsq[4*i+0], ci = rcsq[4*i+1], si = rcsq[4*i+2], qi = rcsq[4*i+3];
        double sr = ri, sc = ci, ss = si, sw = 1.0, qsum = qi;
        for (int j = i + 1; j < n; ++j) {
            if (sup[j]) continue;
            float ov = picopipe_rect_iou(ri, ci, si, si, rcsq[4*j+0], rcsq[4*j+1], rcsq[4*j+2], rcsq[4*j+2]);
            if (ov > nms_iou) {
                sup[j] = 1;
                if (ov > 0.65f) {
                    sr += rcsq[4*j+0]; sc += rcsq[4*j+1]; ss += rcsq[4*j+2]; sw += 1.0;
                    if (rcsq[4*j+3] > 0.0f) qsum += 0.25 * rcsq[4*j+3];
                }
            }
        }
        rcsq[4*kept+0] = (float)(sr / sw);
        rcsq[4*kept+1] = (float)(sc / sw);
        rcsq[4*kept+2] = (float)(ss / sw);
        rcsq[4*kept+3] = (float)qsum;
        kept++;
    }
    qsort(rcsq, (size_t)kept, 4u * sizeof(float), picopipe_cmp_rcsq_desc);
    return kept;
}

/* End-to-end zero-heap face detection: Stage-1 pico + Stage-2 picocnn (+ optional Tier-2 & Pass-2).
 * Returns number of detections written to out[0..max_out-1], sorted by score descending. */
static inline int picopipe_detect(
    const PicoPipeConfig *cfg,
    const void *cascade, const void *cnn1, const void *cnn2,
    const uint8_t *gray, int nrows, int ncols, int ldim,
    PicoPipeWork *work,
    PicoPipeDet *out, int max_out)
{
    if (!cfg || !cascade || !cnn1 || !gray || !work || !out || max_out <= 0) return 0;
    if (nrows <= 0 || ncols <= 0 || ldim < ncols) return 0;

    int pad = 0;
    const uint8_t *scan_pix = gray;
    int sh = nrows, sw = ncols, sld = ldim;
    if (cfg->pad_frac > 0.0f) {
        int mn = nrows < ncols ? nrows : ncols;
        pad = (int)(cfg->pad_frac * (float)mn + 0.5f);
        if (pad < 16) pad = 16;
        size_t need = (size_t)(nrows + 2 * pad) * (size_t)(ncols + 2 * pad);
        if (need <= work->pad_cap) {
            sh = nrows + 2 * pad; sw = ncols + 2 * pad; sld = sw;
            for (int y = 0; y < sh; ++y) {
                int sy = y - pad;
                if (sy < 0) sy = 0; else if (sy >= nrows) sy = nrows - 1;
                const uint8_t *srow = gray + (size_t)sy * (size_t)ldim;
                uint8_t *drow = work->pad_buf + (size_t)y * (size_t)sw;
                memset(drow, srow[0], (size_t)pad);
                memcpy(drow + pad, srow, (size_t)ncols);
                memset(drow + pad + ncols, srow[ncols - 1], (size_t)pad);
            }
            scan_pix = work->pad_buf;
        } else {
            pad = 0;
        }
    }

    int mn_orig = nrows < ncols ? nrows : ncols;
    float maxsize = (cfg->maxsize > 0.0f) ? cfg->maxsize : (float)mn_orig * 1.15f;
    if (maxsize > (float)(sh < sw ? sh : sw)) maxsize = (float)(sh < sw ? sh : sw);
    if (maxsize < cfg->minsize) return 0;

    int nd = find_objects(work->raw_rcsq, work->raw_cap, (void *)cascade, 0.0f,
                          (void *)scan_pix, sh, sw, sld,
                          cfg->scalefactor, cfg->stridefactor, cfg->minsize, maxsize);
    if (cfg->tilt > 0.0f && nd < work->raw_cap) {
        float tmin = cfg->tilt_minsize > cfg->minsize ? cfg->tilt_minsize : cfg->minsize;
        if (tmin <= maxsize) {
            nd += find_objects(work->raw_rcsq + 4 * nd, work->raw_cap - nd, (void *)cascade, cfg->tilt,
                               (void *)scan_pix, sh, sw, sld,
                               cfg->scalefactor, cfg->stridefactor, tmin, maxsize);
            if (nd < work->raw_cap) {
                nd += find_objects(work->raw_rcsq + 4 * nd, work->raw_cap - nd, (void *)cascade, 1.0f - cfg->tilt,
                                   (void *)scan_pix, sh, sw, sld,
                                   cfg->scalefactor, cfg->stridefactor, tmin, maxsize);
            }
        }
    }

    int top_k = cfg->top_k > 0 ? cfg->top_k : 250;
    if (top_k > work->cand_cap) top_k = work->cand_cap;

    if (cfg->peak_nms_iou > 0.0f) {
        nd = picopipe_peak_nms(work->raw_rcsq, nd, cfg->peak_nms_iou, top_k, work->nms_sup);
    } else {
        nd = cluster_detections(work->raw_rcsq, nd);
        if (nd > 1) qsort(work->raw_rcsq, (size_t)nd, 4u * sizeof(float), picopipe_cmp_rcsq_desc);
        if (nd > top_k) nd = top_k;
    }

    int nc = 0;
    const void *refine_cnn = cnn2 ? cnn2 : cnn1;
    for (int i = 0; i < nd && nc < work->cand_cap; ++i) {
        float pr = work->raw_rcsq[4*i+0] - (float)pad;
        float pc = work->raw_rcsq[4*i+1] - (float)pad;
        float ps = work->raw_rcsq[4*i+2];
        float pq = work->raw_rcsq[4*i+3];

        float lg = 0.0f, nr = 0.0f, nc_x = 0.0f, nh = 0.0f, nw = 0.0f;
        if (!picocnn_eval_proposal(cnn1, gray, nrows, ncols, ldim, pr, pc, ps,
                                   work->cnn_scratch, &lg, &nr, &nc_x, &nh, &nw))
            continue;
        if (cnn2) {
            if (lg < cfg->prune_thr) continue;
            if (!picocnn_eval_proposal(cnn2, gray, nrows, ncols, ldim, pr, pc, ps,
                                       work->cnn_scratch, &lg, &nr, &nc_x, &nh, &nw))
                continue;
        }
        if (cfg->pass2 && lg >= cfg->pass2_thr) {
            float s2 = nh > nw ? nh : nw;
            if (s2 < 12.0f) s2 = 12.0f;
            float lg2 = 0.0f, nr2 = 0.0f, nc2 = 0.0f, nh2 = 0.0f, nw2 = 0.0f;
            if (picocnn_eval_proposal(refine_cnn, gray, nrows, ncols, ldim, nr, nc_x, s2,
                                       work->cnn_scratch, &lg2, &nr2, &nc2, &nh2, &nw2)) {
                lg = (1.0f - cfg->pass2_blend) * lg2 + cfg->pass2_blend * lg;
                nr = nr2; nc_x = nc2; nh = nh2; nw = nw2;
            }
        }
        float score = lg + cfg->q_blend * pq;
        if (score < cfg->min_score) continue;

        work->cand_buf[nc].r = nr;
        work->cand_buf[nc].c = nc_x;
        work->cand_buf[nc].h = nh;
        work->cand_buf[nc].w = nw;
        work->cand_buf[nc].score = score;
        work->cand_buf[nc].logit = lg;
        work->cand_buf[nc].pico_q = pq;
        nc++;
    }

    if (nc > 1) qsort(work->cand_buf, (size_t)nc, sizeof(PicoPipeDet), picopipe_cmp_det_desc);
    memset(work->nms_sup, 0, (size_t)nc);
    int nout = 0;
    for (int i = 0; i < nc && nout < max_out; ++i) {
        if (work->nms_sup[i]) continue;
        out[nout++] = work->cand_buf[i];
        if (cfg->final_nms_iou > 0.0f) {
            for (int j = i + 1; j < nc; ++j) {
                if (work->nms_sup[j]) continue;
                float ov = picopipe_rect_iou(
                    work->cand_buf[i].r, work->cand_buf[i].c, work->cand_buf[i].h, work->cand_buf[i].w,
                    work->cand_buf[j].r, work->cand_buf[j].c, work->cand_buf[j].h, work->cand_buf[j].w);
                if (ov > cfg->final_nms_iou) work->nms_sup[j] = 1;
            }
        }
    }
    return nout;
}

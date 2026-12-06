/*
 *  This code is released under the MIT License.
 *
 *  tools/picoreg.h — Optional standalone C11 post-detection bounding-box and
 *  ellipse regressor for pico (zero runtime dependencies, zero heap allocations).
 *
 *  Kept strictly separate from core/picornt.{h,c} so inclusion is opt-in.
 *  Uses the exact same pixel-intensity-comparison tree primitive as pico, run
 *  only on final clustered detections (~2-5 faces/image, <0.007 ms/img).
 *
 *  Companion model & trainer: tools/facefinder.reg (101.8 KB), tools/picoreg_train.c.
 *  Provenance & Verification (see docs/bbox_regression_experiments.md & docs/exp21_thresholded.md):
 *    - Trained strictly on WIDER_train tight face boxes (zero FDDB exposure).
 *    - On full 10-fold FDDB (s=1.1, 2,845 images, 5,171 faces):
 *        * core/facefinder (210 KB v6) + tools/facefinder.reg (101.8 KB, +0.007 ms/img):
 *            Eq-Ellipse Cont@400: 52.61% -> 61.60% (+8.99%), Cont@1000: 62.85%, Disc@1000: 80.06%
 *
 *  Binary format (.reg):
 *    Header (32 bytes):
 *      uint32_t magic      = 0x50524547 ("PREG")
 *      uint32_t version    = 1
 *      int32_t  nstages    (K cascaded coordinate-recentering stages)
 *      int32_t  ntrees_st  (T boosted trees per stage)
 *      int32_t  tdepth     (tree depth D; nodes=(1<<D)-1, leaves=1<<D)
 *      int32_t  noutputs   (3 = [dr, dc, dlog_s] square, 4 = [dr, dc, dlog_h, dlog_w])
 *      float    span       (sampling span multiplier relative to sqrt(h*w), e.g. 1.5f)
 *      float    reserved   (0.0f)
 *    Payload (K * T trees sequentially):
 *      int8_t   tcodes[4 * ((1 << D) - 1)]
 *      float    luts[noutputs * (1 << D)]
 */

#pragma once

#include <stddef.h>
#include <stdint.h>
#include <math.h>

#define PICOREG_MAGIC 0x50524547u
#define PICOREG_EQ_ELLIPSE_SCALE 0.56418958f /* 1 / sqrt(pi): equal-area ellipse half-axis */

typedef struct {
    uint32_t magic;
    uint32_t version;
    int32_t  nstages;
    int32_t  ntrees_st;
    int32_t  tdepth;
    int32_t  noutputs;
    float    span;
    float    reserved;
} PicoRegHeader;

static inline int32_t picoreg_div256_floor(int32_t x) {
#if defined(__GNUC__) || defined(__clang__)
    return x >> 8;
#else
    return (int32_t)(((uint32_t)(x + (1 << 24))) >> 8) - (1 << 16);
#endif
}

/*
 * Refine a single clustered pico detection in-place.
 * Input:  *r, *c = center; *bh = *bw = square size s from find_objects/cluster_detections.
 * Output: refined center (*r, *c) and tight face box (*bh, *bw).
 *         For equal-area upright ellipse semi-axes, use ry = 0.56419f * (*bh), rx = 0.56419f * (*bw).
 */
static inline void picoreg_refine(
    const void *model,
    const uint8_t *pixels, int nrows, int ncols, int ldim,
    float *r, float *c, float *bh, float *bw)
{
    const PicoRegHeader *hdr = (const PicoRegHeader *)model;
    if (!hdr || hdr->magic != PICOREG_MAGIC) return;

    int K = hdr->nstages;
    int T = hdr->ntrees_st;
    int D = hdr->tdepth;
    int O = hdr->noutputs;
    if (K <= 0 || T <= 0 || D <= 0 || D > 8 || (O != 3 && O != 4)) return;

    int nnodes  = (1 << D) - 1;
    int nleaves = 1 << D;
    size_t tc_bytes  = (size_t)nnodes * 4;
    size_t lut_bytes = (size_t)nleaves * (size_t)O * sizeof(float);
    size_t tree_stride = tc_bytes + lut_bytes;
    const uint8_t *ptr = (const uint8_t *)model + sizeof(PicoRegHeader);

    float cr = *r, cc = *c, ch = *bh, cw = *bw;
    float span = hdr->span;

    for (int st = 0; st < K; ++st) {
        float s = sqrtf(ch * cw);
        int is = (int)(s * span + 0.5f);
        int ir = (int)(cr + 0.5f);
        int ic = (int)(cc + 0.5f);
        if (is < 8) break;

        int half = (127 * is) / 256 + 1;
        int interior = (ir >= half && ir + half < nrows && ic >= half && ic + half < ncols);
        const uint8_t *base = interior ? (pixels + (size_t)ir * (size_t)ldim + (size_t)ic) : pixels;

        float acc[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        for (int t = 0; t < T; ++t) {
            const int8_t *tc  = (const int8_t *)ptr;
            const float  *lut = (const float *)(ptr + tc_bytes);
            ptr += tree_stride;

            int idx = 1;
            if (interior) {
                for (int lv = 0; lv < D; ++lv) {
                    const int8_t *p = tc + 4 * (idx - 1);
                    int32_t o0 = picoreg_div256_floor((int32_t)p[0] * is) * ldim + picoreg_div256_floor((int32_t)p[1] * is);
                    int32_t o1 = picoreg_div256_floor((int32_t)p[2] * is) * ldim + picoreg_div256_floor((int32_t)p[3] * is);
                    idx = (idx << 1) + (base[o0] <= base[o1]);
                }
            } else {
                for (int lv = 0; lv < D; ++lv) {
                    const int8_t *p = tc + 4 * (idx - 1);
                    int r1 = ir + picoreg_div256_floor((int32_t)p[0] * is);
                    int c1 = ic + picoreg_div256_floor((int32_t)p[1] * is);
                    int r2 = ir + picoreg_div256_floor((int32_t)p[2] * is);
                    int c2 = ic + picoreg_div256_floor((int32_t)p[3] * is);
                    if (r1 < 0) r1 = 0; else if (r1 >= nrows) r1 = nrows - 1;
                    if (c1 < 0) c1 = 0; else if (c1 >= ncols) c1 = ncols - 1;
                    if (r2 < 0) r2 = 0; else if (r2 >= nrows) r2 = nrows - 1;
                    if (c2 < 0) c2 = 0; else if (c2 >= ncols) c2 = ncols - 1;
                    idx = (idx << 1) + (pixels[(size_t)r1 * (size_t)ldim + (size_t)c1]
                                     <= pixels[(size_t)r2 * (size_t)ldim + (size_t)c2]);
                }
            }
            const float *lvp = lut + (idx - nleaves) * O;
            for (int o = 0; o < O; ++o) acc[o] += lvp[o];
        }

        for (int o = 0; o < O; ++o) {
            if (acc[o] < -0.6f) acc[o] = -0.6f;
            if (acc[o] >  0.6f) acc[o] =  0.6f;
        }
        cr += acc[0] * s;
        cc += acc[1] * s;
        if (O == 3) {
            float ns = s * expf(acc[2]);
            ch = ns; cw = ns;
        } else {
            ch *= expf(acc[2]);
            cw *= expf(acc[3]);
        }
        if (ch < 8.0f) ch = 8.0f;
        if (cw < 8.0f) cw = 8.0f;
    }

    *r = cr; *c = cc; *bh = ch; *bw = cw;
}

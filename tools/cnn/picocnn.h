/*
 *  This code is released under the MIT License.
 *
 *  tools/picocnn.h — Standalone zero-dependency Pure-C11 Stage-2 Micro-CNN
 *  verifier and 4-D tight bounding-box regressor for pico.
 *
 *  Kept strictly separate from core/picornt.{h,c} so inclusion is opt-in.
 *  Zero heap allocations inside inference: caller supplies a reusable float
 *  scratch buffer sized via picocnn_scratch_floats().
 *
 *  Supports both .pcnn v1 (MobileNetV1 DSBlocks + ReLU) and v2 (MBConv inverted
 *  residuals + late FullRes3x3 + HardSE + Hard-Swish), exported by tools/export_picocnn.py:
 *    - v1 Micro24XS (24x24,  24.2 KB .pcnn, 0.23M MACs/crop)
 *    - v1 Micro32S  (32x32,  48.2 KB .pcnn, 0.80M MACs/crop) — tools/micro32_s.pcnn
 *    - v1 Micro48M  (48x48, 153.2 KB .pcnn, 3.69M MACs/crop) — tools/micro48_m.pcnn
 *    - v1 Micro48L  (48x48, 371.2 KB .pcnn, 8.08M MACs/crop)
 *    - v2 MicroV2-S (48x48, 343.9 KB .pcnn, 9.83M MACs/crop) — tools/microv2_s.pcnn
 *    - v2 MicroV2-M (48x48, 538.9 KB .pcnn, 15.28M MACs/crop)
 */

#pragma once

#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>

#if !defined(PICOCNN_NO_SIMD)
#  if defined(__ARM_NEON) || defined(__aarch64__)
#    include <arm_neon.h>
#    define PICOCNN_USE_NEON 1
#    if defined(__ARM_FEATURE_DOTPROD) && defined(PICOCNN_INT8_ACT)
#      define PICOCNN_USE_NEON_SDOT 1
#    endif
#  elif defined(__AVX2__) && defined(__FMA__)
#    include <immintrin.h>
#    define PICOCNN_USE_AVX2 1
#  elif defined(__wasm_simd128__)
#    include <wasm_simd128.h>
#    define PICOCNN_USE_WASM_SIMD 1
#  endif
#endif

#define PICOCNN_MAGIC 0x50434E4Eu
#define PICOCNN_SPAN 1.25f
#define PICOCNN_EQ_ELLIPSE_SCALE 0.56418958f /* 1 / sqrt(pi): equal-area ellipse half-axis */

typedef struct {
    uint32_t magic;
    uint32_t version;
    int32_t  in_sz;
    int32_t  stem_c;
    int32_t  nblocks;
    int32_t  grid_sz;
    int32_t  box_hid;
    int32_t  reserved;
} PicoCnnHeader;

typedef struct {
    int32_t cin;
    int32_t cout;
    int32_t stride;
} PicoCnnBlockV1;

typedef struct {
    int32_t kind;   /* 0 = MBConv, 1 = FullRes3x3 + HardSE */
    int32_t cin;
    int32_t cout;
    int32_t param;  /* kind=0: exp_c | (stride<<16); kind=1: stride | (se_hid<<8) */
} PicoCnnBlockV2;

typedef struct {
    const float  *bias;
    const float  *scale;
    const int8_t *w;
} PicoCnnLayerRef;

enum {
    PICOCNN_ACT_NONE   = 0,
    PICOCNN_ACT_RELU   = 1,
    PICOCNN_ACT_HSWISH = 2
};

static inline float picocnn_act(float v, int act) {
    if (act == PICOCNN_ACT_RELU) return v > 0.0f ? v : 0.0f;
    if (act == PICOCNN_ACT_HSWISH) {
        float t = v + 3.0f;
        if (t <= 0.0f) return 0.0f;
        if (t >= 6.0f) return v;
        return v * (t * (1.0f / 6.0f));
    }
    return v;
}

static inline float picocnn_hsigmoid(float v) {
    float t = v + 3.0f;
    if (t <= 0.0f) return 0.0f;
    if (t >= 6.0f) return 1.0f;
    return t * (1.0f / 6.0f);
}

static inline size_t picocnn_align4(size_t n) {
    return (n + 3u) & ~3u;
}

static inline size_t picocnn_layer_bytes(int cout, int fan_in) {
    size_t qbytes = picocnn_align4((size_t)cout * (size_t)fan_in);
    return (size_t)cout * 2u * sizeof(float) + qbytes;
}

static inline const uint8_t *picocnn_read_layer(
    const uint8_t *ptr, int cout, int fan_in, PicoCnnLayerRef *out)
{
    out->bias  = (const float *)ptr;
    out->scale = (const float *)(ptr + (size_t)cout * sizeof(float));
    out->w     = (const int8_t *)(ptr + (size_t)cout * 2u * sizeof(float));
    return ptr + picocnn_layer_bytes(cout, fan_in);
}

/* Validate .pcnn (v1 or v2) binary buffer; returns 1 if valid, 0 otherwise. */
static inline int picocnn_validate(const void *model, size_t model_bytes) {
    if (!model || model_bytes < sizeof(PicoCnnHeader)) return 0;
    const PicoCnnHeader *h = (const PicoCnnHeader *)model;
    if (h->magic != PICOCNN_MAGIC || (h->version != 1u && h->version != 2u)) return 0;
    if (h->in_sz < 8 || h->in_sz > 128 || h->stem_c <= 0 || h->stem_c > 512) return 0;
    if (h->nblocks <= 0 || h->nblocks > 32 || h->grid_sz <= 0 || h->grid_sz > 16) return 0;
    if (h->box_hid <= 0 || h->box_hid > 512) return 0;

    int cur_c = h->stem_c;
    int cur_sz = (h->in_sz + 1) / 2;
    size_t off = sizeof(PicoCnnHeader);

    if (h->version == 1u) {
        off += (size_t)h->nblocks * sizeof(PicoCnnBlockV1);
        if (off > model_bytes) return 0;
        const PicoCnnBlockV1 *blk = (const PicoCnnBlockV1 *)((const uint8_t *)model + sizeof(PicoCnnHeader));
        off += picocnn_layer_bytes(h->stem_c, 9);
        for (int b = 0; b < h->nblocks; ++b) {
            if (blk[b].cin != cur_c || blk[b].cout <= 0 || blk[b].cout > 512) return 0;
            if (blk[b].stride != 1 && blk[b].stride != 2) return 0;
            off += picocnn_layer_bytes(blk[b].cin, 9);
            off += picocnn_layer_bytes(blk[b].cout, blk[b].cin);
            cur_c = blk[b].cout;
            if (blk[b].stride == 2) cur_sz = (cur_sz + 1) / 2;
        }
    } else {
        off += (size_t)h->nblocks * sizeof(PicoCnnBlockV2);
        if (off > model_bytes) return 0;
        const PicoCnnBlockV2 *blk = (const PicoCnnBlockV2 *)((const uint8_t *)model + sizeof(PicoCnnHeader));
        off += picocnn_layer_bytes(h->stem_c, 9);
        for (int b = 0; b < h->nblocks; ++b) {
            if (blk[b].cin != cur_c || blk[b].cout <= 0 || blk[b].cout > 512) return 0;
            if (blk[b].kind == 0) {
                int exp_c = blk[b].param & 0xFFFF;
                int st = (blk[b].param >> 16) & 0xFF;
                if (exp_c <= 0 || exp_c > 1024 || (st != 1 && st != 2)) return 0;
                off += picocnn_layer_bytes(exp_c, blk[b].cin);
                off += picocnn_layer_bytes(exp_c, 9);
                off += picocnn_layer_bytes(blk[b].cout, exp_c);
                if (st == 2) cur_sz = (cur_sz + 1) / 2;
            } else if (blk[b].kind == 1) {
                int st = blk[b].param & 0xFF;
                int se_hid = (blk[b].param >> 8) & 0xFFFF;
                if ((st != 1 && st != 2) || se_hid < 0 || se_hid > 512) return 0;
                off += picocnn_layer_bytes(blk[b].cout, blk[b].cin * 9);
                off += picocnn_layer_bytes(blk[b].cout, blk[b].cout * 9);
                if (st != 1 || blk[b].cin != blk[b].cout)
                    off += picocnn_layer_bytes(blk[b].cout, blk[b].cin);
                if (se_hid > 0) {
                    off += picocnn_layer_bytes(se_hid, blk[b].cout);
                    off += picocnn_layer_bytes(blk[b].cout, se_hid);
                }
                if (st == 2) cur_sz = (cur_sz + 1) / 2;
            } else {
                return 0;
            }
            cur_c = blk[b].cout;
        }
    }
    if (cur_sz != h->grid_sz) return 0;
    off += picocnn_layer_bytes(1, cur_c);
    off += picocnn_layer_bytes(h->box_hid, cur_c * h->grid_sz * h->grid_sz);
    off += picocnn_layer_bytes(4, h->box_hid);
    return (off == model_bytes) ? 1 : 0;
}

static inline size_t picocnn_max_fm_floats(const void *model) {
    const PicoCnnHeader *h = (const PicoCnnHeader *)model;
    int sz = (h->in_sz + 1) / 2;
    size_t max_fm = (size_t)sz * (size_t)sz * (size_t)h->stem_c;
    if (h->version == 1u) {
        const PicoCnnBlockV1 *blk = (const PicoCnnBlockV1 *)((const uint8_t *)model + sizeof(PicoCnnHeader));
        for (int b = 0; b < h->nblocks; ++b) {
            if (blk[b].stride == 2) sz = (sz + 1) / 2;
            size_t f1 = (size_t)sz * (size_t)sz * (size_t)blk[b].cin;
            size_t f2 = (size_t)sz * (size_t)sz * (size_t)blk[b].cout;
            if (f1 > max_fm) max_fm = f1;
            if (f2 > max_fm) max_fm = f2;
        }
    } else {
        const PicoCnnBlockV2 *blk = (const PicoCnnBlockV2 *)((const uint8_t *)model + sizeof(PicoCnnHeader));
        for (int b = 0; b < h->nblocks; ++b) {
            if (blk[b].kind == 0) {
                int exp_c = blk[b].param & 0xFFFF;
                int st = (blk[b].param >> 16) & 0xFF;
                size_t fe = (size_t)sz * (size_t)sz * (size_t)exp_c;
                if (fe > max_fm) max_fm = fe;
                if (st == 2) sz = (sz + 1) / 2;
                size_t fo = (size_t)sz * (size_t)sz * (size_t)blk[b].cout;
                if (fo > max_fm) max_fm = fo;
            } else {
                int st = blk[b].param & 0xFF;
                if (st == 2) sz = (sz + 1) / 2;
                size_t fo = (size_t)sz * (size_t)sz * (size_t)blk[b].cout;
                if (fo > max_fm) max_fm = fo;
            }
        }
    }
    return max_fm;
}

/* Required scratch buffer size (in floats) for zero-heap inference. */
static inline size_t picocnn_scratch_floats(const void *model) {
    const PicoCnnHeader *h = (const PicoCnnHeader *)model;
    size_t max_fm = picocnn_max_fm_floats(model);
    size_t max_full_c = 128u;
    if (h->version == 2u) {
        const PicoCnnBlockV2 *blk = (const PicoCnnBlockV2 *)((const uint8_t *)model + sizeof(PicoCnnHeader));
        for (int b = 0; b < h->nblocks; ++b) {
            if (blk[b].kind == 1) {
                if ((size_t)blk[b].cin > max_full_c) max_full_c = (size_t)blk[b].cin;
                if ((size_t)blk[b].cout > max_full_c) max_full_c = (size_t)blk[b].cout;
            }
        }
    }
    /* crop_in + 4 feature-map buffers + 4-pixel im2col patch_buf / head workspace */
    size_t work = 4u * 9u * max_full_c + (size_t)h->box_hid + 512u;
    return (size_t)h->in_sz * (size_t)h->in_sz + 4u * max_fm + work;
}

/* --- Guarded SIMD primitives (NEON FP32 / SDOT INT8xINT8, AVX2 FMA, C11 fallback) --- */

#if defined(PICOCNN_USE_NEON)
static inline float picocnn_neon_hsum(float32x4_t v) {
#if defined(__aarch64__)
    return vaddvq_f32(v);
#else
    float32x2_t s = vadd_f32(vget_low_f32(v), vget_high_f32(v));
    s = vpadd_f32(s, s);
    return vget_lane_f32(s, 0);
#endif
}

#if defined(PICOCNN_USE_NEON_SDOT)
#define PICOCNN_SDOT_MAX_K 2048

/* Symmetric per-token dynamic int8 quantization: x[k] ~= q[k] * out_scale. */
static inline float picocnn_quant_row_s8_neon(const float *x, int K, int8_t *q) {
    float32x4_t vmax = vdupq_n_f32(0.0f);
    int k = 0;
    for (; k + 3 < K; k += 4)
        vmax = vmaxq_f32(vmax, vabsq_f32(vld1q_f32(x + k)));
    float mx = vmaxvq_f32(vmax);
    for (; k < K; ++k) {
        float a = x[k] < 0.0f ? -x[k] : x[k];
        if (a > mx) mx = a;
    }
    if (mx <= 1e-8f) {
        memset(q, 0, (size_t)K);
        return 0.0f;
    }
    const float inv_s = 127.0f / mx;
    const float32x4_t vinv = vdupq_n_f32(inv_s);
    k = 0;
    for (; k + 15 < K; k += 16) {
        int32x4_t i0 = vcvtnq_s32_f32(vmulq_f32(vld1q_f32(x + k +  0), vinv));
        int32x4_t i1 = vcvtnq_s32_f32(vmulq_f32(vld1q_f32(x + k +  4), vinv));
        int32x4_t i2 = vcvtnq_s32_f32(vmulq_f32(vld1q_f32(x + k +  8), vinv));
        int32x4_t i3 = vcvtnq_s32_f32(vmulq_f32(vld1q_f32(x + k + 12), vinv));
        int16x8_t s01 = vcombine_s16(vqmovn_s32(i0), vqmovn_s32(i1));
        int16x8_t s23 = vcombine_s16(vqmovn_s32(i2), vqmovn_s32(i3));
        vst1q_s8(q + k, vcombine_s8(vqmovn_s16(s01), vqmovn_s16(s23)));
    }
    for (; k < K; ++k) {
        int iv = (int)lrintf(x[k] * inv_s);
        if (iv > 127) iv = 127; else if (iv < -127) iv = -127;
        q[k] = (int8_t)iv;
    }
    return mx * (1.0f / 127.0f);
}
#endif /* PICOCNN_USE_NEON_SDOT */

/* Single input vector x[K] x W[cout][K] -> y[cout] (+ optional res + act). */
static inline void picocnn_vecmat_i8(
    const float *x, const float *res, int K, int cout,
    const PicoCnnLayerRef *L, int act, float *y)
{
    const float *scale = L->scale;
    const float *bias  = L->bias;
#if defined(PICOCNN_USE_NEON_SDOT)
    if (K >= 64 && K <= PICOCNN_SDOT_MAX_K) {
        int8_t qx[PICOCNN_SDOT_MAX_K];
        const float sx = picocnn_quant_row_s8_neon(x, K, qx);
        int o = 0;
        for (; o + 3 < cout; o += 4) {
            const int8_t *w0 = L->w + (size_t)(o + 0) * (size_t)K;
            const int8_t *w1 = L->w + (size_t)(o + 1) * (size_t)K;
            const int8_t *w2 = L->w + (size_t)(o + 2) * (size_t)K;
            const int8_t *w3 = L->w + (size_t)(o + 3) * (size_t)K;
            int32x4_t a0 = vdupq_n_s32(0), a1 = vdupq_n_s32(0);
            int32x4_t a2 = vdupq_n_s32(0), a3 = vdupq_n_s32(0);
            int k = 0;
            for (; k + 15 < K; k += 16) {
                int8x16_t vx = vld1q_s8(qx + k);
                a0 = vdotq_s32(a0, vx, vld1q_s8(w0 + k));
                a1 = vdotq_s32(a1, vx, vld1q_s8(w1 + k));
                a2 = vdotq_s32(a2, vx, vld1q_s8(w2 + k));
                a3 = vdotq_s32(a3, vx, vld1q_s8(w3 + k));
            }
            int32_t s0 = vaddvq_s32(a0), s1 = vaddvq_s32(a1);
            int32_t s2 = vaddvq_s32(a2), s3 = vaddvq_s32(a3);
            for (; k < K; ++k) {
                int32_t xv = qx[k];
                s0 += xv * w0[k]; s1 += xv * w1[k]; s2 += xv * w2[k]; s3 += xv * w3[k];
            }
            float v0 = (float)s0 * (sx * scale[o + 0]) + bias[o + 0];
            float v1 = (float)s1 * (sx * scale[o + 1]) + bias[o + 1];
            float v2 = (float)s2 * (sx * scale[o + 2]) + bias[o + 2];
            float v3 = (float)s3 * (sx * scale[o + 3]) + bias[o + 3];
            if (res) { v0 += res[o+0]; v1 += res[o+1]; v2 += res[o+2]; v3 += res[o+3]; }
            y[o + 0] = picocnn_act(v0, act); y[o + 1] = picocnn_act(v1, act);
            y[o + 2] = picocnn_act(v2, act); y[o + 3] = picocnn_act(v3, act);
        }
        for (; o < cout; ++o) {
            const int8_t *w = L->w + (size_t)o * (size_t)K;
            int32x4_t a0 = vdupq_n_s32(0);
            int k = 0;
            for (; k + 15 < K; k += 16) a0 = vdotq_s32(a0, vld1q_s8(qx + k), vld1q_s8(w + k));
            int32_t s0 = vaddvq_s32(a0);
            for (; k < K; ++k) s0 += (int32_t)qx[k] * (int32_t)w[k];
            float v = (float)s0 * (sx * scale[o]) + bias[o];
            if (res) v += res[o];
            y[o] = picocnn_act(v, act);
        }
        return;
    }
#endif
    int o = 0;
    for (; o + 3 < cout; o += 4) {
        const int8_t *w0 = L->w + (size_t)(o + 0) * (size_t)K;
        const int8_t *w1 = L->w + (size_t)(o + 1) * (size_t)K;
        const int8_t *w2 = L->w + (size_t)(o + 2) * (size_t)K;
        const int8_t *w3 = L->w + (size_t)(o + 3) * (size_t)K;
        float32x4_t a0 = vdupq_n_f32(0.0f), a1 = vdupq_n_f32(0.0f);
        float32x4_t a2 = vdupq_n_f32(0.0f), a3 = vdupq_n_f32(0.0f);
        int k = 0;
        for (; k + 7 < K; k += 8) {
            float32x4_t xlo = vld1q_f32(x + k);
            float32x4_t xhi = vld1q_f32(x + k + 4);
            int16x8_t q0 = vmovl_s8(vld1_s8(w0 + k));
            int16x8_t q1 = vmovl_s8(vld1_s8(w1 + k));
            int16x8_t q2 = vmovl_s8(vld1_s8(w2 + k));
            int16x8_t q3 = vmovl_s8(vld1_s8(w3 + k));
            a0 = vfmaq_f32(a0, xlo, vcvtq_f32_s32(vmovl_s16(vget_low_s16(q0))));
            a1 = vfmaq_f32(a1, xlo, vcvtq_f32_s32(vmovl_s16(vget_low_s16(q1))));
            a2 = vfmaq_f32(a2, xlo, vcvtq_f32_s32(vmovl_s16(vget_low_s16(q2))));
            a3 = vfmaq_f32(a3, xlo, vcvtq_f32_s32(vmovl_s16(vget_low_s16(q3))));
            a0 = vfmaq_f32(a0, xhi, vcvtq_f32_s32(vmovl_s16(vget_high_s16(q0))));
            a1 = vfmaq_f32(a1, xhi, vcvtq_f32_s32(vmovl_s16(vget_high_s16(q1))));
            a2 = vfmaq_f32(a2, xhi, vcvtq_f32_s32(vmovl_s16(vget_high_s16(q2))));
            a3 = vfmaq_f32(a3, xhi, vcvtq_f32_s32(vmovl_s16(vget_high_s16(q3))));
        }
        float s0 = picocnn_neon_hsum(a0), s1 = picocnn_neon_hsum(a1);
        float s2 = picocnn_neon_hsum(a2), s3 = picocnn_neon_hsum(a3);
        for (; k < K; ++k) {
            float xv = x[k];
            s0 += xv * (float)w0[k]; s1 += xv * (float)w1[k];
            s2 += xv * (float)w2[k]; s3 += xv * (float)w3[k];
        }
        float v0 = s0 * scale[o + 0] + bias[o + 0];
        float v1 = s1 * scale[o + 1] + bias[o + 1];
        float v2 = s2 * scale[o + 2] + bias[o + 2];
        float v3 = s3 * scale[o + 3] + bias[o + 3];
        if (res) { v0 += res[o+0]; v1 += res[o+1]; v2 += res[o+2]; v3 += res[o+3]; }
        y[o + 0] = picocnn_act(v0, act); y[o + 1] = picocnn_act(v1, act);
        y[o + 2] = picocnn_act(v2, act); y[o + 3] = picocnn_act(v3, act);
    }
    for (; o < cout; ++o) {
        const int8_t *w = L->w + (size_t)o * (size_t)K;
        float32x4_t a0 = vdupq_n_f32(0.0f);
        int k = 0;
        for (; k + 7 < K; k += 8) {
            int16x8_t q = vmovl_s8(vld1_s8(w + k));
            a0 = vfmaq_f32(a0, vld1q_f32(x + k),     vcvtq_f32_s32(vmovl_s16(vget_low_s16(q))));
            a0 = vfmaq_f32(a0, vld1q_f32(x + k + 4), vcvtq_f32_s32(vmovl_s16(vget_high_s16(q))));
        }
        float s0 = picocnn_neon_hsum(a0);
        for (; k < K; ++k) s0 += x[k] * (float)w[k];
        float v = s0 * scale[o] + bias[o];
        if (res) v += res[o];
        y[o] = picocnn_act(v, act);
    }
}

/* 4 spatial tokens x 4 output channels register-tiled GEMM (amortizes int8->fp32 4x). */
static inline void picocnn_gemm4_i8(
    const float *x0, const float *x1, const float *x2, const float *x3,
    const float *r0, const float *r1, const float *r2, const float *r3,
    int K, int cout, const PicoCnnLayerRef *L, int act,
    float *y0, float *y1, float *y2, float *y3)
{
    const float *scale = L->scale;
    const float *bias  = L->bias;
#if defined(PICOCNN_USE_NEON_SDOT)
    if (K >= 64 && K <= PICOCNN_SDOT_MAX_K) {
        int8_t qx0[PICOCNN_SDOT_MAX_K], qx1[PICOCNN_SDOT_MAX_K];
        int8_t qx2[PICOCNN_SDOT_MAX_K], qx3[PICOCNN_SDOT_MAX_K];
        const float sx0 = picocnn_quant_row_s8_neon(x0, K, qx0);
        const float sx1 = picocnn_quant_row_s8_neon(x1, K, qx1);
        const float sx2 = picocnn_quant_row_s8_neon(x2, K, qx2);
        const float sx3 = picocnn_quant_row_s8_neon(x3, K, qx3);
        int o = 0;
        for (; o + 3 < cout; o += 4) {
            const int8_t *w0 = L->w + (size_t)(o + 0) * (size_t)K;
            const int8_t *w1 = L->w + (size_t)(o + 1) * (size_t)K;
            const int8_t *w2 = L->w + (size_t)(o + 2) * (size_t)K;
            const int8_t *w3 = L->w + (size_t)(o + 3) * (size_t)K;
            int32x4_t a00 = vdupq_n_s32(0), a01 = vdupq_n_s32(0), a02 = vdupq_n_s32(0), a03 = vdupq_n_s32(0);
            int32x4_t a10 = vdupq_n_s32(0), a11 = vdupq_n_s32(0), a12 = vdupq_n_s32(0), a13 = vdupq_n_s32(0);
            int32x4_t a20 = vdupq_n_s32(0), a21 = vdupq_n_s32(0), a22 = vdupq_n_s32(0), a23 = vdupq_n_s32(0);
            int32x4_t a30 = vdupq_n_s32(0), a31 = vdupq_n_s32(0), a32 = vdupq_n_s32(0), a33 = vdupq_n_s32(0);
            int k = 0;
            for (; k + 15 < K; k += 16) {
                int8x16_t vx0 = vld1q_s8(qx0 + k), vx1 = vld1q_s8(qx1 + k);
                int8x16_t vx2 = vld1q_s8(qx2 + k), vx3 = vld1q_s8(qx3 + k);
                int8x16_t vw0 = vld1q_s8(w0 + k),  vw1 = vld1q_s8(w1 + k);
                int8x16_t vw2 = vld1q_s8(w2 + k),  vw3 = vld1q_s8(w3 + k);
                a00 = vdotq_s32(a00, vx0, vw0); a01 = vdotq_s32(a01, vx0, vw1);
                a02 = vdotq_s32(a02, vx0, vw2); a03 = vdotq_s32(a03, vx0, vw3);
                a10 = vdotq_s32(a10, vx1, vw0); a11 = vdotq_s32(a11, vx1, vw1);
                a12 = vdotq_s32(a12, vx1, vw2); a13 = vdotq_s32(a13, vx1, vw3);
                a20 = vdotq_s32(a20, vx2, vw0); a21 = vdotq_s32(a21, vx2, vw1);
                a22 = vdotq_s32(a22, vx2, vw2); a23 = vdotq_s32(a23, vx2, vw3);
                a30 = vdotq_s32(a30, vx3, vw0); a31 = vdotq_s32(a31, vx3, vw1);
                a32 = vdotq_s32(a32, vx3, vw2); a33 = vdotq_s32(a33, vx3, vw3);
            }
            int32_t s[4][4] = {
                { vaddvq_s32(a00), vaddvq_s32(a01), vaddvq_s32(a02), vaddvq_s32(a03) },
                { vaddvq_s32(a10), vaddvq_s32(a11), vaddvq_s32(a12), vaddvq_s32(a13) },
                { vaddvq_s32(a20), vaddvq_s32(a21), vaddvq_s32(a22), vaddvq_s32(a23) },
                { vaddvq_s32(a30), vaddvq_s32(a31), vaddvq_s32(a32), vaddvq_s32(a33) }
            };
            for (; k < K; ++k) {
                int32_t wv[4] = { w0[k], w1[k], w2[k], w3[k] };
                for (int j = 0; j < 4; ++j) {
                    s[0][j] += (int32_t)qx0[k] * wv[j]; s[1][j] += (int32_t)qx1[k] * wv[j];
                    s[2][j] += (int32_t)qx2[k] * wv[j]; s[3][j] += (int32_t)qx3[k] * wv[j];
                }
            }
            for (int j = 0; j < 4; ++j) {
                float sc = scale[o + j], bi = bias[o + j];
                float v0 = (float)s[0][j] * (sx0 * sc) + bi;
                float v1 = (float)s[1][j] * (sx1 * sc) + bi;
                float v2 = (float)s[2][j] * (sx2 * sc) + bi;
                float v3 = (float)s[3][j] * (sx3 * sc) + bi;
                if (r0) { v0 += r0[o+j]; v1 += r1[o+j]; v2 += r2[o+j]; v3 += r3[o+j]; }
                y0[o+j] = picocnn_act(v0, act); y1[o+j] = picocnn_act(v1, act);
                y2[o+j] = picocnn_act(v2, act); y3[o+j] = picocnn_act(v3, act);
            }
        }
        for (; o < cout; ++o) {
            const int8_t *w = L->w + (size_t)o * (size_t)K;
            int32x4_t a0 = vdupq_n_s32(0), a1 = vdupq_n_s32(0), a2 = vdupq_n_s32(0), a3 = vdupq_n_s32(0);
            int k = 0;
            for (; k + 15 < K; k += 16) {
                int8x16_t vw = vld1q_s8(w + k);
                a0 = vdotq_s32(a0, vld1q_s8(qx0 + k), vw); a1 = vdotq_s32(a1, vld1q_s8(qx1 + k), vw);
                a2 = vdotq_s32(a2, vld1q_s8(qx2 + k), vw); a3 = vdotq_s32(a3, vld1q_s8(qx3 + k), vw);
            }
            int32_t s0 = vaddvq_s32(a0), s1 = vaddvq_s32(a1), s2 = vaddvq_s32(a2), s3 = vaddvq_s32(a3);
            for (; k < K; ++k) {
                int32_t wv = w[k];
                s0 += (int32_t)qx0[k] * wv; s1 += (int32_t)qx1[k] * wv;
                s2 += (int32_t)qx2[k] * wv; s3 += (int32_t)qx3[k] * wv;
            }
            float sc = scale[o], bi = bias[o];
            float v0 = (float)s0 * (sx0 * sc) + bi, v1 = (float)s1 * (sx1 * sc) + bi;
            float v2 = (float)s2 * (sx2 * sc) + bi, v3 = (float)s3 * (sx3 * sc) + bi;
            if (r0) { v0 += r0[o]; v1 += r1[o]; v2 += r2[o]; v3 += r3[o]; }
            y0[o] = picocnn_act(v0, act); y1[o] = picocnn_act(v1, act);
            y2[o] = picocnn_act(v2, act); y3[o] = picocnn_act(v3, act);
        }
        return;
    }
#endif
    int o = 0;
    for (; o + 3 < cout; o += 4) {
        const int8_t *w0 = L->w + (size_t)(o + 0) * (size_t)K;
        const int8_t *w1 = L->w + (size_t)(o + 1) * (size_t)K;
        const int8_t *w2 = L->w + (size_t)(o + 2) * (size_t)K;
        const int8_t *w3 = L->w + (size_t)(o + 3) * (size_t)K;
        float32x4_t a00 = vdupq_n_f32(0.0f), a01 = vdupq_n_f32(0.0f), a02 = vdupq_n_f32(0.0f), a03 = vdupq_n_f32(0.0f);
        float32x4_t a10 = vdupq_n_f32(0.0f), a11 = vdupq_n_f32(0.0f), a12 = vdupq_n_f32(0.0f), a13 = vdupq_n_f32(0.0f);
        float32x4_t a20 = vdupq_n_f32(0.0f), a21 = vdupq_n_f32(0.0f), a22 = vdupq_n_f32(0.0f), a23 = vdupq_n_f32(0.0f);
        float32x4_t a30 = vdupq_n_f32(0.0f), a31 = vdupq_n_f32(0.0f), a32 = vdupq_n_f32(0.0f), a33 = vdupq_n_f32(0.0f);
        int k = 0;
        for (; k + 7 < K; k += 8) {
            int16x8_t q0 = vmovl_s8(vld1_s8(w0 + k));
            int16x8_t q1 = vmovl_s8(vld1_s8(w1 + k));
            int16x8_t q2 = vmovl_s8(vld1_s8(w2 + k));
            int16x8_t q3 = vmovl_s8(vld1_s8(w3 + k));
            float32x4_t vx0 = vld1q_f32(x0 + k), vx1 = vld1q_f32(x1 + k);
            float32x4_t vx2 = vld1q_f32(x2 + k), vx3 = vld1q_f32(x3 + k);
            float32x4_t wf;
            wf = vcvtq_f32_s32(vmovl_s16(vget_low_s16(q0)));
            a00 = vfmaq_f32(a00, vx0, wf); a10 = vfmaq_f32(a10, vx1, wf);
            a20 = vfmaq_f32(a20, vx2, wf); a30 = vfmaq_f32(a30, vx3, wf);
            wf = vcvtq_f32_s32(vmovl_s16(vget_low_s16(q1)));
            a01 = vfmaq_f32(a01, vx0, wf); a11 = vfmaq_f32(a11, vx1, wf);
            a21 = vfmaq_f32(a21, vx2, wf); a31 = vfmaq_f32(a31, vx3, wf);
            wf = vcvtq_f32_s32(vmovl_s16(vget_low_s16(q2)));
            a02 = vfmaq_f32(a02, vx0, wf); a12 = vfmaq_f32(a12, vx1, wf);
            a22 = vfmaq_f32(a22, vx2, wf); a32 = vfmaq_f32(a32, vx3, wf);
            wf = vcvtq_f32_s32(vmovl_s16(vget_low_s16(q3)));
            a03 = vfmaq_f32(a03, vx0, wf); a13 = vfmaq_f32(a13, vx1, wf);
            a23 = vfmaq_f32(a23, vx2, wf); a33 = vfmaq_f32(a33, vx3, wf);

            vx0 = vld1q_f32(x0 + k + 4); vx1 = vld1q_f32(x1 + k + 4);
            vx2 = vld1q_f32(x2 + k + 4); vx3 = vld1q_f32(x3 + k + 4);
            wf = vcvtq_f32_s32(vmovl_s16(vget_high_s16(q0)));
            a00 = vfmaq_f32(a00, vx0, wf); a10 = vfmaq_f32(a10, vx1, wf);
            a20 = vfmaq_f32(a20, vx2, wf); a30 = vfmaq_f32(a30, vx3, wf);
            wf = vcvtq_f32_s32(vmovl_s16(vget_high_s16(q1)));
            a01 = vfmaq_f32(a01, vx0, wf); a11 = vfmaq_f32(a11, vx1, wf);
            a21 = vfmaq_f32(a21, vx2, wf); a31 = vfmaq_f32(a31, vx3, wf);
            wf = vcvtq_f32_s32(vmovl_s16(vget_high_s16(q2)));
            a02 = vfmaq_f32(a02, vx0, wf); a12 = vfmaq_f32(a12, vx1, wf);
            a22 = vfmaq_f32(a22, vx2, wf); a32 = vfmaq_f32(a32, vx3, wf);
            wf = vcvtq_f32_s32(vmovl_s16(vget_high_s16(q3)));
            a03 = vfmaq_f32(a03, vx0, wf); a13 = vfmaq_f32(a13, vx1, wf);
            a23 = vfmaq_f32(a23, vx2, wf); a33 = vfmaq_f32(a33, vx3, wf);
        }
        float s[4][4] = {
            { picocnn_neon_hsum(a00), picocnn_neon_hsum(a01), picocnn_neon_hsum(a02), picocnn_neon_hsum(a03) },
            { picocnn_neon_hsum(a10), picocnn_neon_hsum(a11), picocnn_neon_hsum(a12), picocnn_neon_hsum(a13) },
            { picocnn_neon_hsum(a20), picocnn_neon_hsum(a21), picocnn_neon_hsum(a22), picocnn_neon_hsum(a23) },
            { picocnn_neon_hsum(a30), picocnn_neon_hsum(a31), picocnn_neon_hsum(a32), picocnn_neon_hsum(a33) }
        };
        for (; k < K; ++k) {
            float wv[4] = { (float)w0[k], (float)w1[k], (float)w2[k], (float)w3[k] };
            for (int j = 0; j < 4; ++j) {
                s[0][j] += x0[k] * wv[j]; s[1][j] += x1[k] * wv[j];
                s[2][j] += x2[k] * wv[j]; s[3][j] += x3[k] * wv[j];
            }
        }
        for (int j = 0; j < 4; ++j) {
            float sc = scale[o + j], bi = bias[o + j];
            float v0 = s[0][j] * sc + bi, v1 = s[1][j] * sc + bi;
            float v2 = s[2][j] * sc + bi, v3 = s[3][j] * sc + bi;
            if (r0) { v0 += r0[o+j]; v1 += r1[o+j]; v2 += r2[o+j]; v3 += r3[o+j]; }
            y0[o+j] = picocnn_act(v0, act); y1[o+j] = picocnn_act(v1, act);
            y2[o+j] = picocnn_act(v2, act); y3[o+j] = picocnn_act(v3, act);
        }
    }
    for (; o < cout; ++o) {
        const int8_t *w = L->w + (size_t)o * (size_t)K;
        float32x4_t a0 = vdupq_n_f32(0.0f), a1 = vdupq_n_f32(0.0f), a2 = vdupq_n_f32(0.0f), a3 = vdupq_n_f32(0.0f);
        int k = 0;
        for (; k + 7 < K; k += 8) {
            int16x8_t q = vmovl_s8(vld1_s8(w + k));
            float32x4_t wlo = vcvtq_f32_s32(vmovl_s16(vget_low_s16(q)));
            float32x4_t whi = vcvtq_f32_s32(vmovl_s16(vget_high_s16(q)));
            a0 = vfmaq_f32(a0, vld1q_f32(x0 + k), wlo); a1 = vfmaq_f32(a1, vld1q_f32(x1 + k), wlo);
            a2 = vfmaq_f32(a2, vld1q_f32(x2 + k), wlo); a3 = vfmaq_f32(a3, vld1q_f32(x3 + k), wlo);
            a0 = vfmaq_f32(a0, vld1q_f32(x0 + k + 4), whi); a1 = vfmaq_f32(a1, vld1q_f32(x1 + k + 4), whi);
            a2 = vfmaq_f32(a2, vld1q_f32(x2 + k + 4), whi); a3 = vfmaq_f32(a3, vld1q_f32(x3 + k + 4), whi);
        }
        float s0 = picocnn_neon_hsum(a0), s1 = picocnn_neon_hsum(a1);
        float s2 = picocnn_neon_hsum(a2), s3 = picocnn_neon_hsum(a3);
        for (; k < K; ++k) {
            float wv = (float)w[k];
            s0 += x0[k] * wv; s1 += x1[k] * wv; s2 += x2[k] * wv; s3 += x3[k] * wv;
        }
        float sc = scale[o], bi = bias[o];
        float v0 = s0 * sc + bi, v1 = s1 * sc + bi, v2 = s2 * sc + bi, v3 = s3 * sc + bi;
        if (r0) { v0 += r0[o]; v1 += r1[o]; v2 += r2[o]; v3 += r3[o]; }
        y0[o] = picocnn_act(v0, act); y1[o] = picocnn_act(v1, act);
        y2[o] = picocnn_act(v2, act); y3[o] = picocnn_act(v3, act);
    }
}

#elif defined(PICOCNN_USE_AVX2)
static inline float picocnn_avx2_hsum(__m256 v) {
    __m128 lo = _mm256_castps256_ps128(v);
    __m128 hi = _mm256_extractf128_ps(v, 1);
    __m128 s = _mm_add_ps(lo, hi);
    __m128 shuf = _mm_movehdup_ps(s);
    s = _mm_add_ps(s, shuf);
    shuf = _mm_movehl_ps(shuf, s);
    s = _mm_add_ss(s, shuf);
    return _mm_cvtss_f32(s);
}

static inline void picocnn_vecmat_i8(
    const float *x, const float *res, int K, int cout,
    const PicoCnnLayerRef *L, int act, float *y)
{
    const float *scale = L->scale;
    const float *bias  = L->bias;
    int o = 0;
    for (; o + 3 < cout; o += 4) {
        const int8_t *w0 = L->w + (size_t)(o + 0) * (size_t)K;
        const int8_t *w1 = L->w + (size_t)(o + 1) * (size_t)K;
        const int8_t *w2 = L->w + (size_t)(o + 2) * (size_t)K;
        const int8_t *w3 = L->w + (size_t)(o + 3) * (size_t)K;
        __m256 a0 = _mm256_setzero_ps(), a1 = _mm256_setzero_ps();
        __m256 a2 = _mm256_setzero_ps(), a3 = _mm256_setzero_ps();
        int k = 0;
        for (; k + 7 < K; k += 8) {
            __m256 vx = _mm256_loadu_ps(x + k);
            a0 = _mm256_fmadd_ps(vx, _mm256_cvtepi32_ps(_mm256_cvtepi8_epi32(_mm_loadl_epi64((const __m128i *)(w0 + k)))), a0);
            a1 = _mm256_fmadd_ps(vx, _mm256_cvtepi32_ps(_mm256_cvtepi8_epi32(_mm_loadl_epi64((const __m128i *)(w1 + k)))), a1);
            a2 = _mm256_fmadd_ps(vx, _mm256_cvtepi32_ps(_mm256_cvtepi8_epi32(_mm_loadl_epi64((const __m128i *)(w2 + k)))), a2);
            a3 = _mm256_fmadd_ps(vx, _mm256_cvtepi32_ps(_mm256_cvtepi8_epi32(_mm_loadl_epi64((const __m128i *)(w3 + k)))), a3);
        }
        float s0 = picocnn_avx2_hsum(a0), s1 = picocnn_avx2_hsum(a1);
        float s2 = picocnn_avx2_hsum(a2), s3 = picocnn_avx2_hsum(a3);
        for (; k < K; ++k) {
            float xv = x[k];
            s0 += xv * (float)w0[k]; s1 += xv * (float)w1[k];
            s2 += xv * (float)w2[k]; s3 += xv * (float)w3[k];
        }
        float v0 = s0 * scale[o+0] + bias[o+0], v1 = s1 * scale[o+1] + bias[o+1];
        float v2 = s2 * scale[o+2] + bias[o+2], v3 = s3 * scale[o+3] + bias[o+3];
        if (res) { v0 += res[o+0]; v1 += res[o+1]; v2 += res[o+2]; v3 += res[o+3]; }
        y[o+0] = picocnn_act(v0, act); y[o+1] = picocnn_act(v1, act);
        y[o+2] = picocnn_act(v2, act); y[o+3] = picocnn_act(v3, act);
    }
    for (; o < cout; ++o) {
        const int8_t *w = L->w + (size_t)o * (size_t)K;
        __m256 a0 = _mm256_setzero_ps();
        int k = 0;
        for (; k + 7 < K; k += 8) {
            a0 = _mm256_fmadd_ps(_mm256_loadu_ps(x + k),
                _mm256_cvtepi32_ps(_mm256_cvtepi8_epi32(_mm_loadl_epi64((const __m128i *)(w + k)))), a0);
        }
        float s0 = picocnn_avx2_hsum(a0);
        for (; k < K; ++k) s0 += x[k] * (float)w[k];
        float v = s0 * scale[o] + bias[o];
        if (res) v += res[o];
        y[o] = picocnn_act(v, act);
    }
}

static inline void picocnn_gemm2_i8(
    const float *x0, const float *x1, const float *r0, const float *r1,
    int K, int cout, const PicoCnnLayerRef *L, int act, float *y0, float *y1)
{
    const float *scale = L->scale;
    const float *bias  = L->bias;
    int o = 0;
    for (; o + 3 < cout; o += 4) {
        const int8_t *w0 = L->w + (size_t)(o + 0) * (size_t)K;
        const int8_t *w1 = L->w + (size_t)(o + 1) * (size_t)K;
        const int8_t *w2 = L->w + (size_t)(o + 2) * (size_t)K;
        const int8_t *w3 = L->w + (size_t)(o + 3) * (size_t)K;
        __m256 a00 = _mm256_setzero_ps(), a01 = _mm256_setzero_ps(), a02 = _mm256_setzero_ps(), a03 = _mm256_setzero_ps();
        __m256 a10 = _mm256_setzero_ps(), a11 = _mm256_setzero_ps(), a12 = _mm256_setzero_ps(), a13 = _mm256_setzero_ps();
        int k = 0;
        for (; k + 7 < K; k += 8) {
            __m256 vx0 = _mm256_loadu_ps(x0 + k), vx1 = _mm256_loadu_ps(x1 + k);
            __m256 wf;
            wf = _mm256_cvtepi32_ps(_mm256_cvtepi8_epi32(_mm_loadl_epi64((const __m128i *)(w0 + k))));
            a00 = _mm256_fmadd_ps(vx0, wf, a00); a10 = _mm256_fmadd_ps(vx1, wf, a10);
            wf = _mm256_cvtepi32_ps(_mm256_cvtepi8_epi32(_mm_loadl_epi64((const __m128i *)(w1 + k))));
            a01 = _mm256_fmadd_ps(vx0, wf, a01); a11 = _mm256_fmadd_ps(vx1, wf, a11);
            wf = _mm256_cvtepi32_ps(_mm256_cvtepi8_epi32(_mm_loadl_epi64((const __m128i *)(w2 + k))));
            a02 = _mm256_fmadd_ps(vx0, wf, a02); a12 = _mm256_fmadd_ps(vx1, wf, a12);
            wf = _mm256_cvtepi32_ps(_mm256_cvtepi8_epi32(_mm_loadl_epi64((const __m128i *)(w3 + k))));
            a03 = _mm256_fmadd_ps(vx0, wf, a03); a13 = _mm256_fmadd_ps(vx1, wf, a13);
        }
        float s0[4] = { picocnn_avx2_hsum(a00), picocnn_avx2_hsum(a01), picocnn_avx2_hsum(a02), picocnn_avx2_hsum(a03) };
        float s1[4] = { picocnn_avx2_hsum(a10), picocnn_avx2_hsum(a11), picocnn_avx2_hsum(a12), picocnn_avx2_hsum(a13) };
        for (; k < K; ++k) {
            float wv[4] = { (float)w0[k], (float)w1[k], (float)w2[k], (float)w3[k] };
            for (int j = 0; j < 4; ++j) { s0[j] += x0[k] * wv[j]; s1[j] += x1[k] * wv[j]; }
        }
        for (int j = 0; j < 4; ++j) {
            float v0 = s0[j] * scale[o+j] + bias[o+j], v1 = s1[j] * scale[o+j] + bias[o+j];
            if (r0) { v0 += r0[o+j]; v1 += r1[o+j]; }
            y0[o+j] = picocnn_act(v0, act); y1[o+j] = picocnn_act(v1, act);
        }
    }
    for (; o < cout; ++o) {
        const int8_t *w = L->w + (size_t)o * (size_t)K;
        __m256 a0 = _mm256_setzero_ps(), a1 = _mm256_setzero_ps();
        int k = 0;
        for (; k + 7 < K; k += 8) {
            __m256 wf = _mm256_cvtepi32_ps(_mm256_cvtepi8_epi32(_mm_loadl_epi64((const __m128i *)(w + k))));
            a0 = _mm256_fmadd_ps(_mm256_loadu_ps(x0 + k), wf, a0);
            a1 = _mm256_fmadd_ps(_mm256_loadu_ps(x1 + k), wf, a1);
        }
        float s0 = picocnn_avx2_hsum(a0), s1 = picocnn_avx2_hsum(a1);
        for (; k < K; ++k) { float wv = (float)w[k]; s0 += x0[k] * wv; s1 += x1[k] * wv; }
        float v0 = s0 * scale[o] + bias[o], v1 = s1 * scale[o] + bias[o];
        if (r0) { v0 += r0[o]; v1 += r1[o]; }
        y0[o] = picocnn_act(v0, act); y1[o] = picocnn_act(v1, act);
    }
}

static inline void picocnn_gemm4_i8(
    const float *x0, const float *x1, const float *x2, const float *x3,
    const float *r0, const float *r1, const float *r2, const float *r3,
    int K, int cout, const PicoCnnLayerRef *L, int act,
    float *y0, float *y1, float *y2, float *y3)
{
    picocnn_gemm2_i8(x0, x1, r0, r1, K, cout, L, act, y0, y1);
    picocnn_gemm2_i8(x2, x3, r2, r3, K, cout, L, act, y2, y3);
}

#elif defined(PICOCNN_USE_WASM_SIMD)

static inline float picocnn_wasm_hsum(v128_t v) {
    v128_t hi = wasm_i32x4_shuffle(v, v, 2, 3, 2, 3);
    v128_t s = wasm_f32x4_add(v, hi);
    return wasm_f32x4_extract_lane(s, 0) + wasm_f32x4_extract_lane(s, 1);
}

static inline void picocnn_vecmat_i8(
    const float *x, const float *res, int K, int cout,
    const PicoCnnLayerRef *L, int act, float *y)
{
    const float *scale = L->scale;
    const float *bias  = L->bias;
    int o = 0;
    for (; o + 3 < cout; o += 4) {
        const int8_t *w0 = L->w + (size_t)(o + 0) * (size_t)K;
        const int8_t *w1 = L->w + (size_t)(o + 1) * (size_t)K;
        const int8_t *w2 = L->w + (size_t)(o + 2) * (size_t)K;
        const int8_t *w3 = L->w + (size_t)(o + 3) * (size_t)K;
        v128_t a0 = wasm_f32x4_splat(0.0f), a1 = wasm_f32x4_splat(0.0f);
        v128_t a2 = wasm_f32x4_splat(0.0f), a3 = wasm_f32x4_splat(0.0f);
        int k = 0;
        for (; k + 7 < K; k += 8) {
            v128_t xlo = wasm_v128_load(x + k), xhi = wasm_v128_load(x + k + 4);
            v128_t q0 = wasm_i16x8_load8x8(w0 + k), q1 = wasm_i16x8_load8x8(w1 + k);
            v128_t q2 = wasm_i16x8_load8x8(w2 + k), q3 = wasm_i16x8_load8x8(w3 + k);
            a0 = wasm_f32x4_add(a0, wasm_f32x4_mul(xlo, wasm_f32x4_convert_i32x4(wasm_i32x4_extend_low_i16x8(q0))));
            a1 = wasm_f32x4_add(a1, wasm_f32x4_mul(xlo, wasm_f32x4_convert_i32x4(wasm_i32x4_extend_low_i16x8(q1))));
            a2 = wasm_f32x4_add(a2, wasm_f32x4_mul(xlo, wasm_f32x4_convert_i32x4(wasm_i32x4_extend_low_i16x8(q2))));
            a3 = wasm_f32x4_add(a3, wasm_f32x4_mul(xlo, wasm_f32x4_convert_i32x4(wasm_i32x4_extend_low_i16x8(q3))));
            a0 = wasm_f32x4_add(a0, wasm_f32x4_mul(xhi, wasm_f32x4_convert_i32x4(wasm_i32x4_extend_high_i16x8(q0))));
            a1 = wasm_f32x4_add(a1, wasm_f32x4_mul(xhi, wasm_f32x4_convert_i32x4(wasm_i32x4_extend_high_i16x8(q1))));
            a2 = wasm_f32x4_add(a2, wasm_f32x4_mul(xhi, wasm_f32x4_convert_i32x4(wasm_i32x4_extend_high_i16x8(q2))));
            a3 = wasm_f32x4_add(a3, wasm_f32x4_mul(xhi, wasm_f32x4_convert_i32x4(wasm_i32x4_extend_high_i16x8(q3))));
        }
        float s0 = picocnn_wasm_hsum(a0), s1 = picocnn_wasm_hsum(a1);
        float s2 = picocnn_wasm_hsum(a2), s3 = picocnn_wasm_hsum(a3);
        for (; k < K; ++k) {
            float xv = x[k];
            s0 += xv * (float)w0[k]; s1 += xv * (float)w1[k];
            s2 += xv * (float)w2[k]; s3 += xv * (float)w3[k];
        }
        float v0 = s0 * scale[o+0] + bias[o+0], v1 = s1 * scale[o+1] + bias[o+1];
        float v2 = s2 * scale[o+2] + bias[o+2], v3 = s3 * scale[o+3] + bias[o+3];
        if (res) { v0 += res[o+0]; v1 += res[o+1]; v2 += res[o+2]; v3 += res[o+3]; }
        y[o+0] = picocnn_act(v0, act); y[o+1] = picocnn_act(v1, act);
        y[o+2] = picocnn_act(v2, act); y[o+3] = picocnn_act(v3, act);
    }
    for (; o < cout; ++o) {
        const int8_t *w = L->w + (size_t)o * (size_t)K;
        v128_t a0 = wasm_f32x4_splat(0.0f);
        int k = 0;
        for (; k + 7 < K; k += 8) {
            v128_t q = wasm_i16x8_load8x8(w + k);
            a0 = wasm_f32x4_add(a0, wasm_f32x4_mul(wasm_v128_load(x + k),     wasm_f32x4_convert_i32x4(wasm_i32x4_extend_low_i16x8(q))));
            a0 = wasm_f32x4_add(a0, wasm_f32x4_mul(wasm_v128_load(x + k + 4), wasm_f32x4_convert_i32x4(wasm_i32x4_extend_high_i16x8(q))));
        }
        float s0 = picocnn_wasm_hsum(a0);
        for (; k < K; ++k) s0 += x[k] * (float)w[k];
        float v = s0 * scale[o] + bias[o];
        if (res) v += res[o];
        y[o] = picocnn_act(v, act);
    }
}

static inline void picocnn_gemm4_i8(
    const float *x0, const float *x1, const float *x2, const float *x3,
    const float *r0, const float *r1, const float *r2, const float *r3,
    int K, int cout, const PicoCnnLayerRef *L, int act,
    float *y0, float *y1, float *y2, float *y3)
{
    const float *scale = L->scale;
    const float *bias  = L->bias;
    int o = 0;
    for (; o + 3 < cout; o += 4) {
        const int8_t *w0 = L->w + (size_t)(o + 0) * (size_t)K;
        const int8_t *w1 = L->w + (size_t)(o + 1) * (size_t)K;
        const int8_t *w2 = L->w + (size_t)(o + 2) * (size_t)K;
        const int8_t *w3 = L->w + (size_t)(o + 3) * (size_t)K;
        v128_t a00 = wasm_f32x4_splat(0.0f), a01 = wasm_f32x4_splat(0.0f), a02 = wasm_f32x4_splat(0.0f), a03 = wasm_f32x4_splat(0.0f);
        v128_t a10 = wasm_f32x4_splat(0.0f), a11 = wasm_f32x4_splat(0.0f), a12 = wasm_f32x4_splat(0.0f), a13 = wasm_f32x4_splat(0.0f);
        v128_t a20 = wasm_f32x4_splat(0.0f), a21 = wasm_f32x4_splat(0.0f), a22 = wasm_f32x4_splat(0.0f), a23 = wasm_f32x4_splat(0.0f);
        v128_t a30 = wasm_f32x4_splat(0.0f), a31 = wasm_f32x4_splat(0.0f), a32 = wasm_f32x4_splat(0.0f), a33 = wasm_f32x4_splat(0.0f);
        int k = 0;
        for (; k + 7 < K; k += 8) {
            v128_t q0 = wasm_i16x8_load8x8(w0 + k), q1 = wasm_i16x8_load8x8(w1 + k);
            v128_t q2 = wasm_i16x8_load8x8(w2 + k), q3 = wasm_i16x8_load8x8(w3 + k);
            v128_t vx0 = wasm_v128_load(x0 + k), vx1 = wasm_v128_load(x1 + k);
            v128_t vx2 = wasm_v128_load(x2 + k), vx3 = wasm_v128_load(x3 + k);
            v128_t wf;
            wf = wasm_f32x4_convert_i32x4(wasm_i32x4_extend_low_i16x8(q0));
            a00 = wasm_f32x4_add(a00, wasm_f32x4_mul(vx0, wf)); a10 = wasm_f32x4_add(a10, wasm_f32x4_mul(vx1, wf));
            a20 = wasm_f32x4_add(a20, wasm_f32x4_mul(vx2, wf)); a30 = wasm_f32x4_add(a30, wasm_f32x4_mul(vx3, wf));
            wf = wasm_f32x4_convert_i32x4(wasm_i32x4_extend_low_i16x8(q1));
            a01 = wasm_f32x4_add(a01, wasm_f32x4_mul(vx0, wf)); a11 = wasm_f32x4_add(a11, wasm_f32x4_mul(vx1, wf));
            a21 = wasm_f32x4_add(a21, wasm_f32x4_mul(vx2, wf)); a31 = wasm_f32x4_add(a31, wasm_f32x4_mul(vx3, wf));
            wf = wasm_f32x4_convert_i32x4(wasm_i32x4_extend_low_i16x8(q2));
            a02 = wasm_f32x4_add(a02, wasm_f32x4_mul(vx0, wf)); a12 = wasm_f32x4_add(a12, wasm_f32x4_mul(vx1, wf));
            a22 = wasm_f32x4_add(a22, wasm_f32x4_mul(vx2, wf)); a32 = wasm_f32x4_add(a32, wasm_f32x4_mul(vx3, wf));
            wf = wasm_f32x4_convert_i32x4(wasm_i32x4_extend_low_i16x8(q3));
            a03 = wasm_f32x4_add(a03, wasm_f32x4_mul(vx0, wf)); a13 = wasm_f32x4_add(a13, wasm_f32x4_mul(vx1, wf));
            a23 = wasm_f32x4_add(a23, wasm_f32x4_mul(vx2, wf)); a33 = wasm_f32x4_add(a33, wasm_f32x4_mul(vx3, wf));

            vx0 = wasm_v128_load(x0 + k + 4); vx1 = wasm_v128_load(x1 + k + 4);
            vx2 = wasm_v128_load(x2 + k + 4); vx3 = wasm_v128_load(x3 + k + 4);
            wf = wasm_f32x4_convert_i32x4(wasm_i32x4_extend_high_i16x8(q0));
            a00 = wasm_f32x4_add(a00, wasm_f32x4_mul(vx0, wf)); a10 = wasm_f32x4_add(a10, wasm_f32x4_mul(vx1, wf));
            a20 = wasm_f32x4_add(a20, wasm_f32x4_mul(vx2, wf)); a30 = wasm_f32x4_add(a30, wasm_f32x4_mul(vx3, wf));
            wf = wasm_f32x4_convert_i32x4(wasm_i32x4_extend_high_i16x8(q1));
            a01 = wasm_f32x4_add(a01, wasm_f32x4_mul(vx0, wf)); a11 = wasm_f32x4_add(a11, wasm_f32x4_mul(vx1, wf));
            a21 = wasm_f32x4_add(a21, wasm_f32x4_mul(vx2, wf)); a31 = wasm_f32x4_add(a31, wasm_f32x4_mul(vx3, wf));
            wf = wasm_f32x4_convert_i32x4(wasm_i32x4_extend_high_i16x8(q2));
            a02 = wasm_f32x4_add(a02, wasm_f32x4_mul(vx0, wf)); a12 = wasm_f32x4_add(a12, wasm_f32x4_mul(vx1, wf));
            a22 = wasm_f32x4_add(a22, wasm_f32x4_mul(vx2, wf)); a32 = wasm_f32x4_add(a32, wasm_f32x4_mul(vx3, wf));
            wf = wasm_f32x4_convert_i32x4(wasm_i32x4_extend_high_i16x8(q3));
            a03 = wasm_f32x4_add(a03, wasm_f32x4_mul(vx0, wf)); a13 = wasm_f32x4_add(a13, wasm_f32x4_mul(vx1, wf));
            a23 = wasm_f32x4_add(a23, wasm_f32x4_mul(vx2, wf)); a33 = wasm_f32x4_add(a33, wasm_f32x4_mul(vx3, wf));
        }
        float s[4][4] = {
            { picocnn_wasm_hsum(a00), picocnn_wasm_hsum(a01), picocnn_wasm_hsum(a02), picocnn_wasm_hsum(a03) },
            { picocnn_wasm_hsum(a10), picocnn_wasm_hsum(a11), picocnn_wasm_hsum(a12), picocnn_wasm_hsum(a13) },
            { picocnn_wasm_hsum(a20), picocnn_wasm_hsum(a21), picocnn_wasm_hsum(a22), picocnn_wasm_hsum(a23) },
            { picocnn_wasm_hsum(a30), picocnn_wasm_hsum(a31), picocnn_wasm_hsum(a32), picocnn_wasm_hsum(a33) }
        };
        for (; k < K; ++k) {
            float wv[4] = { (float)w0[k], (float)w1[k], (float)w2[k], (float)w3[k] };
            for (int j = 0; j < 4; ++j) {
                s[0][j] += x0[k] * wv[j]; s[1][j] += x1[k] * wv[j];
                s[2][j] += x2[k] * wv[j]; s[3][j] += x3[k] * wv[j];
            }
        }
        for (int j = 0; j < 4; ++j) {
            float sc = scale[o+j], bi = bias[o+j];
            float v0 = s[0][j]*sc + bi, v1 = s[1][j]*sc + bi, v2 = s[2][j]*sc + bi, v3 = s[3][j]*sc + bi;
            if (r0) { v0 += r0[o+j]; v1 += r1[o+j]; v2 += r2[o+j]; v3 += r3[o+j]; }
            y0[o+j] = picocnn_act(v0, act); y1[o+j] = picocnn_act(v1, act);
            y2[o+j] = picocnn_act(v2, act); y3[o+j] = picocnn_act(v3, act);
        }
    }
    for (; o < cout; ++o) {
        const int8_t *w = L->w + (size_t)o * (size_t)K;
        v128_t a0 = wasm_f32x4_splat(0.0f), a1 = wasm_f32x4_splat(0.0f);
        v128_t a2 = wasm_f32x4_splat(0.0f), a3 = wasm_f32x4_splat(0.0f);
        int k = 0;
        for (; k + 7 < K; k += 8) {
            v128_t q = wasm_i16x8_load8x8(w + k);
            v128_t wlo = wasm_f32x4_convert_i32x4(wasm_i32x4_extend_low_i16x8(q));
            v128_t whi = wasm_f32x4_convert_i32x4(wasm_i32x4_extend_high_i16x8(q));
            a0 = wasm_f32x4_add(a0, wasm_f32x4_mul(wasm_v128_load(x0 + k), wlo));
            a1 = wasm_f32x4_add(a1, wasm_f32x4_mul(wasm_v128_load(x1 + k), wlo));
            a2 = wasm_f32x4_add(a2, wasm_f32x4_mul(wasm_v128_load(x2 + k), wlo));
            a3 = wasm_f32x4_add(a3, wasm_f32x4_mul(wasm_v128_load(x3 + k), wlo));
            a0 = wasm_f32x4_add(a0, wasm_f32x4_mul(wasm_v128_load(x0 + k + 4), whi));
            a1 = wasm_f32x4_add(a1, wasm_f32x4_mul(wasm_v128_load(x1 + k + 4), whi));
            a2 = wasm_f32x4_add(a2, wasm_f32x4_mul(wasm_v128_load(x2 + k + 4), whi));
            a3 = wasm_f32x4_add(a3, wasm_f32x4_mul(wasm_v128_load(x3 + k + 4), whi));
        }
        float s0 = picocnn_wasm_hsum(a0), s1 = picocnn_wasm_hsum(a1);
        float s2 = picocnn_wasm_hsum(a2), s3 = picocnn_wasm_hsum(a3);
        for (; k < K; ++k) {
            float wv = (float)w[k];
            s0 += x0[k]*wv; s1 += x1[k]*wv; s2 += x2[k]*wv; s3 += x3[k]*wv;
        }
        float sc = scale[o], bi = bias[o];
        float v0 = s0*sc + bi, v1 = s1*sc + bi, v2 = s2*sc + bi, v3 = s3*sc + bi;
        if (r0) { v0 += r0[o]; v1 += r1[o]; v2 += r2[o]; v3 += r3[o]; }
        y0[o] = picocnn_act(v0, act); y1[o] = picocnn_act(v1, act);
        y2[o] = picocnn_act(v2, act); y3[o] = picocnn_act(v3, act);
    }
}

#else /* Portable Pure-C11 Scalar Fallback */

static inline void picocnn_vecmat_i8(
    const float *x, const float *res, int K, int cout,
    const PicoCnnLayerRef *L, int act, float *y)
{
    const float *scale = L->scale;
    const float *bias  = L->bias;
    for (int o = 0; o < cout; ++o) {
        const int8_t *w = L->w + (size_t)o * (size_t)K;
        float acc = 0.0f;
        for (int k = 0; k < K; ++k) acc += x[k] * (float)w[k];
        float v = acc * scale[o] + bias[o];
        if (res) v += res[o];
        y[o] = picocnn_act(v, act);
    }
}

static inline void picocnn_gemm4_i8(
    const float *x0, const float *x1, const float *x2, const float *x3,
    const float *r0, const float *r1, const float *r2, const float *r3,
    int K, int cout, const PicoCnnLayerRef *L, int act,
    float *y0, float *y1, float *y2, float *y3)
{
    picocnn_vecmat_i8(x0, r0, K, cout, L, act, y0);
    picocnn_vecmat_i8(x1, r1, K, cout, L, act, y1);
    picocnn_vecmat_i8(x2, r2, K, cout, L, act, y2);
    picocnn_vecmat_i8(x3, r3, K, cout, L, act, y3);
}

#endif /* SIMD selection */

/* Stem Conv3x3(1 -> cout, stride=2, pad=1) + act; output in HWC layout. */
static inline void picocnn_stem_conv3x3(
    const float *in, int H, int W,
    const PicoCnnLayerRef *L, int cout, int act,
    float *out)
{
    const int oH = (H + 1) / 2;
    const int oW = (W + 1) / 2;
    for (int oy = 0; oy < oH; ++oy) {
        const int iy0 = oy * 2 - 1;
        for (int ox = 0; ox < oW; ++ox) {
            const int ix0 = ox * 2 - 1;
            float p[9];
            int k = 0;
            for (int ky = 0; ky < 3; ++ky) {
                int iy = iy0 + ky;
                for (int kx = 0; kx < 3; ++kx) {
                    int ix = ix0 + kx;
                    p[k++] = (iy >= 0 && iy < H && ix >= 0 && ix < W) ? in[iy * W + ix] : 0.0f;
                }
            }
            float *dst = out + ((size_t)oy * (size_t)oW + (size_t)ox) * (size_t)cout;
            for (int o = 0; o < cout; ++o) {
                const int8_t *w = L->w + (size_t)o * 9u;
                float acc = p[0] * (float)w[0] + p[1] * (float)w[1] + p[2] * (float)w[2]
                          + p[3] * (float)w[3] + p[4] * (float)w[4] + p[5] * (float)w[5]
                          + p[6] * (float)w[6] + p[7] * (float)w[7] + p[8] * (float)w[8];
                dst[o] = picocnn_act(acc * L->scale[o] + L->bias[o], act);
            }
        }
    }
}

/* Depthwise Conv3x3(C, stride=1|2, pad=1) + act in HWC layout (kernel-major weights [9][C]). */
static inline void picocnn_dw_conv3x3(
    const float *in, int H, int W, int C, int stride,
    const PicoCnnLayerRef *L, int act,
    float *out)
{
    const int oH = (stride == 2) ? (H + 1) / 2 : H;
    const int oW = (stride == 2) ? (W + 1) / 2 : W;
    const float *scale = L->scale;
    const float *bias  = L->bias;

    for (int oy = 0; oy < oH; ++oy) {
        const int iy0 = oy * stride - 1;
        for (int ox = 0; ox < oW; ++ox) {
            const int ix0 = ox * stride - 1;
            float *dst = out + ((size_t)oy * (size_t)oW + (size_t)ox) * (size_t)C;
            memset(dst, 0, (size_t)C * sizeof(float));
            for (int ky = 0; ky < 3; ++ky) {
                int iy = iy0 + ky;
                if (iy < 0 || iy >= H) continue;
                for (int kx = 0; kx < 3; ++kx) {
                    int ix = ix0 + kx;
                    if (ix < 0 || ix >= W) continue;
                    const float *src = in + ((size_t)iy * (size_t)W + (size_t)ix) * (size_t)C;
                    const int8_t *wk = L->w + (size_t)(ky * 3 + kx) * (size_t)C;
                    int c = 0;
#if defined(PICOCNN_USE_NEON)
                    for (; c + 7 < C; c += 8) {
                        int16x8_t q = vmovl_s8(vld1_s8(wk + c));
                        float32x4_t d0 = vld1q_f32(dst + c);
                        float32x4_t d1 = vld1q_f32(dst + c + 4);
                        d0 = vfmaq_f32(d0, vld1q_f32(src + c),     vcvtq_f32_s32(vmovl_s16(vget_low_s16(q))));
                        d1 = vfmaq_f32(d1, vld1q_f32(src + c + 4), vcvtq_f32_s32(vmovl_s16(vget_high_s16(q))));
                        vst1q_f32(dst + c, d0);
                        vst1q_f32(dst + c + 4, d1);
                    }
#elif defined(PICOCNN_USE_AVX2)
                    for (; c + 7 < C; c += 8) {
                        __m256 wf = _mm256_cvtepi32_ps(_mm256_cvtepi8_epi32(_mm_loadl_epi64((const __m128i *)(wk + c))));
                        __m256 d = _mm256_fmadd_ps(_mm256_loadu_ps(src + c), wf, _mm256_loadu_ps(dst + c));
                        _mm256_storeu_ps(dst + c, d);
                    }
#elif defined(PICOCNN_USE_WASM_SIMD)
                    for (; c + 7 < C; c += 8) {
                        v128_t q = wasm_i16x8_load8x8(wk + c);
                        v128_t d0 = wasm_f32x4_add(wasm_v128_load(dst + c),
                            wasm_f32x4_mul(wasm_v128_load(src + c), wasm_f32x4_convert_i32x4(wasm_i32x4_extend_low_i16x8(q))));
                        v128_t d1 = wasm_f32x4_add(wasm_v128_load(dst + c + 4),
                            wasm_f32x4_mul(wasm_v128_load(src + c + 4), wasm_f32x4_convert_i32x4(wasm_i32x4_extend_high_i16x8(q))));
                        wasm_v128_store(dst + c, d0);
                        wasm_v128_store(dst + c + 4, d1);
                    }
#endif
                    for (; c < C; ++c) dst[c] += src[c] * (float)wk[c];
                }
            }
            for (int c = 0; c < C; ++c)
                dst[c] = picocnn_act(dst[c] * scale[c] + bias[c], act);
        }
    }
}

/* Pointwise Conv1x1(cin -> cout, stride=1|2) + optional residual add + act in HWC layout. */
static inline void picocnn_pw_conv1x1(
    const float *in, const float *res, int H, int W, int stride, int cin, int cout,
    const PicoCnnLayerRef *L, int act,
    float *out)
{
    const int oH = (stride == 2) ? (H + 1) / 2 : H;
    const int oW = (stride == 2) ? (W + 1) / 2 : W;
    if (stride == 1) {
        const int np = oH * oW;
        int p = 0;
        for (; p + 3 < np; p += 4) {
            const float *x0 = in + (size_t)(p + 0) * (size_t)cin;
            const float *x1 = in + (size_t)(p + 1) * (size_t)cin;
            const float *x2 = in + (size_t)(p + 2) * (size_t)cin;
            const float *x3 = in + (size_t)(p + 3) * (size_t)cin;
            const float *r0 = res ? (res + (size_t)(p + 0) * (size_t)cout) : NULL;
            const float *r1 = res ? (res + (size_t)(p + 1) * (size_t)cout) : NULL;
            const float *r2 = res ? (res + (size_t)(p + 2) * (size_t)cout) : NULL;
            const float *r3 = res ? (res + (size_t)(p + 3) * (size_t)cout) : NULL;
            float *y0 = out + (size_t)(p + 0) * (size_t)cout;
            float *y1 = out + (size_t)(p + 1) * (size_t)cout;
            float *y2 = out + (size_t)(p + 2) * (size_t)cout;
            float *y3 = out + (size_t)(p + 3) * (size_t)cout;
            picocnn_gemm4_i8(x0, x1, x2, x3, r0, r1, r2, r3, cin, cout, L, act, y0, y1, y2, y3);
        }
        for (; p < np; ++p) {
            const float *x = in + (size_t)p * (size_t)cin;
            const float *r = res ? (res + (size_t)p * (size_t)cout) : NULL;
            float *y = out + (size_t)p * (size_t)cout;
            picocnn_vecmat_i8(x, r, cin, cout, L, act, y);
        }
        return;
    }
    for (int oy = 0; oy < oH; ++oy) {
        const int iy = oy * stride;
        int ox = 0;
        for (; ox + 3 < oW; ox += 4) {
            const float *x0 = in + ((size_t)iy * (size_t)W + (size_t)((ox + 0) * stride)) * (size_t)cin;
            const float *x1 = in + ((size_t)iy * (size_t)W + (size_t)((ox + 1) * stride)) * (size_t)cin;
            const float *x2 = in + ((size_t)iy * (size_t)W + (size_t)((ox + 2) * stride)) * (size_t)cin;
            const float *x3 = in + ((size_t)iy * (size_t)W + (size_t)((ox + 3) * stride)) * (size_t)cin;
            size_t base = (size_t)oy * (size_t)oW + (size_t)ox;
            const float *r0 = res ? (res + (base + 0u) * (size_t)cout) : NULL;
            const float *r1 = res ? (res + (base + 1u) * (size_t)cout) : NULL;
            const float *r2 = res ? (res + (base + 2u) * (size_t)cout) : NULL;
            const float *r3 = res ? (res + (base + 3u) * (size_t)cout) : NULL;
            float *y0 = out + (base + 0u) * (size_t)cout;
            float *y1 = out + (base + 1u) * (size_t)cout;
            float *y2 = out + (base + 2u) * (size_t)cout;
            float *y3 = out + (base + 3u) * (size_t)cout;
            picocnn_gemm4_i8(x0, x1, x2, x3, r0, r1, r2, r3, cin, cout, L, act, y0, y1, y2, y3);
        }
        for (; ox < oW; ++ox) {
            const float *x = in + ((size_t)iy * (size_t)W + (size_t)(ox * stride)) * (size_t)cin;
            size_t pos = (size_t)oy * (size_t)oW + (size_t)ox;
            const float *r = res ? (res + pos * (size_t)cout) : NULL;
            float *y = out + pos * (size_t)cout;
            picocnn_vecmat_i8(x, r, cin, cout, L, act, y);
        }
    }
}

static inline void picocnn_im2col_3x3_pixel(
    const float *in, int H, int W, int cin, int iy0, int ix0, float *dst_patch)
{
    int k = 0;
    for (int ky = 0; ky < 3; ++ky) {
        int iy = iy0 + ky;
        for (int kx = 0; kx < 3; ++kx) {
            int ix = ix0 + kx;
            float *pd = dst_patch + (size_t)k * (size_t)cin;
            if (iy >= 0 && iy < H && ix >= 0 && ix < W) {
                memcpy(pd, in + ((size_t)iy * (size_t)W + (size_t)ix) * (size_t)cin,
                       (size_t)cin * sizeof(float));
            } else {
                memset(pd, 0, (size_t)cin * sizeof(float));
            }
            k++;
        }
    }
}

/* Full Conv3x3(cin -> cout, stride=1|2, pad=1) + act in HWC layout.
 * Weights are stored [cout][9 * cin] (spatial-then-channel) for contiguous dot products. */
static inline void picocnn_full_conv3x3(
    const float *in, int H, int W, int cin, int cout, int stride,
    const PicoCnnLayerRef *L, int act,
    float *patch_buf, float *out)
{
    const int oH = (stride == 2) ? (H + 1) / 2 : H;
    const int oW = (stride == 2) ? (W + 1) / 2 : W;
    const int fan_in = 9 * cin;
    const int np = oH * oW;
    float *p0 = patch_buf;
    float *p1 = patch_buf + (size_t)fan_in;
    float *p2 = patch_buf + 2u * (size_t)fan_in;
    float *p3 = patch_buf + 3u * (size_t)fan_in;

    int p = 0;
    for (; p + 3 < np; p += 4) {
        for (int t = 0; t < 4; ++t) {
            int oy = (p + t) / oW, ox = (p + t) % oW;
            picocnn_im2col_3x3_pixel(in, H, W, cin, oy * stride - 1, ox * stride - 1,
                                     patch_buf + (size_t)t * (size_t)fan_in);
        }
        picocnn_gemm4_i8(p0, p1, p2, p3, NULL, NULL, NULL, NULL, fan_in, cout, L, act,
                         out + (size_t)(p + 0) * (size_t)cout,
                         out + (size_t)(p + 1) * (size_t)cout,
                         out + (size_t)(p + 2) * (size_t)cout,
                         out + (size_t)(p + 3) * (size_t)cout);
    }
    for (; p < np; ++p) {
        int oy = p / oW, ox = p % oW;
        picocnn_im2col_3x3_pixel(in, H, W, cin, oy * stride - 1, ox * stride - 1, p0);
        picocnn_vecmat_i8(p0, NULL, fan_in, cout, L, act, out + (size_t)p * (size_t)cout);
    }
}

static inline void picocnn_linear(
    const float *in, int fin, int fout, const PicoCnnLayerRef *L, int act, float *out)
{
    picocnn_vecmat_i8(in, NULL, fin, fout, L, act, out);
}

/* Run MicroFaceNet (v1 or v2) on a normalized [-1, 1] crop_in[in_sz * in_sz].
 * Writes out5 = [logit, dr/s, dc/s, dlog_h, dlog_w]. Zero heap allocations. */
static inline void picocnn_eval_crop(
    const void *model, const float *crop_in, float *scratch, float out5[5])
{
    const PicoCnnHeader *h = (const PicoCnnHeader *)model;
    const uint8_t *ptr = (const uint8_t *)model + sizeof(PicoCnnHeader);
    const size_t max_fm = picocnn_max_fm_floats(model);

    float *buf_a = scratch + (size_t)h->in_sz * (size_t)h->in_sz;
    float *buf_b = buf_a + max_fm;
    float *buf_c = buf_b + max_fm;
    float *buf_d = buf_c + max_fm;
    float *work  = buf_d + max_fm; /* patch_buf / box_h / se workspace */

    const int act_main = (h->version == 2u) ? PICOCNN_ACT_HSWISH : PICOCNN_ACT_RELU;
    const PicoCnnBlockV1 *blk1 = NULL;
    const PicoCnnBlockV2 *blk2 = NULL;
    if (h->version == 1u) {
        blk1 = (const PicoCnnBlockV1 *)ptr;
        ptr += (size_t)h->nblocks * sizeof(PicoCnnBlockV1);
    } else {
        blk2 = (const PicoCnnBlockV2 *)ptr;
        ptr += (size_t)h->nblocks * sizeof(PicoCnnBlockV2);
    }

    PicoCnnLayerRef L;
    ptr = picocnn_read_layer(ptr, h->stem_c, 9, &L);
    picocnn_stem_conv3x3(crop_in, h->in_sz, h->in_sz, &L, h->stem_c, act_main, buf_a);

    int cur_sz = (h->in_sz + 1) / 2;
    int cur_c = h->stem_c;
    float *cur_fm = buf_a;
    float *alt_fm = buf_d;

    if (h->version == 1u) {
        for (int b = 0; b < h->nblocks; ++b) {
            int cin = blk1[b].cin, cout = blk1[b].cout, st = blk1[b].stride;
            int next_sz = (st == 2) ? (cur_sz + 1) / 2 : cur_sz;
            ptr = picocnn_read_layer(ptr, cin, 9, &L);
            picocnn_dw_conv3x3(cur_fm, cur_sz, cur_sz, cin, st, &L, PICOCNN_ACT_RELU, buf_b);

            ptr = picocnn_read_layer(ptr, cout, cin, &L);
            const float *res = (cin == cout && st == 1) ? cur_fm : NULL;
            picocnn_pw_conv1x1(buf_b, res, next_sz, next_sz, 1, cin, cout, &L, PICOCNN_ACT_RELU, alt_fm);

            float *tmp = cur_fm; cur_fm = alt_fm; alt_fm = tmp;
            cur_sz = next_sz;
            cur_c = cout;
        }
    } else {
        for (int b = 0; b < h->nblocks; ++b) {
            int cin = blk2[b].cin, cout = blk2[b].cout;
            if (blk2[b].kind == 0) {
                /* MBConv: PW expand (HSwish) -> DW3x3 (HSwish) -> linear PW project (+res) */
                int exp_c = blk2[b].param & 0xFFFF;
                int st = (blk2[b].param >> 16) & 0xFF;
                int next_sz = (st == 2) ? (cur_sz + 1) / 2 : cur_sz;
                ptr = picocnn_read_layer(ptr, exp_c, cin, &L);
                picocnn_pw_conv1x1(cur_fm, NULL, cur_sz, cur_sz, 1, cin, exp_c, &L, PICOCNN_ACT_HSWISH, buf_b);

                ptr = picocnn_read_layer(ptr, exp_c, 9, &L);
                picocnn_dw_conv3x3(buf_b, cur_sz, cur_sz, exp_c, st, &L, PICOCNN_ACT_HSWISH, buf_c);

                ptr = picocnn_read_layer(ptr, cout, exp_c, &L);
                const float *res = (cin == cout && st == 1) ? cur_fm : NULL;
                picocnn_pw_conv1x1(buf_c, res, next_sz, next_sz, 1, exp_c, cout, &L, PICOCNN_ACT_NONE, alt_fm);

                float *tmp = cur_fm; cur_fm = alt_fm; alt_fm = tmp;
                cur_sz = next_sz;
                cur_c = cout;
            } else {
                /* FullRes3x3 + HardSE */
                int st = blk2[b].param & 0xFF;
                int se_hid = (blk2[b].param >> 8) & 0xFFFF;
                int next_sz = (st == 2) ? (cur_sz + 1) / 2 : cur_sz;
                int nsp = next_sz * next_sz;

                ptr = picocnn_read_layer(ptr, cout, cin * 9, &L);
                picocnn_full_conv3x3(cur_fm, cur_sz, cur_sz, cin, cout, st, &L, PICOCNN_ACT_HSWISH, work, buf_b);

                ptr = picocnn_read_layer(ptr, cout, cout * 9, &L);
                picocnn_full_conv3x3(buf_b, next_sz, next_sz, cout, cout, 1, &L, PICOCNN_ACT_NONE, work, buf_c);

                const float *sc_fm = cur_fm;
                if (st != 1 || cin != cout) {
                    ptr = picocnn_read_layer(ptr, cout, cin, &L);
                    picocnn_pw_conv1x1(cur_fm, NULL, cur_sz, cur_sz, st, cin, cout, &L, PICOCNN_ACT_NONE, alt_fm);
                    sc_fm = alt_fm;
                }

                if (se_hid > 0) {
                    float *se_gap = work;
                    float *se_mid = se_gap + cout;
                    float *se_gate = se_mid + se_hid;
                    const float inv = 1.0f / (float)nsp;
                    for (int c = 0; c < cout; ++c) se_gap[c] = 0.0f;
                    for (int p = 0; p < nsp; ++p) {
                        const float *src = buf_c + (size_t)p * (size_t)cout;
                        for (int c = 0; c < cout; ++c) se_gap[c] += src[c];
                    }
                    for (int c = 0; c < cout; ++c) se_gap[c] *= inv;
                    ptr = picocnn_read_layer(ptr, se_hid, cout, &L);
                    picocnn_linear(se_gap, cout, se_hid, &L, PICOCNN_ACT_RELU, se_mid);
                    ptr = picocnn_read_layer(ptr, cout, se_hid, &L);
                    picocnn_linear(se_mid, se_hid, cout, &L, PICOCNN_ACT_NONE, se_gate);
                    for (int c = 0; c < cout; ++c) se_gate[c] = picocnn_hsigmoid(se_gate[c]);
                    for (int p = 0; p < nsp; ++p) {
                        float *dst = buf_c + (size_t)p * (size_t)cout;
                        for (int c = 0; c < cout; ++c) dst[c] *= se_gate[c];
                    }
                }

                /* Residual add + HSwish into alt_fm */
                const int tot = nsp * cout;
                for (int i = 0; i < tot; ++i)
                    alt_fm[i] = picocnn_act(buf_c[i] + sc_fm[i], PICOCNN_ACT_HSWISH);

                float *tmp = cur_fm; cur_fm = alt_fm; alt_fm = tmp;
                cur_sz = next_sz;
                cur_c = cout;
            }
        }
    }

    /* Global average pool -> fc_cls (1 output) */
    float *gap = buf_b;
    const int nsp = cur_sz * cur_sz;
    const float inv_nsp = 1.0f / (float)nsp;
    for (int c = 0; c < cur_c; ++c) gap[c] = 0.0f;
    for (int p = 0; p < nsp; ++p) {
        const float *src = cur_fm + (size_t)p * (size_t)cur_c;
        for (int c = 0; c < cur_c; ++c) gap[c] += src[c];
    }
    for (int c = 0; c < cur_c; ++c) gap[c] *= inv_nsp;

    ptr = picocnn_read_layer(ptr, 1, cur_c, &L);
    picocnn_linear(gap, cur_c, 1, &L, PICOCNN_ACT_NONE, &out5[0]);

    /* Spatial HWC flatten -> fc_box0 (+act_main) -> fc_box1 (4 outputs) */
    ptr = picocnn_read_layer(ptr, h->box_hid, cur_c * nsp, &L);
    picocnn_linear(cur_fm, cur_c * nsp, h->box_hid, &L, act_main, work);

    ptr = picocnn_read_layer(ptr, 4, h->box_hid, &L);
    picocnn_linear(work, h->box_hid, 4, &L, PICOCNN_ACT_NONE, &out5[1]);
}

/* Extract edge-clamped bilinear grayscale crop (span=1.25*s) normalized to [-1, 1]
 * and evaluate MicroFaceNet (v1 or v2), outputting face logit + refined 4-D tight box.
 * Returns 1 on success, 0 on invalid image bounds. */
static inline int picocnn_eval_proposal(
    const void *model,
    const uint8_t *pixels, int nrows, int ncols, int ldim,
    float r, float c, float s,
    float *scratch,
    float *out_logit,
    float *out_r, float *out_c, float *out_h, float *out_w)
{
    if (!model || !pixels || !scratch || nrows <= 0 || ncols <= 0 || ldim < ncols || s <= 0.0f)
        return 0;
    const PicoCnnHeader *h = (const PicoCnnHeader *)model;
    const int sz = h->in_sz;
    const float side = (s * PICOCNN_SPAN > 4.0f) ? (s * PICOCNN_SPAN) : 4.0f;
    const float half = 0.5f * side;
    const float r0 = r - half;
    const float c0 = c - half;
    const float step = side / (float)(sz - 1);
    const float max_y = (float)nrows - 1.001f;
    const float max_x = (float)ncols - 1.001f;

    float *crop = scratch;
    for (int y = 0; y < sz; ++y) {
        float fy = r0 + (float)y * step;
        if (fy < 0.0f) fy = 0.0f;
        else if (fy > max_y) fy = max_y;
        int y0 = (int)fy;
        int y1 = (y0 + 1 < nrows) ? (y0 + 1) : (nrows - 1);
        float wy = fy - (float)y0;
        const uint8_t *row0 = pixels + (size_t)y0 * (size_t)ldim;
        const uint8_t *row1 = pixels + (size_t)y1 * (size_t)ldim;
        float *dst = crop + (size_t)y * (size_t)sz;
        for (int x = 0; x < sz; ++x) {
            float fx = c0 + (float)x * step;
            if (fx < 0.0f) fx = 0.0f;
            else if (fx > max_x) fx = max_x;
            int x0 = (int)fx;
            int x1 = (x0 + 1 < ncols) ? (x0 + 1) : (ncols - 1);
            float wx = fx - (float)x0;
            float v = (1.0f - wy) * ((1.0f - wx) * (float)row0[x0] + wx * (float)row0[x1])
                    + wy * ((1.0f - wx) * (float)row1[x0] + wx * (float)row1[x1]);
            dst[x] = v * (1.0f / 127.5f) - 1.0f;
        }
    }

    float out5[5];
    picocnn_eval_crop(model, crop, scratch, out5);

    float dr = out5[1], dc = out5[2], dh = out5[3], dw = out5[4];
    if (dr < -0.6f) dr = -0.6f; else if (dr > 0.6f) dr = 0.6f;
    if (dc < -0.6f) dc = -0.6f; else if (dc > 0.6f) dc = 0.6f;
    if (dh < -0.9f) dh = -0.9f; else if (dh > 0.9f) dh = 0.9f;
    if (dw < -0.9f) dw = -0.9f; else if (dw > 0.9f) dw = 0.9f;

    if (out_logit) *out_logit = out5[0];
    if (out_r) *out_r = r + dr * s;
    if (out_c) *out_c = c + dc * s;
    if (out_h) { float bh = s * expf(dh); *out_h = bh < 6.0f ? 6.0f : bh; }
    if (out_w) { float bw = s * expf(dw); *out_w = bw < 6.0f ? 6.0f : bw; }
    return 1;
}

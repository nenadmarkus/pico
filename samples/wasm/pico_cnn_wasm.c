/*
 *  This code is released under the MIT License.
 *
 *  samples/wasm/pico_cnn_wasm.c — Standalone zero-import WebAssembly wrapper for
 *  hybrid pico + INT8 Micro-CNN detection (core/picornt.c + tools/picocnn.h + tools/picopipe.h).
 *
 *  Supports WASM SIMD128 (-msimd128) for fast browser inference and 3 presets:
 *    mode 0: Fast     — sparse padB + tools/micro32_s.pcnn  (48 KB INT8)
 *    mode 1: Balanced — sparse padB + tools/microv2_s.pcnn + Pass-2 (344 KB INT8)
 *    mode 2: Accurate — padC250 + 2-tier micro32_s -> microv2_s + Pass-2 (392 KB INT8)
 */

#include <stddef.h>
#include <stdint.h>

#include "picopipe.h"

#define WASM_EXPORT(name) __attribute__((export_name(name)))

#define CNN_MAX_W    1280
#define CNN_MAX_H    720
#define CNN_CAS_CAP  (512 * 1024)
#define CNN_MOD_CAP  (1024 * 1024)
#define CNN_MAX_OUT  256

static uint8_t      g_rgba[CNN_MAX_W * CNN_MAX_H * 4];
static uint8_t      g_gray[CNN_MAX_W * CNN_MAX_H];
static uint8_t      g_cas_raw[CNN_CAS_CAP];
static uint8_t      g_cas_patched[CNN_CAS_CAP];
static uint8_t      g_cnn1[CNN_MOD_CAP];
static uint8_t      g_cnn2[CNN_MOD_CAP];
static float        g_out[5 * CNN_MAX_OUT]; /* [x, y, w, h, score] */
static PicoPipeDet  g_dets[CNN_MAX_OUT];

static PicoPipeConfig g_cfg;
static PicoPipeWork   g_work;
static int            g_has_cnn2 = 0;
static int            g_ready = 0;

WASM_EXPORT("cnn_max_w")       int      cnn_max_w(void)       { return CNN_MAX_W; }
WASM_EXPORT("cnn_max_h")       int      cnn_max_h(void)       { return CNN_MAX_H; }
WASM_EXPORT("cnn_rgba_ptr")    uint8_t *cnn_rgba_ptr(void)    { return g_rgba; }
WASM_EXPORT("cnn_cascade_ptr") uint8_t *cnn_cascade_ptr(void) { return g_cas_raw; }
WASM_EXPORT("cnn_cascade_cap") int      cnn_cascade_cap(void) { return CNN_CAS_CAP; }
WASM_EXPORT("cnn_model1_ptr")  uint8_t *cnn_model1_ptr(void)  { return g_cnn1; }
WASM_EXPORT("cnn_model1_cap")  int      cnn_model1_cap(void)  { return CNN_MOD_CAP; }
WASM_EXPORT("cnn_model2_ptr")  uint8_t *cnn_model2_ptr(void)  { return g_cnn2; }
WASM_EXPORT("cnn_model2_cap")  int      cnn_model2_cap(void)  { return CNN_MOD_CAP; }
WASM_EXPORT("cnn_out_ptr")     float   *cnn_out_ptr(void)     { return g_out; }

WASM_EXPORT("cnn_init")
int cnn_init(int cas_bytes, int m1_bytes, int m2_bytes, int mode, int max_w, int max_h) {
    g_ready = 0;
    picopipe_work_free(&g_work);
    if (cas_bytes <= 0 || cas_bytes > CNN_CAS_CAP) return 0;
    if (m1_bytes <= 0 || m1_bytes > CNN_MOD_CAP) return 0;
    if (m2_bytes < 0 || m2_bytes > CNN_MOD_CAP) return 0;
    if (!picocnn_validate(g_cnn1, (size_t)m1_bytes)) return 0;
    if (m2_bytes > 0 && !picocnn_validate(g_cnn2, (size_t)m2_bytes)) return 0;

    if (max_w <= 0 || max_w > CNN_MAX_W) max_w = 640;
    if (max_h <= 0 || max_h > CNN_MAX_H) max_h = 480;

    int max_trees = 0;
    float thr_shift = -1.5f;
    if (mode == 0) {
        g_cfg = picopipe_cfg_fast();
        g_has_cnn2 = 0;
    } else if (mode == 1) {
        g_cfg = picopipe_cfg_balanced();
        g_has_cnn2 = 0;
    } else {
        g_cfg = picopipe_cfg_accurate();
        max_trees = 240;
        thr_shift = -2.0f;
        g_has_cnn2 = (m2_bytes > 0) ? 1 : 0;
    }

    if (!picopipe_patch_cascade(g_cas_raw, (size_t)cas_bytes,
                                g_cas_patched, (size_t)cas_bytes,
                                max_trees, thr_shift, 18)) {
        return 0;
    }

    if (!picopipe_work_init(&g_work, max_h, max_w, g_cfg.pad_frac,
                            g_cnn1, g_has_cnn2 ? g_cnn2 : NULL)) {
        return 0;
    }
    g_ready = 1;
    return 1;
}

static void rgba_to_gray(const uint8_t *rgba, uint8_t *gray, int npix) {
    for (int i = 0; i < npix; ++i) {
        uint32_t r = rgba[4 * i + 0];
        uint32_t g = rgba[4 * i + 1];
        uint32_t b = rgba[4 * i + 2];
        gray[i] = (uint8_t)((77u * r + 150u * g + 29u * b + 128u) >> 8);
    }
}

WASM_EXPORT("cnn_detect_rgba")
int cnn_detect_rgba(int w, int h, float minsize, float scalefactor, float min_score) {
    if (!g_ready || w <= 0 || h <= 0 || w > CNN_MAX_W || h > CNN_MAX_H) return 0;
    if (minsize < 16.0f) minsize = 16.0f;
    if (scalefactor <= 1.01f) scalefactor = 1.1f;

    /* Ensure border pad buffer covers incoming frame size */
    int mn = h < w ? h : w;
    int pad = g_cfg.pad_frac > 0.0f ? (int)(g_cfg.pad_frac * (float)mn + 0.5f) : 0;
    if (g_cfg.pad_frac > 0.0f && pad < 16) pad = 16;
    size_t need = (size_t)(h + 2 * pad) * (size_t)(w + 2 * pad);
    if (need > g_work.pad_cap) {
        free(g_work.pad_buf);
        g_work.pad_buf = (uint8_t *)malloc(need);
        g_work.pad_cap = g_work.pad_buf ? need : 0;
        if (!g_work.pad_buf) return 0;
    }

    rgba_to_gray(g_rgba, g_gray, w * h);
    g_cfg.minsize = minsize;
    g_cfg.scalefactor = scalefactor;
    g_cfg.min_score = min_score;

    int nd = picopipe_detect(&g_cfg, g_cas_patched, g_cnn1, g_has_cnn2 ? g_cnn2 : NULL,
                             g_gray, h, w, w, &g_work, g_dets, CNN_MAX_OUT);
    for (int i = 0; i < nd; ++i) {
        g_out[5 * i + 0] = g_dets[i].c - 0.5f * g_dets[i].w;
        g_out[5 * i + 1] = g_dets[i].r - 0.5f * g_dets[i].h;
        g_out[5 * i + 2] = g_dets[i].w;
        g_out[5 * i + 3] = g_dets[i].h;
        g_out[5 * i + 4] = g_dets[i].score;
    }
    return nd;
}

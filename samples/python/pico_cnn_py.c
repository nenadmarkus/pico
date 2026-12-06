/*
 *  samples/python/pico_cnn_py.c — Minimal C ABI wrapper around tools/cnn/picopipe.h
 *  for calling pico + INT8 Micro-CNN from Python ctypes (samples/python/demo.py --cnn).
 */

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "picopipe.h"

typedef struct {
    int            mode;
    PicoPipeConfig cfg;
    void          *cascade;
    void          *cnn1;
    void          *cnn2;
    PicoPipeWork   work;
    int            work_h;
    int            work_w;
} PicoCnnCtx;

static void *load_file_bytes(const char *path, size_t *out_size) {
    if (!path) return NULL;
    FILE *f = fopen(path, "rb");
    if (!f) return NULL;
    if (fseek(f, 0, SEEK_END) != 0) { fclose(f); return NULL; }
    long sz = ftell(f);
    if (sz <= 0) { fclose(f); return NULL; }
    rewind(f);
    void *buf = malloc((size_t)sz);
    if (!buf) { fclose(f); return NULL; }
    if (fread(buf, 1, (size_t)sz, f) != (size_t)sz) {
        free(buf);
        fclose(f);
        return NULL;
    }
    fclose(f);
    if (out_size) *out_size = (size_t)sz;
    return buf;
}

void pico_cnn_free(void *handle) {
    PicoCnnCtx *ctx = (PicoCnnCtx *)handle;
    if (!ctx) return;
    picopipe_work_free(&ctx->work);
    free(ctx->cascade);
    free(ctx->cnn1);
    free(ctx->cnn2);
    free(ctx);
}

/* mode: 0 = fast (micro32_s), 1 = balanced (microv2_s + pass2), 2 = accurate (2-tier + pass2) */
void *pico_cnn_create(
    int mode,
    const char *cas_path,
    const char *m32_path,
    const char *mv2_path,
    int max_h,
    int max_w)
{
    if (mode < 0 || mode > 2 || !cas_path || max_h <= 0 || max_w <= 0) return NULL;

    PicoCnnCtx *ctx = (PicoCnnCtx *)calloc(1, sizeof(PicoCnnCtx));
    if (!ctx) return NULL;
    ctx->mode = mode;

    size_t cas_sz = 0;
    void *raw_cas = load_file_bytes(cas_path, &cas_sz);
    if (!raw_cas) { pico_cnn_free(ctx); return NULL; }

    if (mode == 2) {
        ctx->cascade = malloc(cas_sz);
        if (!ctx->cascade || !picopipe_patch_cascade(raw_cas, cas_sz, ctx->cascade, cas_sz, 240, -2.0f, 0)) {
            free(raw_cas);
            pico_cnn_free(ctx);
            return NULL;
        }
        free(raw_cas);
    } else {
        ctx->cascade = raw_cas;
    }

    if (mode == 0) {
        ctx->cfg  = picopipe_cfg_fast();
        ctx->cnn1 = load_file_bytes(m32_path, NULL);
    } else if (mode == 1) {
        ctx->cfg  = picopipe_cfg_balanced();
        ctx->cnn1 = load_file_bytes(mv2_path, NULL);
    } else {
        ctx->cfg  = picopipe_cfg_accurate();
        ctx->cnn1 = load_file_bytes(m32_path, NULL);
        ctx->cnn2 = load_file_bytes(mv2_path, NULL);
    }

    if (!ctx->cnn1 || (mode == 2 && !ctx->cnn2)) {
        pico_cnn_free(ctx);
        return NULL;
    }
    if (!picopipe_work_init(&ctx->work, max_h, max_w, ctx->cfg.pad_frac, ctx->cnn1, ctx->cnn2)) {
        pico_cnn_free(ctx);
        return NULL;
    }
    ctx->work_h = max_h;
    ctx->work_w = max_w;
    return ctx;
}

/* Writes up to max_dets detections as [x, y, w, h, score] (5 floats each). */
int pico_cnn_detect(
    void *handle,
    const uint8_t *gray,
    int h,
    int w,
    int stride,
    float minsize,
    float scalefactor,
    float min_score,
    float *out_xywhs,
    int max_dets)
{
    PicoCnnCtx *ctx = (PicoCnnCtx *)handle;
    if (!ctx || !gray || !out_xywhs || h <= 0 || w <= 0 || stride < w || max_dets <= 0) return 0;

    if (h > ctx->work_h || w > ctx->work_w) {
        int nh = h > ctx->work_h ? h : ctx->work_h;
        int nw = w > ctx->work_w ? w : ctx->work_w;
        picopipe_work_free(&ctx->work);
        if (!picopipe_work_init(&ctx->work, nh, nw, ctx->cfg.pad_frac, ctx->cnn1, ctx->cnn2)) {
            ctx->work_h = ctx->work_w = 0;
            return 0;
        }
        ctx->work_h = nh;
        ctx->work_w = nw;
    }

    PicoPipeConfig cfg = ctx->cfg;
    cfg.minsize     = minsize;
    cfg.scalefactor = scalefactor;
    cfg.min_score   = min_score;

    PicoPipeDet dets[256];
    int cap = max_dets < 256 ? max_dets : 256;
    int n = picopipe_detect(&cfg, ctx->cascade, ctx->cnn1, ctx->cnn2,
                            gray, h, w, stride, &ctx->work, dets, cap);
    for (int i = 0; i < n; ++i) {
        out_xywhs[5 * i + 0] = dets[i].c - 0.5f * dets[i].w;
        out_xywhs[5 * i + 1] = dets[i].r - 0.5f * dets[i].h;
        out_xywhs[5 * i + 2] = dets[i].w;
        out_xywhs[5 * i + 3] = dets[i].h;
        out_xywhs[5 * i + 4] = dets[i].score;
    }
    return n;
}

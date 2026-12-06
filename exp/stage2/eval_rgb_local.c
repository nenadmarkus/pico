/*
 * exp/stage2/eval_rgb_local.c — Local Pure-C11/SIMD evaluator for experimental
 * 3-channel RGB MicroV2-S (.pcnn3) on FDDB (strictly in exp/, tools/picocnn.h untouched!).
 */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <omp.h>
#include <jpeglib.h>

#include "picocnn.h"

typedef struct { int32_t img_idx; float r, c, s, q; } PropRec;

static double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static int decode_jpeg_rgb(const char *path, uint8_t **out, int *oh, int *ow) {
    FILE *f = fopen(path, "rb"); if (!f) return 0;
    struct jpeg_decompress_struct cinfo; struct jpeg_error_mgr jerr;
    cinfo.err = jpeg_std_error(&jerr); jpeg_create_decompress(&cinfo); jpeg_stdio_src(&cinfo, f);
    if (jpeg_read_header(&cinfo, TRUE) != JPEG_HEADER_OK) { jpeg_destroy_decompress(&cinfo); fclose(f); return 0; }
    cinfo.out_color_space = JCS_RGB; jpeg_start_decompress(&cinfo);
    int w = (int)cinfo.output_width, h = (int)cinfo.output_height;
    uint8_t *buf = (uint8_t *)malloc((size_t)w * (size_t)h * 3u);
    while ((int)cinfo.output_scanline < h) {
        JSAMPROW row = buf + (size_t)cinfo.output_scanline * (size_t)w * 3u;
        jpeg_read_scanlines(&cinfo, &row, 1);
    }
    jpeg_finish_decompress(&cinfo); jpeg_destroy_decompress(&cinfo); fclose(f);
    *out = buf; *oh = h; *ow = w; return 1;
}

/* Evaluates .pcnn3 (v2 with 3-channel RGB stem, fan_in=27) reusing tools/picocnn.h kernels! */
static void eval_crop_rgb(const void *model, const float *crop_hwc3, float *scratch, float out5[5]) {
    const PicoCnnHeader *h = (const PicoCnnHeader *)model;
    const uint8_t *ptr = (const uint8_t *)model + sizeof(PicoCnnHeader);
    const size_t max_fm = picocnn_max_fm_floats(model);

    float *buf_a = scratch + (size_t)h->in_sz * (size_t)h->in_sz * 3u;
    float *buf_b = buf_a + max_fm;
    float *buf_c = buf_b + max_fm;
    float *buf_d = buf_c + max_fm;
    float *work  = buf_d + max_fm;

    const PicoCnnBlockV2 *blk2 = (const PicoCnnBlockV2 *)ptr;
    ptr += (size_t)h->nblocks * sizeof(PicoCnnBlockV2);

    PicoCnnLayerRef L;
    ptr = picocnn_read_layer(ptr, h->stem_c, 27, &L);
    picocnn_full_conv3x3(crop_hwc3, h->in_sz, h->in_sz, 3, h->stem_c, 2, &L, PICOCNN_ACT_HSWISH, work, buf_a);

    int cur_sz = (h->in_sz + 1) / 2;
    int cur_c = h->stem_c;
    float *cur_fm = buf_a, *alt_fm = buf_d;

    for (int b = 0; b < h->nblocks; ++b) {
        int cin = blk2[b].cin, cout = blk2[b].cout;
        if (blk2[b].kind == 0) {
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
            cur_sz = next_sz; cur_c = cout;
        } else {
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
                float *se_gap = work, *se_mid = se_gap + cout, *se_gate = se_mid + se_hid;
                float inv = 1.0f / (float)nsp;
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
            int tot = nsp * cout;
            for (int i = 0; i < tot; ++i) alt_fm[i] = picocnn_act(buf_c[i] + sc_fm[i], PICOCNN_ACT_HSWISH);
            float *tmp = cur_fm; cur_fm = alt_fm; alt_fm = tmp;
            cur_sz = next_sz; cur_c = cout;
        }
    }
    float *gap = buf_b;
    int nsp = cur_sz * cur_sz;
    float inv_nsp = 1.0f / (float)nsp;
    for (int c = 0; c < cur_c; ++c) gap[c] = 0.0f;
    for (int p = 0; p < nsp; ++p) {
        const float *src = cur_fm + (size_t)p * (size_t)cur_c;
        for (int c = 0; c < cur_c; ++c) gap[c] += src[c];
    }
    for (int c = 0; c < cur_c; ++c) gap[c] *= inv_nsp;
    ptr = picocnn_read_layer(ptr, 1, cur_c, &L);
    picocnn_linear(gap, cur_c, 1, &L, PICOCNN_ACT_NONE, &out5[0]);
    ptr = picocnn_read_layer(ptr, h->box_hid, cur_c * nsp, &L);
    picocnn_linear(cur_fm, cur_c * nsp, h->box_hid, &L, PICOCNN_ACT_HSWISH, work);
    ptr = picocnn_read_layer(ptr, 4, h->box_hid, &L);
    picocnn_linear(work, h->box_hid, 4, &L, PICOCNN_ACT_NONE, &out5[1]);
}

static void extract_rgb_f32(const uint8_t *img, int h, int w, float r, float c, float s, float *out) {
    float side = s * 1.25f; if (side < 4.0f) side = 4.0f;
    float half = 0.5f * side, r0 = r - half, c0 = c - half, step = side / 47.0f;
    for (int y = 0; y < 48; ++y) {
        float fy = r0 + y * step;
        if (fy < 0.0f) fy = 0.0f; else if (fy > (float)h - 1.001f) fy = (float)h - 1.001f;
        int y0 = (int)fy, y1 = y0 + 1 < h ? y0 + 1 : h - 1;
        float wy = fy - (float)y0;
        for (int x = 0; x < 48; ++x) {
            float fx = c0 + x * step;
            if (fx < 0.0f) fx = 0.0f; else if (fx > (float)w - 1.001f) fx = (float)w - 1.001f;
            int x0 = (int)fx, x1 = x0 + 1 < w ? x0 + 1 : w - 1;
            float wx = fx - (float)x0;
            const uint8_t *p00 = img + ((size_t)y0 * (size_t)w + (size_t)x0) * 3u;
            const uint8_t *p01 = img + ((size_t)y0 * (size_t)w + (size_t)x1) * 3u;
            const uint8_t *p10 = img + ((size_t)y1 * (size_t)w + (size_t)x0) * 3u;
            const uint8_t *p11 = img + ((size_t)y1 * (size_t)w + (size_t)x1) * 3u;
            float *d = out + ((size_t)y * 48u + (size_t)x) * 3u;
            for (int ch = 0; ch < 3; ++ch) {
                float v = (1.0f - wy) * ((1.0f - wx) * p00[ch] + wx * p01[ch])
                        + wy * ((1.0f - wx) * p10[ch] + wx * p11[ch]);
                d[ch] = v * (1.0f / 127.5f) - 1.0f;
            }
        }
    }
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "Usage: %s MODEL.pcnn3 PROPS.bin OUT_SCORES.bin\n", argv[0]); return 1; }
    FILE *fm = fopen(argv[1], "rb"); if (!fm) { perror(argv[1]); return 1; }
    fseek(fm, 0, SEEK_END); size_t msz = (size_t)ftell(fm); rewind(fm);
    void *model = malloc(msz); if (fread(model, 1, msz, fm) != msz) return 1; fclose(fm);

    FILE *fp = fopen(argv[2], "rb"); if (!fp) { perror(argv[2]); return 1; }
    int32_t np = 0; if (fread(&np, 4, 1, fp) != 1) return 1;
    PropRec *props = (PropRec *)malloc((size_t)np * sizeof(PropRec));
    if (fread(props, sizeof(PropRec), (size_t)np, fp) != (size_t)np) return 1;
    fclose(fp);

    char (*rel)[128] = (char (*)[128])calloc(4096, 128);
    int nimgs = 0;
    for (int fd = 1; fd <= 10; ++fd) {
        char path[256]; snprintf(path, sizeof(path), "datasets/fddb/FDDB-folds/FDDB-fold-%02d-ellipseList.txt", fd);
        FILE *f = fopen(path, "r"); if (!f) return 1;
        char line[256];
        while (fgets(line, sizeof(line), f)) {
            char *nl = strchr(line, '\n'); if (nl) *nl = 0;
            nl = strchr(line, '\r'); if (nl) *nl = 0;
            if (!line[0]) continue;
            snprintf(rel[nimgs++], 128, "%.127s", line);
            if (!fgets(line, sizeof(line), f)) break;
            int nf = atoi(line);
            for (int k = 0; k < nf; ++k) if (!fgets(line, sizeof(line), f)) break;
        }
        fclose(f);
    }
    uint8_t **rgbs = (uint8_t **)calloc((size_t)nimgs, sizeof(uint8_t *));
    int *hs = (int *)calloc((size_t)nimgs, sizeof(int));
    int *ws = (int *)calloc((size_t)nimgs, sizeof(int));
    #pragma omp parallel for schedule(dynamic, 16)
    for (int i = 0; i < nimgs; ++i) {
        char jp[512]; snprintf(jp, sizeof(jp), "datasets/fddb/originalPics/%s.jpg", rel[i]);
        decode_jpeg_rgb(jp, &rgbs[i], &hs[i], &ws[i]);
    }

    size_t sc_floats = picocnn_scratch_floats(model) + 48u * 48u * 3u;
    float *out_scores = (float *)malloc((size_t)np * 5u * sizeof(float));
    double t0 = now_s();
    #pragma omp parallel
    {
        float *sc = (float *)malloc(sc_floats * sizeof(float));
        #pragma omp for schedule(dynamic, 64)
        for (int i = 0; i < np; ++i) {
            int id = props[i].img_idx;
            extract_rgb_f32(rgbs[id], hs[id], ws[id], props[i].r, props[i].c, props[i].s, sc);
            eval_crop_rgb(model, sc, sc, out_scores + (size_t)i * 5u);
        }
        free(sc);
    }
    double dt = now_s() - t0;
    printf("RGB MicroV2-S scored %d FDDB crops in %.2fs (10-core NEON SDOT) -> %s\n", np, dt, argv[3]);
    FILE *fo = fopen(argv[3], "wb"); if (!fo) return 1;
    fwrite(out_scores, sizeof(float), (size_t)np * 5u, fo);
    fclose(fo);
    for (int i = 0; i < nimgs; ++i) free(rgbs[i]);
    free(rgbs); free(hs); free(ws); free(rel); free(props); free(out_scores); free(model);
    return 0;
}

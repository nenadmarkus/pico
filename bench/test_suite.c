/*
 *  bench/test_suite.c — Fast deterministic self-test suite for core/ and tools/.
 *
 *  Verifies:
 *    1. core/picornt.c defensive bounds, edge cases, rotation, clustering, update_memory
 *    2. core/facefinder & core/facefinder_2013 v6 binary loading & real-image detection
 *    3. tools/picoreg.h validation & box refinement (tools/facefinder.reg)
 *    4. tools/picocnn.h validation, bounds, & deterministic output dump (for scalar vs SIMD parity)
 *    5. tools/picopipe.h end-to-end fast / balanced / accurate presets
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <jpeglib.h>

#include "picornt.h"
#include "picoreg.h"
#include "picopipe.h"

#define CHECK(cond, msg) do { \
    if (!(cond)) { fprintf(stderr, "FAIL [%s:%d]: %s\n", __FILE__, __LINE__, (msg)); return 1; } \
} while (0)

static void *load_file(const char *path, size_t *out_sz) {
    FILE *f = fopen(path, "rb");
    if (!f) return NULL;
    fseek(f, 0, SEEK_END);
    long sz = ftell(f);
    rewind(f);
    if (sz <= 0) { fclose(f); return NULL; }
    void *b = malloc((size_t)sz);
    if (!b || fread(b, 1, (size_t)sz, f) != (size_t)sz) { free(b); fclose(f); return NULL; }
    fclose(f);
    *out_sz = (size_t)sz;
    return b;
}

static int decode_jpeg_gray(const char *path, uint8_t **out_pix, int *oh, int *ow) {
    FILE *f = fopen(path, "rb");
    if (!f) return 0;
    struct jpeg_decompress_struct cinfo;
    struct jpeg_error_mgr jerr;
    cinfo.err = jpeg_std_error(&jerr);
    jpeg_create_decompress(&cinfo);
    jpeg_stdio_src(&cinfo, f);
    if (jpeg_read_header(&cinfo, TRUE) != JPEG_HEADER_OK) {
        jpeg_destroy_decompress(&cinfo); fclose(f); return 0;
    }
    cinfo.out_color_space = JCS_GRAYSCALE;
    jpeg_start_decompress(&cinfo);
    int w = (int)cinfo.output_width, h = (int)cinfo.output_height;
    uint8_t *buf = (uint8_t *)malloc((size_t)w * (size_t)h);
    while ((int)cinfo.output_scanline < h) {
        JSAMPROW row = buf + (size_t)cinfo.output_scanline * (size_t)w;
        jpeg_read_scanlines(&cinfo, &row, 1);
    }
    jpeg_finish_decompress(&cinfo);
    jpeg_destroy_decompress(&cinfo);
    fclose(f);
    *out_pix = buf; *oh = h; *ow = w;
    return 1;
}

int main(int argc, char **argv) {
    const char *dump_parity = (argc > 2 && !strcmp(argv[1], "--dump-parity")) ? argv[2] : NULL;
    const char *check_parity = (argc > 2 && !strcmp(argv[1], "--check-parity")) ? argv[2] : NULL;

    /* 1. Load production v6 cascades */
    size_t sz_ff = 0, sz_ff13 = 0;
    void *ff = load_file("core/facefinder", &sz_ff);
    void *ff13 = load_file("core/facefinder_2013", &sz_ff13);
    CHECK(ff && sz_ff == 209688u, "core/facefinder exists and is 209,688 bytes");
    CHECK(ff13 && sz_ff13 == 209688u, "core/facefinder_2013 exists and is 209,688 bytes");

    /* 2. Defensive API & edge-case checks on core/picornt.c */
    float rcsq[4 * 256];
    uint8_t tiny[16 * 16];
    memset(tiny, 128, sizeof(tiny));
    CHECK(find_objects(NULL, 256, ff, 0.0f, tiny, 16, 16, 16, 1.1f, 0.1f, 24.0f, 16.0f) == 0, "NULL rcsq");
    CHECK(find_objects(rcsq, 256, NULL, 0.0f, tiny, 16, 16, 16, 1.1f, 0.1f, 24.0f, 16.0f) == 0, "NULL cascade");
    CHECK(find_objects(rcsq, 256, ff, 0.0f, NULL, 16, 16, 16, 1.1f, 0.1f, 24.0f, 16.0f) == 0, "NULL pixels");
    CHECK(find_objects(rcsq, 256, ff, 0.0f, tiny, 0, 16, 16, 1.1f, 0.1f, 24.0f, 64.0f) == 0, "zero rows");
    CHECK(find_objects(rcsq, 256, ff, 0.0f, tiny, 16, 16, 8, 1.1f, 0.1f, 24.0f, 64.0f) == 0, "ldim < ncols");
    CHECK(find_objects(rcsq, 256, ff, -0.1f, tiny, 16, 16, 16, 1.1f, 0.1f, 24.0f, 64.0f) == 0, "negative angle");
    CHECK(find_objects(rcsq, 256, ff, 1.5f, tiny, 16, 16, 16, 1.1f, 0.1f, 24.0f, 64.0f) == 0, "angle > 1");
    CHECK(find_objects(rcsq, 256, ff, 0.0f, tiny, 16, 16, 16, 1.0f, 0.1f, 24.0f, 64.0f) == 0, "scalefactor <= 1");
    int32_t bad_hdr[6] = { 3, 0, 6, 468, 4096, 16 };
    CHECK(find_objects(rcsq, 256, bad_hdr, 0.0f, tiny, 16, 16, 16, 1.1f, 0.1f, 8.0f, 16.0f) == 0, "reject non-v6 cascade");
    CHECK(find_objects(rcsq, 256, ff, 0.0f, tiny, 16, 16, 16, 1.1f, 0.1f, 8.0f, 16.0f) >= 0, "tiny 16x16 scan");
    CHECK(cluster_detections(NULL, 5) == 0 && cluster_detections(rcsq, 0) == 0, "cluster edge cases");

    /* update_memory sanity */
    int slot = 0, counts[3] = {0, 0, 0};
    float mem[3 * 4 * 8];
    float d0[4] = { 100.0f, 120.0f, 60.0f, 5.0f };
    int nm = update_memory(&slot, mem, counts, 3, 8, d0, 1, 1);
    CHECK(nm == 1 && slot == 1, "update_memory basic");

    /* 3. Load optional tools/picoreg.h & tools/cnn/picocnn.h models */
    size_t sz_reg = 0, sz_m32 = 0, sz_v2s = 0;
    void *reg = load_file("tools/facefinder.reg", &sz_reg);
    void *m32 = load_file("tools/cnn/micro32_s.pcnn", &sz_m32);
    void *v2s = load_file("tools/cnn/microv2_s.pcnn", &sz_v2s);
    CHECK(reg && sz_reg > 64u, "tools/facefinder.reg loaded");
    CHECK(m32 && picocnn_validate(m32, sz_m32), "tools/cnn/micro32_s.pcnn valid");
    CHECK(v2s && picocnn_validate(v2s, sz_v2s), "tools/cnn/microv2_s.pcnn valid");
    CHECK(!picocnn_validate(m32, 16u), "picocnn_validate rejects truncated buffer");

    /* 4. Deterministic Micro-CNN outputs (for exact scalar vs SIMD parity verification) */
    const void *models[2] = { m32, v2s };
    float parity_out[10];
    for (int mi = 0; mi < 2; ++mi) {
        const PicoCnnHeader *h = (const PicoCnnHeader *)models[mi];
        float *sc = (float *)malloc(picocnn_scratch_floats(models[mi]) * sizeof(float));
        float *crop = (float *)malloc((size_t)(h->in_sz * h->in_sz) * sizeof(float));
        CHECK(sc && crop, "alloc cnn scratch");
        for (int i = 0; i < h->in_sz * h->in_sz; ++i)
            crop[i] = sinf((float)i * 0.173f) * cosf((float)(i % h->in_sz) * 0.29f);
        picocnn_eval_crop(models[mi], crop, sc, parity_out + mi * 5);
        for (int j = 0; j < 5; ++j) CHECK(isfinite(parity_out[mi * 5 + j]), "finite cnn output");
        free(sc); free(crop);
    }
    if (dump_parity) {
        FILE *fo = fopen(dump_parity, "wb");
        CHECK(fo && fwrite(parity_out, sizeof(float), 10, fo) == 10, "write parity file");
        fclose(fo);
    }
    if (check_parity) {
        float ref[10];
        FILE *fi = fopen(check_parity, "rb");
        CHECK(fi && fread(ref, sizeof(float), 10, fi) == 10, "read parity file");
        fclose(fi);
        float max_d = 0.0f;
        for (int i = 0; i < 10; ++i) {
            float d = fabsf(parity_out[i] - ref[i]);
            if (d > max_d) max_d = d;
        }
        printf("  SIMD vs Scalar parity max_abs_diff = %.3e\n", (double)max_d);
        CHECK(max_d < 1e-4f, "SIMD vs Scalar FP32 parity < 1e-4");
    }

    /* 5. Real-image end-to-end test across core/, picoreg.h, and all 3 picopipe.h presets */
    uint8_t *img = NULL; int ih = 0, iw = 0;
    if (decode_jpeg_gray("datasets/caltechfaces/pic00001.jpg", &img, &ih, &iw) ||
        decode_jpeg_gray("../datasets/caltechfaces/pic00001.jpg", &img, &ih, &iw)) {
        int nd = find_objects(rcsq, 256, ff, 0.0f, img, ih, iw, iw, 1.1f, 0.1f, 24.0f, (float)(ih < iw ? ih : iw));
        nd = cluster_detections(rcsq, nd);
        CHECK(nd >= 1, "core/facefinder detects face on sample portrait");

        int nd_rot = find_objects(rcsq, 256, ff, 0.0625f, img, ih, iw, iw, 1.1f, 0.1f, 24.0f, (float)(ih < iw ? ih : iw));
        CHECK(nd_rot >= 0, "rotated scan succeeds");

        int nd13 = find_objects(rcsq, 256, ff13, 0.0f, img, ih, iw, iw, 1.1f, 0.1f, 24.0f, (float)(ih < iw ? ih : iw));
        nd13 = cluster_detections(rcsq, nd13);
        CHECK(nd13 >= 1, "core/facefinder_2013 detects face on sample portrait");

        float r = rcsq[0], c = rcsq[1], bh = rcsq[2], bw = rcsq[2];
        picoreg_refine(reg, img, ih, iw, iw, &r, &c, &bh, &bw);
        CHECK(bh > 10.0f && bw > 10.0f && isfinite(r) && isfinite(c), "picoreg_refine valid box");

        /* Test all 3 PicoPipe presets */
        void *cas_p = malloc(sz_ff);
        CHECK(cas_p != NULL, "alloc patched cascade");
        PicoPipeDet dets[64];

        PicoPipeConfig c_fast = picopipe_cfg_fast();
        CHECK(picopipe_patch_cascade(ff, sz_ff, cas_p, sz_ff, 0, -1.5f, 18), "patch fast");
        PicoPipeWork w1;
        CHECK(picopipe_work_init(&w1, ih, iw, c_fast.pad_frac, m32, NULL), "work init fast");
        int n1 = picopipe_detect(&c_fast, cas_p, m32, NULL, img, ih, iw, iw, &w1, dets, 64);
        CHECK(n1 >= 1 && dets[0].score > 0.0f, "picopipe fast detects face");
        picopipe_work_free(&w1);

        PicoPipeConfig c_bal = picopipe_cfg_balanced();
        PicoPipeWork w2;
        CHECK(picopipe_work_init(&w2, ih, iw, c_bal.pad_frac, v2s, NULL), "work init balanced");
        int n2 = picopipe_detect(&c_bal, cas_p, v2s, NULL, img, ih, iw, iw, &w2, dets, 64);
        CHECK(n2 >= 1 && dets[0].score > 0.0f, "picopipe balanced detects face");
        picopipe_work_free(&w2);

        PicoPipeConfig c_acc = picopipe_cfg_accurate();
        CHECK(picopipe_patch_cascade(ff, sz_ff, cas_p, sz_ff, 240, -2.0f, 18), "patch accurate");
        PicoPipeWork w3;
        CHECK(picopipe_work_init(&w3, ih, iw, c_acc.pad_frac, m32, v2s), "work init accurate");
        int n3 = picopipe_detect(&c_acc, cas_p, m32, v2s, img, ih, iw, iw, &w3, dets, 64);
        CHECK(n3 >= 1 && dets[0].score > 0.0f, "picopipe accurate detects face");
        picopipe_work_free(&w3);

        free(cas_p);
        free(img);
    }

    free(ff); free(ff13); free(reg); free(m32); free(v2s);
    printf("ALL TESTS PASSED!\n");
    return 0;
}

/*
 *  This code is released under the MIT License.
 *
 *  tools/pico_detect.c — Minimal standalone CLI face detector demonstrating:
 *    --mode core      core/picornt.c + core/facefinder (+ optional --reg tools/facefinder.reg)
 *    --mode fast      tools/picopipe.h + tools/micro32_s.pcnn  (48 KB INT8, ultra-fast)
 *    --mode balanced  tools/picopipe.h + tools/microv2_s.pcnn  (344 KB INT8 + Pass-2)
 *    --mode accurate  tools/picopipe.h 2-tier micro32_s -> microv2_s + Pass-2 (392 KB INT8)
 *
 *  Outputs one line per detection to stdout:
 *    <file> <x> <y> <w> <h> <score>
 */

#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include <jpeglib.h>

#include "picornt.h"
#include "picoreg.h"
#include "picopipe.h"

static double now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return 1000.0 * (double)ts.tv_sec + 1e-6 * (double)ts.tv_nsec;
}

static void *load_file_bytes(const char *path, size_t *out_sz) {
    FILE *f = fopen(path, "rb");
    if (!f) { perror(path); return NULL; }
    if (fseek(f, 0, SEEK_END) != 0) { fclose(f); return NULL; }
    long sz = ftell(f);
    if (sz <= 0 || fseek(f, 0, SEEK_SET) != 0) { fclose(f); return NULL; }
    void *buf = malloc((size_t)sz);
    if (!buf || fread(buf, 1, (size_t)sz, f) != (size_t)sz) {
        free(buf); fclose(f); return NULL;
    }
    fclose(f);
    *out_sz = (size_t)sz;
    return buf;
}

static int decode_jpeg_gray(const char *path, uint8_t **out_pix, int *oh, int *ow) {
    FILE *f = fopen(path, "rb");
    if (!f) { perror(path); return 0; }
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
    int w = (int)cinfo.output_width;
    int h = (int)cinfo.output_height;
    uint8_t *buf = (uint8_t *)malloc((size_t)w * (size_t)h);
    if (!buf) { jpeg_destroy_decompress(&cinfo); fclose(f); return 0; }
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

static void usage(const char *prog) {
    fprintf(stderr,
        "Usage: %s [options] image1.jpg [image2.jpg ...]\n"
        "  --mode M       core | fast | balanced | accurate (default: balanced)\n"
        "  --cascade P    v6 cascade path (default: core/facefinder)\n"
        "  --reg P        optional picoreg.h model for --mode core (e.g. tools/facefinder.reg)\n"
        "  --cnn1 P       override Stage-2 Tier-1 .pcnn model\n"
        "  --cnn2 P       override Stage-2 Tier-2 .pcnn model\n"
        "  --minsize F    minimum face size in px (default: 24)\n"
        "  --thr F        minimum score threshold (default: 3.0 for core, 0.0 for cnn)\n"
        "  -q, --quiet    suppress stderr timing summary\n", prog);
}

int main(int argc, char **argv) {
    const char *mode = "balanced";
    const char *cas_path = "core/facefinder";
    const char *reg_path = NULL;
    const char *cnn1_path = NULL;
    const char *cnn2_path = NULL;
    float minsize = 24.0f;
    float thr = 0.0f;
    int thr_set = 0;
    int quiet = 0;

    const char **files = (const char **)malloc((size_t)argc * sizeof(char *));
    int nfiles = 0;
    if (!files) return 1;

    for (int i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "-h") || !strcmp(argv[i], "--help")) {
            usage(argv[0]); free(files); return 0;
        } else if (!strcmp(argv[i], "--mode") && i + 1 < argc) {
            mode = argv[++i];
        } else if (!strcmp(argv[i], "--cascade") && i + 1 < argc) {
            cas_path = argv[++i];
        } else if (!strcmp(argv[i], "--reg") && i + 1 < argc) {
            reg_path = argv[++i];
        } else if (!strcmp(argv[i], "--cnn1") && i + 1 < argc) {
            cnn1_path = argv[++i];
        } else if (!strcmp(argv[i], "--cnn2") && i + 1 < argc) {
            cnn2_path = argv[++i];
        } else if (!strcmp(argv[i], "--minsize") && i + 1 < argc) {
            minsize = (float)atof(argv[++i]);
        } else if (!strcmp(argv[i], "--thr") && i + 1 < argc) {
            thr = (float)atof(argv[++i]); thr_set = 1;
        } else if (!strcmp(argv[i], "-q") || !strcmp(argv[i], "--quiet")) {
            quiet = 1;
        } else if (argv[i][0] == '-') {
            fprintf(stderr, "Unknown option: %s\n", argv[i]);
            usage(argv[0]); free(files); return 1;
        } else {
            files[nfiles++] = argv[i];
        }
    }
    if (nfiles == 0) { usage(argv[0]); free(files); return 1; }

    int use_core = !strcmp(mode, "core");
    if (!thr_set) thr = use_core ? 3.0f : 0.0f;

    size_t csz = 0, rsz = 0, m1sz = 0, m2sz = 0;
    void *cas_raw = load_file_bytes(cas_path, &csz);
    if (!cas_raw) { free(files); return 1; }
    void *cas = malloc(csz);
    if (!cas) { free(cas_raw); free(files); return 1; }

    void *reg = NULL, *cnn1 = NULL, *cnn2 = NULL;
    PicoPipeConfig cfg = picopipe_cfg_balanced();

    if (use_core) {
        memcpy(cas, cas_raw, csz);
        if (reg_path) {
            reg = load_file_bytes(reg_path, &rsz);
            if (!reg) { free(cas_raw); free(cas); free(files); return 1; }
        }
    } else if (!strcmp(mode, "fast")) {
        cfg = picopipe_cfg_fast();
        if (!picopipe_patch_cascade(cas_raw, csz, cas, csz, 0, -1.5f, 18)) return 1;
        cnn1 = load_file_bytes(cnn1_path ? cnn1_path : "tools/cnn/micro32_s.pcnn", &m1sz);
    } else if (!strcmp(mode, "balanced")) {
        cfg = picopipe_cfg_balanced();
        if (!picopipe_patch_cascade(cas_raw, csz, cas, csz, 0, -1.5f, 18)) return 1;
        cnn1 = load_file_bytes(cnn1_path ? cnn1_path : "tools/cnn/microv2_s.pcnn", &m1sz);
    } else if (!strcmp(mode, "accurate")) {
        cfg = picopipe_cfg_accurate();
        if (!picopipe_patch_cascade(cas_raw, csz, cas, csz, 240, -2.0f, 18)) return 1;
        cnn1 = load_file_bytes(cnn1_path ? cnn1_path : "tools/cnn/micro32_s.pcnn", &m1sz);
        cnn2 = load_file_bytes(cnn2_path ? cnn2_path : "tools/cnn/microv2_s.pcnn", &m2sz);
    } else {
        fprintf(stderr, "Unknown --mode '%s' (expected core|fast|balanced|accurate)\n", mode);
        free(cas_raw); free(cas); free(files); return 1;
    }

    if (!use_core) {
        if (!cnn1 || !picocnn_validate(cnn1, m1sz) || (cnn2 && !picocnn_validate(cnn2, m2sz))) {
            fprintf(stderr, "Failed to load/validate .pcnn model(s)\n");
            free(cas_raw); free(cas); free(cnn1); free(cnn2); free(files); return 1;
        }
        cfg.minsize = minsize;
        cfg.min_score = thr;
    }

    PicoPipeWork work;
    memset(&work, 0, sizeof(work));
    if (!use_core && !picopipe_work_init(&work, 1080, 1920, cfg.pad_frac, cnn1, cnn2)) {
        fprintf(stderr, "Failed to allocate workspace\n");
        free(cas_raw); free(cas); free(cnn1); free(cnn2); free(files); return 1;
    }

    float rcsq[4 * 4096];
    PicoPipeDet dets[256];
    double tot_ms = 0.0;
    int tot_faces = 0;

    for (int fi = 0; fi < nfiles; ++fi) {
        uint8_t *pix = NULL; int h = 0, w = 0;
        if (!decode_jpeg_gray(files[fi], &pix, &h, &w)) continue;
        double t0 = now_ms();
        int n = 0;
        if (use_core) {
            int raw = find_objects(rcsq, 4096, cas, 0.0f, pix, h, w, w,
                                   1.1f, 0.1f, minsize, (float)(h < w ? h : w));
            raw = cluster_detections(rcsq, raw);
            for (int i = 0; i < raw; ++i) {
                float q = rcsq[4 * i + 3];
                if (q < thr) continue;
                float r = rcsq[4 * i + 0], c = rcsq[4 * i + 1];
                float bh = rcsq[4 * i + 2], bw = rcsq[4 * i + 2];
                if (reg) picoreg_refine(reg, pix, h, w, w, &r, &c, &bh, &bw);
                printf("%s\t%.1f\t%.1f\t%.1f\t%.1f\t%.3f\n",
                       files[fi], c - 0.5f * bw, r - 0.5f * bh, bw, bh, q);
                n++;
            }
        } else {
            int mn = h < w ? h : w;
            int pad = cfg.pad_frac > 0.0f ? (int)(cfg.pad_frac * (float)mn + 0.5f) : 0;
            if (cfg.pad_frac > 0.0f && pad < 16) pad = 16;
            size_t need = (size_t)(h + 2 * pad) * (size_t)(w + 2 * pad);
            if (need > work.pad_cap) {
                free(work.pad_buf);
                work.pad_buf = (uint8_t *)malloc(need);
                work.pad_cap = work.pad_buf ? need : 0;
            }
            n = picopipe_detect(&cfg, cas, cnn1, cnn2, pix, h, w, w, &work, dets, 256);
            for (int i = 0; i < n; ++i) {
                printf("%s\t%.1f\t%.1f\t%.1f\t%.1f\t%.3f\n",
                       files[fi],
                       dets[i].c - 0.5f * dets[i].w,
                       dets[i].r - 0.5f * dets[i].h,
                       dets[i].w, dets[i].h, dets[i].score);
            }
        }
        double dt = now_ms() - t0;
        tot_ms += dt;
        tot_faces += n;
        free(pix);
    }

    if (!quiet) {
        fprintf(stderr, "pico_detect [%s]: %d image(s), %d face(s), %.2f ms total (%.2f ms/img)\n",
                mode, nfiles, tot_faces, tot_ms, nfiles > 0 ? tot_ms / nfiles : 0.0);
    }

    picopipe_work_free(&work);
    free(cas_raw); free(cas); free(reg); free(cnn1); free(cnn2); free(files);
    return 0;
}

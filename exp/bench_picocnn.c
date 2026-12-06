/*
 * exp/bench_picocnn.c — Strict Pure-C11 parity verifier & single-core wall-clock
 * CPU benchmark for tools/picocnn.h paired with core/picornt.c.
 *
 * Modes:
 *   1. FDDB Stage-2 benchmark & score dump (verify bit-exact parity vs PyTorch INT8):
 *      ./exp/bench_picocnn --mode fddb --props P.bin --cnn tools/micro32_s.pcnn \
 *          [--cnn2 exp/models/micro48_l.pcnn --prune-thr -2.5] --out-scores S.bin
 *   2. End-to-end 640x480 webcam-style throughput benchmark (Stage-1 pico + Stage-2 picocnn):
 *      ./exp/bench_picocnn --mode webcam --cascade core/facefinder --cnn tools/micro32_s.pcnn \
 *          --dataset datasets/caltechfaces --split bench/splits/caltech_test_1000.txt \
 *          --minsize 100 --scalefactor 1.2 --thr-shift -1.5 --pad-frac 0.0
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
#include "picocnn.h"

#define V6_SENTINEL (-1073741824)
#define MAX_DETS 4096

typedef struct { int32_t img_idx; float r, c, s, q; } PropRec;

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static void *load_file_bytes(const char *path, size_t *out_sz) {
    FILE *f = fopen(path, "rb");
    if (!f) { perror(path); return NULL; }
    fseek(f, 0, SEEK_END);
    long sz = ftell(f);
    rewind(f);
    if (sz <= 0) { fclose(f); return NULL; }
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

static uint8_t *resize_gray(const uint8_t *src, int sh, int sw, int dh, int dw) {
    uint8_t *dst = (uint8_t *)malloc((size_t)dh * (size_t)dw);
    float sy = (float)sh / (float)dh, sx = (float)sw / (float)dw;
    for (int y = 0; y < dh; ++y) {
        float fy = ((float)y + 0.5f) * sy - 0.5f;
        if (fy < 0.0f) fy = 0.0f;
        if (fy > (float)(sh - 1)) fy = (float)(sh - 1);
        int y0 = (int)fy, y1 = (y0 + 1 < sh) ? (y0 + 1) : (sh - 1);
        float wy = fy - (float)y0;
        for (int x = 0; x < dw; ++x) {
            float fx = ((float)x + 0.5f) * sx - 0.5f;
            if (fx < 0.0f) fx = 0.0f;
            if (fx > (float)(sw - 1)) fx = (float)(sw - 1);
            int x0 = (int)fx, x1 = (x0 + 1 < sw) ? (x0 + 1) : (sw - 1);
            float wx = fx - (float)x0;
            float v = (1.0f - wy) * ((1.0f - wx) * src[y0*sw + x0] + wx * src[y0*sw + x1])
                    + wy * ((1.0f - wx) * src[y1*sw + x0] + wx * src[y1*sw + x1]);
            int iv = (int)(v + 0.5f);
            dst[y * dw + x] = (uint8_t)(iv < 0 ? 0 : (iv > 255 ? 255 : iv));
        }
    }
    return dst;
}

static int run_fddb_mode(
    const char *props_path, const char *fddb_dir,
    const void *cnn1, const void *cnn2, float prune_thr,
    const char *out_scores, const char *out_props_kept, int limit_imgs)
{
    FILE *fp = fopen(props_path, "rb");
    if (!fp) { perror(props_path); return 1; }
    int32_t nprops = 0;
    if (fread(&nprops, 4, 1, fp) != 1 || nprops <= 0) return 1;
    PropRec *props = (PropRec *)malloc((size_t)nprops * sizeof(PropRec));
    if (fread(props, sizeof(PropRec), (size_t)nprops, fp) != (size_t)nprops) return 1;
    fclose(fp);

    /* Load FDDB image paths & decode all images into RAM before timing */
    char (*relpaths)[128] = (char (*)[128])calloc(4096, 128);
    int nimgs = 0;
    for (int fd = 1; fd <= 10; ++fd) {
        char path[256];
        snprintf(path, sizeof(path), "%s/FDDB-folds/FDDB-fold-%02d-ellipseList.txt", fddb_dir, fd);
        FILE *f = fopen(path, "r"); if (!f) { perror(path); return 1; }
        char line[256];
        while (fgets(line, sizeof(line), f)) {
            char *nl = strchr(line, '\n'); if (nl) *nl = '\0';
            nl = strchr(line, '\r'); if (nl) *nl = '\0';
            if (!line[0]) continue;
            snprintf(relpaths[nimgs++], 128, "%.127s", line);
            if (!fgets(line, sizeof(line), f)) break;
            int nf = atoi(line);
            for (int k = 0; k < nf; ++k) if (!fgets(line, sizeof(line), f)) break;
        }
        fclose(f);
    }
    if (limit_imgs > 0 && limit_imgs < nimgs) nimgs = limit_imgs;

    uint8_t **pixs = (uint8_t **)calloc((size_t)nimgs, sizeof(uint8_t *));
    int *hs = (int *)calloc((size_t)nimgs, sizeof(int));
    int *ws = (int *)calloc((size_t)nimgs, sizeof(int));
    for (int i = 0; i < nimgs; ++i) {
        char jpath[512];
        snprintf(jpath, sizeof(jpath), "%s/originalPics/%s.jpg", fddb_dir, relpaths[i]);
        if (!decode_jpeg_gray(jpath, &pixs[i], &hs[i], &ws[i])) {
            fprintf(stderr, "Failed to decode %s\n", jpath);
            return 1;
        }
    }

    size_t sc1_n = picocnn_scratch_floats(cnn1);
    size_t sc2_n = cnn2 ? picocnn_scratch_floats(cnn2) : 0;
    size_t sc_n = sc1_n > sc2_n ? sc1_n : sc2_n;
    float *scratch = (float *)malloc(sc_n * sizeof(float));

    float *scores_out = out_scores ? (float *)malloc((size_t)nprops * 5u * sizeof(float)) : NULL;
    PropRec *kept_props = out_props_kept ? (PropRec *)malloc((size_t)nprops * sizeof(PropRec)) : NULL;

    int32_t eval1 = 0, eval2 = 0, n_out = 0;
    double t0 = now_sec();
    for (int p = 0; p < nprops; ++p) {
        int id = props[p].img_idx;
        if (id < 0 || id >= nimgs) continue;
        float lg = 0.0f, nr = 0.0f, nc = 0.0f, nh = 0.0f, nw = 0.0f;
        picocnn_eval_proposal(cnn1, pixs[id], hs[id], ws[id], ws[id],
                              props[p].r, props[p].c, props[p].s,
                              scratch, &lg, &nr, &nc, &nh, &nw);
        eval1++;
        if (cnn2) {
            if (lg < prune_thr) continue;
            picocnn_eval_proposal(cnn2, pixs[id], hs[id], ws[id], ws[id],
                                  props[p].r, props[p].c, props[p].s,
                                  scratch, &lg, &nr, &nc, &nh, &nw);
            eval2++;
        }
        if (scores_out) {
            /* Convert refined box back to relative [logit, dr, dc, dlog_h, dlog_w] for fddb_eval_stage2 */
            float s = props[p].s;
            scores_out[5u * (size_t)n_out + 0] = lg;
            scores_out[5u * (size_t)n_out + 1] = (nr - props[p].r) / s;
            scores_out[5u * (size_t)n_out + 2] = (nc - props[p].c) / s;
            scores_out[5u * (size_t)n_out + 3] = logf(nh / s);
            scores_out[5u * (size_t)n_out + 4] = logf(nw / s);
        }
        if (kept_props) kept_props[n_out] = props[p];
        n_out++;
    }
    double dt_ms = 1000.0 * (now_sec() - t0);

    printf("Pure-C11 Stage-2 FDDB (%d imgs): eval1=%d (%.1f/img) eval2=%d (%.1f/img) | "
           "total=%.1f ms | %.3f ms/img | %.1f us/crop1 | scratch=%.1f KB\n",
           nimgs, eval1, (double)eval1 / nimgs, eval2, (double)eval2 / nimgs,
           dt_ms, dt_ms / nimgs,
           eval1 > 0 ? (1000.0 * dt_ms / (double)eval1) : 0.0,
           (double)(sc_n * sizeof(float)) / 1024.0);

    if (out_scores) {
        FILE *fo = fopen(out_scores, "wb");
        if (fo) { fwrite(scores_out, sizeof(float), (size_t)n_out * 5u, fo); fclose(fo); }
    }
    if (out_props_kept) {
        FILE *fo = fopen(out_props_kept, "wb");
        if (fo) {
            fwrite(&n_out, 4, 1, fo);
            fwrite(kept_props, sizeof(PropRec), (size_t)n_out, fo);
            fclose(fo);
        }
    }

    for (int i = 0; i < nimgs; ++i) free(pixs[i]);
    free(pixs); free(hs); free(ws); free(relpaths);
    free(props); free(scratch); free(scores_out); free(kept_props);
    return 0;
}

static int run_webcam_mode(
    const char *cas_path, const void *cnn1,
    const char *dataset_dir, const char *split_path,
    float minsize, float scalefactor, float thr_shift, int limit_imgs)
{
    size_t cas_sz = 0;
    uint8_t *cas = (uint8_t *)load_file_bytes(cas_path, &cas_sz);
    if (!cas) return 1;
    if (thr_shift != 0.0f) {
        int32_t *hdr = (int32_t *)cas;
        int nt = hdr[3], scale = hdr[4];
        int32_t dthr = (int32_t)llround((double)thr_shift * (double)scale);
        for (int t = 18; t < nt; ++t) {
            int32_t *pt = (int32_t *)(cas + 24 + (size_t)t * 448u + 444u);
            if (*pt > V6_SENTINEL / 2) *pt += dthr;
        }
    }

    FILE *sf = fopen(split_path, "r");
    if (!sf) { perror(split_path); free(cas); return 1; }
    uint8_t **imgs = (uint8_t **)calloc(2048, sizeof(uint8_t *));
    int nimgs = 0;
    char name[128];
    while (fscanf(sf, "%127s", name) == 1 && nimgs < 2048) {
        if (limit_imgs > 0 && nimgs >= limit_imgs) break;
        char path[512];
        snprintf(path, sizeof(path), "%s/%s", dataset_dir, name);
        uint8_t *raw = NULL; int h = 0, w = 0;
        if (!decode_jpeg_gray(path, &raw, &h, &w)) continue;
        imgs[nimgs++] = resize_gray(raw, h, w, 480, 640);
        free(raw);
    }
    fclose(sf);

    size_t sc_n = picocnn_scratch_floats(cnn1);
    float *scratch = (float *)malloc(sc_n * sizeof(float));
    float rcsq[4 * MAX_DETS];
    double t_s1 = 0.0, t_s2 = 0.0;
    long long tot_props = 0, tot_faces = 0;

    for (int i = 0; i < nimgs; ++i) {
        double t0 = now_sec();
        int nd = find_objects(rcsq, MAX_DETS, cas, 0.0f, imgs[i], 480, 640, 640,
                              scalefactor, 0.1f, minsize, 480.0f);
        nd = cluster_detections(rcsq, nd);
        double t1 = now_sec();
        t_s1 += (t1 - t0);
        tot_props += nd;
        for (int d = 0; d < nd; ++d) {
            float lg = 0.0f, nr = 0.0f, nc = 0.0f, nh = 0.0f, nw = 0.0f;
            picocnn_eval_proposal(cnn1, imgs[i], 480, 640, 640,
                                  rcsq[4*d+0], rcsq[4*d+1], rcsq[4*d+2],
                                  scratch, &lg, &nr, &nc, &nh, &nw);
            if (lg > 0.0f) tot_faces++;
        }
        t_s2 += (now_sec() - t1);
    }

    double tot_ms = 1000.0 * (t_s1 + t_s2);
    printf("640x480 End-to-End (%d imgs, min=%.0f s=%.2f thr=%.1f): "
           "Stage1=%.3f ms/img | Stage2=%.3f ms/img (%.2f props/img, %.2f faces/img) | "
           "Total=%.3f ms/img (%.0f FPS, 1 core)\n",
           nimgs, minsize, scalefactor, thr_shift,
           1000.0 * t_s1 / nimgs, 1000.0 * t_s2 / nimgs,
           (double)tot_props / nimgs, (double)tot_faces / nimgs,
           tot_ms / nimgs, (double)nimgs / (tot_ms / 1000.0));

    for (int i = 0; i < nimgs; ++i) free(imgs[i]);
    free(imgs); free(scratch); free(cas);
    return 0;
}

int main(int argc, char **argv) {
    const char *mode = "fddb";
    const char *props_path = NULL, *fddb_dir = "datasets/fddb";
    const char *cnn1_path = NULL, *cnn2_path = NULL;
    const char *out_scores = NULL, *out_props = NULL;
    const char *cas_path = "core/facefinder";
    const char *dataset_dir = "datasets/caltechfaces";
    const char *split_path = "bench/splits/caltech_test_1000.txt";
    float prune_thr = -2.5f, minsize = 100.0f, scalefactor = 1.2f, thr_shift = 0.0f;
    int limit_imgs = 0;

    for (int i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "--mode") && i+1 < argc) mode = argv[++i];
        else if (!strcmp(argv[i], "--props") && i+1 < argc) props_path = argv[++i];
        else if (!strcmp(argv[i], "--fddb") && i+1 < argc) fddb_dir = argv[++i];
        else if (!strcmp(argv[i], "--cnn") && i+1 < argc) cnn1_path = argv[++i];
        else if (!strcmp(argv[i], "--cnn2") && i+1 < argc) cnn2_path = argv[++i];
        else if (!strcmp(argv[i], "--prune-thr") && i+1 < argc) prune_thr = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--out-scores") && i+1 < argc) out_scores = argv[++i];
        else if (!strcmp(argv[i], "--out-props") && i+1 < argc) out_props = argv[++i];
        else if (!strcmp(argv[i], "--cascade") && i+1 < argc) cas_path = argv[++i];
        else if (!strcmp(argv[i], "--dataset") && i+1 < argc) dataset_dir = argv[++i];
        else if (!strcmp(argv[i], "--split") && i+1 < argc) split_path = argv[++i];
        else if (!strcmp(argv[i], "--minsize") && i+1 < argc) minsize = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--scalefactor") && i+1 < argc) scalefactor = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--thr-shift") && i+1 < argc) thr_shift = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--limit") && i+1 < argc) limit_imgs = atoi(argv[++i]);
    }
    if (!cnn1_path) { fprintf(stderr, "ERROR: --cnn required\n"); return 1; }

    size_t sz1 = 0, sz2 = 0;
    void *cnn1 = load_file_bytes(cnn1_path, &sz1);
    if (!cnn1 || !picocnn_validate(cnn1, sz1)) {
        fprintf(stderr, "ERROR: invalid .pcnn '%s'\n", cnn1_path);
        free(cnn1); return 1;
    }
    void *cnn2 = NULL;
    if (cnn2_path) {
        cnn2 = load_file_bytes(cnn2_path, &sz2);
        if (!cnn2 || !picocnn_validate(cnn2, sz2)) {
            fprintf(stderr, "ERROR: invalid .pcnn '%s'\n", cnn2_path);
            free(cnn1); free(cnn2); return 1;
        }
    }

    int rc = 0;
    if (!strcmp(mode, "fddb")) {
        if (!props_path) { fprintf(stderr, "ERROR: --props required in fddb mode\n"); rc = 1; }
        else rc = run_fddb_mode(props_path, fddb_dir, cnn1, cnn2, prune_thr, out_scores, out_props, limit_imgs);
    } else if (!strcmp(mode, "webcam")) {
        rc = run_webcam_mode(cas_path, cnn1, dataset_dir, split_path, minsize, scalefactor, thr_shift, limit_imgs);
    } else {
        fprintf(stderr, "ERROR: unknown mode '%s'\n", mode);
        rc = 1;
    }

    free(cnn1); free(cnn2);
    return rc;
}

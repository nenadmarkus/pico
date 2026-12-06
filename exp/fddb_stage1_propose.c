/*
 * exp/fddb_stage1_propose.c — Run Stage-1 pico region proposals over all 2,845 FDDB
 * images (with optional threshold loosening / early tree truncation) and extract
 * exact 48x48 grayscale bilinear crops (span=1.25*s) matching FaceTeacherCNN.
 */
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <jpeglib.h>
#include "picornt.h"

#define MAX_DETS 8192
#define V6_SENTINEL (-1073741824)
#define MIN(a,b) ((a)<(b)?(a):(b))
#define MAX(a,b) ((a)>(b)?(a):(b))

typedef struct { int32_t img_idx; float r, c, s, q; } PropRec;

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static int decode_jpeg_gray(const char *path, uint8_t **out_pix, int *oh, int *ow) {
    FILE *f = fopen(path, "rb");
    if (!f) return 0;
    struct jpeg_decompress_struct cinfo;
    struct jpeg_error_mgr jerr;
    cinfo.err = jpeg_std_error(&jerr);
    jpeg_create_decompress(&cinfo);
    jpeg_stdio_src(&cinfo, f);
    if (jpeg_read_header(&cinfo, TRUE) != JPEG_HEADER_OK) { jpeg_destroy_decompress(&cinfo); fclose(f); return 0; }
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

static void extract_crop_48(const uint8_t *img, int h, int w, float r, float c, float s, float span, uint8_t out[48 * 48]) {
    float side = MAX(4.0f, s * span);
    float half = 0.5f * side;
    float r0 = r - half, c0 = c - half;
    float step = side / 47.0f;
    for (int y = 0; y < 48; ++y) {
        float fy = r0 + y * step;
        if (fy < 0.0f) fy = 0.0f;
        if (fy > (float)h - 1.001f) fy = (float)h - 1.001f;
        int y0 = (int)fy, y1 = MIN(h - 1, y0 + 1);
        float wy = fy - (float)y0;
        for (int x = 0; x < 48; ++x) {
            float fx = c0 + x * step;
            if (fx < 0.0f) fx = 0.0f;
            if (fx > (float)w - 1.001f) fx = (float)w - 1.001f;
            int x0 = (int)fx, x1 = MIN(w - 1, x0 + 1);
            float wx = fx - (float)x0;
            float v = (1.0f - wy) * ((1.0f - wx) * img[y0*w + x0] + wx * img[y0*w + x1])
                    + wy * ((1.0f - wx) * img[y1*w + x0] + wx * img[y1*w + x1]);
            int iv = (int)(v + 0.5f);
            out[y * 48 + x] = (uint8_t)(iv < 0 ? 0 : (iv > 255 ? 255 : iv));
        }
    }
}

static int cmp_prop_q_desc(const void *a, const void *b) {
    float qa = ((const PropRec *)a)->q, qb = ((const PropRec *)b)->q;
    return (qb > qa) - (qb < qa);
}

static float sq_iou(const PropRec *a, const PropRec *b) {
    float ax1 = a->c - 0.5f * a->s, ay1 = a->r - 0.5f * a->s;
    float ax2 = a->c + 0.5f * a->s, ay2 = a->r + 0.5f * a->s;
    float bx1 = b->c - 0.5f * b->s, by1 = b->r - 0.5f * b->s;
    float bx2 = b->c + 0.5f * b->s, by2 = b->r + 0.5f * b->s;
    float ix1 = ax1 > bx1 ? ax1 : bx1, iy1 = ay1 > by1 ? ay1 : by1;
    float ix2 = ax2 < bx2 ? ax2 : bx2, iy2 = ay2 < by2 ? ay2 : by2;
    if (ix2 <= ix1 || iy2 <= iy1) return 0.0f;
    float inter = (ix2 - ix1) * (iy2 - iy1);
    float ua = a->s * a->s + b->s * b->s - inter;
    return ua > 0.0f ? inter / ua : 0.0f;
}

/* Non-transitive greedy Peak-NMS: avoids single-linkage chaining in dense Stage-1 proposals. */
static int peak_nms_props(PropRec *arr, int n, float nms_iou, int max_keep) {
    if (n <= 1) return n;
    qsort(arr, (size_t)n, sizeof(PropRec), cmp_prop_q_desc);
    uint8_t *sup = (uint8_t *)calloc((size_t)n, 1);
    int kept = 0;
    for (int i = 0; i < n && kept < max_keep; ++i) {
        if (sup[i]) continue;
        /* Average very tight neighbors (IoU > 0.65) for sub-stride localization without chaining */
        double sr = arr[i].r, sc = arr[i].c, ss = arr[i].s, sw = 1.0;
        double qsum = arr[i].q;
        for (int j = i + 1; j < n; ++j) {
            if (sup[j]) continue;
            float ov = sq_iou(&arr[i], &arr[j]);
            if (ov > nms_iou) {
                sup[j] = 1;
                if (ov > 0.65f) {
                    sr += arr[j].r; sc += arr[j].c; ss += arr[j].s; sw += 1.0;
                    if (arr[j].q > 0.0f) qsum += 0.25 * arr[j].q;
                }
            }
        }
        arr[kept] = arr[i];
        arr[kept].r = (float)(sr / sw);
        arr[kept].c = (float)(sc / sw);
        arr[kept].s = (float)(ss / sw);
        arr[kept].q = (float)qsum;
        kept++;
    }
    free(sup);
    qsort(arr, (size_t)kept, sizeof(PropRec), cmp_prop_q_desc);
    return kept;
}

static uint8_t *load_and_patch_cascade(const char *path, int max_trees, float thr_shift, int thr_start, int *out_nt) {
    FILE *fc = fopen(path, "rb"); if (!fc) { perror(path); return NULL; }
    fseek(fc, 0, SEEK_END); long csz = ftell(fc); rewind(fc);
    uint8_t *cas = (uint8_t *)malloc((size_t)csz);
    if (fread(cas, 1, (size_t)csz, fc) != (size_t)csz) { fclose(fc); free(cas); return NULL; }
    fclose(fc);
    int32_t *hdr = (int32_t *)cas;
    int orig_nt = hdr[3];
    int32_t scale = hdr[4];
    if (max_trees > 0 && max_trees < orig_nt) hdr[3] = max_trees;
    int nt = hdr[3];
    if (thr_shift != 0.0f) {
        int32_t dthr = (int32_t)llround((double)thr_shift * (double)scale);
        for (int t = thr_start; t < nt; ++t) {
            int32_t *pt = (int32_t *)(cas + 24 + (size_t)t * 448u + 444u);
            if (*pt > V6_SENTINEL / 2) *pt += dthr;
        }
    }
    *out_nt = nt;
    return cas;
}

int main(int argc, char **argv) {
    const char *cas_path = "core/facefinder";
    const char *cas2_path = NULL;
    const char *fddb_dir = "datasets/fddb";
    const char *out_props = NULL;
    const char *out_crops = NULL;
    float minsize = 24.0f, scalefactor = 1.1f, stridefactor = 0.1f;
    float thr_shift = 0.0f, thr_shift2 = 0.0f;
    int thr_start = 18;
    int max_trees = 0, max_trees2 = 0;
    int top_k = 100;
    float tilt = 0.0f; /* if > 0, run angles {0, +tilt, 1-tilt} on cascade 1 */
    float tilt_minsize = 0.0f; /* if > 0, restrict tilt pass to s >= tilt_minsize */
    float peak_nms = 0.0f; /* if > 0, use non-transitive Peak-NMS instead of cluster_detections */
    float pad_frac = 0.0f; /* if > 0, edge-replicate pad border by pad_frac * min(h,w) */

    for (int i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "--cascade") && i+1 < argc) cas_path = argv[++i];
        else if (!strcmp(argv[i], "--cascade2") && i+1 < argc) cas2_path = argv[++i];
        else if (!strcmp(argv[i], "--fddb") && i+1 < argc) fddb_dir = argv[++i];
        else if (!strcmp(argv[i], "--out-props") && i+1 < argc) out_props = argv[++i];
        else if (!strcmp(argv[i], "--out-crops") && i+1 < argc) out_crops = argv[++i];
        else if (!strcmp(argv[i], "--minsize") && i+1 < argc) minsize = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--scalefactor") && i+1 < argc) scalefactor = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--stridefactor") && i+1 < argc) stridefactor = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--thr-shift") && i+1 < argc) thr_shift = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--thr-shift2") && i+1 < argc) thr_shift2 = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--thr-start") && i+1 < argc) thr_start = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--max-trees") && i+1 < argc) max_trees = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--max-trees2") && i+1 < argc) max_trees2 = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--top-k") && i+1 < argc) top_k = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--tilt") && i+1 < argc) tilt = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--tilt-minsize") && i+1 < argc) tilt_minsize = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--peak-nms") && i+1 < argc) peak_nms = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--pad-frac") && i+1 < argc) pad_frac = (float)atof(argv[++i]);
    }
    if (!out_props) {
        fprintf(stderr, "Usage: %s --out-props P [--out-crops C] [options]\n", argv[0]);
        return 1;
    }

    int nt = 0, nt2 = 0;
    uint8_t *cas = load_and_patch_cascade(cas_path, max_trees, thr_shift, thr_start, &nt);
    if (!cas) return 1;
    uint8_t *cas2 = NULL;
    if (cas2_path) {
        cas2 = load_and_patch_cascade(cas2_path, max_trees2, thr_shift2, thr_start, &nt2);
        if (!cas2) return 1;
    }

    /* Load FDDB image list (exact same fold 1..10 order as bench_fddb.c) */
    char (*relpaths)[128] = (char (*)[128])calloc(4096, 128);
    int nimgs = 0;
    for (int fd = 1; fd <= 10; ++fd) {
        char fp[256];
        snprintf(fp, sizeof(fp), "%s/FDDB-folds/FDDB-fold-%02d-ellipseList.txt", fddb_dir, fd);
        FILE *f = fopen(fp, "r"); if (!f) { perror(fp); return 1; }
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

    /* Pre-decode FDDB images */
    uint8_t **pixs = (uint8_t **)calloc((size_t)nimgs, sizeof(uint8_t *));
    int *hs = (int *)calloc((size_t)nimgs, sizeof(int));
    int *ws = (int *)calloc((size_t)nimgs, sizeof(int));
    for (int i = 0; i < nimgs; ++i) {
        char path[512];
        snprintf(path, sizeof(path), "%s/originalPics/%s.jpg", fddb_dir, relpaths[i]);
        if (!decode_jpeg_gray(path, &pixs[i], &hs[i], &ws[i])) { fprintf(stderr, "fail %s\n", path); return 1; }
    }

    FILE *fp_out = fopen(out_props, "wb");
    FILE *fc_out = out_crops ? fopen(out_crops, "wb") : NULL;
    int32_t placeholder = 0;
    fwrite(&placeholder, 4, 1, fp_out);

    float rcsq[4 * MAX_DETS];
    PropRec tmp[MAX_DETS];
    uint8_t crop48[48 * 48];
    double t_find = 0.0, t_clus = 0.0, t_crop = 0.0;
    int32_t total_props = 0;
    long long raw_dets_tot = 0;

    for (int i = 0; i < nimgs; ++i) {
        int h = hs[i], w = ws[i];
        int pad = 0;
        uint8_t *scan_pix = pixs[i];
        int sh = h, sw = w;
        if (pad_frac > 0.0f) {
            int mn = h < w ? h : w;
            pad = (int)(pad_frac * (float)mn + 0.5f);
            if (pad < 16) pad = 16;
            sh = h + 2 * pad;
            sw = w + 2 * pad;
            scan_pix = (uint8_t *)malloc((size_t)sh * (size_t)sw);
            for (int y = 0; y < sh; ++y) {
                int sy = y - pad;
                if (sy < 0) sy = 0; else if (sy >= h) sy = h - 1;
                const uint8_t *src = pixs[i] + (size_t)sy * (size_t)w;
                uint8_t *dst = scan_pix + (size_t)y * (size_t)sw;
                memset(dst, src[0], (size_t)pad);
                memcpy(dst + pad, src, (size_t)w);
                memset(dst + pad + w, src[w - 1], (size_t)pad);
            }
        }
        float mx = (pad > 0) ? MIN((float)(sh < sw ? sh : sw) - 2.0f, 1.15f * (float)(h < w ? h : w))
                             : (float)(h < w ? h : w);
        double t0 = now_sec();
        int nd = 0;
        float angs[3] = {0.0f, tilt, 1.0f - tilt};
        int na = (tilt > 0.0f) ? 3 : 1;
        for (int ai = 0; ai < na; ++ai) {
            float msz = (ai == 0 || tilt_minsize <= minsize) ? minsize : tilt_minsize;
            if (nd < MAX_DETS && msz <= mx)
                nd += find_objects(&rcsq[4*nd], MAX_DETS - nd, cas, angs[ai], scan_pix, sh, sw, sw,
                                   scalefactor, stridefactor, msz, mx);
        }
        if (cas2) {
            if (nd < MAX_DETS)
                nd += find_objects(&rcsq[4*nd], MAX_DETS - nd, cas2, 0.0f, scan_pix, sh, sw, sw,
                                   scalefactor, stridefactor, minsize, mx);
            uint8_t *flip = (uint8_t *)malloc((size_t)sh * (size_t)sw);
            for (int y = 0; y < sh; ++y) {
                const uint8_t *src = scan_pix + (size_t)y * (size_t)sw;
                uint8_t *dst = flip + (size_t)y * (size_t)sw;
                for (int x = 0; x < sw; ++x) dst[x] = src[sw - 1 - x];
            }
            if (nd < MAX_DETS) {
                int nf = find_objects(&rcsq[4*nd], MAX_DETS - nd, cas2, 0.0f, flip, sh, sw, sw,
                                      scalefactor, stridefactor, minsize, mx);
                for (int k = 0; k < nf; ++k) rcsq[4*(nd + k) + 1] = (float)(sw - 1) - rcsq[4*(nd + k) + 1];
                nd += nf;
            }
            free(flip);
        }
        if (pad > 0) {
            free(scan_pix);
            int wnd = 0;
            for (int k = 0; k < nd; ++k) {
                float r = rcsq[4*k + 0] - (float)pad;
                float c = rcsq[4*k + 1] - (float)pad;
                float s = rcsq[4*k + 2];
                float q = rcsq[4*k + 3];
                /* Keep windows centered inside or slightly over the original image border */
                if (r >= -0.15f * s && r <= (float)h + 0.15f * s &&
                    c >= -0.15f * s && c <= (float)w + 0.15f * s) {
                    rcsq[4*wnd + 0] = r;
                    rcsq[4*wnd + 1] = c;
                    rcsq[4*wnd + 2] = s;
                    rcsq[4*wnd + 3] = q;
                    wnd++;
                }
            }
            nd = wnd;
        }
        double t1 = now_sec();
        raw_dets_tot += nd;
        if (peak_nms > 0.0f) {
            for (int d = 0; d < nd; ++d)
                tmp[d] = (PropRec){ i, rcsq[4*d+0], rcsq[4*d+1], rcsq[4*d+2], rcsq[4*d+3] };
            nd = peak_nms_props(tmp, nd, peak_nms, top_k);
        } else {
            nd = cluster_detections(rcsq, nd);
            for (int d = 0; d < nd; ++d)
                tmp[d] = (PropRec){ i, rcsq[4*d+0], rcsq[4*d+1], rcsq[4*d+2], rcsq[4*d+3] };
            if (nd > top_k) {
                qsort(tmp, (size_t)nd, sizeof(PropRec), cmp_prop_q_desc);
                nd = top_k;
            }
        }
        double t2 = now_sec();
        t_find += (t1 - t0);
        t_clus += (t2 - t1);
        double t3 = now_sec();
        fwrite(tmp, sizeof(PropRec), (size_t)nd, fp_out);
        if (fc_out) {
            for (int d = 0; d < nd; ++d) {
                extract_crop_48(pixs[i], h, w, tmp[d].r, tmp[d].c, tmp[d].s, 1.25f, crop48);
                fwrite(crop48, 1, 48 * 48, fc_out);
            }
        }
        t_crop += (now_sec() - t3);
        total_props += nd;
        free(pixs[i]);
    }
    rewind(fp_out);
    fwrite(&total_props, 4, 1, fp_out);
    fclose(fp_out);
    if (fc_out) fclose(fc_out);
    free(relpaths); free(pixs); free(hs); free(ws); free(cas); free(cas2);

    printf("Stage-1 [%s nt=%d thr_shift=%.2f min=%.0f s=%.2f]: find=%.1f ms clus=%.1f ms crop=%.1f ms | raw=%lld -> props=%d (%.1f/img, %.1f MB crops)\n",
           cas_path, nt, thr_shift, minsize, scalefactor,
           1000.0 * t_find, 1000.0 * t_clus, 1000.0 * t_crop,
           raw_dets_tot, total_props, (double)total_props / (double)nimgs,
           (double)total_props * 2304.0 / 1e6);
    return 0;
}

/*
 * Reproducible speed, memory, and accuracy benchmark harness for pico.
 * Links against core/picornt.c (or any candidate via PICO_SRC) + libjpeg + libm.
 */

#define _POSIX_C_SOURCE 200809L

#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/resource.h>
#include <time.h>

#include <jpeglib.h>

#include "picornt.h"

#define MAX_DETS_PER_IMG 4096

typedef struct {
    float r, c, s;
    int matched;
} GtBox;

typedef struct {
    char name[64];
    GtBox *boxes;
    int nboxes;
    int cap;
} ImageGt;

typedef struct {
    char name[64];
    uint8_t *pixels;
    int nrows;
    int ncols;
    int gt_idx; /* -1 if none */
} GrayImage;

typedef struct {
    int img_idx;
    float r, c, s, q;
} Detection;

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static float box_iou(float r1, float c1, float s1, float r2, float c2, float s2) {
    float rmin = fmaxf(r1 - 0.5f * s1, r2 - 0.5f * s2);
    float rmax = fminf(r1 + 0.5f * s1, r2 + 0.5f * s2);
    float cmin = fmaxf(c1 - 0.5f * s1, c2 - 0.5f * s2);
    float cmax = fminf(c1 + 0.5f * s1, c2 + 0.5f * s2);
    float inter_r = rmax - rmin;
    float inter_c = cmax - cmin;
    if (inter_r <= 0.0f || inter_c <= 0.0f) return 0.0f;
    float inter = inter_r * inter_c;
    float uni = s1 * s1 + s2 * s2 - inter;
    return uni > 0.0f ? inter / uni : 0.0f;
}

static void *load_file_bytes(const char *path, size_t *out_size) {
    FILE *f = fopen(path, "rb");
    if (!f) {
        fprintf(stderr, "ERROR: cannot open '%s': %s\n", path, strerror(errno));
        return NULL;
    }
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

/* Decode JPEG directly to 8-bit grayscale via libjpeg. */
static int decode_jpeg_gray(const char *path, uint8_t **out_pixels, int *out_rows, int *out_cols) {
    FILE *f = fopen(path, "rb");
    if (!f) return 0;

    struct jpeg_decompress_struct cinfo;
    struct jpeg_error_mgr jerr;
    cinfo.err = jpeg_std_error(&jerr);
    jpeg_create_decompress(&cinfo);
    jpeg_stdio_src(&cinfo, f);

    if (jpeg_read_header(&cinfo, TRUE) != JPEG_HEADER_OK) {
        jpeg_destroy_decompress(&cinfo);
        fclose(f);
        return 0;
    }

    int is_cmyk = (cinfo.jpeg_color_space == JCS_CMYK || cinfo.jpeg_color_space == JCS_YCCK);
    if (is_cmyk) {
        cinfo.out_color_space = JCS_CMYK;
    } else {
        cinfo.out_color_space = JCS_GRAYSCALE;
    }

    jpeg_start_decompress(&cinfo);

    int w = (int)cinfo.output_width;
    int h = (int)cinfo.output_height;
    uint8_t *pixels = (uint8_t *)malloc((size_t)w * (size_t)h);
    if (!pixels) {
        jpeg_finish_decompress(&cinfo);
        jpeg_destroy_decompress(&cinfo);
        fclose(f);
        return 0;
    }

    if (!is_cmyk) {
        while (cinfo.output_scanline < cinfo.output_height) {
            JSAMPROW rowptr = pixels + (size_t)cinfo.output_scanline * (size_t)w;
            jpeg_read_scanlines(&cinfo, &rowptr, 1);
        }
    } else {
        uint8_t *rowbuf = (uint8_t *)malloc((size_t)w * 4);
        if (!rowbuf) {
            free(pixels);
            jpeg_finish_decompress(&cinfo);
            jpeg_destroy_decompress(&cinfo);
            fclose(f);
            return 0;
        }
        while (cinfo.output_scanline < cinfo.output_height) {
            int y = (int)cinfo.output_scanline;
            JSAMPROW rowptr = rowbuf;
            jpeg_read_scanlines(&cinfo, &rowptr, 1);
            uint8_t *dst = pixels + (size_t)y * (size_t)w;
            for (int x = 0; x < w; ++x) {
                int c = rowbuf[4 * x + 0];
                int m = rowbuf[4 * x + 1];
                int yv = rowbuf[4 * x + 2];
                int k = rowbuf[4 * x + 3];
                int r = (c * k) / 255;
                int g = (m * k) / 255;
                int b = (yv * k) / 255;
                dst[x] = (uint8_t)((77 * r + 150 * g + 29 * b) >> 8);
            }
        }
        free(rowbuf);
    }

    jpeg_finish_decompress(&cinfo);
    jpeg_destroy_decompress(&cinfo);
    fclose(f);

    *out_pixels = pixels;
    *out_rows = h;
    *out_cols = w;
    return 1;
}

static uint8_t *resize_gray_bilinear(const uint8_t *src, int sh, int sw, int dh, int dw) {
    uint8_t *dst = (uint8_t *)malloc((size_t)dh * (size_t)dw);
    if (!dst) return NULL;
    float sy_scale = (float)sh / (float)dh;
    float sx_scale = (float)sw / (float)dw;
    for (int y = 0; y < dh; ++y) {
        float fy = (y + 0.5f) * sy_scale - 0.5f;
        if (fy < 0.0f) fy = 0.0f;
        if (fy > sh - 1.0f) fy = (float)(sh - 1);
        int y0 = (int)fy;
        int y1 = y0 + 1 < sh ? y0 + 1 : y0;
        float wy = fy - y0;
        for (int x = 0; x < dw; ++x) {
            float fx = (x + 0.5f) * sx_scale - 0.5f;
            if (fx < 0.0f) fx = 0.0f;
            if (fx > sw - 1.0f) fx = (float)(sw - 1);
            int x0 = (int)fx;
            int x1 = x0 + 1 < sw ? x0 + 1 : x0;
            float wx = fx - x0;
            float v00 = src[(size_t)y0 * sw + x0];
            float v01 = src[(size_t)y0 * sw + x1];
            float v10 = src[(size_t)y1 * sw + x0];
            float v11 = src[(size_t)y1 * sw + x1];
            float v = (1.0f - wy) * ((1.0f - wx) * v00 + wx * v01)
                    + wy * ((1.0f - wx) * v10 + wx * v11);
            int iv = (int)(v + 0.5f);
            if (iv < 0) iv = 0;
            if (iv > 255) iv = 255;
            dst[(size_t)y * dw + x] = (uint8_t)iv;
        }
    }
    return dst;
}

static int cmp_gt_name(const void *a, const void *b) {
    return strcmp(((const ImageGt *)a)->name, ((const ImageGt *)b)->name);
}

static int cmp_det_q_desc(const void *a, const void *b) {
    float qa = ((const Detection *)a)->q;
    float qb = ((const Detection *)b)->q;
    if (qb > qa) return 1;
    if (qb < qa) return -1;
    return 0;
}

/* Load Caltech WebFaces ground truth (pico anthropometric box conversion). */
static ImageGt *load_caltech_gt(const char *gt_path, int *out_nimgs) {
    FILE *f = fopen(gt_path, "r");
    if (!f) {
        fprintf(stderr, "ERROR: cannot open GT '%s'\n", gt_path);
        return NULL;
    }

    int cap = 8192;
    int n = 0;
    ImageGt *arr = (ImageGt *)calloc((size_t)cap, sizeof(ImageGt));
    if (!arr) { fclose(f); return NULL; }

    /* Temporary linear lookup by name -> fine for ~7k images if sorted at end,
       use simple open-address hash table to stay O(N). */
    int hcap = 16384;
    int *htab = (int *)malloc((size_t)hcap * sizeof(int));
    for (int i = 0; i < hcap; ++i) htab[i] = -1;

    char line[512];
    while (fgets(line, sizeof(line), f)) {
        char imgname[64];
        double lx, ly, rx, ry, nx, ny, mx, my;
        if (sscanf(line, "%63s %lf %lf %lf %lf %lf %lf %lf %lf",
                   imgname, &lx, &ly, &rx, &ry, &nx, &ny, &mx, &my) != 9) {
            continue;
        }

        /* Hash imgname */
        uint32_t h = 2166136261u;
        for (const char *p = imgname; *p; ++p) {
            h ^= (uint8_t)*p;
            h *= 16777619u;
        }
        int slot = (int)(h & (uint32_t)(hcap - 1));
        int idx = -1;
        while (htab[slot] != -1) {
            if (strcmp(arr[htab[slot]].name, imgname) == 0) {
                idx = htab[slot];
                break;
            }
            slot = (slot + 1) & (hcap - 1);
        }
        if (idx == -1) {
            if (n >= cap) {
                cap *= 2;
                arr = (ImageGt *)realloc(arr, (size_t)cap * sizeof(ImageGt));
            }
            idx = n++;
            memset(&arr[idx], 0, sizeof(ImageGt));
            snprintf(arr[idx].name, sizeof(arr[idx].name), "%s", imgname);
            htab[slot] = idx;
        }

        /* Anthropometric conversion from upstream gen/sample/caltechfaces.py */
        double eyedist = hypot(lx - rx, ly - ry);
        float r = (float)(0.5 * (ly + ry) + 0.25 * eyedist);
        float c = (float)(0.5 * (lx + rx));
        float s = (float)(3.0 * eyedist);

        ImageGt *g = &arr[idx];
        if (g->nboxes >= g->cap) {
            g->cap = g->cap ? g->cap * 2 : 4;
            g->boxes = (GtBox *)realloc(g->boxes, (size_t)g->cap * sizeof(GtBox));
        }
        g->boxes[g->nboxes].r = r;
        g->boxes[g->nboxes].c = c;
        g->boxes[g->nboxes].s = s;
        g->boxes[g->nboxes].matched = 0;
        g->nboxes++;
    }

    free(htab);
    fclose(f);

    qsort(arr, (size_t)n, sizeof(ImageGt), cmp_gt_name);
    *out_nimgs = n;
    return arr;
}

static int find_gt_idx(const ImageGt *gts, int ngts, const char *name) {
    ImageGt key;
    strncpy(key.name, name, sizeof(key.name) - 1);
    key.name[sizeof(key.name) - 1] = '\0';
    const ImageGt *res = (const ImageGt *)bsearch(&key, gts, (size_t)ngts, sizeof(ImageGt), cmp_gt_name);
    return res ? (int)(res - gts) : -1;
}

static long long estimate_windows(int nrows, int ncols, float scalefactor, float stridefactor,
                                  float minsize, float maxsize, int nangles) {
    long long total = 0;
    float s = minsize;
    while (s <= maxsize) {
        float dr = fmaxf(stridefactor * s, 1.0f);
        float r0 = s * 0.5f + 1.0f;
        float r1 = (float)nrows - s * 0.5f - 1.0f;
        float c0 = s * 0.5f + 1.0f;
        float c1 = (float)ncols - s * 0.5f - 1.0f;
        if (r1 >= r0 && c1 >= c0) {
            long long nr = (long long)((r1 - r0) / dr) + 1;
            long long nc = (long long)((c1 - c0) / dr) + 1;
            total += nr * nc * nangles;
        }
        s *= scalefactor;
    }
    return total;
}

typedef struct {
    double ap;
    double recall_at_50fp;
    double recall_at_100fp;
    double recall_at_500fp;
    int total_gt;
    int eligible_gt;
} EvalSummary;

static EvalSummary evaluate_dets(Detection *dets, int ndets,
                                 ImageGt *gts, const GrayImage *imgs, int nimgs,
                                 float iou_thr, float minsize, int print_table) {
    EvalSummary sum = {0};

    /* Count GT faces in evaluated images */
    for (int i = 0; i < nimgs; ++i) {
        int gi = imgs[i].gt_idx;
        if (gi < 0) continue;
        for (int b = 0; b < gts[gi].nboxes; ++b) {
            gts[gi].boxes[b].matched = 0;
            sum.total_gt++;
            if (gts[gi].boxes[b].s >= minsize) sum.eligible_gt++;
        }
    }

    qsort(dets, (size_t)ndets, sizeof(Detection), cmp_det_q_desc);

    uint8_t *is_tp = (uint8_t *)calloc((size_t)(ndets > 0 ? ndets : 1), 1);
    int cum_tp = 0, cum_fp = 0;
    double prev_rec = 0.0;
    double ap = 0.0;

    for (int i = 0; i < ndets; ++i) {
        int gi = imgs[dets[i].img_idx].gt_idx;
        int best_b = -1;
        float best_iou = iou_thr;
        if (gi >= 0) {
            for (int b = 0; b < gts[gi].nboxes; ++b) {
                if (gts[gi].boxes[b].matched) continue;
                float iou = box_iou(dets[i].r, dets[i].c, dets[i].s,
                                    gts[gi].boxes[b].r, gts[gi].boxes[b].c, gts[gi].boxes[b].s);
                if (iou >= best_iou) {
                    best_iou = iou;
                    best_b = b;
                }
            }
        }
        if (best_b >= 0) {
            gts[gi].boxes[best_b].matched = 1;
            is_tp[i] = 1;
            cum_tp++;
        } else {
            cum_fp++;
        }

        double rec = sum.total_gt > 0 ? (double)cum_tp / (double)sum.total_gt : 0.0;
        double prec = (double)cum_tp / (double)(cum_tp + cum_fp);
        if (is_tp[i]) {
            ap += (rec - prev_rec) * prec;
            prev_rec = rec;
        }

        if (cum_fp <= 50) sum.recall_at_50fp = rec;
        if (cum_fp <= 100) sum.recall_at_100fp = rec;
        if (cum_fp <= 500) sum.recall_at_500fp = rec;
    }

    sum.ap = ap;

    if (print_table) {
        const float qthrs[] = {0.0f, 1.0f, 2.0f, 3.0f, 5.0f, 7.5f, 10.0f, 15.0f, 25.0f, 50.0f};
        int nq = (int)(sizeof(qthrs) / sizeof(qthrs[0]));
        printf("\nOperating Points (IoU >= %.2f, total_gt=%d, gt_s>=%.0f=%d):\n",
               iou_thr, sum.total_gt, minsize, sum.eligible_gt);
        printf("  %6s | %6s | %6s | %8s | %8s | %8s | %7s | %6s\n",
               "q_thr", "TP", "FP", "Rec(all)", "Rec(elg)", "Prec", "F1", "FP/img");
        printf("  -------+--------+--------+----------+----------+----------+---------+-------\n");
        for (int qi = 0; qi < nq; ++qi) {
            float qt = qthrs[qi];
            int tp = 0, fp = 0;
            for (int i = 0; i < ndets; ++i) {
                if (dets[i].q < qt) break;
                if (is_tp[i]) tp++;
                else fp++;
            }
            double rec_all = sum.total_gt > 0 ? (double)tp / sum.total_gt : 0.0;
            double rec_elg = sum.eligible_gt > 0 ? (double)tp / sum.eligible_gt : 0.0;
            double prec = (tp + fp) > 0 ? (double)tp / (tp + fp) : 1.0;
            double f1 = (prec + rec_all) > 0.0 ? 2.0 * prec * rec_all / (prec + rec_all) : 0.0;
            printf("  %6.1f | %6d | %6d | %7.2f%% | %7.2f%% | %7.2f%% | %6.2f%% | %6.3f\n",
                   qt, tp, fp, 100.0 * rec_all, 100.0 * rec_elg, 100.0 * prec, 100.0 * f1,
                   nimgs > 0 ? (double)fp / nimgs : 0.0);
        }
    }

    free(is_tp);
    return sum;
}

static void usage(const char *prog) {
    printf("Usage: %s [options]\n", prog);
    printf("  --cascade PATH       Cascade binary (default: bench/cascades/facefinder)\n");
    printf("  --dataset DIR        Dataset image folder (default: datasets/caltechfaces)\n");
    printf("  --gt PATH            Ground truth file (optional)\n");
    printf("  --split PATH         Image filename list (optional; defaults to all GT images)\n");
    printf("  --minsize F          Minimum window size (default: 24)\n");
    printf("  --maxsize F          Maximum window size, 0=min(H,W) (default: 0)\n");
    printf("  --scalefactor F      Scale step multiplier (default: 1.1)\n");
    printf("  --stridefactor F     Window stride fraction (default: 0.1)\n");
    printf("  --angles N           Number of rotation angles [1..32] (default: 1)\n");
    printf("  --nocluster          Disable detection clustering\n");
    printf("  --repeats N          Timing repetitions over preloaded images (default: 1)\n");
    printf("  --resize WxH         Resize all loaded images to WxH (speed-only mode)\n");
    printf("  --dump-dets PATH     Write detections to file for regression comparison\n");
}

int main(int argc, char **argv) {
    const char *cascade_path = "bench/cascades/facefinder";
    const char *dataset_dir = "datasets/caltechfaces";
    const char *gt_path = "datasets/caltechfaces/WebFaces_GroundThruth.txt";
    const char *split_path = NULL;
    const char *dump_path = NULL;

    float minsize = 24.0f;
    float maxsize = 0.0f;
    float scalefactor = 1.1f;
    float stridefactor = 0.1f;
    int nangles = 1;
    int nocluster = 0;
    int repeats = 1;
    int resize_w = 0, resize_h = 0;

    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--help") == 0 || strcmp(argv[i], "-h") == 0) {
            usage(argv[0]);
            return 0;
        } else if (strcmp(argv[i], "--cascade") == 0 && i + 1 < argc) {
            cascade_path = argv[++i];
        } else if (strcmp(argv[i], "--dataset") == 0 && i + 1 < argc) {
            dataset_dir = argv[++i];
        } else if (strcmp(argv[i], "--gt") == 0 && i + 1 < argc) {
            gt_path = argv[++i];
        } else if (strcmp(argv[i], "--split") == 0 && i + 1 < argc) {
            split_path = argv[++i];
        } else if (strcmp(argv[i], "--minsize") == 0 && i + 1 < argc) {
            minsize = (float)atof(argv[++i]);
        } else if (strcmp(argv[i], "--maxsize") == 0 && i + 1 < argc) {
            maxsize = (float)atof(argv[++i]);
        } else if (strcmp(argv[i], "--scalefactor") == 0 && i + 1 < argc) {
            scalefactor = (float)atof(argv[++i]);
        } else if (strcmp(argv[i], "--stridefactor") == 0 && i + 1 < argc) {
            stridefactor = (float)atof(argv[++i]);
        } else if (strcmp(argv[i], "--angles") == 0 && i + 1 < argc) {
            nangles = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--nocluster") == 0) {
            nocluster = 1;
        } else if (strcmp(argv[i], "--repeats") == 0 && i + 1 < argc) {
            repeats = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--resize") == 0 && i + 1 < argc) {
            if (sscanf(argv[++i], "%dx%d", &resize_w, &resize_h) != 2) {
                fprintf(stderr, "ERROR: invalid --resize format, expected WxH\n");
                return 1;
            }
        } else if (strcmp(argv[i], "--dump-dets") == 0 && i + 1 < argc) {
            dump_path = argv[++i];
        } else {
            fprintf(stderr, "ERROR: unknown option '%s'\n", argv[i]);
            return 1;
        }
    }

    size_t cascade_size = 0;
    void *cascade = load_file_bytes(cascade_path, &cascade_size);
    if (!cascade) return 1;

    int ngts = 0;
    ImageGt *gts = NULL;
    if (gt_path && gt_path[0]) {
        gts = load_caltech_gt(gt_path, &ngts);
        if (!gts) { free(cascade); return 1; }
    }

    /* Build image list */
    int nimgs = 0, cap_imgs = 1024;
    GrayImage *imgs = (GrayImage *)calloc((size_t)cap_imgs, sizeof(GrayImage));

    if (split_path) {
        FILE *sf = fopen(split_path, "r");
        if (!sf) {
            fprintf(stderr, "ERROR: cannot open split '%s'\n", split_path);
            return 1;
        }
        char buf[128];
        while (fgets(buf, sizeof(buf), sf)) {
            char name[64];
            if (sscanf(buf, "%63s", name) != 1) continue;
            if (nimgs >= cap_imgs) {
                cap_imgs *= 2;
                imgs = (GrayImage *)realloc(imgs, (size_t)cap_imgs * sizeof(GrayImage));
            }
            memset(&imgs[nimgs], 0, sizeof(GrayImage));
            snprintf(imgs[nimgs].name, sizeof(imgs[nimgs].name), "%s", name);
            imgs[nimgs].gt_idx = gts ? find_gt_idx(gts, ngts, name) : -1;
            nimgs++;
        }
        fclose(sf);
    } else if (gts) {
        nimgs = ngts;
        imgs = (GrayImage *)realloc(imgs, (size_t)nimgs * sizeof(GrayImage));
        for (int i = 0; i < nimgs; ++i) {
            memset(&imgs[i], 0, sizeof(GrayImage));
            snprintf(imgs[i].name, sizeof(imgs[i].name), "%s", gts[i].name);
            imgs[i].gt_idx = i;
        }
    } else {
        fprintf(stderr, "ERROR: specify --split or --gt\n");
        return 1;
    }

    /* Pre-decode images to exclude JPEG I/O from detection timing */
    double t_load0 = now_sec();
    long long total_pixels = 0;
    long long total_windows = 0;
    for (int i = 0; i < nimgs; ++i) {
        char path[512];
        snprintf(path, sizeof(path), "%s/%s", dataset_dir, imgs[i].name);
        if (!decode_jpeg_gray(path, &imgs[i].pixels, &imgs[i].nrows, &imgs[i].ncols)) {
            fprintf(stderr, "ERROR: failed to decode '%s'\n", path);
            return 1;
        }
        if (resize_w > 0 && resize_h > 0) {
            uint8_t *rz = resize_gray_bilinear(imgs[i].pixels, imgs[i].nrows, imgs[i].ncols,
                                               resize_h, resize_w);
            free(imgs[i].pixels);
            imgs[i].pixels = rz;
            imgs[i].nrows = resize_h;
            imgs[i].ncols = resize_w;
        }
        total_pixels += (long long)imgs[i].nrows * (long long)imgs[i].ncols;
        float mx = maxsize > 0.0f ? maxsize : (float)(imgs[i].nrows < imgs[i].ncols ? imgs[i].nrows : imgs[i].ncols);
        total_windows += estimate_windows(imgs[i].nrows, imgs[i].ncols, scalefactor, stridefactor,
                                          minsize, mx, nangles);
    }
    double t_load = now_sec() - t_load0;

    /* Run benchmark */
    float rcsq[4 * MAX_DETS_PER_IMG];
    int det_cap = nimgs * 4 + 1024;
    int ndets_total = 0;
    Detection *all_dets = (Detection *)malloc((size_t)det_cap * sizeof(Detection));

    double find_sec = 0.0;
    double cluster_sec = 0.0;
    long long raw_dets_total = 0;

    for (int rep = 0; rep < repeats; ++rep) {
        if (rep == repeats - 1) ndets_total = 0;
        raw_dets_total = 0;

        for (int i = 0; i < nimgs; ++i) {
            int nrows = imgs[i].nrows;
            int ncols = imgs[i].ncols;
            float mx = maxsize > 0.0f ? maxsize : (float)(nrows < ncols ? nrows : ncols);

            double t0 = now_sec();
            int nd = 0;
            for (int ai = 0; ai < nangles; ++ai) {
                float angle = (nangles == 1) ? 0.0f : ((float)ai / (float)nangles);
                if (nd < MAX_DETS_PER_IMG) {
                    nd += find_objects(&rcsq[4 * nd], MAX_DETS_PER_IMG - nd,
                                       cascade, angle,
                                       imgs[i].pixels, nrows, ncols, ncols,
                                       scalefactor, stridefactor, minsize, mx);
                }
            }
            double t1 = now_sec();
            raw_dets_total += nd;

            if (!nocluster) {
                nd = cluster_detections(rcsq, nd);
            }
            double t2 = now_sec();

            find_sec += (t1 - t0);
            cluster_sec += (t2 - t1);

            if (rep == repeats - 1) {
                if (ndets_total + nd > det_cap) {
                    while (ndets_total + nd > det_cap) det_cap *= 2;
                    all_dets = (Detection *)realloc(all_dets, (size_t)det_cap * sizeof(Detection));
                }
                for (int d = 0; d < nd; ++d) {
                    all_dets[ndets_total].img_idx = i;
                    all_dets[ndets_total].r = rcsq[4 * d + 0];
                    all_dets[ndets_total].c = rcsq[4 * d + 1];
                    all_dets[ndets_total].s = rcsq[4 * d + 2];
                    all_dets[ndets_total].q = rcsq[4 * d + 3];
                    ndets_total++;
                }
            }
        }
    }

    double total_sec = find_sec + cluster_sec;
    double avg_find_ms = 1000.0 * find_sec / repeats;
    double avg_cluster_ms = 1000.0 * cluster_sec / repeats;
    double avg_total_ms = 1000.0 * total_sec / repeats;

    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);

    printf("=== PICO BENCHMARK ===\n");
    printf("Cascade: %s (%zu bytes, tdepth=%d, ntrees=%d)\n",
           cascade_path, cascade_size, ((int *)cascade)[2], ((int *)cascade)[3]);
    printf("Dataset: %d images (%.2f MP), preload=%.2f s",
           nimgs, (double)total_pixels / 1e6, t_load);
    if (resize_w > 0) printf(" [resized %dx%d]", resize_w, resize_h);
    printf("\n");
    printf("Params:  minsize=%.1f maxsize=%.1f scale=%.2f stride=%.2f angles=%d cluster=%d repeats=%d\n",
           minsize, maxsize, scalefactor, stridefactor, nangles, !nocluster, repeats);
    printf("Speed:   total=%.2f ms (find=%.2f ms, cluster=%.2f ms)\n",
           avg_total_ms, avg_find_ms, avg_cluster_ms);
    printf("         %.3f ms/img | %.2f MP/s | %.2f Mwin/s | raw_dets=%lld | clustered_dets=%d\n",
           avg_total_ms / nimgs,
           ((double)total_pixels / 1e6) / (avg_total_ms / 1000.0),
           ((double)total_windows / 1e6) / (avg_find_ms / 1000.0),
           raw_dets_total, ndets_total);
    printf("Memory:  peak_rss=%ld KB\n", ru.ru_maxrss);

    if (dump_path) {
        FILE *df = fopen(dump_path, "w");
        if (!df) {
            fprintf(stderr, "ERROR: cannot write '%s'\n", dump_path);
        } else {
            for (int d = 0; d < ndets_total; ++d) {
                fprintf(df, "%s %.4f %.4f %.4f %.6f\n",
                        imgs[all_dets[d].img_idx].name,
                        all_dets[d].r, all_dets[d].c, all_dets[d].s, all_dets[d].q);
            }
            fclose(df);
            printf("Dumped %d detections to %s\n", ndets_total, dump_path);
        }
    }

    if (gts && resize_w == 0) {
        /* Copy detections so sorting for IoU 0.5 and 0.3 stays clean */
        Detection *dets_copy = (Detection *)malloc((size_t)(ndets_total > 0 ? ndets_total : 1) * sizeof(Detection));
        memcpy(dets_copy, all_dets, (size_t)ndets_total * sizeof(Detection));

        EvalSummary s50 = evaluate_dets(all_dets, ndets_total, gts, imgs, nimgs, 0.50f, minsize, 1);
        EvalSummary s30 = evaluate_dets(dets_copy, ndets_total, gts, imgs, nimgs, 0.30f, minsize, 0);

        printf("\nAccuracy Summary:\n");
        printf("  AP@0.50: %.4f  (Rec@50FP=%.2f%%, Rec@100FP=%.2f%%, Rec@500FP=%.2f%%)\n",
               s50.ap, 100.0 * s50.recall_at_50fp, 100.0 * s50.recall_at_100fp, 100.0 * s50.recall_at_500fp);
        printf("  AP@0.30: %.4f  (Rec@50FP=%.2f%%, Rec@100FP=%.2f%%, Rec@500FP=%.2f%%)\n",
               s30.ap, 100.0 * s30.recall_at_50fp, 100.0 * s30.recall_at_100fp, 100.0 * s30.recall_at_500fp);

        free(dets_copy);
    }

    for (int i = 0; i < nimgs; ++i) free(imgs[i].pixels);
    free(imgs);
    free(all_dets);
    if (gts) {
        for (int i = 0; i < ngts; ++i) free(gts[i].boxes);
        free(gts);
    }
    free(cascade);
    return 0;
}

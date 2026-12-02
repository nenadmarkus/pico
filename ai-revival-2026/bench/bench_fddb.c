/*
 * Official-protocol FDDB benchmark harness for pico (zero OpenCV dependency).
 * Implements pixel-grid region IoU + Kuhn-Munkres (Hungarian) bipartite matching
 * + Discrete & Continuous ROC curves matching UMass FDDB evaluation (Jain & Learned-Miller 2010).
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

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define MAX_DETS_PER_IMG 4096

typedef enum {
    SHAPE_RECT = 0,   /* Square [c - s/2, r - s/2, s, s] */
    SHAPE_CIRCLE = 1, /* Circle centered at (c, r) with radius s/2 */
    SHAPE_ELLIPSE = 2 /* Vertical face ellipse (ra = 0.6*s, rb = 0.45*s) */
} DetShape;

typedef struct {
    double ra, rb, phi; /* phi = M_PI - angle_rad (matches UMass EllipsesSingleImage.cpp) */
    double cx, cy;
    double cos_p, sin_p;
    int min_x, max_x, min_y, max_y;
} FddbEllipse;

typedef struct {
    char relpath[128];
    FddbEllipse *gt;
    int ngt;
    int gt_cap;
    uint8_t *pixels;
    int nrows;
    int ncols;
} FddbImage;

typedef struct {
    float r, c, s, q;
} RawDet;

typedef struct {
    double score;
    int d_tp_disc;
    double d_tp_cont;
    int d_fp;
} RocEvent;

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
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
    cinfo.out_color_space = is_cmyk ? JCS_CMYK : JCS_GRAYSCALE;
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
        while (cinfo.output_scanline < cinfo.output_height) {
            int y = (int)cinfo.output_scanline;
            JSAMPROW rowptr = rowbuf;
            jpeg_read_scanlines(&cinfo, &rowptr, 1);
            uint8_t *dst = pixels + (size_t)y * (size_t)w;
            for (int x = 0; x < w; ++x) {
                int r = (rowbuf[4 * x + 0] * rowbuf[4 * x + 3]) / 255;
                int g = (rowbuf[4 * x + 1] * rowbuf[4 * x + 3]) / 255;
                int b = (rowbuf[4 * x + 2] * rowbuf[4 * x + 3]) / 255;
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

static void init_ellipse_bbox(FddbEllipse *e) {
    e->cos_p = cos(e->phi);
    e->sin_p = sin(e->phi);
    double rx = hypot(e->ra * e->cos_p, e->rb * e->sin_p);
    double ry = hypot(e->ra * e->sin_p, e->rb * e->cos_p);
    e->min_x = (int)floor(e->cx - rx) - 1;
    e->max_x = (int)ceil(e->cx + rx) + 1;
    e->min_y = (int)floor(e->cy - ry) - 1;
    e->max_y = (int)ceil(e->cy + ry) + 1;
}

static inline int point_in_ellipse(const FddbEllipse *e, int x, int y) {
    double dx = (double)x - e->cx;
    double dy = (double)y - e->cy;
    double u = dx * e->cos_p + dy * e->sin_p;
    double v = -dx * e->sin_p + dy * e->cos_p;
    double ur = u / e->ra;
    double vr = v / e->rb;
    return (ur * ur + vr * vr) <= 1.0;
}

/* Pixel-grid IoU clipped to image [0, W) x [0, H), matching UMass FDDB evaluation. */
static double fddb_iou(const FddbEllipse *e, const RawDet *d, DetShape shape, int W, int H) {
    double d_x0, d_x1, d_y0, d_y1;
    double rx = 0.5 * d->s, ry = 0.5 * d->s;
    if (shape == SHAPE_ELLIPSE) {
        rx = 0.45 * d->s;
        ry = 0.60 * d->s;
    }
    d_x0 = d->c - rx;
    d_x1 = d->c + rx;
    d_y0 = d->r - ry;
    d_y1 = d->r + ry;

    int dx0 = (int)floor(d_x0);
    int dx1 = (int)ceil(d_x1);
    int dy0 = (int)floor(d_y0);
    int dy1 = (int)ceil(d_y1);

    /* Clip bounding boxes to image bounds */
    int ex0 = e->min_x < 0 ? 0 : e->min_x;
    int ex1 = e->max_x >= W ? W - 1 : e->max_x;
    int ey0 = e->min_y < 0 ? 0 : e->min_y;
    int ey1 = e->max_y >= H ? H - 1 : e->max_y;

    int rx0 = dx0 < 0 ? 0 : dx0;
    int rx1 = dx1 >= W ? W - 1 : dx1;
    int ry0 = dy0 < 0 ? 0 : dy0;
    int ry1 = dy1 >= H ? H - 1 : dy1;

    /* Fast reject if bounding boxes don't overlap */
    int ix0 = ex0 > rx0 ? ex0 : rx0;
    int ix1 = ex1 < rx1 ? ex1 : rx1;
    int iy0 = ey0 > ry0 ? ey0 : ry0;
    int iy1 = ey1 < ry1 ? ey1 : ry1;
    if (ix0 > ix1 || iy0 > iy1) return 0.0;

    /* Compute union bounding box */
    int ux0 = ex0 < rx0 ? ex0 : rx0;
    int ux1 = ex1 > rx1 ? ex1 : rx1;
    int uy0 = ey0 < ry0 ? ey0 : ry0;
    int uy1 = ey1 > ry1 ? ey1 : ry1;

    long long inter = 0, uni = 0;
    double inv_rx2 = 1.0 / (rx * rx);
    double inv_ry2 = 1.0 / (ry * ry);

    for (int y = uy0; y <= uy1; ++y) {
        int y_in_e = (y >= ey0 && y <= ey1);
        int y_in_d = (y >= ry0 && y <= ry1);
        double ddy = (double)y - d->r;
        double ddy2_ry2 = ddy * ddy * inv_ry2;

        for (int x = ux0; x <= ux1; ++x) {
            int in_e = (y_in_e && x >= ex0 && x <= ex1) ? point_in_ellipse(e, x, y) : 0;
            int in_d = 0;
            if (y_in_d && x >= rx0 && x <= rx1) {
                if (shape == SHAPE_RECT) {
                    in_d = (x >= d_x0 && x <= d_x1 && y >= d_y0 && y <= d_y1);
                } else {
                    double ddx = (double)x - d->c;
                    in_d = (ddx * ddx * inv_rx2 + ddy2_ry2) <= 1.0;
                }
            }
            if (in_e && in_d) inter++;
            if (in_e || in_d) uni++;
        }
    }

    return uni > 0 ? (double)inter / (double)uni : 0.0;
}

/*
 * Exact Kuhn-Munkres (Hungarian) algorithm for maximum-weight bipartite matching.
 * Matrix w has nrows x ncols (nrows <= ncols), weights >= 0.
 * Output: match_col[r] = assigned column c (0..ncols-1) for each row r.
 */
static void hungarian_max(const double *w, int nrows, int ncols, int *match_col) {
    /* Standard O(n^2 m) potential-based Jonker-Volgenant / Hungarian for min-cost on (-w). */
    double *u = (double *)calloc((size_t)(nrows + 1), sizeof(double));
    double *v = (double *)calloc((size_t)(ncols + 1), sizeof(double));
    int *p = (int *)calloc((size_t)(ncols + 1), sizeof(int));
    int *way = (int *)calloc((size_t)(ncols + 1), sizeof(int));
    double *minv = (double *)malloc((size_t)(ncols + 1) * sizeof(double));
    uint8_t *used = (uint8_t *)malloc((size_t)(ncols + 1));

    for (int i = 1; i <= nrows; ++i) {
        p[0] = i;
        int j0 = 0;
        for (int j = 0; j <= ncols; ++j) {
            minv[j] = 1e30;
            used[j] = 0;
        }
        do {
            used[j0] = 1;
            int i0 = p[j0];
            double delta = 1e30;
            int j1 = 0;
            for (int j = 1; j <= ncols; ++j) {
                if (!used[j]) {
                    double cur = -w[(i0 - 1) * ncols + (j - 1)] - u[i0] - v[j];
                    if (cur < minv[j]) {
                        minv[j] = cur;
                        way[j] = j0;
                    }
                    if (minv[j] < delta) {
                        delta = minv[j];
                        j1 = j;
                    }
                }
            }
            for (int j = 0; j <= ncols; ++j) {
                if (used[j]) {
                    u[p[j]] += delta;
                    v[j] -= delta;
                } else {
                    minv[j] -= delta;
                }
            }
            j0 = j1;
        } while (p[j0] != 0);

        do {
            int j1 = way[j0];
            p[j0] = p[j1];
            j0 = j1;
        } while (j0 != 0);
    }

    for (int i = 0; i < nrows; ++i) match_col[i] = -1;
    for (int j = 1; j <= ncols; ++j) {
        if (p[j] > 0) match_col[p[j] - 1] = j - 1;
    }

    free(u); free(v); free(p); free(way); free(minv); free(used);
}

/* Solve optimal matching for ngt ellipses and ndet active detections using precomputed IoU matrix [ngt * stride + d]. */
static void solve_image_matching(const double *iou_mat, int ngt, int stride, int ndet,
                                 int *out_tp_disc, double *out_tp_cont, int *out_fp) {
    int tp_disc = 0;
    double tp_cont = 0.0;
    int fp = ndet;

    if (ngt > 0 && ndet > 0) {
        int transposed = (ngt > ndet);
        int nr = transposed ? ndet : ngt;
        int nc = transposed ? ngt : ndet;
        double *mat = (double *)malloc((size_t)nr * (size_t)nc * sizeof(double));
        int *mcol = (int *)malloc((size_t)nr * sizeof(int));

        if (!transposed) {
            for (int g = 0; g < ngt; ++g)
                for (int d = 0; d < ndet; ++d)
                    mat[g * nc + d] = iou_mat[g * stride + d];
        } else {
            for (int d = 0; d < ndet; ++d)
                for (int g = 0; g < ngt; ++g)
                    mat[d * nc + g] = iou_mat[g * stride + d];
        }

        hungarian_max(mat, nr, nc, mcol);

        for (int r = 0; r < nr; ++r) {
            int c = mcol[r];
            if (c >= 0) {
                double sc = mat[r * nc + c];
                if (sc > 0.0) {
                    tp_cont += sc;
                    if (sc > 0.5) {
                        tp_disc++;
                        fp--;
                    }
                }
            }
        }
        free(mat);
        free(mcol);
    }

    *out_tp_disc = tp_disc;
    *out_tp_cont = tp_cont;
    *out_fp = fp;
}

static int cmp_rawdet_desc(const void *a, const void *b) {
    float qa = ((const RawDet *)a)->q;
    float qb = ((const RawDet *)b)->q;
    if (qb > qa) return 1;
    if (qb < qa) return -1;
    return 0;
}

static int cmp_event_desc(const void *a, const void *b) {
    double sa = ((const RocEvent *)a)->score;
    double sb = ((const RocEvent *)b)->score;
    if (sb > sa) return 1;
    if (sb < sa) return -1;
    return 0;
}

static FddbImage *load_fddb_folds(const char *fddb_dir, int nfolds, int *out_nimgs, int *out_nfaces) {
    int cap = 3000;
    int nimgs = 0;
    int nfaces = 0;
    FddbImage *imgs = (FddbImage *)calloc((size_t)cap, sizeof(FddbImage));

    for (int fold = 1; fold <= nfolds; ++fold) {
        char path[512];
        snprintf(path, sizeof(path), "%s/FDDB-folds/FDDB-fold-%02d-ellipseList.txt", fddb_dir, fold);
        FILE *f = fopen(path, "r");
        if (!f) {
            fprintf(stderr, "ERROR: cannot open '%s'\n", path);
            return NULL;
        }
        char line[256];
        while (fgets(line, sizeof(line), f)) {
            char rel[128];
            if (sscanf(line, "%127s", rel) != 1) continue;
            if (!fgets(line, sizeof(line), f)) break;
            int nf = atoi(line);

            if (nimgs >= cap) {
                cap *= 2;
                imgs = (FddbImage *)realloc(imgs, (size_t)cap * sizeof(FddbImage));
            }
            FddbImage *im = &imgs[nimgs++];
            memset(im, 0, sizeof(FddbImage));
            snprintf(im->relpath, sizeof(im->relpath), "%s", rel);
            im->ngt = nf;
            im->gt_cap = nf > 0 ? nf : 1;
            im->gt = (FddbEllipse *)calloc((size_t)im->gt_cap, sizeof(FddbEllipse));

            for (int k = 0; k < nf; ++k) {
                if (!fgets(line, sizeof(line), f)) break;
                double ra, rb, ang, cx, cy;
                int s1 = 0;
                if (sscanf(line, "%lf %lf %lf %lf %lf %d", &ra, &rb, &ang, &cx, &cy, &s1) >= 5) {
                    im->gt[k].ra = ra;
                    im->gt[k].rb = rb;
                    im->gt[k].phi = M_PI - ang;
                    im->gt[k].cx = cx;
                    im->gt[k].cy = cy;
                    init_ellipse_bbox(&im->gt[k]);
                    nfaces++;
                }
            }
        }
        fclose(f);
    }

    *out_nimgs = nimgs;
    *out_nfaces = nfaces;
    return imgs;
}

static void usage(const char *prog) {
    printf("Usage: %s [options]\n", prog);
    printf("  --cascade PATH       Cascade binary (default: bench/cascades/facefinder)\n");
    printf("  --fddb DIR           FDDB root directory (default: datasets/fddb)\n");
    printf("  --folds N            Number of folds 1..10 (default: 10)\n");
    printf("  --minsize F          Minimum window size (default: 24)\n");
    printf("  --maxsize F          Maximum window size, 0=min(H,W) (default: 0)\n");
    printf("  --scalefactor F      Scale step multiplier (default: 1.1)\n");
    printf("  --stridefactor F     Window stride fraction (default: 0.1)\n");
    printf("  --angles N           Number of rotation angles (default: 1)\n");
    printf("  --det-shape S        Detection shape: rect | circle | ellipse (default: rect)\n");
    printf("  --save-roc PREFIX    Save PREFIX_DiscROC.txt and PREFIX_ContROC.txt\n");
    printf("  --dump-dets PATH     Write detections to file for regression comparison\n");
}

int main(int argc, char **argv) {
    const char *cascade_path = "bench/cascades/facefinder";
    const char *fddb_dir = "datasets/fddb";
    const char *save_roc_prefix = NULL;
    const char *dump_path = NULL;
    int nfolds = 10;
    float minsize = 24.0f;
    float maxsize = 0.0f;
    float scalefactor = 1.1f;
    float stridefactor = 0.1f;
    int nangles = 1;
    DetShape det_shape = SHAPE_RECT;

    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--help") == 0 || strcmp(argv[i], "-h") == 0) {
            usage(argv[0]);
            return 0;
        } else if (strcmp(argv[i], "--cascade") == 0 && i + 1 < argc) {
            cascade_path = argv[++i];
        } else if (strcmp(argv[i], "--fddb") == 0 && i + 1 < argc) {
            fddb_dir = argv[++i];
        } else if (strcmp(argv[i], "--folds") == 0 && i + 1 < argc) {
            nfolds = atoi(argv[++i]);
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
        } else if (strcmp(argv[i], "--det-shape") == 0 && i + 1 < argc) {
            const char *s = argv[++i];
            if (strcmp(s, "rect") == 0) det_shape = SHAPE_RECT;
            else if (strcmp(s, "circle") == 0) det_shape = SHAPE_CIRCLE;
            else if (strcmp(s, "ellipse") == 0) det_shape = SHAPE_ELLIPSE;
            else { fprintf(stderr, "ERROR: unknown --det-shape '%s'\n", s); return 1; }
        } else if (strcmp(argv[i], "--save-roc") == 0 && i + 1 < argc) {
            save_roc_prefix = argv[++i];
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

    int nimgs = 0, nfaces = 0;
    FddbImage *imgs = load_fddb_folds(fddb_dir, nfolds, &nimgs, &nfaces);
    if (!imgs) { free(cascade); return 1; }

    /* Pre-decode all FDDB JPEGs */
    double t_load0 = now_sec();
    long long total_pixels = 0;
    for (int i = 0; i < nimgs; ++i) {
        char path[512];
        snprintf(path, sizeof(path), "%s/originalPics/%s.jpg", fddb_dir, imgs[i].relpath);
        if (!decode_jpeg_gray(path, &imgs[i].pixels, &imgs[i].nrows, &imgs[i].ncols)) {
            fprintf(stderr, "ERROR: failed to decode '%s'\n", path);
            return 1;
        }
        total_pixels += (long long)imgs[i].nrows * (long long)imgs[i].ncols;
    }
    double t_load = now_sec() - t_load0;

    /* Detect + evaluate per image */
    float rcsq[4 * MAX_DETS_PER_IMG];
    int ev_cap = nimgs * 4 + 1024;
    int nev = 0;
    RocEvent *events = (RocEvent *)malloc((size_t)ev_cap * sizeof(RocEvent));

    FILE *df = NULL;
    if (dump_path) {
        df = fopen(dump_path, "w");
        if (!df) {
            fprintf(stderr, "ERROR: cannot write '%s'\n", dump_path);
            return 1;
        }
    }

    double find_sec = 0.0, cluster_sec = 0.0, eval_sec = 0.0;
    long long raw_dets_total = 0, clustered_dets_total = 0;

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

        nd = cluster_detections(rcsq, nd);
        double t2 = now_sec();
        clustered_dets_total += nd;

        find_sec += (t1 - t0);
        cluster_sec += (t2 - t1);

        if (nd <= 0) continue;

        RawDet *dets = (RawDet *)malloc((size_t)nd * sizeof(RawDet));
        for (int d = 0; d < nd; ++d) {
            dets[d].r = rcsq[4 * d + 0];
            dets[d].c = rcsq[4 * d + 1];
            dets[d].s = rcsq[4 * d + 2];
            dets[d].q = rcsq[4 * d + 3];
            if (df) {
                fprintf(df, "%s %.4f %.4f %.4f %.6f\n",
                        imgs[i].relpath, dets[d].r, dets[d].c, dets[d].s, dets[d].q);
            }
        }

        double te0 = now_sec();
        qsort(dets, (size_t)nd, sizeof(RawDet), cmp_rawdet_desc);

        /* Precompute pairwise IoU matrix [ngt x nd] for this image */
        int ngt = imgs[i].ngt;
        double *iou_mat = (double *)calloc((size_t)(ngt > 0 ? ngt : 1) * (size_t)nd, sizeof(double));
        for (int g = 0; g < ngt; ++g) {
            for (int d = 0; d < nd; ++d) {
                iou_mat[g * nd + d] = fddb_iou(&imgs[i].gt[g], &dets[d], det_shape, ncols, nrows);
            }
        }

        int prev_tpd = 0, prev_fp = 0;
        double prev_tpc = 0.0;
        int d = 0;
        while (d < nd) {
            float sc = dets[d].q;
            int end = d + 1;
            while (end < nd && dets[end].q == sc) end++;

            int tpd = 0, fp = 0;
            double tpc = 0.0;
            solve_image_matching(iou_mat, ngt, nd, end, &tpd, &tpc, &fp);

            if (nev >= ev_cap) {
                ev_cap *= 2;
                events = (RocEvent *)realloc(events, (size_t)ev_cap * sizeof(RocEvent));
            }
            events[nev].score = (double)sc;
            events[nev].d_tp_disc = tpd - prev_tpd;
            events[nev].d_tp_cont = tpc - prev_tpc;
            events[nev].d_fp = fp - prev_fp;
            nev++;

            prev_tpd = tpd;
            prev_tpc = tpc;
            prev_fp = fp;
            d = end;
        }

        free(iou_mat);
        free(dets);
        eval_sec += (now_sec() - te0);
    }

    if (df) fclose(df);

    /* Merge events across all images by descending confidence score */
    qsort(events, (size_t)nev, sizeof(RocEvent), cmp_event_desc);

    FILE *fdisc = NULL, *fcont = NULL;
    if (save_roc_prefix) {
        char p1[512], p2[512];
        snprintf(p1, sizeof(p1), "%s_DiscROC.txt", save_roc_prefix);
        snprintf(p2, sizeof(p2), "%s_ContROC.txt", save_roc_prefix);
        fdisc = fopen(p1, "w");
        fcont = fopen(p2, "w");
    }

    const int fp_targets[] = {25, 50, 100, 150, 200, 250, 300, 350, 400, 500, 1000};
    int ntargets = (int)(sizeof(fp_targets) / sizeof(fp_targets[0]));
    double disc_at_fp[16] = {0}, cont_at_fp[16] = {0}, thr_at_fp[16] = {0};
    int seen_fp[16] = {0};

    int cum_tpd = 0, cum_fp = 0;
    double cum_tpc = 0.0;
    int max_tpd = 0, max_fp = 0;
    double max_tpc = 0.0;

    int ei = 0;
    while (ei < nev) {
        double sc = events[ei].score;
        while (ei < nev && events[ei].score == sc) {
            cum_tpd += events[ei].d_tp_disc;
            cum_tpc += events[ei].d_tp_cont;
            cum_fp += events[ei].d_fp;
            ei++;
        }
        double r_disc = nfaces > 0 ? (double)cum_tpd / (double)nfaces : 0.0;
        double r_cont = nfaces > 0 ? cum_tpc / (double)nfaces : 0.0;
        if (fdisc) fprintf(fdisc, "%.6f %d %.6f\n", r_disc, cum_fp, sc);
        if (fcont) fprintf(fcont, "%.6f %d\n", r_cont, cum_fp);

        for (int ti = 0; ti < ntargets; ++ti) {
            if (cum_fp <= fp_targets[ti]) {
                disc_at_fp[ti] = r_disc;
                cont_at_fp[ti] = r_cont;
                thr_at_fp[ti] = sc;
                seen_fp[ti] = 1;
            }
        }
        max_tpd = cum_tpd;
        max_tpc = cum_tpc;
        max_fp = cum_fp;
    }

    if (fdisc) fclose(fdisc);
    if (fcont) fclose(fcont);

    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);

    double total_ms = 1000.0 * (find_sec + cluster_sec);
    const char *shape_str = det_shape == SHAPE_RECT ? "rect" : (det_shape == SHAPE_CIRCLE ? "circle" : "ellipse");

    printf("=== FDDB BENCHMARK (UMass Protocol) ===\n");
    printf("Cascade: %s (%zu bytes, tdepth=%d, ntrees=%d)\n",
           cascade_path, cascade_size, ((int *)cascade)[2], ((int *)cascade)[3]);
    printf("Dataset: %d folds, %d images (%.2f MP), %d faces, preload=%.2f s\n",
           nfolds, nimgs, (double)total_pixels / 1e6, nfaces, t_load);
    printf("Params:  minsize=%.1f maxsize=%.1f scale=%.2f stride=%.2f angles=%d shape=%s\n",
           minsize, maxsize, scalefactor, stridefactor, nangles, shape_str);
    printf("Speed:   total=%.2f ms (find=%.2f ms, cluster=%.2f ms) | %.3f ms/img | %.2f MP/s\n",
           total_ms, 1000.0 * find_sec, 1000.0 * cluster_sec,
           total_ms / nimgs, ((double)total_pixels / 1e6) / (total_ms / 1000.0));
    printf("Eval:    %.2f ms | raw_dets=%lld | clustered_dets=%lld | peak_rss=%ld KB\n",
           1000.0 * eval_sec, raw_dets_total, clustered_dets_total, ru.ru_maxrss);

    printf("\nFDDB ROC Curve (Official Discrete & Continuous Detection Rates):\n");
    printf("  %6s | %10s | %10s | %8s\n", "FP <=", "Discrete", "Continuous", "q_thr");
    printf("  -------+------------+------------+---------\n");
    for (int ti = 0; ti < ntargets; ++ti) {
        if (seen_fp[ti]) {
            printf("  %6d | %9.4f%% | %9.4f%% | %8.3f\n",
                   fp_targets[ti], 100.0 * disc_at_fp[ti], 100.0 * cont_at_fp[ti], thr_at_fp[ti]);
        }
    }
    printf("  %6d | %9.4f%% | %9.4f%% | %8s (all dets)\n",
           max_fp,
           nfaces > 0 ? 100.0 * (double)max_tpd / nfaces : 0.0,
           nfaces > 0 ? 100.0 * max_tpc / nfaces : 0.0,
           "min");

    for (int i = 0; i < nimgs; ++i) {
        free(imgs[i].gt);
        free(imgs[i].pixels);
    }
    free(imgs);
    free(events);
    free(cascade);
    return 0;
}

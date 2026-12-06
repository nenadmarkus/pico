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

#include "picoreg.h"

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
    float r, c, h, w, q;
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
static double fddb_iou(const FddbEllipse *e, const RawDet *d, DetShape shape,
                       double ell_ry_mult, double ell_rx_mult, int W, int H) {
    double d_x0, d_x1, d_y0, d_y1;
    double rx = 0.5 * d->w, ry = 0.5 * d->h;
    if (shape == SHAPE_ELLIPSE) {
        rx = ell_rx_mult * d->w;
        ry = ell_ry_mult * d->h;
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

typedef struct { int32_t img_idx; float r, c, s, q; } PropRec;

static float rect_iou_det(const RawDet *a, const RawDet *b, int use_iom) {
    float ax1 = a->c - 0.5f * a->w, ay1 = a->r - 0.5f * a->h;
    float ax2 = a->c + 0.5f * a->w, ay2 = a->r + 0.5f * a->h;
    float bx1 = b->c - 0.5f * b->w, by1 = b->r - 0.5f * b->h;
    float bx2 = b->c + 0.5f * b->w, by2 = b->r + 0.5f * b->h;
    float ix1 = ax1 > bx1 ? ax1 : bx1;
    float iy1 = ay1 > by1 ? ay1 : by1;
    float ix2 = ax2 < bx2 ? ax2 : bx2;
    float iy2 = ay2 < by2 ? ay2 : by2;
    if (ix2 <= ix1 || iy2 <= iy1) return 0.0f;
    float inter = (ix2 - ix1) * (iy2 - iy1);
    float aa = a->w * a->h, ba = b->w * b->h;
    if (use_iom) {
        float mn = aa < ba ? aa : ba;
        return mn > 0.0f ? inter / mn : 0.0f;
    }
    float ua = aa + ba - inter;
    return ua > 0.0f ? inter / ua : 0.0f;
}

static int apply_nms(RawDet *dets, int n, float nms_thr, float iom_thr, int use_wbf) {
    if ((nms_thr <= 0.0f && iom_thr <= 0.0f) || n <= 1) return n;
    /* dets must already be sorted descending by q */
    if (!use_wbf) {
        int kept = 0;
        for (int i = 0; i < n; ++i) {
            int suppress = 0;
            for (int j = 0; j < kept; ++j) {
                if (nms_thr > 0.0f && rect_iou_det(&dets[i], &dets[j], 0) > nms_thr) { suppress = 1; break; }
                if (iom_thr > 0.0f && rect_iou_det(&dets[i], &dets[j], 1) > iom_thr) { suppress = 1; break; }
            }
            if (!suppress) dets[kept++] = dets[i];
        }
        return kept;
    }
    /* Weighted Box Fusion (WBF): fuse overlapping high-confidence boxes weighted by sigmoid(q) */
    uint8_t *used = (uint8_t *)calloc((size_t)n, 1);
    int kept = 0;
    for (int i = 0; i < n; ++i) {
        if (used[i]) continue;
        used[i] = 1;
        RawDet base = dets[i];
        double wi = 1.0 / (1.0 + exp(-(double)base.q));
        if (wi < 1e-4) wi = 1e-4;
        double sw = wi, sr = wi * base.r, sc = wi * base.c, sh = wi * base.h, swb = wi * base.w;
        double qmax = base.q;
        int cnt = 1;
        for (int j = i + 1; j < n; ++j) {
            if (used[j]) continue;
            float ov = rect_iou_det(&base, &dets[j], 0);
            int hit = (nms_thr > 0.0f && ov > nms_thr) || (iom_thr > 0.0f && rect_iou_det(&base, &dets[j], 1) > iom_thr);
            if (hit) {
                used[j] = 1;
                /* Only blend boxes reasonably close to the top box's score so weak FPs don't pull the box */
                if (dets[j].q >= qmax - 3.0 && ov > 0.55f) {
                    double wj = 1.0 / (1.0 + exp(-(double)dets[j].q));
                    if (wj < 1e-4) wj = 1e-4;
                    sw += wj; sr += wj * dets[j].r; sc += wj * dets[j].c;
                    sh += wj * dets[j].h; swb += wj * dets[j].w;
                    cnt++;
                }
            }
        }
        dets[kept].r = (float)(sr / sw);
        dets[kept].c = (float)(sc / sw);
        dets[kept].h = (float)(sh / sw);
        dets[kept].w = (float)(swb / sw);
        dets[kept].q = (float)qmax + (cnt > 1 ? 0.10f * logf((float)cnt) : 0.0f);
        kept++;
    }
    free(used);
    return kept;
}

static void usage(const char *prog) {
    printf("Usage: %s --props P [options]\n", prog);
    printf("  --props PATH         Stage-1 proposals binary (from fddb_stage1_propose)\n");
    printf("  --scores PATH        Stage-2 CNN scores binary (N x 4 float32: logit,dr,dc,ds)\n");
    printf("  --reg PATH           Optional tools/facefinder.reg bbox/ellipse regressor\n");
    printf("  --use-cnn 0|1        Use CNN logit (1) vs pico q (0) (default: 1 if --scores else 0)\n");
    printf("  --use-box 0|1        Apply CNN box_head (dr,dc,ds) refinement (default: 0)\n");
    printf("  --q-blend F          Add F * pico_q to CNN logit (default: 0.0)\n");
    printf("  --nms F              Post-refinement greedy box NMS IoU threshold, 0=off (default: 0)\n");
    printf("  --det-shape S        rect | circle | ellipse (default: rect)\n");
    printf("  --ell-scale RY RX    Ellipse axis multipliers (default: 0.56418958 0.56418958)\n");
    printf("  --fddb DIR           FDDB root directory (default: datasets/fddb)\n");
    printf("  --save-roc PREFIX    Save PREFIX_DiscROC.txt and PREFIX_ContROC.txt\n");
}

int main(int argc, char **argv) {
    const char *props_path = NULL;
    const char *scores_path = NULL;
    const char *reg_path = NULL;
    const char *fddb_dir = "datasets/fddb";
    const char *save_roc_prefix = NULL;
    int nfolds = 10;
    int use_cnn = -1;
    int use_box = 0;
    int box_dim = 3; /* 3=[dr,dc,ds] (4 floats/prop) or 4=[dr,dc,dh,dw] (5 floats/prop) */
    float q_blend = 0.0f;
    float nms_thr = 0.0f;
    float iom_thr = 0.0f;
    int use_wbf = 0;
    DetShape det_shape = SHAPE_RECT;
    double ell_ry_mult = 0.56418958, ell_rx_mult = 0.56418958;

    for (int i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "--help") || !strcmp(argv[i], "-h")) { usage(argv[0]); return 0; }
        else if (!strcmp(argv[i], "--props") && i + 1 < argc) props_path = argv[++i];
        else if (!strcmp(argv[i], "--scores") && i + 1 < argc) scores_path = argv[++i];
        else if (!strcmp(argv[i], "--reg") && i + 1 < argc) reg_path = argv[++i];
        else if (!strcmp(argv[i], "--fddb") && i + 1 < argc) fddb_dir = argv[++i];
        else if (!strcmp(argv[i], "--use-cnn") && i + 1 < argc) use_cnn = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--use-box") && i + 1 < argc) use_box = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--box-dim") && i + 1 < argc) box_dim = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--q-blend") && i + 1 < argc) q_blend = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--nms") && i + 1 < argc) nms_thr = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--nms-iom") && i + 1 < argc) iom_thr = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--wbf") && i + 1 < argc) use_wbf = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--ell-scale") && i + 2 < argc) {
            ell_ry_mult = atof(argv[++i]);
            ell_rx_mult = atof(argv[++i]);
        } else if (!strcmp(argv[i], "--det-shape") && i + 1 < argc) {
            const char *s = argv[++i];
            if (!strcmp(s, "rect")) det_shape = SHAPE_RECT;
            else if (!strcmp(s, "circle")) det_shape = SHAPE_CIRCLE;
            else if (!strcmp(s, "ellipse")) det_shape = SHAPE_ELLIPSE;
            else { fprintf(stderr, "ERROR: unknown --det-shape '%s'\n", s); return 1; }
        } else if (!strcmp(argv[i], "--save-roc") && i + 1 < argc) save_roc_prefix = argv[++i];
        else { fprintf(stderr, "ERROR: unknown option '%s'\n", argv[i]); return 1; }
    }
    if (!props_path) { usage(argv[0]); return 1; }
    if (use_cnn < 0) use_cnn = (scores_path != NULL) ? 1 : 0;
    if ((use_cnn || use_box) && !scores_path) {
        fprintf(stderr, "ERROR: --scores required when --use-cnn 1 or --use-box 1\n");
        return 1;
    }

    /* Load proposals */
    FILE *fp = fopen(props_path, "rb");
    if (!fp) { perror(props_path); return 1; }
    int32_t nprops = 0;
    if (fread(&nprops, 4, 1, fp) != 1 || nprops <= 0) {
        fprintf(stderr, "ERROR: bad props file '%s'\n", props_path);
        fclose(fp);
        return 1;
    }
    PropRec *props = (PropRec *)malloc((size_t)nprops * sizeof(PropRec));
    if (fread(props, sizeof(PropRec), (size_t)nprops, fp) != (size_t)nprops) {
        fprintf(stderr, "ERROR: short read on '%s'\n", props_path);
        fclose(fp);
        return 1;
    }
    fclose(fp);

    int score_stride = box_dim + 1;
    float *scores = NULL;
    if (scores_path) {
        FILE *fs = fopen(scores_path, "rb");
        if (!fs) { perror(scores_path); return 1; }
        scores = (float *)malloc((size_t)nprops * (size_t)score_stride * sizeof(float));
        if (fread(scores, sizeof(float), (size_t)nprops * (size_t)score_stride, fs) != (size_t)nprops * (size_t)score_stride) {
            fprintf(stderr, "ERROR: short read on '%s' (expected %d x %d floats)\n", scores_path, nprops, score_stride);
            fclose(fs);
            return 1;
        }
        fclose(fs);
    }

    size_t reg_size = 0;
    void *reg_model = NULL;
    if (reg_path) {
        reg_model = load_file_bytes(reg_path, &reg_size);
        if (!reg_model) return 1;
    }

    int nimgs = 0, nfaces = 0;
    FddbImage *imgs = load_fddb_folds(fddb_dir, nfolds, &nimgs, &nfaces);
    if (!imgs) return 1;

    /* Index proposal slices per image (props are stored in img_idx order) */
    int *img_start = (int *)calloc((size_t)nimgs, sizeof(int));
    int *img_count = (int *)calloc((size_t)nimgs, sizeof(int));
    for (int p = 0; p < nprops; ++p) {
        int id = props[p].img_idx;
        if (id >= 0 && id < nimgs) img_count[id]++;
    }
    int cur = 0;
    for (int i = 0; i < nimgs; ++i) {
        img_start[i] = cur;
        cur += img_count[i];
    }

    /* Decode JPEGs (dimensions always needed for IoU clamping; pixels needed for picoreg) */
    for (int i = 0; i < nimgs; ++i) {
        char path[512];
        snprintf(path, sizeof(path), "%s/originalPics/%s.jpg", fddb_dir, imgs[i].relpath);
        if (!decode_jpeg_gray(path, &imgs[i].pixels, &imgs[i].nrows, &imgs[i].ncols)) {
            fprintf(stderr, "ERROR: failed to decode '%s'\n", path);
            return 1;
        }
    }

    int ev_cap = nprops + 1024;
    int nev = 0;
    RocEvent *events = (RocEvent *)malloc((size_t)ev_cap * sizeof(RocEvent));
    double reg_sec = 0.0, eval_sec = 0.0;
    long long kept_total = 0;

    for (int i = 0; i < nimgs; ++i) {
        int nd = img_count[i];
        if (nd <= 0) continue;
        int nrows = imgs[i].nrows, ncols = imgs[i].ncols;

        double tr0 = now_sec();
        RawDet *dets = (RawDet *)malloc((size_t)nd * sizeof(RawDet));
        int base = img_start[i];
        for (int d = 0; d < nd; ++d) {
            int p = base + d;
            float r = props[p].r;
            float c = props[p].c;
            float s = props[p].s;
            float q = props[p].q;
            float bh = s, bw = s;
            if (use_box) {
                const float *sp = &scores[(size_t)p * (size_t)score_stride];
                float dr = sp[1], dc = sp[2];
                if (dr < -0.6f) dr = -0.6f; else if (dr > 0.6f) dr = 0.6f;
                if (dc < -0.6f) dc = -0.6f; else if (dc > 0.6f) dc = 0.6f;
                r += dr * s;
                c += dc * s;
                if (box_dim == 4) {
                    float dh = sp[3], dw = sp[4];
                    if (dh < -0.9f) dh = -0.9f; else if (dh > 0.9f) dh = 0.9f;
                    if (dw < -0.9f) dw = -0.9f; else if (dw > 0.9f) dw = 0.9f;
                    bh = s * expf(dh);
                    bw = s * expf(dw);
                    if (bh < 6.0f) bh = 6.0f;
                    if (bw < 6.0f) bw = 6.0f;
                } else {
                    float ds = sp[3];
                    if (ds < -0.6f) ds = -0.6f; else if (ds > 0.6f) ds = 0.6f;
                    bh = bw = s * expf(ds);
                    if (bh < 8.0f) bh = bw = 8.0f;
                }
            }
            float sc = use_cnn ? (scores[(size_t)p * (size_t)score_stride + 0] + q_blend * q) : q;
            dets[d].r = r; dets[d].c = c; dets[d].h = bh; dets[d].w = bw; dets[d].q = sc;
        }
        qsort(dets, (size_t)nd, sizeof(RawDet), cmp_rawdet_desc);
        if (nms_thr > 0.0f || iom_thr > 0.0f) nd = apply_nms(dets, nd, nms_thr, iom_thr, use_wbf);
        if (reg_model) {
            for (int d = 0; d < nd; ++d) {
                picoreg_refine(reg_model, imgs[i].pixels, nrows, ncols, ncols,
                               &dets[d].r, &dets[d].c, &dets[d].h, &dets[d].w);
            }
        }
        reg_sec += (now_sec() - tr0);

        double te0 = now_sec();
        kept_total += nd;

        int ngt = imgs[i].ngt;
        double *iou_mat = (double *)calloc((size_t)(ngt > 0 ? ngt : 1) * (size_t)nd, sizeof(double));
        for (int g = 0; g < ngt; ++g) {
            for (int d = 0; d < nd; ++d) {
                iou_mat[g * nd + d] = fddb_iou(&imgs[i].gt[g], &dets[d], det_shape, ell_ry_mult, ell_rx_mult, ncols, nrows);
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
    double disc_at_fp[16] = {0}, cont_at_fp[16] = {0};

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
            }
        }
        max_tpd = cum_tpd;
        max_tpc = cum_tpc;
        max_fp = cum_fp;
    }
    if (fdisc) fclose(fdisc);
    if (fcont) fclose(fcont);

    const char *shape_str = det_shape == SHAPE_RECT ? "rect" : (det_shape == SHAPE_CIRCLE ? "circle" : "ellipse");
    printf("=== FDDB STAGE-2 EVAL (UMass Protocol) ===\n");
    printf("Props: %s (%d, %.1f/img -> %lld post-NMS) | CNN=%d Box=%d Qblend=%.2f NMS=%.2f Reg=%s Shape=%s | reg=%.1f ms eval=%.1f ms\n",
           props_path, nprops, (double)nprops / nimgs, kept_total,
           use_cnn, use_box, q_blend, nms_thr, reg_path ? reg_path : "none", shape_str,
           1000.0 * reg_sec, 1000.0 * eval_sec);
    printf("  D@25=%.2f%% D@50=%.2f%% D@100=%.2f%% D@400=%.2f%% D@1000=%.2f%% | C@100=%.2f%% C@400=%.2f%% C@1000=%.2f%% | Oracle: D=%.2f%% C=%.2f%% (@FP=%d)\n",
           100.0 * disc_at_fp[0], 100.0 * disc_at_fp[1], 100.0 * disc_at_fp[2],
           100.0 * disc_at_fp[8], 100.0 * disc_at_fp[10],
           100.0 * cont_at_fp[2], 100.0 * cont_at_fp[8], 100.0 * cont_at_fp[10],
           100.0 * (double)max_tpd / nfaces, 100.0 * max_tpc / nfaces, max_fp);

    for (int i = 0; i < nimgs; ++i) {
        free(imgs[i].gt);
        free(imgs[i].pixels);
    }
    free(imgs); free(img_start); free(img_count);
    free(events); free(props); free(scores); free(reg_model);
    return 0;
}

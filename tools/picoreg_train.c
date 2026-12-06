/*
 *  tools/picoreg_train.c — OpenMP trainer for Cascaded PICO Bounding-Box / Ellipse
 *  Regression Forests (optional post-detection refinement; see tools/picoreg.h).
 *
 *  Build: gcc -std=c11 -O3 -fopenmp -Icore -Itools tools/picoreg_train.c core/picornt.c -ljpeg -lm -o tools/picoreg_train
 *
 *  Training data pipeline (100% blind to FDDB and Caltech test_1000):
 *    1. Reads WIDER_train images & tight ground-truth boxes (x, y, w, h)
 *       (filtering to invalid==0, blur<=1, occlusion<=1, min(w,h)>=20).
 *    2. Runs the actual pico detector (core/picornt.c + specified cascade)
 *       over WIDER_train to harvest real clustered detection boxes matching GT
 *       (IoU >= 0.30) — PLUS synthetic jitter & zero-RAM horizontal flip!
 *    3. Splits WIDER_train 90% train / 10% internal val by image index.
 *    4. Reports static-affine control (3 scalars: mean dr, dh, dw) on internal val,
 *       then trains a K-stage x T-tree multi-output GBDT regressor with coordinate
 *       re-centering after every stage.
 */

#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <omp.h>
#include <jpeglib.h>

#include "picornt.h"
#include "picoreg.h"

#define MAX_NRANDS 1024
#define MAX_IMGS   16384

static double now_sec(void) {
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static inline uint32_t xorshift32(uint64_t *st) {
    uint64_t x = *st;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    *st = x;
    return (uint32_t)(x >> 16);
}

typedef struct { float r, c, h, w; } RectBox;
typedef struct {
    char path[512];
    uint8_t *pix;
    int h, w;
    RectBox *gt;
    int ngt;
} WiderImg;

typedef struct {
    int   img_idx;
    int8_t flip;
    float cur_r, cur_c, cur_h, cur_w;
    float gt_r,  gt_c,  gt_h,  gt_w;
    float res[4]; /* current residual target inside stage */
} RegSample;

typedef struct {
    const uint8_t *base;
    int32_t ir, ic, is_row, is_col, h, w;
    int32_t orig_idx;
    float   y[4];
    uint8_t interior;
} NodeSamp;

static float rect_iou(float r1, float c1, float h1, float w1,
                      float r2, float c2, float h2, float w2)
{
    float rmin = fmaxf(r1 - 0.5f * h1, r2 - 0.5f * h2);
    float rmax = fminf(r1 + 0.5f * h1, r2 + 0.5f * h2);
    float cmin = fmaxf(c1 - 0.5f * w1, c2 - 0.5f * w2);
    float cmax = fminf(c1 + 0.5f * w1, c2 + 0.5f * w2);
    float ir = rmax - rmin, ic = cmax - cmin;
    if (ir <= 0.0f || ic <= 0.0f) return 0.0f;
    float inter = ir * ic;
    float uni = h1 * w1 + h2 * w2 - inter;
    return uni > 0.0f ? inter / uni : 0.0f;
}

static int decode_jpeg_gray_capped(const char *path, int max_dim,
                                   uint8_t **out_pix, int *out_h, int *out_w, float *out_sc)
{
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
    int is_cmyk = (cinfo.jpeg_color_space == JCS_CMYK || cinfo.jpeg_color_space == JCS_YCCK);
    cinfo.out_color_space = is_cmyk ? JCS_CMYK : JCS_GRAYSCALE;
    jpeg_start_decompress(&cinfo);
    int w = (int)cinfo.output_width, h = (int)cinfo.output_height;
    uint8_t *pix = (uint8_t *)malloc((size_t)w * (size_t)h);
    if (!pix) { jpeg_finish_decompress(&cinfo); jpeg_destroy_decompress(&cinfo); fclose(f); return 0; }
    if (!is_cmyk) {
        while (cinfo.output_scanline < cinfo.output_height) {
            JSAMPROW row = pix + (size_t)cinfo.output_scanline * (size_t)w;
            jpeg_read_scanlines(&cinfo, &row, 1);
        }
    } else {
        uint8_t *rb = (uint8_t *)malloc((size_t)w * 4);
        while (cinfo.output_scanline < cinfo.output_height) {
            int y = (int)cinfo.output_scanline;
            JSAMPROW row = rb;
            jpeg_read_scanlines(&cinfo, &row, 1);
            uint8_t *dst = pix + (size_t)y * (size_t)w;
            for (int x = 0; x < w; ++x) {
                int r = (rb[4*x+0]*rb[4*x+3])/255, g = (rb[4*x+1]*rb[4*x+3])/255, b = (rb[4*x+2]*rb[4*x+3])/255;
                dst[x] = (uint8_t)((77*r + 150*g + 29*b) >> 8);
            }
        }
        free(rb);
    }
    jpeg_finish_decompress(&cinfo);
    jpeg_destroy_decompress(&cinfo);
    fclose(f);

    float sc = 1.0f;
    if (max_dim > 0 && (w > max_dim || h > max_dim)) {
        sc = (float)max_dim / (float)(w > h ? w : h);
        int dw = (int)(w * sc + 0.5f), dh = (int)(h * sc + 0.5f);
        if (dw < 16) dw = 16;
        if (dh < 16) dh = 16;
        uint8_t *dst = (uint8_t *)malloc((size_t)dw * (size_t)dh);
        float sy = (float)h / (float)dh, sx = (float)w / (float)dw;
        for (int y = 0; y < dh; ++y) {
            float fy = (y + 0.5f) * sy - 0.5f; if (fy < 0) fy = 0;
            int y0 = (int)fy, y1 = y0 + 1 < h ? y0 + 1 : h - 1; float wy = fy - y0;
            for (int x = 0; x < dw; ++x) {
                float fx = (x + 0.5f) * sx - 0.5f; if (fx < 0) fx = 0;
                int x0 = (int)fx, x1 = x0 + 1 < w ? x0 + 1 : w - 1; float wx = fx - x0;
                float v = (1-wy)*((1-wx)*pix[y0*w+x0] + wx*pix[y0*w+x1])
                        +    wy *((1-wx)*pix[y1*w+x0] + wx*pix[y1*w+x1]);
                int iv = (int)(v + 0.5f);
                dst[y*dw+x] = (uint8_t)(iv < 0 ? 0 : (iv > 255 ? 255 : iv));
            }
        }
        free(pix); pix = dst; w = dw; h = dh;
    }
    *out_pix = pix; *out_h = h; *out_w = w; *out_sc = sc;
    return 1;
}

static WiderImg *load_wider_train(const char *gt_path, const char *img_dir, int max_dim, int *out_n) {
    FILE *f = fopen(gt_path, "r");
    if (!f) { perror(gt_path); return NULL; }
    WiderImg *imgs = (WiderImg *)calloc(MAX_IMGS, sizeof(WiderImg));
    int n = 0;
    char line[512];
    while (n < MAX_IMGS && fgets(line, sizeof(line), f)) {
        line[strcspn(line, "\r\n")] = 0;
        if (!line[0]) continue;
        int nb = 0;
        if (fscanf(f, "%d\n", &nb) != 1) break;
        RectBox *tmp = (RectBox *)malloc((size_t)(nb > 0 ? nb : 1) * sizeof(RectBox));
        int k = 0;
        if (nb == 0) {
            if (!fgets(line, sizeof(line), f)) { free(tmp); break; }
        } else {
            char bline[512];
            for (int i = 0; i < nb; ++i) {
                if (!fgets(bline, sizeof(bline), f)) break;
                int x, y, w, h, bl, ex, il, iv, oc, po;
                if (sscanf(bline, "%d %d %d %d %d %d %d %d %d %d",
                           &x, &y, &w, &h, &bl, &ex, &il, &iv, &oc, &po) == 10) {
                    if (iv == 0 && bl <= 1 && oc <= 1 && w >= 20 && h >= 20) {
                        tmp[k++] = (RectBox){ y + 0.5f * h, x + 0.5f * w, (float)h, (float)w };
                    }
                }
            }
        }
        if (k > 0) {
            int pw = snprintf(imgs[n].path, sizeof(imgs[n].path), "%.250s/%.250s", img_dir, line);
            if (pw > 0 && pw < (int)sizeof(imgs[n].path)) {
                imgs[n].gt = tmp;
                imgs[n].ngt = k;
                n++;
            } else {
                free(tmp);
            }
        } else {
            free(tmp);
        }
    }
    fclose(f);

    #pragma omp parallel for schedule(dynamic, 16)
    for (int i = 0; i < n; ++i) {
        float sc = 1.0f;
        if (decode_jpeg_gray_capped(imgs[i].path, max_dim, &imgs[i].pix, &imgs[i].h, &imgs[i].w, &sc)) {
            int kept = 0;
            for (int b = 0; b < imgs[i].ngt; ++b) {
                RectBox g = imgs[i].gt[b];
                g.r *= sc; g.c *= sc; g.h *= sc; g.w *= sc;
                if (g.h >= 20.0f && g.w >= 20.0f) imgs[i].gt[kept++] = g;
            }
            imgs[i].ngt = kept;
        }
    }
    *out_n = n;
    return imgs;
}

static inline int bintest_ns(const int8_t *p, const NodeSamp *ns) {
    if (ns->interior) {
        int32_t o0 = picoreg_div256_floor((int32_t)p[0] * ns->is_row) * ns->w
                   + picoreg_div256_floor((int32_t)p[1] * ns->is_col);
        int32_t o1 = picoreg_div256_floor((int32_t)p[2] * ns->is_row) * ns->w
                   + picoreg_div256_floor((int32_t)p[3] * ns->is_col);
        return ns->base[o0] <= ns->base[o1];
    }
    int r1 = ns->ir + picoreg_div256_floor((int32_t)p[0] * ns->is_row);
    int c1 = ns->ic + picoreg_div256_floor((int32_t)p[1] * ns->is_col);
    int r2 = ns->ir + picoreg_div256_floor((int32_t)p[2] * ns->is_row);
    int c2 = ns->ic + picoreg_div256_floor((int32_t)p[3] * ns->is_col);
    if (r1 < 0) r1 = 0; else if (r1 >= ns->h) r1 = ns->h - 1;
    if (c1 < 0) c1 = 0; else if (c1 >= ns->w) c1 = ns->w - 1;
    if (r2 < 0) r2 = 0; else if (r2 >= ns->h) r2 = ns->h - 1;
    if (c2 < 0) c2 = 0; else if (c2 >= ns->w) c2 = ns->w - 1;
    return ns->base[(size_t)r1 * (size_t)ns->w + (size_t)c1]
        <= ns->base[(size_t)r2 * (size_t)ns->w + (size_t)c2];
}

static void grow_reg_tree(
    int8_t *tcodes, float *luts, int nodeidx, int d, int maxd, int O,
    NodeSamp *ns, int n, RegSample *train,
    int nrands, float lr, float leaf_l2,
    uint64_t *rng, double *thr_S1, int *thr_N1, int nthreads)
{
    if (d == maxd) {
        int lf = nodeidx - ((1 << maxd) - 1);
        double sum[4] = {0, 0, 0, 0};
        for (int i = 0; i < n; ++i)
            for (int o = 0; o < O; ++o) sum[o] += (double)ns[i].y[o];
        double denom = (double)n + (double)leaf_l2;
        float outv[4] = {0, 0, 0, 0};
        for (int o = 0; o < O; ++o) {
            outv[o] = denom > 1e-9 ? (float)((double)lr * sum[o] / denom) : 0.0f;
            luts[lf * O + o] = outv[o];
        }
        for (int i = 0; i < n; ++i) {
            int oi = ns[i].orig_idx;
            for (int o = 0; o < O; ++o) train[oi].res[o] -= outv[o];
        }
        return;
    }
    if (n <= 4) {
        memset(tcodes + 4 * nodeidx, 0, 4);
        grow_reg_tree(tcodes, luts, 2*nodeidx+1, d+1, maxd, O, ns, n, train, nrands, lr, leaf_l2, rng, thr_S1, thr_N1, nthreads);
        grow_reg_tree(tcodes, luts, 2*nodeidx+2, d+1, maxd, O, ns, 0, train, nrands, lr, leaf_l2, rng, thr_S1, thr_N1, nthreads);
        return;
    }

    int8_t p0[MAX_NRANDS], p1[MAX_NRANDS], p2[MAX_NRANDS], p3[MAX_NRANDS];
    for (int f = 0; f < nrands; ++f) {
        p0[f] = (int8_t)((int)(xorshift32(rng) % 255u) - 127);
        p1[f] = (int8_t)((int)(xorshift32(rng) % 255u) - 127);
        p2[f] = (int8_t)((int)(xorshift32(rng) % 255u) - 127);
        p3[f] = (int8_t)((int)(xorshift32(rng) % 255u) - 127);
    }

    double Stot[4] = {0, 0, 0, 0};
    double S1[MAX_NRANDS * 4];
    int    N1[MAX_NRANDS];
    memset(S1, 0, (size_t)nrands * 4 * sizeof(double));
    memset(N1, 0, (size_t)nrands * sizeof(int));

    if (n >= 512 && nthreads > 1) {
        memset(thr_S1, 0, (size_t)nthreads * (size_t)nrands * 4 * sizeof(double));
        memset(thr_N1, 0, (size_t)nthreads * (size_t)nrands * sizeof(int));
        double st0=0, st1=0, st2=0, st3=0;
        #pragma omp parallel reduction(+:st0,st1,st2,st3)
        {
            int tid = omp_get_thread_num();
            double *ts1 = thr_S1 + (size_t)tid * (size_t)nrands * 4;
            int    *tn1 = thr_N1 + (size_t)tid * (size_t)nrands;
            #pragma omp for schedule(static)
            for (int i = 0; i < n; ++i) {
                const NodeSamp s = ns[i];
                st0 += s.y[0]; st1 += s.y[1]; st2 += s.y[2]; st3 += s.y[3];
                if (s.interior) {
                    const uint8_t *base = s.base;
                    int32_t sr = s.is_row, sc = s.is_col, w = s.w;
                    for (int f = 0; f < nrands; ++f) {
                        int32_t o0 = picoreg_div256_floor((int32_t)p0[f] * sr) * w + picoreg_div256_floor((int32_t)p1[f] * sc);
                        int32_t o1 = picoreg_div256_floor((int32_t)p2[f] * sr) * w + picoreg_div256_floor((int32_t)p3[f] * sc);
                        if (base[o0] <= base[o1]) {
                            tn1[f]++;
                            ts1[4*f+0] += s.y[0]; ts1[4*f+1] += s.y[1];
                            ts1[4*f+2] += s.y[2]; ts1[4*f+3] += s.y[3];
                        }
                    }
                } else {
                    for (int f = 0; f < nrands; ++f) {
                        int8_t pc[4] = {p0[f], p1[f], p2[f], p3[f]};
                        if (bintest_ns(pc, &s)) {
                            tn1[f]++;
                            ts1[4*f+0] += s.y[0]; ts1[4*f+1] += s.y[1];
                            ts1[4*f+2] += s.y[2]; ts1[4*f+3] += s.y[3];
                        }
                    }
                }
            }
        }
        Stot[0]=st0; Stot[1]=st1; Stot[2]=st2; Stot[3]=st3;
        for (int tid = 0; tid < nthreads; ++tid) {
            const double *ts1 = thr_S1 + (size_t)tid * (size_t)nrands * 4;
            const int    *tn1 = thr_N1 + (size_t)tid * (size_t)nrands;
            for (int f = 0; f < nrands; ++f) {
                N1[f] += tn1[f];
                S1[4*f+0] += ts1[4*f+0]; S1[4*f+1] += ts1[4*f+1];
                S1[4*f+2] += ts1[4*f+2]; S1[4*f+3] += ts1[4*f+3];
            }
        }
    } else {
        for (int i = 0; i < n; ++i) {
            const NodeSamp s = ns[i];
            for (int o = 0; o < O; ++o) Stot[o] += s.y[o];
            for (int f = 0; f < nrands; ++f) {
                int8_t pc[4] = {p0[f], p1[f], p2[f], p3[f]};
                if (bintest_ns(pc, &s)) {
                    N1[f]++;
                    for (int o = 0; o < O; ++o) S1[4*f+o] += s.y[o];
                }
            }
        }
    }

    int best_f = 0;
    double best_gain = -1.0;
    for (int f = 0; f < nrands; ++f) {
        int n1 = N1[f], n0 = n - n1;
        if (n0 < 4 || n1 < 4) continue;
        double g0 = 0.0, g1 = 0.0;
        for (int o = 0; o < O; ++o) {
            double s1 = S1[4*f+o], s0 = Stot[o] - s1;
            g0 += s0 * s0;
            g1 += s1 * s1;
        }
        double gain = g0 / (double)n0 + g1 / (double)n1;
        if (gain > best_gain) { best_gain = gain; best_f = f; }
    }

    int8_t best_p[4] = {p0[best_f], p1[best_f], p2[best_f], p3[best_f]};
    memcpy(tcodes + 4 * nodeidx, best_p, 4);

    int i = 0, j = n - 1;
    while (i <= j) {
        if (!bintest_ns(best_p, &ns[i])) i++;
        else { NodeSamp tmp = ns[i]; ns[i] = ns[j]; ns[j] = tmp; j--; }
    }
    int n0 = i;
    grow_reg_tree(tcodes, luts, 2*nodeidx+1, d+1, maxd, O, ns, n0, train, nrands, lr, leaf_l2, rng, thr_S1, thr_N1, nthreads);
    grow_reg_tree(tcodes, luts, 2*nodeidx+2, d+1, maxd, O, ns + n0, n - n0, train, nrands, lr, leaf_l2, rng, thr_S1, thr_N1, nthreads);
}

static void eval_samples(const char *tag, const RegSample *s, int n) {
    double sum_iou = 0.0;
    int ge50 = 0, ge75 = 0;
    for (int i = 0; i < n; ++i) {
        float iou = rect_iou(s[i].cur_r, s[i].cur_c, s[i].cur_h, s[i].cur_w,
                             s[i].gt_r,  s[i].gt_c,  s[i].gt_h,  s[i].gt_w);
        sum_iou += iou;
        if (iou >= 0.50f) ge50++;
        if (iou >= 0.75f) ge75++;
    }
    printf("  [%s] n=%d | mean_IoU=%.4f | IoU>=0.50: %.2f%% | IoU>=0.75: %.2f%%\n",
           tag, n, sum_iou / (double)n, 100.0 * ge50 / n, 100.0 * ge75 / n);
}

int main(int argc, char **argv) {
    const char *casc_path  = "bench/cascades/facefinder";
    const char *casc2_path = NULL;
    const char *out_path   = "exp/cascades/reg_default.reg";
    int K = 4, T = 16, D = 5, O = 4, nrands = 256, max_dim = 640, jitter = 3;
    float span = 1.5f, lr = 0.12f, leaf_l2 = 10.0f;

    for (int i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "--cascade") && i+1 < argc) casc_path = argv[++i];
        else if (!strcmp(argv[i], "--cascade2") && i+1 < argc) casc2_path = argv[++i];
        else if (!strcmp(argv[i], "--out") && i+1 < argc) out_path = argv[++i];
        else if (!strcmp(argv[i], "--stages") && i+1 < argc) K = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--trees") && i+1 < argc) T = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--depth") && i+1 < argc) D = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--outputs") && i+1 < argc) O = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--nrands") && i+1 < argc) nrands = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--span") && i+1 < argc) span = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--lr") && i+1 < argc) lr = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--l2") && i+1 < argc) leaf_l2 = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--jitter") && i+1 < argc) jitter = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--max-dim") && i+1 < argc) max_dim = atoi(argv[++i]);
    }

    double t0 = now_sec();
    FILE *cf = fopen(casc_path, "rb");
    if (!cf) { perror(casc_path); return 1; }
    fseek(cf, 0, SEEK_END); long csz = ftell(cf); rewind(cf);
    void *casc = malloc((size_t)csz);
    if (fread(casc, 1, (size_t)csz, cf) != (size_t)csz) return 1;
    fclose(cf);

    void *casc2 = NULL;
    if (casc2_path) {
        FILE *cf2 = fopen(casc2_path, "rb");
        if (cf2) {
            fseek(cf2, 0, SEEK_END); long csz2 = ftell(cf2); rewind(cf2);
            casc2 = malloc((size_t)csz2);
            if (fread(casc2, 1, (size_t)csz2, cf2) != (size_t)csz2) { free(casc2); casc2 = NULL; }
            fclose(cf2);
        }
    }

    int nimgs = 0;
    WiderImg *imgs = load_wider_train(
        "datasets/wider_face/wider_face_split/wider_face_train_bbx_gt.txt",
        "datasets/wider_face/WIDER_train/images", max_dim, &nimgs);
    if (!imgs) return 1;
    printf("Loaded %d WIDER_train images in %.2f s\n", nimgs, now_sec() - t0);

    /* Harvest real detector boxes matched to WIDER_train GT (90% train, 10% internal val) */
    int nthreads = omp_get_max_threads();
    RegSample **t_tr = (RegSample **)calloc((size_t)nthreads, sizeof(RegSample *));
    RegSample **t_va = (RegSample **)calloc((size_t)nthreads, sizeof(RegSample *));
    int *tr_cnt = (int *)calloc((size_t)nthreads, sizeof(int));
    int *tr_cap = (int *)calloc((size_t)nthreads, sizeof(int));
    int *va_cnt = (int *)calloc((size_t)nthreads, sizeof(int));
    int *va_cap = (int *)calloc((size_t)nthreads, sizeof(int));

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        uint64_t rng = 0x9e3779b97f4a7c15ULL ^ ((uint64_t)(tid + 1) * 0xbf58476d1ce4e5b9ULL);
        tr_cap[tid] = 4096; t_tr[tid] = (RegSample *)malloc((size_t)tr_cap[tid] * sizeof(RegSample));
        va_cap[tid] = 1024; t_va[tid] = (RegSample *)malloc((size_t)va_cap[tid] * sizeof(RegSample));
        float *rcsq = (float *)malloc(4 * 2048 * sizeof(float));

        #pragma omp for schedule(dynamic, 16)
        for (int i = 0; i < nimgs; ++i) {
            if (!imgs[i].pix || imgs[i].ngt == 0) continue;
            int is_val = ((i % 10) == 0);
            int nc = casc2 ? 2 : 1;
            for (int ci = 0; ci < nc; ++ci) {
                void *cc = (ci == 0) ? casc : casc2;
                int nd = find_objects(rcsq, 2048, cc, 0.0f, imgs[i].pix, imgs[i].h, imgs[i].w, imgs[i].w,
                                      1.1f, 0.1f, 24.0f, (float)(imgs[i].h < imgs[i].w ? imgs[i].h : imgs[i].w));
                nd = cluster_detections(rcsq, nd);
                for (int d = 0; d < nd; ++d) {
                    if (rcsq[4*d+3] < 0.5f) continue;
                    float dr = rcsq[4*d+0], dc = rcsq[4*d+1], ds = rcsq[4*d+2];
                    int best_g = -1; float best_iou = 0.0f;
                    for (int g = 0; g < imgs[i].ngt; ++g) {
                        float iou = rect_iou(dr, dc, ds, ds,
                                             imgs[i].gt[g].r, imgs[i].gt[g].c, imgs[i].gt[g].h, imgs[i].gt[g].w);
                        if (iou > best_iou) { best_iou = iou; best_g = g; }
                    }
                    if (best_g < 0 || best_iou < 0.30f) continue;
                    RectBox gt = imgs[i].gt[best_g];
                    /* For 3-output square mode, set square target s* = sqrt(h*w) or optimal IoU square */
                    float gth = (O == 3) ? sqrtf(gt.h * gt.w) : gt.h;
                    float gtw = (O == 3) ? sqrtf(gt.h * gt.w) : gt.w;
                    if (is_val) {
                        if (ci == 0) {
                            if (va_cnt[tid] >= va_cap[tid]) {
                                va_cap[tid] *= 2;
                                t_va[tid] = (RegSample *)realloc(t_va[tid], (size_t)va_cap[tid] * sizeof(RegSample));
                            }
                            t_va[tid][va_cnt[tid]++] = (RegSample){ i, 0, dr, dc, ds, ds, gt.r, gt.c, gth, gtw, {0} };
                        }
                    } else {
                        /* Original + horizontal flip + synthetic jitter copies */
                        int ncopies = 1 + jitter;
                        for (int cp = 0; cp < ncopies; ++cp) {
                            float rr = dr, ccx = dc, ss = ds;
                            if (cp > 0) {
                                float jr = (((float)(xorshift32(&rng) & 1023u)/1023.0f) - 0.5f) * 0.20f * ds;
                                float jc = (((float)(xorshift32(&rng) & 1023u)/1023.0f) - 0.5f) * 0.20f * ds;
                                float js = expf((((float)(xorshift32(&rng) & 1023u)/1023.0f) - 0.5f) * 0.24f);
                                rr += jr; ccx += jc; ss *= js;
                                if (rect_iou(rr, ccx, ss, ss, gt.r, gt.c, gt.h, gt.w) < 0.25f) continue;
                            }
                            for (int fl = 0; fl < 2; ++fl) {
                                if (tr_cnt[tid] >= tr_cap[tid]) {
                                    tr_cap[tid] *= 2;
                                    t_tr[tid] = (RegSample *)realloc(t_tr[tid], (size_t)tr_cap[tid] * sizeof(RegSample));
                                }
                                t_tr[tid][tr_cnt[tid]++] = (RegSample){ i, (int8_t)fl, rr, ccx, ss, ss, gt.r, gt.c, gth, gtw, {0} };
                            }
                        }
                    }
                }
            }
        }
        free(rcsq);
    }

    int ntr = 0, nva = 0;
    for (int t = 0; t < nthreads; ++t) { ntr += tr_cnt[t]; nva += va_cnt[t]; }
    RegSample *train = (RegSample *)malloc((size_t)ntr * sizeof(RegSample));
    RegSample *val   = (RegSample *)malloc((size_t)nva * sizeof(RegSample));
    int pt = 0, pv = 0;
    for (int t = 0; t < nthreads; ++t) {
        memcpy(train + pt, t_tr[t], (size_t)tr_cnt[t] * sizeof(RegSample)); pt += tr_cnt[t]; free(t_tr[t]);
        memcpy(val   + pv, t_va[t], (size_t)va_cnt[t] * sizeof(RegSample)); pv += va_cnt[t]; free(t_va[t]);
    }
    free(t_tr); free(t_va); free(tr_cnt); free(tr_cap); free(va_cnt); free(va_cap);
    printf("Harvested train=%d val=%d samples in %.2f s\n", ntr, nva, now_sec() - t0);

    /* Print raw baseline & static-affine control on internal WIDER val */
    eval_samples("val_raw   ", val, nva);
    double m_dr = 0, m_lh = 0, m_lw = 0;
    for (int i = 0; i < ntr; ++i) {
        float s = sqrtf(train[i].cur_h * train[i].cur_w);
        m_dr += (train[i].gt_r - train[i].cur_r) / s;
        m_lh += logf(train[i].gt_h / train[i].cur_h);
        m_lw += logf(train[i].gt_w / train[i].cur_w);
    }
    m_dr /= ntr; m_lh /= ntr; m_lw /= ntr;
    printf("  Static affine fit on WIDER_train: dr=%.4f*s, h=%.4f*s, w=%.4f*s\n", m_dr, exp(m_lh), exp(m_lw));
    {
        RegSample *vaff = (RegSample *)malloc((size_t)nva * sizeof(RegSample));
        memcpy(vaff, val, (size_t)nva * sizeof(RegSample));
        for (int i = 0; i < nva; ++i) {
            float s = vaff[i].cur_h;
            vaff[i].cur_r += (float)m_dr * s;
            vaff[i].cur_h = (float)exp(m_lh) * s;
            vaff[i].cur_w = (float)exp(m_lw) * s;
        }
        eval_samples("val_affine", vaff, nva);
        free(vaff);
    }

    /* Allocate model buffer */
    int nnodes = (1 << D) - 1, nleaves = 1 << D;
    size_t tc_bytes = (size_t)nnodes * 4;
    size_t lut_bytes = (size_t)nleaves * (size_t)O * sizeof(float);
    size_t tree_stride = tc_bytes + lut_bytes;
    size_t model_bytes = sizeof(PicoRegHeader) + (size_t)K * (size_t)T * tree_stride;
    uint8_t *model = (uint8_t *)calloc(model_bytes, 1);
    PicoRegHeader *hdr = (PicoRegHeader *)model;
    *hdr = (PicoRegHeader){ PICOREG_MAGIC, 1, K, T, D, O, span, 0.0f };

    NodeSamp *ns = (NodeSamp *)malloc((size_t)ntr * sizeof(NodeSamp));
    double *thr_S1 = (double *)malloc((size_t)nthreads * (size_t)nrands * 4 * sizeof(double));
    int    *thr_N1 = (int *)malloc((size_t)nthreads * (size_t)nrands * sizeof(int));
    uint64_t rng = 123456789ULL;

    for (int st = 0; st < K; ++st) {
        double ts = now_sec();
        /* Compute stage residual targets relative to current boxes */
        float *orig_res = (float *)malloc((size_t)ntr * 4 * sizeof(float));
        #pragma omp parallel for
        for (int i = 0; i < ntr; ++i) {
            float s = sqrtf(train[i].cur_h * train[i].cur_w);
            float dc_sign = train[i].flip ? -1.0f : 1.0f;
            float r0 = (train[i].gt_r - train[i].cur_r) / s;
            float r1 = dc_sign * (train[i].gt_c - train[i].cur_c) / s;
            float r2 = logf(train[i].gt_h / train[i].cur_h);
            float r3 = logf(train[i].gt_w / train[i].cur_w);
            if (r0 < -0.5f) r0 = -0.5f; else if (r0 > 0.5f) r0 = 0.5f;
            if (r1 < -0.5f) r1 = -0.5f; else if (r1 > 0.5f) r1 = 0.5f;
            if (r2 < -0.5f) r2 = -0.5f; else if (r2 > 0.5f) r2 = 0.5f;
            if (r3 < -0.5f) r3 = -0.5f; else if (r3 > 0.5f) r3 = 0.5f;
            train[i].res[0] = r0; train[i].res[1] = r1; train[i].res[2] = r2; train[i].res[3] = r3;
            orig_res[4*i+0] = r0; orig_res[4*i+1] = r1; orig_res[4*i+2] = r2; orig_res[4*i+3] = r3;
        }

        for (int t = 0; t < T; ++t) {
            /* Repack NodeSamp with updated residuals */
            #pragma omp parallel for
            for (int i = 0; i < ntr; ++i) {
                const WiderImg *im = &imgs[train[i].img_idx];
                float s = sqrtf(train[i].cur_h * train[i].cur_w);
                int is = (int)(s * span + 0.5f);
                int ir = (int)(train[i].cur_r + 0.5f);
                int ic = (int)(train[i].cur_c + 0.5f);
                int half = (127 * is) / 256 + 1;
                uint8_t inter = (uint8_t)(ir >= half && ir + half < im->h && ic >= half && ic + half < im->w);
                ns[i].base = inter ? (im->pix + (size_t)ir * (size_t)im->w + (size_t)ic) : im->pix;
                ns[i].ir = ir; ns[i].ic = ic;
                ns[i].is_row = is; ns[i].is_col = train[i].flip ? -is : is;
                ns[i].h = im->h; ns[i].w = im->w;
                ns[i].orig_idx = i;
                ns[i].interior = inter;
                for (int o = 0; o < 4; ++o) ns[i].y[o] = train[i].res[o];
            }
            uint8_t *tptr = model + sizeof(PicoRegHeader) + ((size_t)st * (size_t)T + (size_t)t) * tree_stride;
            grow_reg_tree((int8_t *)tptr, (float *)(tptr + tc_bytes), 0, 0, D, O,
                          ns, ntr, train, nrands, lr, leaf_l2, &rng, thr_S1, thr_N1, nthreads);
        }

        /* Apply stage predictions to update current boxes (coordinate re-centering!) */
        #pragma omp parallel for
        for (int i = 0; i < ntr; ++i) {
            float pred[4];
            for (int o = 0; o < O; ++o) pred[o] = orig_res[4*i+o] - train[i].res[o];
            float s = sqrtf(train[i].cur_h * train[i].cur_w);
            float dc_sign = train[i].flip ? -1.0f : 1.0f;
            train[i].cur_r += pred[0] * s;
            train[i].cur_c += dc_sign * pred[1] * s;
            if (O == 3) {
                float ns_sz = s * expf(pred[2]);
                train[i].cur_h = ns_sz; train[i].cur_w = ns_sz;
            } else {
                train[i].cur_h *= expf(pred[2]);
                train[i].cur_w *= expf(pred[3]);
            }
        }
        free(orig_res);

        /* Evaluate prefix model (st+1 stages) on internal val */
        hdr->nstages = st + 1;
        RegSample *ve = (RegSample *)malloc((size_t)nva * sizeof(RegSample));
        memcpy(ve, val, (size_t)nva * sizeof(RegSample));
        #pragma omp parallel for
        for (int i = 0; i < nva; ++i) {
            const WiderImg *im = &imgs[ve[i].img_idx];
            picoreg_refine(model, im->pix, im->h, im->w, im->w,
                           &ve[i].cur_r, &ve[i].cur_c, &ve[i].cur_h, &ve[i].cur_w);
        }
        printf("Stage %d/%d (%.2f s):\n", st + 1, K, now_sec() - ts);
        eval_samples("train     ", train, ntr);
        eval_samples("val       ", ve, nva);
        free(ve);
    }

    hdr->nstages = K;
    FILE *of = fopen(out_path, "wb");
    if (!of) { perror(out_path); return 1; }
    fwrite(model, 1, model_bytes, of);
    fclose(of);
    printf("Saved %s (%zu bytes = %.1f KB) in %.2f s total\n",
           out_path, model_bytes, (double)model_bytes / 1024.0, now_sec() - t0);

    free(model); free(ns); free(thr_S1); free(thr_N1); free(train); free(val);
    for (int i = 0; i < nimgs; ++i) { free(imgs[i].pix); free(imgs[i].gt); }
    free(imgs); free(casc); free(casc2);
    return 0;
}

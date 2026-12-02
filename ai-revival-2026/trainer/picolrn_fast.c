/*
 *  exp/picolrn_fast.c — Fast, modernized pure-C11 + OpenMP pico cascade trainer.
 *
 *  Phase 1 speedups over upstream tools/picolrn.c (same v3 binary cascade format):
 *    1. Sample-outer, feature-inner OpenMP split search over contiguous NodeSample
 *       structs (keeps each window's image patch in L1 across all NRANDS tests;
 *       eliminates 128x DRAM pointer-chasing & indirect inds[] lookups).
 *    2. Algebraic WMSE simplification (tvals in {-1,+1} -> only W1/S1 tracked,
 *       W0/S0 derived; NaN guard on degenerate splits; single-pass partition;
 *       direct leaf update of os[] eliminating post-tree re-evaluation).
 *    3. Exact O(Np log Np) quantile sort replacing the O(8000*N) 0.001 linear scan.
 *    4. Two-tier 8-wide precomputed-offset detector (from core/picornt_exact.c)
 *       inside search_for_training_data() with thread-local buffers & per-image
 *       reservoir sampling (eliminates lock contention & top-left bias).
 *    5. Lock-free thread-local counters & batched writes in sample_training_data().
 *
 *  Phase 2 & 3 quality/speed knobs (all default to upstream behavior unless set):
 *    --loss exp|logit        : Exponential (AdaBoost) or Logistic (LogitBoost) weights
 *    --shrink <f>            : Leaf learning rate (default 1.0)
 *    --leaf-l2 <f>           : L2 leaf smoothing in avg-weight units (default 0.0)
 *    --nrands <n>            : Candidate splits per node (default 128, up to 2048)
 *    --early-nrands <n>      : Larger split budget for trees 0..15 (default = nrands)
 *    --sym-frac <f>          : Fraction of symmetric/structured candidate splits (default 0.0)
 *    --hflip 0|1             : Zero-RAM horizontal-flip augmentation via signed s_col
 *    --pos-jitter <n>        : Extra jittered positive copies per GT face (+/-5% r,c,s)
 *    --interior-neg 0|1      : Sample random negatives strictly interior + log-uniform scale
 *    --soft-cal <q> <m>      : Post-training soft-cascade per-tree threshold calibration
 *    --stage-sched <csv>     : Explicit trees-per-stage schedule (e.g. facefinder 24 stages)
 *    --skip-est-fpr 0|1      : Skip redundant sample_training_data() FPR probe after scans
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

#define MAX(a, b) ((a)>(b)?(a):(b))
#define MIN(a, b) ((a)<(b)?(a):(b))

#define MAX_TREES   1024
#define MAX_NRANDS  2048
#define MAX_IMAGES  65536
#define MAX_OBJECTS 400000
#define MAX_SAMPLES 600000

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static inline uint32_t xorshift32(uint64_t *st) {
    uint64_t x = *st;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    *st = x;
    return (uint32_t)(x >> 16);
}

static inline int32_t div256_floor(int32_t x) { return x >> 8; }

/* ---------------- Dataset Storage ---------------- */
typedef struct {
    uint8_t *pix;
    int h, w;
    int obj_start, obj_end;
} TrainImg;

typedef struct {
    int r, c, s, iind;
} GtObj;

static TrainImg *g_imgs = NULL;
static int g_nimgs = 0;
static GtObj *g_objs = NULL;
static int g_nobjs = 0;

static int decode_jpeg_gray_capped(const char *path, int max_dim,
                                   uint8_t **out_pix, int *out_h, int *out_w, float *out_scale)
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
    *out_pix = pix; *out_h = h; *out_w = w; *out_scale = sc;
    return 1;
}

static int load_rid(const char *path) {
    FILE *f = fopen(path, "rb");
    if (!f) { perror(path); return 0; }
    g_imgs = (TrainImg *)calloc(MAX_IMAGES, sizeof(TrainImg));
    g_objs = (GtObj *)calloc(MAX_OBJECTS, sizeof(GtObj));
    g_nimgs = 0; g_nobjs = 0;
    while (g_nimgs < MAX_IMAGES) {
        int h, w, n;
        if (fread(&h, sizeof(int), 1, f) != 1) break;
        if (fread(&w, sizeof(int), 1, f) != 1) break;
        uint8_t *pix = (uint8_t *)malloc((size_t)h * (size_t)w);
        if (!pix || fread(pix, 1, (size_t)h * (size_t)w, f) != (size_t)h * (size_t)w) { free(pix); break; }
        if (fread(&n, sizeof(int), 1, f) != 1) { free(pix); break; }
        g_imgs[g_nimgs].pix = pix;
        g_imgs[g_nimgs].h = h;
        g_imgs[g_nimgs].w = w;
        g_imgs[g_nimgs].obj_start = g_nobjs;
        for (int i = 0; i < n; ++i) {
            int r, c, s;
            if (fread(&r, sizeof(int), 1, f) != 1) break;
            if (fread(&c, sizeof(int), 1, f) != 1) break;
            if (fread(&s, sizeof(int), 1, f) != 1) break;
            if (g_nobjs < MAX_OBJECTS) g_objs[g_nobjs++] = (GtObj){ r, c, s, g_nimgs };
        }
        g_imgs[g_nimgs].obj_end = g_nobjs;
        g_nimgs++;
    }
    fclose(f);
    return g_nimgs > 0;
}

/* Manifest format per line: <img_path> <nboxes> [r0 c0 s0 r1 c1 s1 ...] */
typedef struct { char path[512]; int nb; int *rcs; } ManifestLine;

static int load_manifest(const char *path, int max_dim, int min_obj_size) {
    FILE *f = fopen(path, "r");
    if (!f) { perror(path); return 0; }
    ManifestLine *lines = (ManifestLine *)calloc(MAX_IMAGES, sizeof(ManifestLine));
    int nlines = 0;
    char *buf = (char *)malloc(131072);
    while (nlines < MAX_IMAGES && fgets(buf, 131072, f)) {
        char *p = buf;
        while (*p == ' ' || *p == '\t') p++;
        if (*p == '\0' || *p == '\n' || *p == '#') continue;
        char *sp = p;
        while (*sp && *sp != ' ' && *sp != '\t' && *sp != '\n' && *sp != '\r') sp++;
        size_t plen = (size_t)(sp - p);
        if (plen >= sizeof(lines[nlines].path)) continue;
        memcpy(lines[nlines].path, p, plen);
        lines[nlines].path[plen] = '\0';
        p = sp;
        int nb = (int)strtol(p, &p, 10);
        lines[nlines].nb = nb;
        if (nb > 0) {
            lines[nlines].rcs = (int *)malloc((size_t)nb * 3 * sizeof(int));
            for (int i = 0; i < nb * 3; ++i) lines[nlines].rcs[i] = (int)strtol(p, &p, 10);
        }
        nlines++;
    }
    free(buf); fclose(f);

    uint8_t **pixs = (uint8_t **)calloc((size_t)nlines, sizeof(uint8_t *));
    int *hs = (int *)calloc((size_t)nlines, sizeof(int));
    int *ws = (int *)calloc((size_t)nlines, sizeof(int));
    float *scs = (float *)calloc((size_t)nlines, sizeof(float));

    #pragma omp parallel for schedule(dynamic, 16)
    for (int i = 0; i < nlines; ++i) {
        decode_jpeg_gray_capped(lines[i].path, max_dim, &pixs[i], &hs[i], &ws[i], &scs[i]);
    }

    g_imgs = (TrainImg *)calloc((size_t)nlines + 1, sizeof(TrainImg));
    g_objs = (GtObj *)calloc(MAX_OBJECTS, sizeof(GtObj));
    g_nimgs = 0; g_nobjs = 0;
    for (int i = 0; i < nlines; ++i) {
        if (!pixs[i]) { free(lines[i].rcs); continue; }
        float sc = scs[i];
        int h = hs[i], w = ws[i];
        g_imgs[g_nimgs].pix = pixs[i];
        g_imgs[g_nimgs].h = h;
        g_imgs[g_nimgs].w = w;
        g_imgs[g_nimgs].obj_start = g_nobjs;
        for (int b = 0; b < lines[i].nb; ++b) {
            int raw_s = lines[i].rcs[3*b+2];
            int is_ign = (raw_s < 0);
            int abs_s = is_ign ? -raw_s : raw_s;
            int r = (int)llroundf((float)lines[i].rcs[3*b+0] * sc);
            int c = (int)llroundf((float)lines[i].rcs[3*b+1] * sc);
            int s = (int)llroundf((float)abs_s * sc);
            if (!is_ign && s < min_obj_size) continue;
            if (is_ign && s < 8) continue;
            if (r < 0 || r >= h || c < 0 || c >= w) continue;
            if (g_nobjs < MAX_OBJECTS) g_objs[g_nobjs++] = (GtObj){ r, c, is_ign ? -s : s, g_nimgs };
        }
        g_imgs[g_nimgs].obj_end = g_nobjs;
        g_nimgs++;
        free(lines[i].rcs);
    }
    free(lines); free(pixs); free(hs); free(ws); free(scs);
    return g_nimgs > 0;
}

/* ---------------- Cascade State (v3 format) ---------------- */
static int32_t g_version = 3;
static int8_t  g_bbox[4] = {-127, +127, -127, +127};
static int     g_tdepth = 6;
static int     g_ntrees = 0;
static int32_t g_tcodes[MAX_TREES][256];
static float   g_luts[MAX_TREES][256];
static float   g_thrs[MAX_TREES];

static int save_cascade(const char *path) {
    FILE *f = fopen(path, "wb");
    if (!f) { perror(path); return 0; }
    int n_nodes = (1 << g_tdepth) - 1;
    int n_leaves = 1 << g_tdepth;
    fwrite(&g_version, sizeof(int32_t), 1, f);
    fwrite(g_bbox, sizeof(int8_t), 4, f);
    fwrite(&g_tdepth, sizeof(int32_t), 1, f);
    fwrite(&g_ntrees, sizeof(int32_t), 1, f);
    for (int i = 0; i < g_ntrees; ++i) {
        fwrite(g_tcodes[i], sizeof(int32_t), (size_t)n_nodes, f);
        fwrite(g_luts[i], sizeof(float), (size_t)n_leaves, f);
        fwrite(&g_thrs[i], sizeof(float), 1, f);
    }
    fclose(f);
    return 1;
}

/* ---------------- Sample Representation ---------------- */
typedef struct {
    int32_t r, c, s, iind;
    int8_t  tval;   /* +1 or -1 */
    int8_t  flip;   /* 0 or 1 (horizontal mirror via -s_col) */
    float   o;      /* current cascade score */
} TrainSample;

typedef struct {
    const uint8_t *base; /* interior: pix + r*w + c; border: pix */
    int32_t r, c, s_row, s_col, h, w;
    int32_t orig_idx;
    float   w_abs;
    float   w_signed;
    uint8_t interior;
} NodeSample;

static inline int bintest_sample(int32_t tcode, const NodeSample *ns) {
    const int8_t *p = (const int8_t *)&tcode;
    if (ns->interior) {
        int32_t off0 = div256_floor((int32_t)p[0] * ns->s_row) * ns->w + div256_floor((int32_t)p[1] * ns->s_col);
        int32_t off1 = div256_floor((int32_t)p[2] * ns->s_row) * ns->w + div256_floor((int32_t)p[3] * ns->s_col);
        return ns->base[off0] <= ns->base[off1];
    }
    int r1 = (256 * ns->r + (int32_t)p[0] * ns->s_row) / 256;
    int c1 = (256 * ns->c + (int32_t)p[1] * ns->s_col) / 256;
    int r2 = (256 * ns->r + (int32_t)p[2] * ns->s_row) / 256;
    int c2 = (256 * ns->c + (int32_t)p[3] * ns->s_col) / 256;
    r1 = MIN(MAX(0, r1), ns->h - 1); c1 = MIN(MAX(0, c1), ns->w - 1);
    r2 = MIN(MAX(0, r2), ns->h - 1); c2 = MIN(MAX(0, c2), ns->w - 1);
    return ns->base[(size_t)r1 * (size_t)ns->w + (size_t)c1]
        <= ns->base[(size_t)r2 * (size_t)ns->w + (size_t)c2];
}

static inline int bintest_raw(int32_t tcode, int r, int c, int s_row, int s_col, int iind) {
    const int8_t *p = (const int8_t *)&tcode;
    int h = g_imgs[iind].h, w = g_imgs[iind].w;
    int r1 = (256 * r + (int32_t)p[0] * s_row) / 256;
    int c1 = (256 * c + (int32_t)p[1] * s_col) / 256;
    int r2 = (256 * r + (int32_t)p[2] * s_row) / 256;
    int c2 = (256 * c + (int32_t)p[3] * s_col) / 256;
    r1 = MIN(MAX(0, r1), h - 1); c1 = MIN(MAX(0, c1), w - 1);
    r2 = MIN(MAX(0, r2), h - 1); c2 = MIN(MAX(0, c2), w - 1);
    const uint8_t *pix = g_imgs[iind].pix;
    return pix[(size_t)r1 * (size_t)w + (size_t)c1] <= pix[(size_t)r2 * (size_t)w + (size_t)c2];
}

static int classify_scalar(float *o, int r, int c, int s, int flip, int iind) {
    float q = 0.0f;
    if (g_ntrees == 0) { *o = 0.0f; return 1; }
    int s_col = flip ? -s : s;
    const uint8_t *pix = g_imgs[iind].pix;
    int h = g_imgs[iind].h, w = g_imgs[iind].w;
    int half = (127 * s) / 256 + 1;
    int interior = (r >= half && r + half < h && c >= half && c + half < w);
    const uint8_t *base = interior ? (pix + (size_t)r * (size_t)w + (size_t)c) : pix;
    int n_leaves = 1 << g_tdepth;

    for (int t = 0; t < g_ntrees; ++t) {
        int idx = 1;
        if (interior) {
            for (int lv = 0; lv < g_tdepth; ++lv) {
                const int8_t *p = (const int8_t *)&g_tcodes[t][idx - 1];
                int32_t o0 = div256_floor((int32_t)p[0] * s) * w + div256_floor((int32_t)p[1] * s_col);
                int32_t o1 = div256_floor((int32_t)p[2] * s) * w + div256_floor((int32_t)p[3] * s_col);
                idx = (idx << 1) + (base[o0] <= base[o1]);
            }
        } else {
            for (int lv = 0; lv < g_tdepth; ++lv)
                idx = (idx << 1) + bintest_raw(g_tcodes[t][idx - 1], r, c, s, s_col, iind);
        }
        q += g_luts[t][idx - n_leaves];
        if (q <= g_thrs[t]) { *o = q; return -1; }
    }
    *o = q;
    return 1;
}

/* ---------------- Fast Two-Tier 8-Wide Scanner for Hard-Negative Mining ---------------- */
#define M_T1_TREES 4
#define M_T1_FLUSH 256
#define M_T1_CAP   (M_T1_FLUSH + 16)
#define M_S3_FLUSH 1024
#define M_S3_CAP   (M_S3_FLUSH + M_T1_CAP)
#define M_COL_MAX  4096

static inline void precomp_tree_upright(int32_t *off, int t, int s, int w) {
    int n_nodes = (1 << g_tdepth) - 1;
    for (int idx = 1; idx <= n_nodes; ++idx) {
        const int8_t *p = (const int8_t *)&g_tcodes[t][idx - 1];
        off[2*idx + 0] = div256_floor((int32_t)p[0] * s) * w + div256_floor((int32_t)p[1] * s);
        off[2*idx + 1] = div256_floor((int32_t)p[2] * s) * w + div256_floor((int32_t)p[3] * s);
    }
}

#define M_STEP(b, i, o) ((i) = ((i) << 1) + ((b)[(o)[2*(i)]] <= (b)[(o)[2*(i)+1]]))

static inline int eval_tree_1x(const uint8_t *b, const int32_t *off, int td) {
    int idx = 2 + (b[off[2]] <= b[off[3]]);
    for (int lv = 1; lv < td; ++lv) M_STEP(b, idx, off);
    return idx - (1 << td);
}

static inline void eval_tree_4x(
    const uint8_t *b0, const uint8_t *b1, const uint8_t *b2, const uint8_t *b3,
    const int32_t *off, int td, int *l0, int *l1, int *l2, int *l3)
{
    int32_t r0 = off[2], r1 = off[3];
    int i0 = 2+(b0[r0]<=b0[r1]), i1 = 2+(b1[r0]<=b1[r1]), i2 = 2+(b2[r0]<=b2[r1]), i3 = 2+(b3[r0]<=b3[r1]);
    for (int lv = 1; lv < td; ++lv) {
        M_STEP(b0, i0, off); M_STEP(b1, i1, off); M_STEP(b2, i2, off); M_STEP(b3, i3, off);
    }
    int nl = 1 << td;
    *l0 = i0 - nl; *l1 = i1 - nl; *l2 = i2 - nl; *l3 = i3 - nl;
}

static inline void eval_tree_8x(
    const uint8_t *b0, const uint8_t *b1, const uint8_t *b2, const uint8_t *b3,
    const uint8_t *b4, const uint8_t *b5, const uint8_t *b6, const uint8_t *b7,
    const int32_t *off, int td,
    int *l0, int *l1, int *l2, int *l3, int *l4, int *l5, int *l6, int *l7)
{
    int32_t r0 = off[2], r1 = off[3];
    int i0 = 2+(b0[r0]<=b0[r1]), i1 = 2+(b1[r0]<=b1[r1]), i2 = 2+(b2[r0]<=b2[r1]), i3 = 2+(b3[r0]<=b3[r1]);
    int i4 = 2+(b4[r0]<=b4[r1]), i5 = 2+(b5[r0]<=b5[r1]), i6 = 2+(b6[r0]<=b6[r1]), i7 = 2+(b7[r0]<=b7[r1]);
    for (int lv = 1; lv < td; ++lv) {
        M_STEP(b0, i0, off); M_STEP(b1, i1, off); M_STEP(b2, i2, off); M_STEP(b3, i3, off);
        M_STEP(b4, i4, off); M_STEP(b5, i5, off); M_STEP(b6, i6, off); M_STEP(b7, i7, off);
    }
    int nl = 1 << td;
    *l0=i0-nl; *l1=i1-nl; *l2=i2-nl; *l3=i3-nl; *l4=i4-nl; *l5=i5-nl; *l6=i6-nl; *l7=i7-nl;
}

static int apply_precomp(int n, uint32_t *bp, float *bq, const uint8_t *pix, const int32_t *off, int t, int td) {
    const float *lut = g_luts[t];
    float thr = g_thrs[t];
    if (thr <= -14.5f) {
        int k = 0;
        for (; k + 7 < n; k += 8) {
            int l0,l1,l2,l3,l4,l5,l6,l7;
            eval_tree_8x(pix+bp[k+0],pix+bp[k+1],pix+bp[k+2],pix+bp[k+3],
                         pix+bp[k+4],pix+bp[k+5],pix+bp[k+6],pix+bp[k+7],
                         off, td, &l0,&l1,&l2,&l3,&l4,&l5,&l6,&l7);
            bq[k+0]+=lut[l0]; bq[k+1]+=lut[l1]; bq[k+2]+=lut[l2]; bq[k+3]+=lut[l3];
            bq[k+4]+=lut[l4]; bq[k+5]+=lut[l5]; bq[k+6]+=lut[l6]; bq[k+7]+=lut[l7];
        }
        for (; k + 3 < n; k += 4) {
            int l0,l1,l2,l3;
            eval_tree_4x(pix+bp[k+0],pix+bp[k+1],pix+bp[k+2],pix+bp[k+3], off, td, &l0,&l1,&l2,&l3);
            bq[k+0]+=lut[l0]; bq[k+1]+=lut[l1]; bq[k+2]+=lut[l2]; bq[k+3]+=lut[l3];
        }
        for (; k < n; ++k) bq[k] += lut[eval_tree_1x(pix+bp[k], off, td)];
        return n;
    }
    int out = 0, k = 0;
    for (; k + 7 < n; k += 8) {
        int l0,l1,l2,l3,l4,l5,l6,l7;
        eval_tree_8x(pix+bp[k+0],pix+bp[k+1],pix+bp[k+2],pix+bp[k+3],
                     pix+bp[k+4],pix+bp[k+5],pix+bp[k+6],pix+bp[k+7],
                     off, td, &l0,&l1,&l2,&l3,&l4,&l5,&l6,&l7);
        float q0=bq[k+0]+lut[l0]; bp[out]=bp[k+0]; bq[out]=q0; out+=(q0>thr);
        float q1=bq[k+1]+lut[l1]; bp[out]=bp[k+1]; bq[out]=q1; out+=(q1>thr);
        float q2=bq[k+2]+lut[l2]; bp[out]=bp[k+2]; bq[out]=q2; out+=(q2>thr);
        float q3=bq[k+3]+lut[l3]; bp[out]=bp[k+3]; bq[out]=q3; out+=(q3>thr);
        float q4=bq[k+4]+lut[l4]; bp[out]=bp[k+4]; bq[out]=q4; out+=(q4>thr);
        float q5=bq[k+5]+lut[l5]; bp[out]=bp[k+5]; bq[out]=q5; out+=(q5>thr);
        float q6=bq[k+6]+lut[l6]; bp[out]=bp[k+6]; bq[out]=q6; out+=(q6>thr);
        float q7=bq[k+7]+lut[l7]; bp[out]=bp[k+7]; bq[out]=q7; out+=(q7>thr);
    }
    for (; k + 3 < n; k += 4) {
        int l0,l1,l2,l3;
        eval_tree_4x(pix+bp[k+0],pix+bp[k+1],pix+bp[k+2],pix+bp[k+3], off, td, &l0,&l1,&l2,&l3);
        float q0=bq[k+0]+lut[l0]; bp[out]=bp[k+0]; bq[out]=q0; out+=(q0>thr);
        float q1=bq[k+1]+lut[l1]; bp[out]=bp[k+1]; bq[out]=q1; out+=(q1>thr);
        float q2=bq[k+2]+lut[l2]; bp[out]=bp[k+2]; bq[out]=q2; out+=(q2>thr);
        float q3=bq[k+3]+lut[l3]; bp[out]=bp[k+3]; bq[out]=q3; out+=(q3>thr);
    }
    for (; k < n; ++k) {
        float q0 = bq[k] + lut[eval_tree_1x(pix+bp[k], off, td)];
        bp[out] = bp[k]; bq[out] = q0; out += (q0 > thr);
    }
    return out;
}

typedef struct { int r, c, s; float o; } RawDet;

static void emit_hits(int n, const uint32_t *bp, const float *bq, int w, int is,
                      RawDet *out_dets, int *ndets, int cap, uint64_t *rng, int *seen)
{
    for (int k = 0; k < n; ++k) {
        int ir = (int)(bp[k] / (uint32_t)w);
        int ic = (int)(bp[k] - (uint32_t)ir * (uint32_t)w);
        (*seen)++;
        if (*ndets < cap) {
            out_dets[(*ndets)++] = (RawDet){ ir, ic, is, bq[k] };
        } else {
            /* Unbiased reservoir sampling when detections exceed cap */
            uint32_t j = xorshift32(rng) % (uint32_t)(*seen);
            if ((int)j < cap) out_dets[j] = (RawDet){ ir, ic, is, bq[k] };
        }
    }
}

static void flush_deep(int n, uint32_t *bp, float *bq, const uint8_t *pix, int w, int is,
                       int t_start, RawDet *out_dets, int *ndets, int cap, uint64_t *rng, int *seen)
{
    int td = g_tdepth;
    int32_t off[256];
    for (int t = t_start; t < g_ntrees && n > 0; ++t) {
        if (n >= 4) {
            precomp_tree_upright(off, t, is, w);
            n = apply_precomp(n, bp, bq, pix, off, t, td);
        } else {
            const float *lut = g_luts[t];
            float thr = g_thrs[t];
            int out = 0;
            for (int k = 0; k < n; ++k) {
                const uint8_t *b = pix + bp[k];
                int idx = 1;
                for (int lv = 0; lv < td; ++lv) {
                    const int8_t *p = (const int8_t *)&g_tcodes[t][idx - 1];
                    int32_t o0 = div256_floor((int32_t)p[0] * is) * w + div256_floor((int32_t)p[1] * is);
                    int32_t o1 = div256_floor((int32_t)p[2] * is) * w + div256_floor((int32_t)p[3] * is);
                    idx = (idx << 1) + (b[o0] <= b[o1]);
                }
                float q = bq[k] + lut[idx - (1 << td)];
                if (q > thr) { bp[out] = bp[k]; bq[out] = q; out++; }
            }
            n = out;
        }
    }
    if (n > 0) emit_hits(n, bp, bq, w, is, out_dets, ndets, cap, rng, seen);
}

static int fast_scan_image(int iind, float scalefactor, float stridefactor, float minsize, float maxsize,
                           RawDet *out_dets, int cap, uint64_t *rng)
{
    const uint8_t *pix = g_imgs[iind].pix;
    int h = g_imgs[iind].h, w = g_imgs[iind].w;
    int ndets = 0, seen = 0;
    if (g_ntrees == 0) return 0;

    int td = g_tdepth;
    int t1_end = g_ntrees < M_T1_TREES ? g_ntrees : M_T1_TREES;
    int n_leaves = 1 << td;
    const float *lut0 = g_luts[0];
    float thr0 = g_thrs[0];
    uint64_t pass_mask0 = 0;
    if (td <= 6) {
        for (int lf = 0; lf < n_leaves; ++lf)
            if (lut0[lf] > thr0) pass_mask0 |= (1ULL << lf);
    }

    int32_t t1_offs[M_T1_TREES][256];
    int col_ic[M_COL_MAX];
    uint32_t t1_pix[M_T1_CAP], s3_pix[M_S3_CAP];
    float    t1_q[M_T1_CAP],   s3_q[M_S3_CAP];

    float maxs = MIN(maxsize, (float)(h < w ? h : w));
    float s = minsize;
    while (s <= maxs) {
        int is = (int)s;
        float dr = MAX(stridefactor * s, 1.0f), dc = dr;
        float r_end = (float)h - s * 0.5f - 1.0f;
        float c_end = (float)w - s * 0.5f - 1.0f;
        int n_cols = 0;
        for (float c = s * 0.5f + 1.0f; c <= c_end && n_cols < M_COL_MAX; c += dc)
            col_ic[n_cols++] = (int)c;
        if (n_cols == 0) { s *= scalefactor; continue; }

        precomp_tree_upright(t1_offs[0], 0, is, w);
        int t1_ready[M_T1_TREES] = {1, 0, 0, 0};
        int n1 = 0, ns3 = 0;

        for (float r = s * 0.5f + 1.0f; r <= r_end; r += dr) {
            uint32_t row_off = (uint32_t)(int)r * (uint32_t)w;
            const uint8_t *rowp = pix + row_off;
            int ci = 0;
            for (; ci + 7 < n_cols; ci += 8) {
                int l0,l1,l2,l3,l4,l5,l6,l7;
                eval_tree_8x(rowp+col_ic[ci+0],rowp+col_ic[ci+1],rowp+col_ic[ci+2],rowp+col_ic[ci+3],
                             rowp+col_ic[ci+4],rowp+col_ic[ci+5],rowp+col_ic[ci+6],rowp+col_ic[ci+7],
                             t1_offs[0], td, &l0,&l1,&l2,&l3,&l4,&l5,&l6,&l7);
                if (td <= 6) {
                    t1_pix[n1]=row_off+(uint32_t)col_ic[ci+0]; t1_q[n1]=lut0[l0]; n1+=(int)((pass_mask0>>l0)&1);
                    t1_pix[n1]=row_off+(uint32_t)col_ic[ci+1]; t1_q[n1]=lut0[l1]; n1+=(int)((pass_mask0>>l1)&1);
                    t1_pix[n1]=row_off+(uint32_t)col_ic[ci+2]; t1_q[n1]=lut0[l2]; n1+=(int)((pass_mask0>>l2)&1);
                    t1_pix[n1]=row_off+(uint32_t)col_ic[ci+3]; t1_q[n1]=lut0[l3]; n1+=(int)((pass_mask0>>l3)&1);
                    t1_pix[n1]=row_off+(uint32_t)col_ic[ci+4]; t1_q[n1]=lut0[l4]; n1+=(int)((pass_mask0>>l4)&1);
                    t1_pix[n1]=row_off+(uint32_t)col_ic[ci+5]; t1_q[n1]=lut0[l5]; n1+=(int)((pass_mask0>>l5)&1);
                    t1_pix[n1]=row_off+(uint32_t)col_ic[ci+6]; t1_q[n1]=lut0[l6]; n1+=(int)((pass_mask0>>l6)&1);
                    t1_pix[n1]=row_off+(uint32_t)col_ic[ci+7]; t1_q[n1]=lut0[l7]; n1+=(int)((pass_mask0>>l7)&1);
                } else {
                    int ls[8] = {l0,l1,l2,l3,l4,l5,l6,l7};
                    for (int u = 0; u < 8; ++u) {
                        float q = lut0[ls[u]];
                        t1_pix[n1]=row_off+(uint32_t)col_ic[ci+u]; t1_q[n1]=q; n1+=(q>thr0);
                    }
                }
                if (n1 >= M_T1_FLUSH) {
                    int n = n1;
                    for (int t = 1; t < t1_end && n > 0; ++t) {
                        if (!t1_ready[t]) { precomp_tree_upright(t1_offs[t], t, is, w); t1_ready[t] = 1; }
                        n = apply_precomp(n, t1_pix, t1_q, pix, t1_offs[t], t, td);
                    }
                    if (n > 0) {
                        if (t1_end >= g_ntrees) emit_hits(n, t1_pix, t1_q, w, is, out_dets, &ndets, cap, rng, &seen);
                        else {
                            memcpy(s3_pix + ns3, t1_pix, (size_t)n * sizeof(uint32_t));
                            memcpy(s3_q   + ns3, t1_q,   (size_t)n * sizeof(float));
                            ns3 += n;
                            if (ns3 >= M_S3_FLUSH) {
                                flush_deep(ns3, s3_pix, s3_q, pix, w, is, t1_end, out_dets, &ndets, cap, rng, &seen);
                                ns3 = 0;
                            }
                        }
                    }
                    n1 = 0;
                }
            }
            for (; ci < n_cols; ++ci) {
                int l0 = eval_tree_1x(rowp + col_ic[ci], t1_offs[0], td);
                float q = lut0[l0];
                t1_pix[n1] = row_off + (uint32_t)col_ic[ci]; t1_q[n1] = q; n1 += (q > thr0);
                if (n1 >= M_T1_FLUSH) {
                    int n = n1;
                    for (int t = 1; t < t1_end && n > 0; ++t) {
                        if (!t1_ready[t]) { precomp_tree_upright(t1_offs[t], t, is, w); t1_ready[t] = 1; }
                        n = apply_precomp(n, t1_pix, t1_q, pix, t1_offs[t], t, td);
                    }
                    if (n > 0) {
                        if (t1_end >= g_ntrees) emit_hits(n, t1_pix, t1_q, w, is, out_dets, &ndets, cap, rng, &seen);
                        else {
                            memcpy(s3_pix + ns3, t1_pix, (size_t)n * sizeof(uint32_t));
                            memcpy(s3_q   + ns3, t1_q,   (size_t)n * sizeof(float));
                            ns3 += n;
                            if (ns3 >= M_S3_FLUSH) {
                                flush_deep(ns3, s3_pix, s3_q, pix, w, is, t1_end, out_dets, &ndets, cap, rng, &seen);
                                ns3 = 0;
                            }
                        }
                    }
                    n1 = 0;
                }
            }
        }
        if (n1 > 0) {
            int n = n1;
            for (int t = 1; t < t1_end && n > 0; ++t) {
                if (!t1_ready[t]) { precomp_tree_upright(t1_offs[t], t, is, w); t1_ready[t] = 1; }
                n = apply_precomp(n, t1_pix, t1_q, pix, t1_offs[t], t, td);
            }
            if (n > 0) {
                if (t1_end >= g_ntrees) emit_hits(n, t1_pix, t1_q, w, is, out_dets, &ndets, cap, rng, &seen);
                else {
                    memcpy(s3_pix + ns3, t1_pix, (size_t)n * sizeof(uint32_t));
                    memcpy(s3_q   + ns3, t1_q,   (size_t)n * sizeof(float));
                    ns3 += n;
                }
            }
        }
        if (ns3 > 0)
            flush_deep(ns3, s3_pix, s3_q, pix, w, is, t1_end, out_dets, &ndets, cap, rng, &seen);

        s *= scalefactor;
    }
    return ndets;
}

/* ---------------- Fast Sample-Outer Tree Grower ---------------- */
typedef struct {
    int   nrands;
    int   early_nrands;
    float sym_frac;
    float shrink;
    float leaf_l2;
    int   use_logit;
    int   hflip;
    int   pos_jitter;
    int   interior_neg;
    int   skip_est_fpr;
    int   max_pos;
    int   max_neg;
    double soft_q;
    float  soft_margin;
    uint64_t seed;
} TrainCfg;

static int32_t propose_tcode(uint64_t *rng, float sym_frac) {
    int32_t tc;
    int8_t *p = (int8_t *)&tc;
    int r_span = (int)g_bbox[1] - (int)g_bbox[0] + 1;
    int c_span = (int)g_bbox[3] - (int)g_bbox[2] + 1;
    if (sym_frac > 0.0f && (float)(xorshift32(rng) & 1023u) < sym_frac * 1024.0f) {
        /* Structured proposal: 50% horizontal-symmetric pair, 50% vertical/local pair */
        uint32_t mode = xorshift32(rng) & 1u;
        if (mode == 0) {
            int8_t r = (int8_t)(g_bbox[0] + (int)(xorshift32(rng) % (uint32_t)r_span));
            int8_t c = (int8_t)(g_bbox[2] + (int)(xorshift32(rng) % (uint32_t)c_span));
            p[0] = r; p[1] = c;
            p[2] = r; p[3] = (int8_t)(-c);
        } else {
            int8_t r = (int8_t)(g_bbox[0] + (int)(xorshift32(rng) % (uint32_t)r_span));
            int8_t c = (int8_t)(g_bbox[2] + (int)(xorshift32(rng) % (uint32_t)c_span));
            int8_t dr = (int8_t)((int)(xorshift32(rng) % 65u) - 32);
            int8_t dc = (int8_t)((int)(xorshift32(rng) % 65u) - 32);
            int r2 = MIN(MAX((int)g_bbox[0], (int)r + dr), (int)g_bbox[1]);
            int c2 = MIN(MAX((int)g_bbox[2], (int)c + dc), (int)g_bbox[3]);
            p[0] = r; p[1] = c; p[2] = (int8_t)r2; p[3] = (int8_t)c2;
        }
    } else {
        p[0] = (int8_t)(g_bbox[0] + (int)(xorshift32(rng) % (uint32_t)r_span));
        p[1] = (int8_t)(g_bbox[2] + (int)(xorshift32(rng) % (uint32_t)c_span));
        p[2] = (int8_t)(g_bbox[0] + (int)(xorshift32(rng) % (uint32_t)r_span));
        p[3] = (int8_t)(g_bbox[2] + (int)(xorshift32(rng) % (uint32_t)c_span));
    }
    return tc;
}

static void grow_subtree_fast(
    int32_t *tcodes, float *lut, int nodeidx, int d, int maxd,
    NodeSample *ns, int n, TrainSample *all_samples,
    int nrands, float sym_frac, float shrink, float leaf_l2_abs,
    uint64_t *rng, double *thr_W1, double *thr_S1, int nthreads)
{
    if (d == maxd) {
        int lutidx = nodeidx - ((1 << maxd) - 1);
        double sw = 0.0, w = 0.0;
        for (int i = 0; i < n; ++i) {
            sw += (double)ns[i].w_signed;
            w  += (double)ns[i].w_abs;
        }
        float val = (w + (double)leaf_l2_abs > 1e-12)
                  ? (float)((double)shrink * sw / (w + (double)leaf_l2_abs))
                  : 0.0f;
        lut[lutidx] = val;
        /* Direct leaf score update — eliminates post-tree get_tree_output() pass */
        for (int i = 0; i < n; ++i)
            all_samples[ns[i].orig_idx].o += val;
        return;
    }
    if (n <= 1) {
        tcodes[nodeidx] = 0;
        grow_subtree_fast(tcodes, lut, 2*nodeidx+1, d+1, maxd, ns, n, all_samples,
                          nrands, sym_frac, shrink, leaf_l2_abs, rng, thr_W1, thr_S1, nthreads);
        grow_subtree_fast(tcodes, lut, 2*nodeidx+2, d+1, maxd, ns, 0, all_samples,
                          nrands, sym_frac, shrink, leaf_l2_abs, rng, thr_W1, thr_S1, nthreads);
        return;
    }

    int32_t cands[MAX_NRANDS];
    int8_t p0[MAX_NRANDS], p1[MAX_NRANDS], p2[MAX_NRANDS], p3[MAX_NRANDS];
    for (int f = 0; f < nrands; ++f) {
        cands[f] = propose_tcode(rng, sym_frac);
        const int8_t *p = (const int8_t *)&cands[f];
        p0[f] = p[0]; p1[f] = p[1]; p2[f] = p[2]; p3[f] = p[3];
    }

    double W_tot = 0.0, S_tot = 0.0;
    double W1[MAX_NRANDS], S1[MAX_NRANDS];
    memset(W1, 0, (size_t)nrands * sizeof(double));
    memset(S1, 0, (size_t)nrands * sizeof(double));

    /* Sample-outer, feature-inner: each sample's image patch hits L1 once for all nrands features! */
    if (n >= 512 && nthreads > 1) {
        memset(thr_W1, 0, (size_t)nthreads * (size_t)nrands * sizeof(double));
        memset(thr_S1, 0, (size_t)nthreads * (size_t)nrands * sizeof(double));

        #pragma omp parallel reduction(+:W_tot,S_tot)
        {
            int tid = omp_get_thread_num();
            double *w1 = thr_W1 + (size_t)tid * (size_t)nrands;
            double *s1 = thr_S1 + (size_t)tid * (size_t)nrands;

            #pragma omp for schedule(static)
            for (int i = 0; i < n; ++i) {
                const NodeSample s = ns[i];
                double wa = (double)s.w_abs, ws = (double)s.w_signed;
                W_tot += wa; S_tot += ws;
                if (s.interior) {
                    const uint8_t *base = s.base;
                    int32_t sr = s.s_row, sc = s.s_col, w = s.w;
                    for (int f = 0; f < nrands; ++f) {
                        int32_t o0 = div256_floor((int32_t)p0[f] * sr) * w + div256_floor((int32_t)p1[f] * sc);
                        int32_t o1 = div256_floor((int32_t)p2[f] * sr) * w + div256_floor((int32_t)p3[f] * sc);
                        if (base[o0] <= base[o1]) { w1[f] += wa; s1[f] += ws; }
                    }
                } else {
                    for (int f = 0; f < nrands; ++f) {
                        if (bintest_sample(cands[f], &s)) { w1[f] += wa; s1[f] += ws; }
                    }
                }
            }
        }
        for (int tid = 0; tid < nthreads; ++tid) {
            const double *w1 = thr_W1 + (size_t)tid * (size_t)nrands;
            const double *s1 = thr_S1 + (size_t)tid * (size_t)nrands;
            for (int f = 0; f < nrands; ++f) { W1[f] += w1[f]; S1[f] += s1[f]; }
        }
    } else {
        for (int i = 0; i < n; ++i) {
            const NodeSample s = ns[i];
            double wa = (double)s.w_abs, ws = (double)s.w_signed;
            W_tot += wa; S_tot += ws;
            if (s.interior) {
                const uint8_t *base = s.base;
                int32_t sr = s.s_row, sc = s.s_col, w = s.w;
                for (int f = 0; f < nrands; ++f) {
                    int32_t o0 = div256_floor((int32_t)p0[f] * sr) * w + div256_floor((int32_t)p1[f] * sc);
                    int32_t o1 = div256_floor((int32_t)p2[f] * sr) * w + div256_floor((int32_t)p3[f] * sc);
                    if (base[o0] <= base[o1]) { W1[f] += wa; S1[f] += ws; }
                }
            } else {
                for (int f = 0; f < nrands; ++f) {
                    if (bintest_sample(cands[f], &s)) { W1[f] += wa; S1[f] += ws; }
                }
            }
        }
    }

    int best_f = 0;
    double best_gain = -1.0;
    for (int f = 0; f < nrands; ++f) {
        double w1 = W1[f], w0 = W_tot - w1;
        if (w0 <= 1e-12 || w1 <= 1e-12) continue;
        double s1 = S1[f], s0 = S_tot - s1;
        double gain = (s0 * s0) / w0 + (s1 * s1) / w1;
        if (gain > best_gain) { best_gain = gain; best_f = f; }
    }
    int32_t best_tc = cands[best_f];
    tcodes[nodeidx] = best_tc;

    /* Single-pass in-place partition (0-branch on [0..n0), 1-branch on [n0..n)) */
    int i = 0, j = n - 1;
    while (i <= j) {
        if (!bintest_sample(best_tc, &ns[i])) {
            i++;
        } else {
            NodeSample tmp = ns[i];
            ns[i] = ns[j];
            ns[j] = tmp;
            j--;
        }
    }
    int n0 = i;

    grow_subtree_fast(tcodes, lut, 2*nodeidx+1, d+1, maxd, ns, n0, all_samples,
                      nrands, sym_frac, shrink, leaf_l2_abs, rng, thr_W1, thr_S1, nthreads);
    grow_subtree_fast(tcodes, lut, 2*nodeidx+2, d+1, maxd, ns + n0, n - n0, all_samples,
                      nrands, sym_frac, shrink, leaf_l2_abs, rng, thr_W1, thr_S1, nthreads);
}

static int cmp_float(const void *a, const void *b) {
    float fa = *(const float *)a, fb = *(const float *)b;
    return (fa > fb) - (fa < fb);
}

/* ---------------- Training Stage ---------------- */
static float learn_new_stage(float mintpr, float maxfpr, int maxntrees_stage,
                             TrainSample *samples, int ntotal, int np, int nn,
                             const TrainCfg *cfg, uint64_t *rng)
{
    int target_end = MIN(g_ntrees + maxntrees_stage, MAX_TREES);
    int nthreads = omp_get_max_threads();
    int max_nr = MAX(cfg->nrands, cfg->early_nrands);
    NodeSample *ns = (NodeSample *)malloc((size_t)ntotal * sizeof(NodeSample));
    double *thr_W1 = (double *)malloc((size_t)nthreads * (size_t)max_nr * sizeof(double));
    double *thr_S1 = (double *)malloc((size_t)nthreads * (size_t)max_nr * sizeof(double));
    float *pos_scores = (float *)malloc((size_t)np * sizeof(float));

    float fpr = 1.0f, threshold = -15.0f;
    printf("* learning stage (trees=%d..%d, np=%d, nn=%d, mintpr=%.4f, maxfpr=%.4f)\n",
           g_ntrees, target_end - 1, np, nn, mintpr, maxfpr);

    while (g_ntrees < target_end && fpr > maxfpr) {
        double t0 = now_sec();

        /* Compute sample weights (exp or logit loss) & pack contiguous NodeSample buffer */
        double wsum = 0.0;
        #pragma omp parallel for reduction(+:wsum)
        for (int i = 0; i < ntotal; ++i) {
            const TrainSample *sp = &samples[i];
            double w;
            if (cfg->use_logit) {
                double yz = (double)sp->tval * (double)sp->o;
                double p = yz >= 0.0 ? exp(-yz) / (1.0 + exp(-yz)) : 1.0 / (1.0 + exp(yz));
                w = p / (sp->tval > 0 ? (double)np : (double)nn);
            } else {
                double yz = (double)sp->tval * (double)sp->o;
                if (yz < -20.0) yz = -20.0; /* guard exp overflow */
                w = exp(-yz) / (sp->tval > 0 ? (double)np : (double)nn);
            }
            wsum += w;
            int h = g_imgs[sp->iind].h, iw = g_imgs[sp->iind].w;
            int half = (127 * sp->s) / 256 + 1;
            uint8_t inter = (uint8_t)(sp->r >= half && sp->r + half < h && sp->c >= half && sp->c + half < iw);
            const uint8_t *pix = g_imgs[sp->iind].pix;
            ns[i].base = inter ? (pix + (size_t)sp->r * (size_t)iw + (size_t)sp->c) : pix;
            ns[i].r = sp->r; ns[i].c = sp->c;
            ns[i].s_row = sp->s; ns[i].s_col = sp->flip ? -sp->s : sp->s;
            ns[i].h = h; ns[i].w = iw;
            ns[i].orig_idx = i;
            ns[i].w_abs = (float)w;
            ns[i].w_signed = (float)(w * (double)sp->tval);
            ns[i].interior = inter;
        }
        float inv_wsum = (float)(1.0 / (wsum > 1e-30 ? wsum : 1.0));
        #pragma omp parallel for
        for (int i = 0; i < ntotal; ++i) {
            ns[i].w_abs *= inv_wsum;
            ns[i].w_signed *= inv_wsum;
        }

        int nr = (g_ntrees < 16) ? cfg->early_nrands : cfg->nrands;
        float sh = (g_ntrees < 18) ? 1.0f : cfg->shrink;
        float leaf_l2_abs = cfg->leaf_l2 / (float)ntotal; /* units of mean sample weight */

        grow_subtree_fast(g_tcodes[g_ntrees], g_luts[g_ntrees], 0, 0, g_tdepth,
                          ns, ntotal, samples, nr, cfg->sym_frac, sh, leaf_l2_abs,
                          rng, thr_W1, thr_S1, nthreads);
        g_thrs[g_ntrees] = -15.0f;
        g_ntrees++;

        /* Exact O(Np log Np) quantile threshold */
        int pk = 0;
        for (int i = 0; i < ntotal; ++i)
            if (samples[i].tval > 0) pos_scores[pk++] = samples[i].o;
        qsort(pos_scores, (size_t)pk, sizeof(float), cmp_float);
        int need_tp = (int)ceil((double)mintpr * (double)pk);
        if (need_tp > pk) need_tp = pk;
        if (need_tp < 1) need_tp = 1;
        int cut_idx = pk - need_tp;
        threshold = pos_scores[cut_idx] - 1e-5f;

        int num_tp = 0, num_fp = 0;
        for (int i = 0; i < ntotal; ++i) {
            if (samples[i].o > threshold) {
                if (samples[i].tval > 0) num_tp++;
                else num_fp++;
            }
        }
        float tpr = (float)num_tp / (float)pk;
        fpr = (float)num_fp / (float)nn;
        printf("  tree %3d (%.3f s) | thr=%7.3f | tpr=%.4f fpr=%.4f\n",
               g_ntrees, now_sec() - t0, threshold, tpr, fpr);
    }

    g_thrs[g_ntrees - 1] = threshold;
    free(ns); free(thr_W1); free(thr_S1); free(pos_scores);
    return fpr;
}

/* ---------------- Overlap & Data Mining ---------------- */
static inline float get_overlap(float r1, float c1, float s1, float r2, float c2, float s2) {
    float orr = MAX(0.0f, MIN(r1+0.5f*s1, r2+0.5f*s2) - MAX(r1-0.5f*s1, r2-0.5f*s2));
    float occ = MAX(0.0f, MIN(c1+0.5f*s1, c2+0.5f*s2) - MAX(c1-0.5f*s1, c2-0.5f*s2));
    float inter = orr * occ;
    return inter / (s1*s1 + s2*s2 - inter);
}

static int collect_positives(TrainSample *samples, int max_pos, const TrainCfg *cfg, uint64_t *rng) {
    int np = 0;
    for (int i = 0; i < g_nobjs && np < max_pos; ++i) {
        GtObj o = g_objs[i];
        if (o.s <= 0) continue; /* ignore-only region */
        int nflip = cfg->hflip ? 2 : 1;
        for (int fl = 0; fl < nflip && np < max_pos; ++fl) {
            float sc;
            if (classify_scalar(&sc, o.r, o.c, o.s, fl, o.iind) == 1)
                samples[np++] = (TrainSample){ o.r, o.c, o.s, o.iind, +1, (int8_t)fl, sc };
            for (int j = 0; j < cfg->pos_jitter && np < max_pos; ++j) {
                float jr = (((float)(xorshift32(rng) & 1023u) / 1023.0f) - 0.5f) * 0.10f * (float)o.s;
                float jc = (((float)(xorshift32(rng) & 1023u) / 1023.0f) - 0.5f) * 0.10f * (float)o.s;
                float js = 1.0f + (((float)(xorshift32(rng) & 1023u) / 1023.0f) - 0.5f) * 0.10f;
                int rr = o.r + (int)llroundf(jr), cc = o.c + (int)llroundf(jc), ss = (int)llroundf((float)o.s * js);
                if (ss < 18) continue;
                if (classify_scalar(&sc, rr, cc, ss, fl, o.iind) == 1)
                    samples[np++] = (TrainSample){ rr, cc, ss, o.iind, +1, (int8_t)fl, sc };
            }
        }
    }
    return np;
}

static float sample_training_data(TrainSample *samples, int *out_np, int *out_nn,
                                  const TrainCfg *cfg, uint64_t *rng)
{
    double t0 = now_sec();
    int np = collect_positives(samples, cfg->max_pos, cfg, rng);
    int target_nn = MIN(np, cfg->max_neg);
    if (target_nn > MAX_SAMPLES - np) target_nn = MAX_SAMPLES - np;

    int nn = 0;
    int64_t total_nw = 0;
    volatile int stop = 0;
    int nthreads = omp_get_max_threads();
    uint64_t base_seed = xorshift32(rng);

    #pragma omp parallel reduction(+:total_nw)
    {
        int tid = omp_get_thread_num();
        uint64_t trng = (base_seed + 1ULL) * 0x9e3779b97f4a7c15ULL ^ ((uint64_t)(tid + 1) * 0xbf58476d1ce4e5b9ULL);
        TrainSample local[64];
        int lcnt = 0;
        int64_t lnw = 0;

        while (!stop) {
            int iind = (int)(xorshift32(&trng) % (uint32_t)g_nimgs);
            int h = g_imgs[iind].h, w = g_imgs[iind].w;
            int r, c, s;
            if (cfg->interior_neg) {
                int maxs = MIN(h, w) - 4;
                if (maxs < 24) continue;
                float u = (float)(xorshift32(&trng) & 65535u) / 65535.0f;
                s = (int)(24.0f * powf((float)maxs / 24.0f, u));
                int margin = s / 2 + 1;
                if (h <= 2 * margin || w <= 2 * margin) continue;
                r = margin + (int)(xorshift32(&trng) % (uint32_t)(h - 2 * margin));
                c = margin + (int)(xorshift32(&trng) % (uint32_t)(w - 2 * margin));
            } else {
                r = (int)(xorshift32(&trng) % (uint32_t)h);
                c = (int)(xorshift32(&trng) % (uint32_t)w);
                s = g_objs[xorshift32(&trng) % (uint32_t)g_nobjs].s;
            }
            lnw++;
            float sc;
            if (classify_scalar(&sc, r, c, s, 0, iind) == 1) {
                int ok = 1;
                for (int k = g_imgs[iind].obj_start; k < g_imgs[iind].obj_end; ++k) {
                    int osz = g_objs[k].s < 0 ? -g_objs[k].s : g_objs[k].s;
                    if (get_overlap((float)r, (float)c, (float)s,
                                    (float)g_objs[k].r, (float)g_objs[k].c, (float)osz) > 0.35f) {
                        ok = 0; break;
                    }
                }
                if (ok) {
                    local[lcnt++] = (TrainSample){ r, c, s, iind, -1, 0, sc };
                    if (lcnt == 64 || (lnw & 4095) == 0) {
                        #pragma omp critical
                        {
                            for (int u = 0; u < lcnt; ++u) {
                                if (nn < target_nn) samples[np + nn++] = local[u];
                                else { stop = 1; break; }
                            }
                            if (nn >= target_nn) stop = 1;
                        }
                        lcnt = 0;
                    }
                }
            }
            if (lcnt > 0 && (lnw & 4095) == 0) {
                #pragma omp critical
                {
                    for (int u = 0; u < lcnt; ++u) {
                        if (nn < target_nn) samples[np + nn++] = local[u];
                        else { stop = 1; break; }
                    }
                    if (nn >= target_nn) stop = 1;
                }
                lcnt = 0;
            }
            if ((lnw & 65535) == 0 && nn >= target_nn) stop = 1;
        }
        total_nw += lnw;
        (void)nthreads;
    }

    *out_np = np;
    *out_nn = nn;
    float efpr = total_nw > 0 ? (float)((double)nn / (double)total_nw) : 0.0f;
    printf("* random mining (%.2f s): np=%d (of %d base objs), nn=%d, efpr=%.6e (%d/%lld)\n",
           now_sec() - t0, np, g_nobjs, nn, efpr, nn, (long long)total_nw);
    return efpr;
}

static void search_for_training_data(TrainSample *samples, int *out_np, int *out_nn,
                                     float subsf, const TrainCfg *cfg, uint64_t *rng)
{
    double t0 = now_sec();
    int nthreads = omp_get_max_threads();
    TrainSample **t_pos  = (TrainSample **)calloc((size_t)nthreads, sizeof(TrainSample *));
    TrainSample **t_negs = (TrainSample **)calloc((size_t)nthreads, sizeof(TrainSample *));
    int *tp_cnt = (int *)calloc((size_t)nthreads, sizeof(int));
    int *tp_cap = (int *)calloc((size_t)nthreads, sizeof(int));
    int *tn_cnt = (int *)calloc((size_t)nthreads, sizeof(int));
    int *tn_cap = (int *)calloc((size_t)nthreads, sizeof(int));
    uint64_t base_seed = xorshift32(rng);
    int64_t total_raw_tp = 0, total_raw_fp = 0;

    #pragma omp parallel reduction(+:total_raw_tp,total_raw_fp)
    {
        int tid = omp_get_thread_num();
        uint64_t trng = (base_seed + 13ULL) * 0x9e3779b97f4a7c15ULL ^ ((uint64_t)(tid + 1) * 0x94d049bb133111ebULL);
        tp_cap[tid] = 4096; t_pos[tid]  = (TrainSample *)malloc((size_t)tp_cap[tid] * sizeof(TrainSample));
        tn_cap[tid] = 4096; t_negs[tid] = (TrainSample *)malloc((size_t)tn_cap[tid] * sizeof(TrainSample));
        RawDet *dets = (RawDet *)malloc(8192 * sizeof(RawDet));

        #pragma omp for schedule(dynamic, 8)
        for (int i = 0; i < g_nimgs; ++i) {
            int nd = fast_scan_image(i, 1.1f, 0.1f, 24.0f, 1000.0f, dets, 8192, &trng);
            for (int j = 0; j < nd; ++j) {
                int assigned = 0;
                float best_ov = 0.0f;
                for (int k = g_imgs[i].obj_start; k < g_imgs[i].obj_end; ++k) {
                    int is_ign = (g_objs[k].s < 0);
                    int osz = is_ign ? -g_objs[k].s : g_objs[k].s;
                    float ov = get_overlap((float)dets[j].r, (float)dets[j].c, (float)dets[j].s,
                                           (float)g_objs[k].r, (float)g_objs[k].c, (float)osz);
                    if (!is_ign && ov > best_ov) best_ov = ov;
                    if (ov > 0.35f) assigned = 1;
                }
                if (best_ov > 0.6f) {
                    total_raw_tp++;
                    if (tp_cnt[tid] + 2 >= tp_cap[tid]) {
                        tp_cap[tid] *= 2;
                        t_pos[tid] = (TrainSample *)realloc(t_pos[tid], (size_t)tp_cap[tid] * sizeof(TrainSample));
                    }
                    t_pos[tid][tp_cnt[tid]++] = (TrainSample){ dets[j].r, dets[j].c, dets[j].s, i, +1, 0, dets[j].o };
                    if (cfg->hflip) {
                        float sc_fl;
                        if (classify_scalar(&sc_fl, dets[j].r, dets[j].c, dets[j].s, 1, i) == 1)
                            t_pos[tid][tp_cnt[tid]++] = (TrainSample){ dets[j].r, dets[j].c, dets[j].s, i, +1, 1, sc_fl };
                    }
                } else if (!assigned) {
                    total_raw_fp++;
                    if (subsf >= 1.0f || (float)(xorshift32(&trng) & 65535u) < subsf * 65536.0f) {
                        if (tn_cnt[tid] >= tn_cap[tid]) {
                            tn_cap[tid] *= 2;
                            t_negs[tid] = (TrainSample *)realloc(t_negs[tid], (size_t)tn_cap[tid] * sizeof(TrainSample));
                        }
                        t_negs[tid][tn_cnt[tid]++] = (TrainSample){ dets[j].r, dets[j].c, dets[j].s, i, -1, 0, dets[j].o };
                    }
                }
            }
        }
        free(dets);
    }

    /* Merge thread-local TPs (reservoir cap at cfg->max_pos) */
    int np = 0, seen_p = 0;
    for (int tid = 0; tid < nthreads; ++tid) {
        for (int u = 0; u < tp_cnt[tid]; ++u) {
            seen_p++;
            if (np < cfg->max_pos) samples[np++] = t_pos[tid][u];
            else {
                uint32_t idx = xorshift32(rng) % (uint32_t)seen_p;
                if ((int)idx < cfg->max_pos) samples[idx] = t_pos[tid][u];
            }
        }
        free(t_pos[tid]);
    }
    /* Fallback to GT positives if scan found too few */
    if (np < 200) np = collect_positives(samples, cfg->max_pos, cfg, rng);

    int target_nn = MIN(np, cfg->max_neg);
    if (target_nn > MAX_SAMPLES - np) target_nn = MAX_SAMPLES - np;
    int nn = 0, seen_n = 0;
    for (int tid = 0; tid < nthreads; ++tid) {
        for (int u = 0; u < tn_cnt[tid]; ++u) {
            seen_n++;
            if (nn < target_nn) samples[np + nn++] = t_negs[tid][u];
            else {
                uint32_t idx = xorshift32(rng) % (uint32_t)seen_n;
                if ((int)idx < target_nn) samples[np + idx] = t_negs[tid][u];
            }
        }
        free(t_negs[tid]);
    }
    free(t_pos); free(tp_cnt); free(tp_cap);
    free(t_negs); free(tn_cnt); free(tn_cap);

    *out_np = np;
    *out_nn = nn;
    printf("* fast scan mining (%.2f s): np=%d (raw_tp=%lld), nn=%d (raw_fp=%lld)\n",
           now_sec() - t0, np, (long long)total_raw_tp, nn, (long long)total_raw_fp);
}

/* Optional post-training soft-cascade per-tree threshold calibration on passing positives */
static void post_calibrate_soft(const TrainCfg *cfg, uint64_t *rng) {
    if (cfg->soft_q < 0.0) return;
    double t0 = now_sec();
    TrainSample *pos = (TrainSample *)malloc((size_t)cfg->max_pos * sizeof(TrainSample));
    int np = collect_positives(pos, cfg->max_pos, cfg, rng);
    if (np < 100) { free(pos); return; }

    float *q_acc = (float *)calloc((size_t)np, sizeof(float));
    float *tmp   = (float *)malloc((size_t)np * sizeof(float));
    int n_leaves = 1 << g_tdepth;

    for (int t = 0; t < g_ntrees; ++t) {
        #pragma omp parallel for
        for (int i = 0; i < np; ++i) {
            int idx = 1;
            int sc = pos[i].flip ? -pos[i].s : pos[i].s;
            for (int lv = 0; lv < g_tdepth; ++lv)
                idx = (idx << 1) + bintest_raw(g_tcodes[t][idx - 1], pos[i].r, pos[i].c, pos[i].s, sc, pos[i].iind);
            q_acc[i] += g_luts[t][idx - n_leaves];
        }
        if (t >= 4 && t < g_ntrees - 1) {
            memcpy(tmp, q_acc, (size_t)np * sizeof(float));
            qsort(tmp, (size_t)np, sizeof(float), cmp_float);
            size_t qi = (size_t)(cfg->soft_q * (double)(np - 1));
            float cand = tmp[qi] - cfg->soft_margin;
            if (g_thrs[t] > -14.5f && g_thrs[t] > cand) cand = g_thrs[t];
            g_thrs[t] = cand;
        }
    }
    printf("* post soft-cascade calibration (%.2f s, np=%d, q=%.4f, margin=%.2f)\n",
           now_sec() - t0, np, cfg->soft_q, cfg->soft_margin);
    free(pos); free(q_acc); free(tmp);
}

int main(int argc, char **argv) {
    const char *rid_path = NULL, *manifest_path = NULL, *out_path = NULL;
    const char *sched_str = NULL;
    float stagetpr = 0.98f, stagefpr = 0.4f;
    int maxntrees_stage = 16, nscan_stages = 5;
    int max_dim = 0, min_obj_size = 18;

    TrainCfg cfg = {
        .nrands = 128, .early_nrands = -1, .sym_frac = 0.0f,
        .shrink = 1.0f, .leaf_l2 = 0.0f, .use_logit = 0,
        .hflip = 0, .pos_jitter = 0, .interior_neg = 0, .skip_est_fpr = 1,
        .max_pos = 150000, .max_neg = 150000,
        .soft_q = -1.0, .soft_margin = 0.25f, .seed = 42ULL
    };

    for (int i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "--rid") && i+1 < argc) rid_path = argv[++i];
        else if (!strcmp(argv[i], "--manifest") && i+1 < argc) manifest_path = argv[++i];
        else if (!strcmp(argv[i], "--out") && i+1 < argc) out_path = argv[++i];
        else if (!strcmp(argv[i], "--tdepth") && i+1 < argc) g_tdepth = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--tpr") && i+1 < argc) stagetpr = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--fpr") && i+1 < argc) stagefpr = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--max-stage-trees") && i+1 < argc) maxntrees_stage = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--scan-stages") && i+1 < argc) nscan_stages = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--stage-sched") && i+1 < argc) sched_str = argv[++i];
        else if (!strcmp(argv[i], "--nrands") && i+1 < argc) cfg.nrands = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--early-nrands") && i+1 < argc) cfg.early_nrands = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--sym-frac") && i+1 < argc) cfg.sym_frac = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--loss") && i+1 < argc) cfg.use_logit = !strcmp(argv[++i], "logit");
        else if (!strcmp(argv[i], "--shrink") && i+1 < argc) cfg.shrink = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--leaf-l2") && i+1 < argc) cfg.leaf_l2 = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--hflip") && i+1 < argc) cfg.hflip = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--pos-jitter") && i+1 < argc) cfg.pos_jitter = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--interior-neg") && i+1 < argc) cfg.interior_neg = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--skip-est-fpr") && i+1 < argc) cfg.skip_est_fpr = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--max-pos") && i+1 < argc) cfg.max_pos = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--max-neg") && i+1 < argc) cfg.max_neg = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--max-dim") && i+1 < argc) max_dim = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--min-obj") && i+1 < argc) min_obj_size = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--seed") && i+1 < argc) cfg.seed = (uint64_t)strtoull(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "--soft-cal") && i+2 < argc) {
            cfg.soft_q = atof(argv[++i]); cfg.soft_margin = (float)atof(argv[++i]);
        }
    }
    if ((!rid_path && !manifest_path) || !out_path) {
        fprintf(stderr, "Usage: %s (--rid file | --manifest file) --out cascade.bin [options]\n", argv[0]);
        return 1;
    }
    if (cfg.early_nrands < 0) cfg.early_nrands = cfg.nrands;
    if (cfg.nrands > MAX_NRANDS) cfg.nrands = MAX_NRANDS;
    if (cfg.early_nrands > MAX_NRANDS) cfg.early_nrands = MAX_NRANDS;

    double t_all = now_sec();
    int ok = rid_path ? load_rid(rid_path) : load_manifest(manifest_path, max_dim, min_obj_size);
    if (!ok) return 1;
    printf("Loaded %d images, %d objects in %.2f s (threads=%d)\n",
           g_nimgs, g_nobjs, now_sec() - t_all, omp_get_max_threads());

    uint64_t rng = cfg.seed * 0x9e3779b97f4a7c15ULL + 1ULL;
    TrainSample *samples = (TrainSample *)malloc((size_t)MAX_SAMPLES * sizeof(TrainSample));
    int np = 0, nn = 0;

    if (sched_str) {
        /* Explicit stage tree-count schedule (like facefinder's 24 stages):
           uses fast random mining while efpr >= 0.01, then fast scan mining. */
        int sched[64], nst = 0;
        const char *p = sched_str;
        while (*p && nst < 64) {
            sched[nst++] = (int)strtol(p, (char **)&p, 10);
            if (*p == ',') p++;
        }
        int use_scan = 0;
        float subsf = 0.05f;
        for (int st = 0; st < nst; ++st) {
            if (!use_scan) {
                float efpr = sample_training_data(samples, &np, &nn, &cfg, &rng);
                if (efpr < 0.015f) {
                    use_scan = 1;
                    search_for_training_data(samples, &np, &nn, subsf, &cfg, &rng);
                    subsf = MIN(1.0f, subsf * 2.0f);
                }
            } else {
                search_for_training_data(samples, &np, &nn, subsf, &cfg, &rng);
                subsf = MIN(1.0f, subsf * 2.0f);
                if (nn < 50) { printf("* no more hard FPs (nn=%d), stopping early\n", nn); break; }
            }
            float tpr_s = (sched[st] <= 2) ? MIN(stagetpr, 0.985f) : stagetpr;
            learn_new_stage(tpr_s, stagefpr, sched[st], samples, np + nn, np, nn, &cfg, &rng);
            save_cascade(out_path);
        }
    } else {
        /* Upstream learn_a_cascade schedule */
        while (g_ntrees < MAX_TREES) {
            float efpr = sample_training_data(samples, &np, &nn, &cfg, &rng);
            if (efpr < 0.01f) break;
            learn_new_stage(stagetpr, stagefpr, maxntrees_stage, samples, np + nn, np, nn, &cfg, &rng);
        }
        float subsf = 0.01f;
        for (int i = 0; i < nscan_stages && g_ntrees < MAX_TREES; ++i) {
            search_for_training_data(samples, &np, &nn, subsf, &cfg, &rng);
            if (nn < 20) { printf("* exhausted FPs (nn=%d), stopping\n", nn); break; }
            learn_new_stage(stagetpr * stagetpr, stagefpr * stagefpr, maxntrees_stage,
                            samples, np + nn, np, nn, &cfg, &rng);
            save_cascade(out_path);
            if (!cfg.skip_est_fpr) sample_training_data(samples, &np, &nn, &cfg, &rng);
            subsf = MIN(1.0f, subsf * 3.0f);
        }
    }

    post_calibrate_soft(&cfg, &rng);
    save_cascade(out_path);
    printf("DONE: %d trees (%d bytes) saved to %s in %.2f s total\n",
           g_ntrees, 16 + g_ntrees * (((1 << g_tdepth) - 1) * 4 + (1 << g_tdepth) * 4 + 4),
           out_path, now_sec() - t_all);

    free(samples);
    for (int i = 0; i < g_nimgs; ++i) free(g_imgs[i].pix);
    free(g_imgs); free(g_objs);
    return 0;
}

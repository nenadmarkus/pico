/*
 *  tools/picorefit.c — Unified v6 Cascade Refitter (C11 + OpenMP + guarded NEON/AVX2).
 *  Disable SIMD with -DPICO_NO_SIMD=1 (portable scalar C11 fallback).
 *
 *  Reads and writes production v6 int16 cascades directly. Wraps a strictly convex
 *  L2-regularized Logistic Loss solver (parallel L-BFGS) inside a multi-round
 *  full-dataset hard-negative bootstrapping loop:
 *    1. Freeze early rejection trees [0 .. t_start-1] so cascade speed is preserved.
 *    2. Each round r = 1..R:
 *       a) Scan ALL training images with the current cascade to mine newly surfaced
 *          hard negatives (down to thr_final - mine_margin).
 *       b) Merge unique hard negatives into a persistent working set.
 *       c) Solve strictly convex L2-regularized Logistic Loss via parallel L-BFGS:
 *            --mode leaf : v[t][l] = v0[t][l] + delta[t][l],  reg = (lambda/2) ||delta||^2
 *            --mode tree : v[t][l] = (1 + dw[t]) * v0[t][l],  reg = (lambda/2) ||dw||^2
 *       d) Re-calibrate deep soft thresholds [t_start .. ntrees-2] safely on passing
 *          positives (with optional --contrast-aug 1, default ON).
 *    3. Output a production v6 int16 cascade binary (209.7 KB for 468 trees).
 *
 *  Build: gcc -std=c11 -O3 -fopenmp tools/picorefit.c -ljpeg -lm -o tools/picorefit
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

#if !defined(PICO_NO_SIMD) && (defined(__ARM_NEON) || defined(__aarch64__))
#define PICO_RF_NEON 1
#include <arm_neon.h>
#else
#define PICO_RF_NEON 0
#endif

#if !defined(PICO_NO_SIMD) && defined(__AVX2__)
#define PICO_RF_AVX2 1
#include <immintrin.h>
#else
#define PICO_RF_AVX2 0
#endif

#define MAX(a, b) ((a)>(b)?(a):(b))
#define MIN(a, b) ((a)<(b)?(a):(b))

#define MAX_TREES   1024
#define MAX_OBJECTS 400000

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
    int crop_mode = 0, cx0 = 0, cy0 = 0, cw = 0, ch = 0;
    if (strncmp(path, "CROP:", 5) == 0) {
        const char *p = path + 5;
        char *end = NULL;
        cx0 = (int)strtol(p, &end, 10); if (!end || *end != ',') return 0; p = end + 1;
        cy0 = (int)strtol(p, &end, 10); if (!end || *end != ',') return 0; p = end + 1;
        cw  = (int)strtol(p, &end, 10); if (!end || *end != ',') return 0; p = end + 1;
        ch  = (int)strtol(p, &end, 10); if (!end || *end != ':') return 0; path = end + 1;
        if (cx0 < 0 || cy0 < 0 || cw < 16 || ch < 16) return 0;
        crop_mode = 1;
    }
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
        uint8_t *rowbuf = (uint8_t *)malloc((size_t)w * 4);
        while (cinfo.output_scanline < cinfo.output_height) {
            int y = (int)cinfo.output_scanline;
            JSAMPROW rp = rowbuf;
            jpeg_read_scanlines(&cinfo, &rp, 1);
            uint8_t *dst = pix + (size_t)y * (size_t)w;
            for (int x = 0; x < w; ++x) {
                int c = rowbuf[4*x+0], m = rowbuf[4*x+1], ye = rowbuf[4*x+2], k = rowbuf[4*x+3];
                int r = (c * k) / 255, g = (m * k) / 255, b = (ye * k) / 255;
                dst[x] = (uint8_t)((77 * r + 150 * g + 29 * b) >> 8);
            }
        }
        free(rowbuf);
    }
    jpeg_finish_decompress(&cinfo);
    jpeg_destroy_decompress(&cinfo);
    fclose(f);

    if (crop_mode) {
        if (cx0 + cw > w || cy0 + ch > h) { free(pix); return 0; }
        uint8_t *dst = (uint8_t *)malloc((size_t)cw * (size_t)ch);
        if (!dst) { free(pix); return 0; }
        for (int y = 0; y < ch; ++y)
            memcpy(dst + (size_t)y * (size_t)cw, pix + (size_t)(cy0 + y) * (size_t)w + (size_t)cx0, (size_t)cw);
        free(pix); pix = dst; w = cw; h = ch;
        *out_pix = pix; *out_h = h; *out_w = w; *out_scale = 1.0f;
        return 1;
    }

    float scale = 1.0f;
    if (max_dim > 0 && (w > max_dim || h > max_dim)) {
        scale = (float)max_dim / (float)MAX(w, h);
        int nw = MAX(1, (int)llroundf((float)w * scale));
        int nh = MAX(1, (int)llroundf((float)h * scale));
        uint8_t *small = (uint8_t *)malloc((size_t)nw * (size_t)nh);
        float inv_s = 1.0f / scale;
        for (int y = 0; y < nh; ++y) {
            int sy = MIN(h - 1, (int)((float)y * inv_s + 0.5f));
            const uint8_t *srow = pix + (size_t)sy * (size_t)w;
            uint8_t *drow = small + (size_t)y * (size_t)nw;
            for (int x = 0; x < nw; ++x) {
                int sx = MIN(w - 1, (int)((float)x * inv_s + 0.5f));
                drow[x] = srow[sx];
            }
        }
        free(pix);
        pix = small; w = nw; h = nh;
    }
    *out_pix = pix; *out_h = h; *out_w = w; *out_scale = scale;
    return 1;
}

typedef struct { char path[512]; int nb; int *rcs; } ManifestLine;

static int load_manifest(const char *path, int max_dim, int min_obj_size) {
    FILE *f = fopen(path, "r");
    if (!f) { perror(path); return 0; }
    int cap = 4096, nlines = 0;
    ManifestLine *lines = (ManifestLine *)malloc((size_t)cap * sizeof(ManifestLine));
    char *buf = (char *)malloc(1 << 20);
    while (fgets(buf, 1 << 20, f)) {
        char *p = buf;
        while (*p == ' ' || *p == '\t') p++;
        if (*p == '\n' || *p == '\0' || *p == '#') continue;
        if (nlines >= cap) { cap *= 2; lines = (ManifestLine *)realloc(lines, (size_t)cap * sizeof(ManifestLine)); }
        int k = 0;
        while (*p && *p != ' ' && *p != '\t' && *p != '\n' && k < 511) lines[nlines].path[k++] = *p++;
        lines[nlines].path[k] = '\0';
        int nb = (int)strtol(p, &p, 10);
        lines[nlines].nb = nb;
        lines[nlines].rcs = nb > 0 ? (int *)malloc((size_t)(3 * nb) * sizeof(int)) : NULL;
        for (int b = 0; b < nb; ++b) {
            lines[nlines].rcs[3*b+0] = (int)strtol(p, &p, 10);
            lines[nlines].rcs[3*b+1] = (int)strtol(p, &p, 10);
            lines[nlines].rcs[3*b+2] = (int)strtol(p, &p, 10);
        }
        nlines++;
    }
    free(buf); fclose(f);

    uint8_t **pixs = (uint8_t **)calloc((size_t)nlines, sizeof(uint8_t *));
    int *hs = (int *)calloc((size_t)nlines, sizeof(int));
    int *ws = (int *)calloc((size_t)nlines, sizeof(int));
    float *scs = (float *)calloc((size_t)nlines, sizeof(float));
    uint8_t *flips = (uint8_t *)calloc((size_t)nlines, sizeof(uint8_t));

    #pragma omp parallel for schedule(dynamic, 16)
    for (int i = 0; i < nlines; ++i) {
        const char *img_path = lines[i].path;
        int do_flip = 0;
        if (strncmp(img_path, "FLIP:", 5) == 0) {
            img_path += 5;
            do_flip = 1;
            flips[i] = 1;
        }
        if (decode_jpeg_gray_capped(img_path, max_dim, &pixs[i], &hs[i], &ws[i], &scs[i]) && do_flip) {
            int h = hs[i], w = ws[i];
            uint8_t *px = pixs[i];
            for (int y = 0; y < h; ++y) {
                uint8_t *row = px + (size_t)y * (size_t)w;
                for (int x = 0; x < w / 2; ++x) {
                    uint8_t t = row[x];
                    row[x] = row[w - 1 - x];
                    row[w - 1 - x] = t;
                }
            }
        }
    }

    g_imgs = (TrainImg *)calloc((size_t)nlines + 1, sizeof(TrainImg));
    g_objs = (GtObj *)calloc(MAX_OBJECTS, sizeof(GtObj));
    g_nimgs = 0; g_nobjs = 0;
    for (int i = 0; i < nlines; ++i) {
        if (!pixs[i]) { free(lines[i].rcs); continue; }
        float sc = scs[i];
        int h = hs[i], w = ws[i];
        int do_flip = flips[i];
        g_imgs[g_nimgs].pix = pixs[i];
        g_imgs[g_nimgs].h = h; g_imgs[g_nimgs].w = w;
        g_imgs[g_nimgs].obj_start = g_nobjs;
        for (int b = 0; b < lines[i].nb; ++b) {
            int raw_s = lines[i].rcs[3*b+2];
            int is_ign = (raw_s < 0);
            int abs_s = is_ign ? -raw_s : (raw_s >= 10000 ? raw_s - 10000 : raw_s);
            int r = (int)llroundf((float)lines[i].rcs[3*b+0] * sc);
            int c = (int)llroundf((float)lines[i].rcs[3*b+1] * sc);
            if (do_flip) c = (w - 1) - c;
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
    free(lines); free(pixs); free(hs); free(ws); free(scs); free(flips);
    return g_nimgs > 0;
}

/* ---------------- Cascade Storage (v6 thresholded + int16 format) ---------------- */
#define V6_SENTINEL (-1073741824) /* -(1 << 30): internal non-exit sentinel */
static int32_t g_version = 6;
static int8_t  g_bbox[4] = {-127, +127, -127, +127};
static int     g_tdepth = 6;
static int     g_ntrees = 0;
static int32_t g_scale = 4096;
static int32_t g_lut_bits = 16;
static int32_t g_tcodes[MAX_TREES][256];
static int8_t  g_taus[MAX_TREES][64];       /* tau[1..63] indexed by 1-based idx */
static float   g_luts0[MAX_TREES][256];     /* original frozen leaves */
static float   g_luts[MAX_TREES][256];      /* current refitted leaves */
static float   g_thrs0[MAX_TREES];          /* original thresholds */
static float   g_thrs[MAX_TREES];           /* current thresholds */

static int load_cascade(const char *path) {
    FILE *f = fopen(path, "rb");
    if (!f) { perror(path); return 0; }
    if (fread(&g_version, sizeof(int32_t), 1, f) != 1 ||
        fread(g_bbox, sizeof(int8_t), 4, f) != 4 ||
        fread(&g_tdepth, sizeof(int32_t), 1, f) != 1 ||
        fread(&g_ntrees, sizeof(int32_t), 1, f) != 1 ||
        fread(&g_scale, sizeof(int32_t), 1, f) != 1 ||
        fread(&g_lut_bits, sizeof(int32_t), 1, f) != 1) {
        fclose(f); return 0;
    }
    if (g_version != 6 || g_tdepth != 6 || g_ntrees <= 0 || g_ntrees > MAX_TREES ||
        g_scale <= 0 || g_lut_bits != 16) {
        fprintf(stderr, "Unsupported v6 int16 cascade (ver=%d, tdepth=%d, ntrees=%d, scale=%d, bits=%d)\n",
                g_version, g_tdepth, g_ntrees, g_scale, g_lut_bits);
        fclose(f); return 0;
    }
    int n_nodes = (1 << g_tdepth) - 1;
    int n_leaves = 1 << g_tdepth;
    float inv_scale = 1.0f / (float)g_scale;
    int16_t qlut[256];
    int32_t qthr = 0;
    for (int i = 0; i < g_ntrees; ++i) {
        if (fread(g_tcodes[i], sizeof(int32_t), (size_t)n_nodes, f) != (size_t)n_nodes ||
            fread(g_taus[i], sizeof(int8_t), 64, f) != 64 ||
            fread(qlut, sizeof(int16_t), (size_t)n_leaves, f) != (size_t)n_leaves ||
            fread(&qthr, sizeof(int32_t), 1, f) != 1) {
            fclose(f); return 0;
        }
        for (int j = 0; j < n_leaves; ++j) g_luts0[i][j] = (float)qlut[j] * inv_scale;
        g_thrs0[i] = (qthr <= V6_SENTINEL / 2) ? -15.0f : ((float)qthr * inv_scale);
        memcpy(g_luts[i], g_luts0[i], (size_t)n_leaves * sizeof(float));
        g_thrs[i] = g_thrs0[i];
    }
    fclose(f);
    return 1;
}

static int save_cascade(const char *path) {
    FILE *f = fopen(path, "wb");
    if (!f) { perror(path); return 0; }
    int n_nodes = (1 << g_tdepth) - 1;
    int n_leaves = 1 << g_tdepth;
    float max_abs_leaf = 0.0f;
    for (int i = 0; i < g_ntrees; ++i)
        for (int j = 0; j < n_leaves; ++j) {
            float a = fabsf(g_luts[i][j]);
            if (a > max_abs_leaf) max_abs_leaf = a;
        }
    int32_t scale = (max_abs_leaf <= 7.99f) ? 4096 : MAX(1, (int32_t)(32767.0f / max_abs_leaf));
    int32_t lut_bits = 16;
    fwrite(&g_version, sizeof(int32_t), 1, f);
    fwrite(g_bbox, sizeof(int8_t), 4, f);
    fwrite(&g_tdepth, sizeof(int32_t), 1, f);
    fwrite(&g_ntrees, sizeof(int32_t), 1, f);
    fwrite(&scale, sizeof(int32_t), 1, f);
    fwrite(&lut_bits, sizeof(int32_t), 1, f);
    int16_t qlut[256];
    for (int i = 0; i < g_ntrees; ++i) {
        fwrite(g_tcodes[i], sizeof(int32_t), (size_t)n_nodes, f);
        fwrite(g_taus[i], sizeof(int8_t), 64, f);
        for (int j = 0; j < n_leaves; ++j) {
            long qv = lroundf(g_luts[i][j] * (float)scale);
            if (qv > 32767) qv = 32767;
            if (qv < -32767) qv = -32767;
            qlut[j] = (int16_t)qv;
        }
        fwrite(qlut, sizeof(int16_t), (size_t)n_leaves, f);
        int32_t qthr = (g_thrs[i] <= -14.5f) ? V6_SENTINEL : (int32_t)llround((double)g_thrs[i] * (double)scale);
        fwrite(&qthr, sizeof(int32_t), 1, f);
    }
    fclose(f);
    return 1;
}

/* ---------------- Fast Two-Tier SIMD Hard-Negative Scanner ---------------- */
#define N_CLEVELS 5
static const float kCAlphas[N_CLEVELS] = { 1.00f, 0.40f, 0.55f, 0.75f, 1.25f };

static inline int8_t eff_tau_c(int8_t tau, int c_idx) {
    if (c_idx <= 0 || tau == 0) return tau;
    int t = (int)floorf((float)tau / kCAlphas[c_idx]);
    if (t < -127) t = -127;
    if (t >  127) t =  127;
    return (int8_t)t;
}

typedef struct {
    int32_t r, c, s, iind;
    float   o;
    int8_t  flip;
    uint8_t c_idx;
} SampleWin;

static inline int bintest_raw_tau(int32_t tcode, int8_t tau, int c_idx, int r, int c, int s_row, int s_col, int iind) {
    const int8_t *p = (const int8_t *)&tcode;
    int h = g_imgs[iind].h, w = g_imgs[iind].w;
    int r1 = (256 * r + (int32_t)p[0] * s_row) / 256;
    int c1 = (256 * c + (int32_t)p[1] * s_col) / 256;
    int r2 = (256 * r + (int32_t)p[2] * s_row) / 256;
    int c2 = (256 * c + (int32_t)p[3] * s_col) / 256;
    r1 = MIN(MAX(0, r1), h - 1); c1 = MIN(MAX(0, c1), w - 1);
    r2 = MIN(MAX(0, r2), h - 1); c2 = MIN(MAX(0, c2), w - 1);
    const uint8_t *pix = g_imgs[iind].pix;
    return ((int)pix[(size_t)r1 * (size_t)w + (size_t)c1]
          - (int)pix[(size_t)r2 * (size_t)w + (size_t)c2]) <= (int)eff_tau_c(tau, c_idx);
}

static inline int eval_leaf_raw(int t, int r, int c, int s_row, int s_col, int c_idx, int iind) {
    int idx = 1;
    const int32_t *tc = g_tcodes[t];
    const int8_t  *tau = g_taus[t];
    for (int lv = 0; lv < 6; ++lv)
        idx = (idx << 1) + bintest_raw_tau(tc[idx - 1], tau[idx], c_idx, r, c, s_row, s_col, iind);
    return idx - 64;
}

static int classify_prefix(float *out_o, int r, int c, int s, int flip, int c_idx, int iind, int max_t) {
    int sc = flip ? -s : s;
    float acc = 0.0f;
    for (int t = 0; t < max_t; ++t) {
        int lf = eval_leaf_raw(t, r, c, s, sc, c_idx, iind);
        acc += g_luts[t][lf];
        if (acc <= g_thrs[t]) return -1;
    }
    *out_o = acc;
    return 1;
}

#define M_T1_TREES 4
#define M_T1_FLUSH 256
#define M_T1_CAP   (M_T1_FLUSH + 16)
#define M_S3_FLUSH 1024
#define M_S3_CAP   (M_S3_FLUSH + M_T1_CAP)
#define M_COL_MAX  4096

static inline uint64_t m_pack_off_tau(int32_t o0, int32_t o1, int8_t tau) {
    return ((uint64_t)((uint32_t)o0 & 0x0FFFFFFFu))
         | ((uint64_t)((uint32_t)o1 & 0x0FFFFFFFu) << 28)
         | ((uint64_t)(uint8_t)tau << 56);
}

static inline void precomp_tree_upright(uint64_t *pt, int t, int s, int w, int c_idx) {
    const int8_t *ptree = (const int8_t *)g_tcodes[t];
    const int8_t *tau   = g_taus[t];
    int32_t off[128];
    int p = 0;
#if PICO_RF_NEON
    if (s <= 255) {
        int16x8_t vs16 = vdupq_n_s16((int16_t)s);
        int32x4_t vw   = vdupq_n_s32(w);
        for (; p <= 110; p += 16) {
            int8x16x2_t rc = vld2q_s8(ptree + 2*p);
            int16x8_t rlo = vshrq_n_s16(vmulq_s16(vmovl_s8(vget_low_s8(rc.val[0])), vs16), 8);
            int16x8_t clo = vshrq_n_s16(vmulq_s16(vmovl_s8(vget_low_s8(rc.val[1])), vs16), 8);
            int16x8_t rhi = vshrq_n_s16(vmulq_s16(vmovl_high_s8(rc.val[0]),         vs16), 8);
            int16x8_t chi = vshrq_n_s16(vmulq_s16(vmovl_high_s8(rc.val[1]),         vs16), 8);
            vst1q_s32(off + 2 + p +  0, vmlaq_s32(vmovl_s16(vget_low_s16(clo)), vmovl_s16(vget_low_s16(rlo)), vw));
            vst1q_s32(off + 2 + p +  4, vmlaq_s32(vmovl_high_s16(clo),          vmovl_high_s16(rlo),          vw));
            vst1q_s32(off + 2 + p +  8, vmlaq_s32(vmovl_s16(vget_low_s16(chi)), vmovl_s16(vget_low_s16(rhi)), vw));
            vst1q_s32(off + 2 + p + 12, vmlaq_s32(vmovl_high_s16(chi),          vmovl_high_s16(rhi),          vw));
        }
    }
#elif PICO_RF_AVX2
    if (s <= 255 && w <= 32767) {
        const __m256i vs16 = _mm256_set1_epi16((int16_t)s);
        const __m256i vw1  = _mm256_setr_epi16((int16_t)w, 1, (int16_t)w, 1, (int16_t)w, 1, (int16_t)w, 1,
                                               (int16_t)w, 1, (int16_t)w, 1, (int16_t)w, 1, (int16_t)w, 1);
        for (; p <= 118; p += 8) {
            __m256i rc = _mm256_cvtepi8_epi16(_mm_loadu_si128((const __m128i *)(ptree + 2*p)));
            __m256i q  = _mm256_srai_epi16(_mm256_mullo_epi16(rc, vs16), 8);
            _mm256_storeu_si256((__m256i *)(off + 2 + p), _mm256_madd_epi16(q, vw1));
        }
    }
#endif
    for (; p < 126; ++p)
        off[2 + p] = div256_floor((int32_t)ptree[2*p] * s) * w + div256_floor((int32_t)ptree[2*p + 1] * s);
    pt[0] = 0;
    for (int idx = 1; idx < 64; ++idx)
        pt[idx] = m_pack_off_tau(off[2*idx + 0], off[2*idx + 1], eff_tau_c(tau[idx], c_idx));
}

static inline int m_step_packed(const uint8_t *b, int idx, const uint64_t *pt) {
    uint64_t e = pt[idx];
    int64_t o0 = ((int64_t)(e << 36)) >> 36;
    int64_t o1 = ((int64_t)(e << 8))  >> 36;
    int32_t t  = (int32_t)(((int64_t)e) >> 56);
    return (idx << 1) + ((int32_t)b[o0] - (int32_t)b[o1] <= t);
}
#define M_STEP(b, i, pt) ((i) = m_step_packed((b), (i), (pt)))

static inline void m_unpack_root(uint64_t e, int64_t *r0, int64_t *r1, int32_t *t0) {
    *r0 = ((int64_t)(e << 36)) >> 36;
    *r1 = ((int64_t)(e << 8))  >> 36;
    *t0 = (int32_t)(((int64_t)e) >> 56);
}

static inline int eval_tree6_1x(const uint8_t *b, const uint64_t *pt) {
    int64_t r0, r1; int32_t t0;
    m_unpack_root(pt[1], &r0, &r1, &t0);
    int idx = 2 + ((int32_t)b[r0] - (int32_t)b[r1] <= t0);
    for (int lv = 1; lv < 6; ++lv) M_STEP(b, idx, pt);
    return idx - 64;
}

static inline void eval_tree6_4x(
    const uint8_t *b0, const uint8_t *b1, const uint8_t *b2, const uint8_t *b3,
    const uint64_t *pt, int *l0, int *l1, int *l2, int *l3)
{
    int64_t r0, r1; int32_t t0;
    m_unpack_root(pt[1], &r0, &r1, &t0);
    int i0 = 2+((int32_t)b0[r0]-(int32_t)b0[r1]<=t0), i1 = 2+((int32_t)b1[r0]-(int32_t)b1[r1]<=t0);
    int i2 = 2+((int32_t)b2[r0]-(int32_t)b2[r1]<=t0), i3 = 2+((int32_t)b3[r0]-(int32_t)b3[r1]<=t0);
    for (int lv = 1; lv < 6; ++lv) {
        M_STEP(b0, i0, pt); M_STEP(b1, i1, pt); M_STEP(b2, i2, pt); M_STEP(b3, i3, pt);
    }
    *l0 = i0 - 64; *l1 = i1 - 64; *l2 = i2 - 64; *l3 = i3 - 64;
}

static inline void eval_tree6_8x(
    const uint8_t *b0, const uint8_t *b1, const uint8_t *b2, const uint8_t *b3,
    const uint8_t *b4, const uint8_t *b5, const uint8_t *b6, const uint8_t *b7,
    const uint64_t *pt,
    int *l0, int *l1, int *l2, int *l3, int *l4, int *l5, int *l6, int *l7)
{
    int64_t r0, r1; int32_t t0;
    m_unpack_root(pt[1], &r0, &r1, &t0);
    int i0 = 2+((int32_t)b0[r0]-(int32_t)b0[r1]<=t0), i1 = 2+((int32_t)b1[r0]-(int32_t)b1[r1]<=t0);
    int i2 = 2+((int32_t)b2[r0]-(int32_t)b2[r1]<=t0), i3 = 2+((int32_t)b3[r0]-(int32_t)b3[r1]<=t0);
    int i4 = 2+((int32_t)b4[r0]-(int32_t)b4[r1]<=t0), i5 = 2+((int32_t)b5[r0]-(int32_t)b5[r1]<=t0);
    int i6 = 2+((int32_t)b6[r0]-(int32_t)b6[r1]<=t0), i7 = 2+((int32_t)b7[r0]-(int32_t)b7[r1]<=t0);
    for (int lv = 1; lv < 6; ++lv) {
        M_STEP(b0, i0, pt); M_STEP(b1, i1, pt); M_STEP(b2, i2, pt); M_STEP(b3, i3, pt);
        M_STEP(b4, i4, pt); M_STEP(b5, i5, pt); M_STEP(b6, i6, pt); M_STEP(b7, i7, pt);
    }
    *l0 = i0 - 64; *l1 = i1 - 64; *l2 = i2 - 64; *l3 = i3 - 64;
    *l4 = i4 - 64; *l5 = i5 - 64; *l6 = i6 - 64; *l7 = i7 - 64;
}

static int apply_precomp_tree_m(int n, uint32_t *bp, float *bq, const uint8_t *pix,
                                const uint64_t *pt, const float *lut, float thr)
{
    int out = 0, k = 0;
    for (; k + 7 < n; k += 8) {
        int l0, l1, l2, l3, l4, l5, l6, l7;
        eval_tree6_8x(pix+bp[k+0], pix+bp[k+1], pix+bp[k+2], pix+bp[k+3],
                      pix+bp[k+4], pix+bp[k+5], pix+bp[k+6], pix+bp[k+7],
                      pt, &l0, &l1, &l2, &l3, &l4, &l5, &l6, &l7);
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
        int l0, l1, l2, l3;
        eval_tree6_4x(pix+bp[k+0], pix+bp[k+1], pix+bp[k+2], pix+bp[k+3], pt, &l0, &l1, &l2, &l3);
        float q0=bq[k+0]+lut[l0]; bp[out]=bp[k+0]; bq[out]=q0; out+=(q0>thr);
        float q1=bq[k+1]+lut[l1]; bp[out]=bp[k+1]; bq[out]=q1; out+=(q1>thr);
        float q2=bq[k+2]+lut[l2]; bp[out]=bp[k+2]; bq[out]=q2; out+=(q2>thr);
        float q3=bq[k+3]+lut[l3]; bp[out]=bp[k+3]; bq[out]=q3; out+=(q3>thr);
    }
    for (; k < n; ++k) {
        float q0 = bq[k] + lut[eval_tree6_1x(pix + bp[k], pt)];
        bp[out] = bp[k]; bq[out] = q0; out += (q0 > thr);
    }
    return out;
}

typedef struct { int32_t r, c, s; float o; } RawDet;

static inline void emit_hits(int n, const uint32_t *bp, const float *bq, int w, int is,
                             RawDet *out_dets, int *ndets, int cap, uint64_t *rng, int *seen)
{
    for (int k = 0; k < n; ++k) {
        int ir = (int)(bp[k] / (uint32_t)w), ic = (int)(bp[k] % (uint32_t)w);
        (*seen)++;
        if (*ndets < cap) {
            out_dets[(*ndets)++] = (RawDet){ ir, ic, is, bq[k] };
        } else {
            uint32_t idx = xorshift32(rng) % (uint32_t)(*seen);
            if ((int)idx < cap) out_dets[idx] = (RawDet){ ir, ic, is, bq[k] };
        }
    }
}

static void flush_deep(int n, uint32_t *bp, float *bq, const uint8_t *pix, int w, int is, int c_idx,
                       int start_t, float final_mine_thr,
                       RawDet *out_dets, int *ndets, int cap, uint64_t *rng, int *seen)
{
    uint64_t pt[64];
    int t = start_t;
    while (n >= 4 && t < g_ntrees) {
        precomp_tree_upright(pt, t, is, w, c_idx);
        float thr = (t == g_ntrees - 1) ? final_mine_thr : g_thrs[t];
        n = apply_precomp_tree_m(n, bp, bq, pix, pt, g_luts[t], thr);
        t++;
    }
    for (int k = 0; k < n; ++k) {
        const uint8_t *base = pix + bp[k];
        float acc = bq[k];
        int ok = 1;
        for (int ti = t; ti < g_ntrees; ++ti) {
            const int8_t *tcodes = (const int8_t *)g_tcodes[ti] - 4;
            const int8_t *tau = g_taus[ti];
            int idx = 1;
            for (int lv = 0; lv < 6; ++lv) {
                const int8_t *tc = tcodes + 4 * idx;
                int32_t o1 = div256_floor((int32_t)tc[0] * is) * w + div256_floor((int32_t)tc[1] * is);
                int32_t o2 = div256_floor((int32_t)tc[2] * is) * w + div256_floor((int32_t)tc[3] * is);
                idx = (idx << 1) + ((int)base[o1] - (int)base[o2] <= (int)eff_tau_c(tau[idx], c_idx));
            }
            acc += g_luts[ti][idx - 64];
            float thr = (ti == g_ntrees - 1) ? final_mine_thr : g_thrs[ti];
            if (acc <= thr) { ok = 0; break; }
        }
        if (ok) {
            uint32_t p = bp[k];
            emit_hits(1, &p, &acc, w, is, out_dets, ndets, cap, rng, seen);
        }
    }
}

static int fast_scan_image(int iind, int c_idx, float scalefactor, float stridefactor, float minsize, float maxsize,
                           float final_mine_thr, RawDet *out_dets, int cap, uint64_t *rng)
{
    const uint8_t *pix = g_imgs[iind].pix;
    int h = g_imgs[iind].h, w = g_imgs[iind].w;
    int t1_end = MIN(g_ntrees, M_T1_TREES);
    uint64_t pass_mask0 = 0;
    for (int lf = 0; lf < 64; ++lf)
        if (g_luts[0][lf] > g_thrs[0]) pass_mask0 |= (1ULL << lf);

    uint64_t t1_offs[M_T1_TREES][64];
    uint8_t  t1_ready[M_T1_TREES];
    uint32_t t1_pix[M_T1_CAP], s3_pix[M_S3_CAP];
    float    t1_q[M_T1_CAP],   s3_q[M_S3_CAP];
    int32_t  col_ic[M_COL_MAX];

    int ndets = 0, seen = 0;
    float s = minsize, ms = MIN(maxsize, (float)MIN(h, w));
    while (s <= ms) {
        int is = (int)s;
        float dr = MAX(stridefactor * s, 1.0f), dc = dr;
        int safe_min = (128 * is + 255) / 256;
        int safe_max_r = h - 1 - (128 * is) / 256;
        int safe_max_c = w - 1 - (128 * is) / 256;
        int n_cols = 0;
        for (float c = s * 0.5f + 1.0f; c <= (float)w - s * 0.5f - 1.0f; c += dc) {
            int ic = (int)c;
            if (ic < safe_min) continue;
            if (ic > safe_max_c) break;
            if (n_cols < M_COL_MAX) col_ic[n_cols++] = ic;
        }
        if (n_cols == 0) { s *= scalefactor; continue; }

        precomp_tree_upright(t1_offs[0], 0, is, w, c_idx);
        t1_ready[0] = 1;
        for (int t = 1; t < t1_end; ++t) t1_ready[t] = 0;
        int n1 = 0, ns3 = 0;

        for (float r = s * 0.5f + 1.0f; r <= (float)h - s * 0.5f - 1.0f; r += dr) {
            int ir = (int)r;
            if (ir < safe_min || ir > safe_max_r) continue;
            uint32_t row_off = (uint32_t)ir * (uint32_t)w;
            const uint8_t *row_ptr = pix + row_off;
            int ci = 0;
            for (; ci + 7 < n_cols; ci += 8) {
                int l0, l1, l2, l3, l4, l5, l6, l7;
                eval_tree6_8x(row_ptr+col_ic[ci+0], row_ptr+col_ic[ci+1], row_ptr+col_ic[ci+2], row_ptr+col_ic[ci+3],
                              row_ptr+col_ic[ci+4], row_ptr+col_ic[ci+5], row_ptr+col_ic[ci+6], row_ptr+col_ic[ci+7],
                              t1_offs[0], &l0, &l1, &l2, &l3, &l4, &l5, &l6, &l7);
                t1_pix[n1]=row_off+(uint32_t)col_ic[ci+0]; t1_q[n1]=g_luts[0][l0]; n1+=(int)((pass_mask0>>l0)&1);
                t1_pix[n1]=row_off+(uint32_t)col_ic[ci+1]; t1_q[n1]=g_luts[0][l1]; n1+=(int)((pass_mask0>>l1)&1);
                t1_pix[n1]=row_off+(uint32_t)col_ic[ci+2]; t1_q[n1]=g_luts[0][l2]; n1+=(int)((pass_mask0>>l2)&1);
                t1_pix[n1]=row_off+(uint32_t)col_ic[ci+3]; t1_q[n1]=g_luts[0][l3]; n1+=(int)((pass_mask0>>l3)&1);
                t1_pix[n1]=row_off+(uint32_t)col_ic[ci+4]; t1_q[n1]=g_luts[0][l4]; n1+=(int)((pass_mask0>>l4)&1);
                t1_pix[n1]=row_off+(uint32_t)col_ic[ci+5]; t1_q[n1]=g_luts[0][l5]; n1+=(int)((pass_mask0>>l5)&1);
                t1_pix[n1]=row_off+(uint32_t)col_ic[ci+6]; t1_q[n1]=g_luts[0][l6]; n1+=(int)((pass_mask0>>l6)&1);
                t1_pix[n1]=row_off+(uint32_t)col_ic[ci+7]; t1_q[n1]=g_luts[0][l7]; n1+=(int)((pass_mask0>>l7)&1);
                if (n1 >= M_T1_FLUSH) {
                    int n = n1;
                    for (int t = 1; t < t1_end && n > 0; ++t) {
                        if (!t1_ready[t]) { precomp_tree_upright(t1_offs[t], t, is, w, c_idx); t1_ready[t] = 1; }
                        n = apply_precomp_tree_m(n, t1_pix, t1_q, pix, t1_offs[t], g_luts[t], g_thrs[t]);
                    }
                    if (n > 0) {
                        memcpy(s3_pix + ns3, t1_pix, (size_t)n * sizeof(uint32_t));
                        memcpy(s3_q   + ns3, t1_q,   (size_t)n * sizeof(float));
                        ns3 += n;
                        if (ns3 >= M_S3_FLUSH) {
                            flush_deep(ns3, s3_pix, s3_q, pix, w, is, c_idx, t1_end, final_mine_thr,
                                       out_dets, &ndets, cap, rng, &seen);
                            ns3 = 0;
                        }
                    }
                    n1 = 0;
                }
            }
            for (; ci < n_cols; ++ci) {
                int l0 = eval_tree6_1x(row_ptr + col_ic[ci], t1_offs[0]);
                t1_pix[n1]=row_off+(uint32_t)col_ic[ci]; t1_q[n1]=g_luts[0][l0]; n1+=(int)((pass_mask0>>l0)&1);
                if (n1 >= M_T1_FLUSH) {
                    int n = n1;
                    for (int t = 1; t < t1_end && n > 0; ++t) {
                        if (!t1_ready[t]) { precomp_tree_upright(t1_offs[t], t, is, w, c_idx); t1_ready[t] = 1; }
                        n = apply_precomp_tree_m(n, t1_pix, t1_q, pix, t1_offs[t], g_luts[t], g_thrs[t]);
                    }
                    if (n > 0) {
                        memcpy(s3_pix + ns3, t1_pix, (size_t)n * sizeof(uint32_t));
                        memcpy(s3_q   + ns3, t1_q,   (size_t)n * sizeof(float));
                        ns3 += n;
                        if (ns3 >= M_S3_FLUSH) {
                            flush_deep(ns3, s3_pix, s3_q, pix, w, is, c_idx, t1_end, final_mine_thr,
                                       out_dets, &ndets, cap, rng, &seen);
                            ns3 = 0;
                        }
                    }
                    n1 = 0;
                }
            }
        }
        if (n1 > 0) {
            int n = n1;
            for (int t = 1; t < t1_end && n > 0; ++t) {
                if (!t1_ready[t]) { precomp_tree_upright(t1_offs[t], t, is, w, c_idx); t1_ready[t] = 1; }
                n = apply_precomp_tree_m(n, t1_pix, t1_q, pix, t1_offs[t], g_luts[t], g_thrs[t]);
            }
            if (n > 0) {
                memcpy(s3_pix + ns3, t1_pix, (size_t)n * sizeof(uint32_t));
                memcpy(s3_q   + ns3, t1_q,   (size_t)n * sizeof(float));
                ns3 += n;
            }
        }
        if (ns3 > 0)
            flush_deep(ns3, s3_pix, s3_q, pix, w, is, c_idx, t1_end, final_mine_thr,
                       out_dets, &ndets, cap, rng, &seen);
        s *= scalefactor;
    }
    return ndets;
}

static inline float get_overlap(float r1, float c1, float s1, float r2, float c2, float s2) {
    float orr = MAX(0.0f, MIN(r1+0.5f*s1, r2+0.5f*s2) - MAX(r1-0.5f*s1, r2-0.5f*s2));
    float occ = MAX(0.0f, MIN(c1+0.5f*s1, c2+0.5f*s2) - MAX(c1-0.5f*s1, c2-0.5f*s2));
    float inter = orr * occ;
    return inter / (s1*s1 + s2*s2 - inter);
}

/* ---------------- Open-Addressed Deduplication Set for Hard Negatives ---------------- */
typedef struct {
    uint64_t *keys;
    size_t mask;
} KeySet;

static uint64_t pack_win_key(int32_t iind, int32_t r, int32_t c, int32_t s) {
    uint64_t k = ((uint64_t)(uint32_t)iind << 44)
               | ((uint64_t)((uint32_t)r & 0x3FFFu) << 30)
               | ((uint64_t)((uint32_t)c & 0x3FFFu) << 16)
               | ((uint64_t)((uint32_t)s & 0xFFFFu));
    return k ? k : 1ULL;
}

static void keyset_init(KeySet *ks, size_t pow2_cap) {
    ks->keys = (uint64_t *)calloc(pow2_cap, sizeof(uint64_t));
    ks->mask = pow2_cap - 1;
}

static int keyset_insert(KeySet *ks, uint64_t k) {
    uint64_t h = k * 0x9e3779b97f4a7c15ULL;
    size_t slot = (size_t)(h >> 40) & ks->mask;
    while (ks->keys[slot] != 0ULL) {
        if (ks->keys[slot] == k) return 0; /* duplicate */
        slot = (slot + 1) & ks->mask;
    }
    ks->keys[slot] = k;
    return 1;
}

static int cmp_float(const void *a, const void *b) {
    float fa = *(const float *)a, fb = *(const float *)b;
    return (fa > fb) - (fa < fb);
}

static int cmp_sample_desc(const void *a, const void *b) {
    float fa = ((const SampleWin *)a)->o, fb = ((const SampleWin *)b)->o;
    return (fb > fa) - (fb < fa);
}

/* ---------------- L-BFGS Convex Optimizer (Leaf & Tree Modes) ---------------- */
typedef struct {
    int n_samples;
    int n_pos;
    int n_neg;
    int t_start;
    int n_act;        /* g_ntrees - t_start */
    int mode_tree;    /* 0 = leaf deltas (64 * n_act), 1 = tree weights (n_act) */
    double lambda;
    double fp_weight;
    double margin;
    float *base_z;    /* [n_samples]: original full score - thr_final */
    int8_t *label;    /* [n_samples]: +1 or -1 */
    uint8_t *leaves;  /* [n_samples * n_act]: leaf index 0..63 */
} OptProb;

/* x has length D + 1: x[0..D-1] are regularized leaf/tree deltas, x[D] is unregularized scalar bias b. */
static double eval_loss_grad(const OptProb *P, const double *x, double *grad, double *out_pos_err, double *out_neg_err) {
    int D = P->mode_tree ? P->n_act : (P->n_act * 64);
    int N = P->n_samples;
    int Ta = P->n_act;
    double bias = x[D];
    double cp = 1.0 / (double)MAX(1, P->n_pos);
    double cn = P->fp_weight / (double)MAX(1, P->n_neg);
    double m  = P->margin;
    int nthreads = omp_get_max_threads();
    double *tgrad = (double *)calloc((size_t)nthreads * (size_t)(D + 1), sizeof(double));

    double loss_data = 0.0;
    int64_t pos_err = 0, neg_err = 0;

    #pragma omp parallel reduction(+:loss_data,pos_err,neg_err)
    {
        int tid = omp_get_thread_num();
        double *lg = tgrad + (size_t)tid * (size_t)(D + 1);

        #pragma omp for schedule(static)
        for (int i = 0; i < N; ++i) {
            const uint8_t *lf = P->leaves + (size_t)i * (size_t)Ta;
            double z = (double)P->base_z[i] + bias;
            if (P->mode_tree) {
                for (int k = 0; k < Ta; ++k)
                    z += x[k] * (double)g_luts0[P->t_start + k][lf[k]];
            } else {
                for (int k = 0; k < Ta; ++k)
                    z += x[(size_t)k * 64u + lf[k]];
            }
            if (P->label[i] > 0) {
                if (z <= 0.0) pos_err++;
                double u = -(z - m);
                double lp, sig;
                if (u > 0.0) {
                    double eu = exp(-u);
                    lp = u + log1p(eu);
                    sig = 1.0 / (1.0 + eu);
                } else {
                    double eu = exp(u);
                    lp = log1p(eu);
                    sig = eu / (1.0 + eu);
                }
                loss_data += cp * lp;
                double dz = -cp * sig;
                lg[D] += dz;
                if (P->mode_tree) {
                    for (int k = 0; k < Ta; ++k) lg[k] += dz * (double)g_luts0[P->t_start + k][lf[k]];
                } else {
                    for (int k = 0; k < Ta; ++k) lg[(size_t)k * 64u + lf[k]] += dz;
                }
            } else {
                if (z > 0.0) neg_err++;
                double u = z + m;
                double ln, sig;
                if (u > 0.0) {
                    double eu = exp(-u);
                    ln = u + log1p(eu);
                    sig = 1.0 / (1.0 + eu);
                } else {
                    double eu = exp(u);
                    ln = log1p(eu);
                    sig = eu / (1.0 + eu);
                }
                loss_data += cn * ln;
                double dz = cn * sig;
                lg[D] += dz;
                if (P->mode_tree) {
                    for (int k = 0; k < Ta; ++k) lg[k] += dz * (double)g_luts0[P->t_start + k][lf[k]];
                } else {
                    for (int k = 0; k < Ta; ++k) lg[(size_t)k * 64u + lf[k]] += dz;
                }
            }
        }
    }

    memset(grad, 0, (size_t)(D + 1) * sizeof(double));
    for (int tid = 0; tid < nthreads; ++tid) {
        const double *lg = tgrad + (size_t)tid * (size_t)(D + 1);
        for (int j = 0; j <= D; ++j) grad[j] += lg[j];
    }
    free(tgrad);

    double reg = 0.0;
    for (int j = 0; j < D; ++j) {
        reg += 0.5 * P->lambda * x[j] * x[j];
        grad[j] += P->lambda * x[j];
    }
    /* Bias x[D] is unregularized (absorbed into thr_final = thr_ref - bias). */
    if (out_pos_err) *out_pos_err = (double)pos_err / (double)MAX(1, P->n_pos);
    if (out_neg_err) *out_neg_err = (double)neg_err / (double)MAX(1, P->n_neg);
    return loss_data + reg;
}

static double dot_d(const double *a, const double *b, int n) {
    double s = 0.0;
    for (int i = 0; i < n; ++i) s += a[i] * b[i];
    return s;
}

static void solve_lbfgs(const OptProb *P, double *x, int max_iters, double clamp_abs) {
    int D = P->mode_tree ? P->n_act : (P->n_act * 64);
    int Np = D + 1;
    const int M = 10;
    double *g      = (double *)malloc((size_t)Np * sizeof(double));
    double *g_new  = (double *)malloc((size_t)Np * sizeof(double));
    double *x_try  = (double *)malloc((size_t)Np * sizeof(double));
    double *dir    = (double *)malloc((size_t)Np * sizeof(double));
    double *q      = (double *)malloc((size_t)Np * sizeof(double));
    double *S      = (double *)calloc((size_t)M * (size_t)Np, sizeof(double));
    double *Y      = (double *)calloc((size_t)M * (size_t)Np, sizeof(double));
    double rho[10], alpha[10];

    double perr = 0.0, nerr = 0.0;
    double f = eval_loss_grad(P, x, g, &perr, &nerr);
    printf("    [lbfgs] iter  0: loss=%.6f  pos_err=%.4f  neg_fp=%.4f  b=%+.3f  |g|=%.4e\n",
           f, perr, nerr, x[D], sqrt(dot_d(g, g, Np)));

    int hist = 0, head = 0;
    for (int it = 1; it <= max_iters; ++it) {
        memcpy(q, g, (size_t)Np * sizeof(double));
        for (int k = hist - 1; k >= 0; --k) {
            int idx = (head - 1 - (hist - 1 - k) + M * 4) % M;
            alpha[k] = rho[idx] * dot_d(S + (size_t)idx * (size_t)Np, q, Np);
            const double *yk = Y + (size_t)idx * (size_t)Np;
            for (int j = 0; j < Np; ++j) q[j] -= alpha[k] * yk[j];
        }
        double gamma = 1.0;
        if (hist > 0) {
            int last = (head - 1 + M) % M;
            double sy = dot_d(S + (size_t)last * (size_t)Np, Y + (size_t)last * (size_t)Np, Np);
            double yy = dot_d(Y + (size_t)last * (size_t)Np, Y + (size_t)last * (size_t)Np, Np);
            if (yy > 1e-20 && sy > 0.0) gamma = sy / yy;
        } else {
            double gnorm = sqrt(dot_d(g, g, Np));
            if (gnorm > 1.0) gamma = 1.0 / gnorm;
        }
        for (int j = 0; j < Np; ++j) dir[j] = -gamma * q[j];
        for (int k = 0; k < hist; ++k) {
            int idx = (head - hist + k + M * 4) % M;
            double beta = rho[idx] * dot_d(Y + (size_t)idx * (size_t)Np, dir, Np);
            const double *sk = S + (size_t)idx * (size_t)Np;
            for (int j = 0; j < Np; ++j) dir[j] += sk[j] * (alpha[k] - beta);
        }

        double dg = dot_d(dir, g, Np);
        if (dg >= 0.0) {
            for (int j = 0; j < Np; ++j) dir[j] = -g[j];
            dg = dot_d(dir, g, Np);
            hist = 0;
        }

        double step = 1.0, f_new = f;
        int accepted = 0;
        for (int ls = 0; ls < 18; ++ls) {
            for (int j = 0; j < D; ++j) {
                double v = x[j] + step * dir[j];
                if (P->mode_tree && v < -1.0) v = -1.0;
                if (clamp_abs > 0.0) {
                    if (v >  clamp_abs) v =  clamp_abs;
                    if (v < -clamp_abs) v = -clamp_abs;
                }
                x_try[j] = v;
            }
            x_try[D] = x[D] + step * dir[D]; /* unregularized bias */
            f_new = eval_loss_grad(P, x_try, g_new, &perr, &nerr);
            if (f_new <= f + 1e-4 * step * dg) { accepted = 1; break; }
            step *= 0.5;
        }
        if (!accepted) {
            printf("    [lbfgs] line search stalled at iter %d (loss=%.6f)\n", it, f);
            break;
        }

        double *sk = S + (size_t)head * (size_t)Np;
        double *yk = Y + (size_t)head * (size_t)Np;
        double sy = 0.0;
        for (int j = 0; j < Np; ++j) {
            sk[j] = x_try[j] - x[j];
            yk[j] = g_new[j] - g[j];
            sy += sk[j] * yk[j];
        }
        if (sy > 1e-16) {
            rho[head] = 1.0 / sy;
            head = (head + 1) % M;
            if (hist < M) hist++;
        }

        double rel_df = fabs(f - f_new) / MAX(1.0, fabs(f));
        memcpy(x, x_try, (size_t)Np * sizeof(double));
        memcpy(g, g_new, (size_t)Np * sizeof(double));
        f = f_new;

        if (it % 10 == 0 || it == max_iters || rel_df < 1e-6) {
            double max_x = 0.0;
            for (int j = 0; j < D; ++j) if (fabs(x[j]) > max_x) max_x = fabs(x[j]);
            printf("    [lbfgs] iter %2d: loss=%.6f  pos_err=%.4f  neg_fp=%.4f  b=%+.3f  |g|=%.3e  max|x|=%.3f\n",
                   it, f, perr, nerr, x[D], sqrt(dot_d(g, g, Np)), max_x);
        }
        if (rel_df < 1e-6) break;
    }

    free(g); free(g_new); free(x_try); free(dir); free(q); free(S); free(Y);
}

static void apply_params_to_cascade(int t_start, int mode_tree, const double *x) {
    int Ta = g_ntrees - t_start;
    for (int k = 0; k < Ta; ++k) {
        int t = t_start + k;
        if (mode_tree) {
            float mult = (float)(1.0 + x[k]);
            if (mult < 0.0f) mult = 0.0f;
            for (int lf = 0; lf < 64; ++lf) g_luts[t][lf] = g_luts0[t][lf] * mult;
        } else {
            for (int lf = 0; lf < 64; ++lf) g_luts[t][lf] = g_luts0[t][lf] + (float)x[(size_t)k * 64u + (size_t)lf];
        }
    }
}

/* Re-calibrate deep thresholds [t_start .. ntrees-2] safely on FINAL-PASSING positives only.
 * Also optionally adjusts thr_final to preserve target positive recall (avoiding recall truncation). */
static void recalibrate_deep_thrs(const SampleWin *pos, int np, int t_start,
                                  double soft_q, float soft_margin, float target_tpr, float *io_thr_final)
{
    if (np < 100) return;
    float *q_all = (float *)calloc((size_t)np, sizeof(float));
    /* First compute full-cascade scores of all positives */
    #pragma omp parallel for
    for (int i = 0; i < np; ++i) {
        int sc = pos[i].flip ? -pos[i].s : pos[i].s;
        float acc = 0.0f;
        for (int t = 0; t < g_ntrees; ++t)
            acc += g_luts[t][eval_leaf_raw(t, pos[i].r, pos[i].c, pos[i].s, sc, pos[i].c_idx, pos[i].iind)];
        q_all[i] = acc;
    }
    if (target_tpr > 0.0f && target_tpr < 1.0f) {
        float *sorted = (float *)malloc((size_t)np * sizeof(float));
        memcpy(sorted, q_all, (size_t)np * sizeof(float));
        qsort(sorted, (size_t)np, sizeof(float), cmp_float);
        int idx = (int)((1.0 - (double)target_tpr) * (double)(np - 1));
        if (idx < 0) idx = 0;
        if (idx >= np) idx = np - 1;
        *io_thr_final = sorted[idx];
        free(sorted);
    }
    float tf = *io_thr_final;
    g_thrs[g_ntrees - 1] = tf;

    if (soft_q < 0.0) { free(q_all); return; }

    /* Filter strictly to positives that pass final threshold tf */
    int *pass_idx = (int *)malloc((size_t)np * sizeof(int));
    int n_pass = 0;
    for (int i = 0; i < np; ++i)
        if (q_all[i] > tf) pass_idx[n_pass++] = i;
    free(q_all);
    if (n_pass < 100) { free(pass_idx); return; }

    float *q_acc = (float *)calloc((size_t)n_pass, sizeof(float));
    float *tmp   = (float *)malloc((size_t)n_pass * sizeof(float));
    for (int t = 0; t < g_ntrees - 1; ++t) {
        #pragma omp parallel for
        for (int k = 0; k < n_pass; ++k) {
            int i = pass_idx[k];
            int sc = pos[i].flip ? -pos[i].s : pos[i].s;
            int lf = eval_leaf_raw(t, pos[i].r, pos[i].c, pos[i].s, sc, pos[i].c_idx, pos[i].iind);
            q_acc[k] += g_luts[t][lf];
        }
        if (t >= t_start) {
            memcpy(tmp, q_acc, (size_t)n_pass * sizeof(float));
            qsort(tmp, (size_t)n_pass, sizeof(float), cmp_float);
            size_t qi = (size_t)(soft_q * (double)(n_pass - 1));
            g_thrs[t] = tmp[qi] - soft_margin;
        }
    }
    free(pass_idx); free(q_acc); free(tmp);
}

int main(int argc, char **argv) {
    const char *in_cas = NULL, *out_cas = NULL, *manifest_path = NULL;
    const char *mode_str = "leaf";
    int t_start = 18;
    int n_rounds = 4;
    int max_iters = 45;
    int max_pos = 80000;
    int max_neg_pool = 250000;
    int max_dim = 1024;
    int hflip = 1;
    int pos_jitter = 1;
    int contrast_aug = 1;
    double lambda = 1e-3;
    double fp_weight = 1.5;
    double margin = 0.5;
    double clamp_abs = 0.5;
    float mine_margin = 1.0f;
    double soft_q = 0.001;
    float soft_margin = 0.25f;
    float target_tpr_override = -1.0f;
    uint64_t seed = 42ULL;

    for (int i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "--in") && i+1 < argc) in_cas = argv[++i];
        else if (!strcmp(argv[i], "--out") && i+1 < argc) out_cas = argv[++i];
        else if (!strcmp(argv[i], "--manifest") && i+1 < argc) manifest_path = argv[++i];
        else if (!strcmp(argv[i], "--mode") && i+1 < argc) mode_str = argv[++i];
        else if (!strcmp(argv[i], "--t-start") && i+1 < argc) t_start = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--rounds") && i+1 < argc) n_rounds = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--iters") && i+1 < argc) max_iters = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--max-pos") && i+1 < argc) max_pos = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--max-neg") && i+1 < argc) max_neg_pool = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--max-dim") && i+1 < argc) max_dim = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--hflip") && i+1 < argc) hflip = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--pos-jitter") && i+1 < argc) pos_jitter = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--lambda") && i+1 < argc) lambda = atof(argv[++i]);
        else if (!strcmp(argv[i], "--fp-weight") && i+1 < argc) fp_weight = atof(argv[++i]);
        else if (!strcmp(argv[i], "--margin") && i+1 < argc) margin = atof(argv[++i]);
        else if (!strcmp(argv[i], "--clamp") && i+1 < argc) clamp_abs = atof(argv[++i]);
        else if (!strcmp(argv[i], "--mine-margin") && i+1 < argc) mine_margin = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--soft-cal") && i+2 < argc) {
            soft_q = atof(argv[++i]); soft_margin = (float)atof(argv[++i]);
        }
        else if (!strcmp(argv[i], "--target-tpr") && i+1 < argc) target_tpr_override = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--contrast-aug") && i+1 < argc) contrast_aug = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--seed") && i+1 < argc) seed = (uint64_t)strtoull(argv[++i], NULL, 10);
    }
    if (!in_cas || !out_cas || !manifest_path) {
        fprintf(stderr, "Usage: %s --in in.bin --out out.bin --manifest data.manifest [options]\n", argv[0]);
        return 1;
    }

    int mode_tree = !strcmp(mode_str, "tree");
    double t_all = now_sec();
    if (!load_cascade(in_cas)) return 1;
    if (t_start < 4) t_start = 4;
    if (t_start >= g_ntrees) { fprintf(stderr, "Invalid t_start=%d for ntrees=%d\n", t_start, g_ntrees); return 1; }
    if (!load_manifest(manifest_path, max_dim, 18)) return 1;
    printf("Loaded cascade %s (ntrees=%d, thr_final=%.3f) and %d images (%d objs) in %.2f s\n",
           in_cas, g_ntrees, g_thrs0[g_ntrees - 1], g_nimgs, g_nobjs, now_sec() - t_all);
    printf("Config: mode=%s t_start=%d rounds=%d iters=%d lambda=%.4g fp_w=%.2f margin=%.2f clamp=%.2f mine_m=%.2f c_aug=%d\n",
           mode_str, t_start, n_rounds, max_iters, lambda, fp_weight, margin, clamp_abs, mine_margin, contrast_aug);

    uint64_t rng = seed * 0x9e3779b97f4a7c15ULL + 1ULL;

    /* Collect clean positives passing frozen prefix [0 .. t_start-1] */
    SampleWin *pos = (SampleWin *)malloc((size_t)max_pos * sizeof(SampleWin));
    int np = 0;
    for (int i = 0; i < g_nobjs && np < max_pos; ++i) {
        GtObj o = g_objs[i];
        if (o.s <= 0) continue;
        int nf = hflip ? 2 : 1;
        for (int fl = 0; fl < nf && np < max_pos; ++fl) {
            float sc;
            if (classify_prefix(&sc, o.r, o.c, o.s, fl, 0, o.iind, t_start) == 1)
                pos[np++] = (SampleWin){ o.r, o.c, o.s, o.iind, sc, (int8_t)fl, 0 };
            if (contrast_aug && np < max_pos) {
                uint8_t ci = (uint8_t)(1 + ((i * 3 + fl) & 3));
                if (classify_prefix(&sc, o.r, o.c, o.s, fl, ci, o.iind, t_start) == 1)
                    pos[np++] = (SampleWin){ o.r, o.c, o.s, o.iind, sc, (int8_t)fl, ci };
            }
            for (int j = 0; j < pos_jitter && np < max_pos; ++j) {
                float jr = (((float)(xorshift32(&rng) & 1023u) / 1023.0f) - 0.5f) * 0.08f * (float)o.s;
                float jc = (((float)(xorshift32(&rng) & 1023u) / 1023.0f) - 0.5f) * 0.08f * (float)o.s;
                float js = 1.0f + (((float)(xorshift32(&rng) & 1023u) / 1023.0f) - 0.5f) * 0.08f;
                int rr = o.r + (int)llroundf(jr), cc = o.c + (int)llroundf(jc), ss = (int)llroundf((float)o.s * js);
                if (ss < 18) continue;
                uint8_t ci = 0;
                if (contrast_aug) {
                    uint32_t rv = xorshift32(&rng);
                    ci = (rv & 1u) ? 0 : (uint8_t)(1 + ((rv >> 1) & 3u));
                }
                if (classify_prefix(&sc, rr, cc, ss, fl, ci, o.iind, t_start) == 1)
                    pos[np++] = (SampleWin){ rr, cc, ss, o.iind, sc, (int8_t)fl, ci };
            }
        }
    }
    /* Measure original full-cascade TPR on collected positives so refitting never truncates recall */
    int orig_pass = 0;
    #pragma omp parallel for reduction(+:orig_pass)
    for (int i = 0; i < np; ++i) {
        int sc = pos[i].flip ? -pos[i].s : pos[i].s;
        float acc = 0.0f;
        for (int t = 0; t < g_ntrees; ++t)
            acc += g_luts0[t][eval_leaf_raw(t, pos[i].r, pos[i].c, pos[i].s, sc, pos[i].c_idx, pos[i].iind)];
        if (acc > g_thrs0[g_ntrees - 1]) orig_pass++;
    }
    float orig_tpr = (float)orig_pass / (float)MAX(1, np);
    /* Aim slightly above orig_tpr (keep +1% margin toward high-recall tail) */
    float target_tpr = (target_tpr_override > 0.0f) ? target_tpr_override : MIN(0.995f, orig_tpr + 0.015f);
    printf("* collected %d positives passing prefix [0..%d) (orig full-cascade TPR=%.4f -> target=%.4f)\n",
           np, t_start, orig_tpr, target_tpr);

    /* Persistent working set of unique hard negatives across rounds */
    SampleWin *neg_pool = (SampleWin *)malloc((size_t)max_neg_pool * sizeof(SampleWin));
    int nn_pool = 0;
    KeySet seen_negs;
    keyset_init(&seen_negs, 1u << 21); /* 2M slots */

    int Ta = g_ntrees - t_start;
    int D = mode_tree ? Ta : (Ta * 64);
    double *x = (double *)calloc((size_t)(D + 1), sizeof(double));
    const float thr_ref = g_thrs0[g_ntrees - 1]; /* fixed reference zero for base_z */
    float thr_final = thr_ref;
    int nthreads = omp_get_max_threads();

    for (int rd = 1; rd <= n_rounds; ++rd) {
        double tr = now_sec();
        float final_mine_thr = thr_final - mine_margin;

        /* 1. Full-dataset hard-negative scan with current refitted cascade */
        SampleWin **t_negs = (SampleWin **)calloc((size_t)nthreads, sizeof(SampleWin *));
        int *tn_cnt = (int *)calloc((size_t)nthreads, sizeof(int));
        int *tn_cap = (int *)calloc((size_t)nthreads, sizeof(int));
        uint64_t bseed = xorshift32(&rng);
        int64_t total_fp_strict = 0, total_fp_margin = 0;

        #pragma omp parallel reduction(+:total_fp_strict,total_fp_margin)
        {
            int tid = omp_get_thread_num();
            uint64_t trng = (bseed + (uint64_t)rd * 31ULL) * 0x9e3779b97f4a7c15ULL ^ ((uint64_t)(tid + 1) * 0xbf58476d1ce4e5b9ULL);
            tn_cap[tid] = 4096;
            t_negs[tid] = (SampleWin *)malloc((size_t)tn_cap[tid] * sizeof(SampleWin));
            RawDet *dets = (RawDet *)malloc(4096 * sizeof(RawDet));

            #pragma omp for schedule(dynamic, 16)
            for (int i = 0; i < g_nimgs; ++i) {
                uint8_t c_idx = 0;
                if (contrast_aug) {
                    uint32_t h = (uint32_t)(i + rd * 7);
                    c_idx = (h & 1u) ? 0 : (uint8_t)(1 + ((h >> 1) & 3u));
                }
                int nd = fast_scan_image(i, c_idx, 1.1f, 0.1f, 24.0f, 1000.0f, final_mine_thr, dets, 4096, &trng);
                for (int j = 0; j < nd; ++j) {
                    int near_face = 0;
                    for (int k = g_imgs[i].obj_start; k < g_imgs[i].obj_end; ++k) {
                        int osz = g_objs[k].s < 0 ? -g_objs[k].s : g_objs[k].s;
                        if (get_overlap((float)dets[j].r, (float)dets[j].c, (float)dets[j].s,
                                        (float)g_objs[k].r, (float)g_objs[k].c, (float)osz) > 0.30f) {
                            near_face = 1; break;
                        }
                    }
                    if (!near_face) {
                        total_fp_margin++;
                        if (dets[j].o > thr_final) total_fp_strict++;
                        if (tn_cnt[tid] >= tn_cap[tid]) {
                            tn_cap[tid] *= 2;
                            t_negs[tid] = (SampleWin *)realloc(t_negs[tid], (size_t)tn_cap[tid] * sizeof(SampleWin));
                        }
                        t_negs[tid][tn_cnt[tid]++] = (SampleWin){ dets[j].r, dets[j].c, dets[j].s, i, dets[j].o, 0, c_idx };
                    }
                }
            }
            free(dets);
        }

        /* Gather newly mined unique hard negatives */
        int n_new_raw = 0;
        for (int tid = 0; tid < nthreads; ++tid) n_new_raw += tn_cnt[tid];
        SampleWin *new_negs = (SampleWin *)malloc((size_t)MAX(1, n_new_raw) * sizeof(SampleWin));
        int n_new = 0;
        for (int tid = 0; tid < nthreads; ++tid) {
            for (int u = 0; u < tn_cnt[tid]; ++u) {
                SampleWin sw = t_negs[tid][u];
                uint64_t k = pack_win_key(sw.iind, sw.r, sw.c, sw.s) ^ ((uint64_t)sw.c_idx * 0x9e3779b97f4a7c15ULL);
                if (!k) k = 1ULL;
                if (keyset_insert(&seen_negs, k)) new_negs[n_new++] = sw;
            }
            free(t_negs[tid]);
        }
        free(t_negs); free(tn_cnt); free(tn_cap);

        /* Sort newly mined negatives by descending score (hardest FPs first) */
        if (n_new > 1) qsort(new_negs, (size_t)n_new, sizeof(SampleWin), cmp_sample_desc);

        /* Merge into persistent working set; if full, evict easiest existing negatives */
        if (nn_pool + n_new <= max_neg_pool) {
            memcpy(neg_pool + nn_pool, new_negs, (size_t)n_new * sizeof(SampleWin));
            nn_pool += n_new;
        } else {
            /* Re-score existing pool with current cascade & keep top-scoring union */
            #pragma omp parallel for
            for (int i = 0; i < nn_pool; ++i) {
                float acc = 0.0f;
                for (int t = 0; t < g_ntrees; ++t)
                    acc += g_luts[t][eval_leaf_raw(t, neg_pool[i].r, neg_pool[i].c, neg_pool[i].s, neg_pool[i].s, neg_pool[i].c_idx, neg_pool[i].iind)];
                neg_pool[i].o = acc;
            }
            qsort(neg_pool, (size_t)nn_pool, sizeof(SampleWin), cmp_sample_desc);
            int take_new = MIN(n_new, max_neg_pool / 2);
            int keep_old = MIN(nn_pool, max_neg_pool - take_new);
            memcpy(neg_pool + keep_old, new_negs, (size_t)take_new * sizeof(SampleWin));
            nn_pool = keep_old + take_new;
        }
        free(new_negs);

        printf("=== Round %d/%d (scan %.2f s): strict_FP=%lld  margin_FP=%lld  new_unique=%d  pool=%d ===\n",
               rd, n_rounds, now_sec() - tr, (long long)total_fp_strict, (long long)total_fp_margin, n_new, nn_pool);
        if (nn_pool < 100) { printf("Too few hard negatives, stopping.\n"); break; }

        /* 2. Build compact leaf matrix for [pos + neg_pool] */
        double tb = now_sec();
        int N = np + nn_pool;
        OptProb P;
        P.n_samples = N; P.n_pos = np; P.n_neg = nn_pool;
        P.t_start = t_start; P.n_act = Ta; P.mode_tree = mode_tree;
        P.lambda = lambda; P.fp_weight = fp_weight; P.margin = margin;
        P.base_z = (float *)malloc((size_t)N * sizeof(float));
        P.label  = (int8_t *)malloc((size_t)N * sizeof(int8_t));
        P.leaves = (uint8_t *)malloc((size_t)N * (size_t)Ta);

        #pragma omp parallel for schedule(static)
        for (int i = 0; i < N; ++i) {
            SampleWin sw = (i < np) ? pos[i] : neg_pool[i - np];
            int sc = sw.flip ? -sw.s : sw.s;
            float z0 = -thr_ref;
            for (int t = 0; t < t_start; ++t)
                z0 += g_luts0[t][eval_leaf_raw(t, sw.r, sw.c, sw.s, sc, sw.c_idx, sw.iind)];
            uint8_t *dst_lf = P.leaves + (size_t)i * (size_t)Ta;
            for (int k = 0; k < Ta; ++k) {
                int lf = eval_leaf_raw(t_start + k, sw.r, sw.c, sw.s, sc, sw.c_idx, sw.iind);
                dst_lf[k] = (uint8_t)lf;
                z0 += g_luts0[t_start + k][lf];
            }
            P.base_z[i] = z0;
            P.label[i]  = (i < np) ? +1 : -1;
        }
        printf("  built leaf matrix (%d x %d = %.1f MB) in %.2f s\n",
               N, Ta, (double)((size_t)N * (size_t)Ta) / (1024.0 * 1024.0), now_sec() - tb);

        /* 3. Solve L2-regularized Logistic Loss via L-BFGS (warm-started from previous round!) */
        double ts = now_sec();
        solve_lbfgs(&P, x, max_iters, clamp_abs);
        printf("  solved L-BFGS in %.2f s\n", now_sec() - ts);

        free(P.base_z); free(P.label); free(P.leaves);

        /* 4. Apply refitted parameters & safely recalibrate deep soft thresholds on passing positives */
        apply_params_to_cascade(t_start, mode_tree, x);
        recalibrate_deep_thrs(pos, np, t_start, soft_q, soft_margin, target_tpr, &thr_final);
        printf("  updated thr_final=%.3f (soft_q=%.4f, margin=%.2f)\n", thr_final, soft_q, soft_margin);
        save_cascade(out_cas);
    }

    printf("DONE: refitted cascade saved to %s in %.2f s total\n", out_cas, now_sec() - t_all);
    free(x); free(pos); free(neg_pool); free(seen_negs.keys);
    for (int i = 0; i < g_nimgs; ++i) free(g_imgs[i].pix);
    free(g_imgs); free(g_objs);
    return 0;
}

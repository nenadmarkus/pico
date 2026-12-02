/*
 * exp/recalib_collect.c — Fast OpenMP collector of cascade leaf trajectories
 * and stage reach statistics on caltech_train_5592 (strictly disjoint from
 * caltech_val_500, caltech_test_1000, and FDDB).
 *
 * Output binary format (/tmp/caltech_calib/samples.bin):
 *   Header: uint32_t magic (0x50494331), ntrees (468), nsamples, reserved
 *   uint64_t reach_count[468]  (exact count of scanned windows reaching tree t)
 *   Sample[nsamples]:
 *     uint8_t  leaves[468]     (leaf index 0..63 per tree; valid for all 468 trees)
 *     uint8_t  label           (1 = TP iou>=0.50, 0 = Hard Neg iou<0.15)
 *     uint8_t  passed_orig     (1 = passed all 468 trees of original cascade)
 *     int16_t  fail_tree       (-1 if passed_orig, else first tree where q <= thr)
 *     float    iou             (best GT IoU)
 *     float    orig_q          (full 468-tree score - final_thr, even if failed earlier)
 */

#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <jpeglib.h>
#include <omp.h>

#define NTREES 468
#define MAX(a,b) ((a)>(b)?(a):(b))
#define MIN(a,b) ((a)<(b)?(a):(b))

typedef struct { float r, c, s; } GtBox;
typedef struct { char name[64]; GtBox *boxes; int nboxes, cap; } ImageGt;

typedef struct {
    uint8_t  leaves[NTREES];
    uint8_t  label;
    uint8_t  passed_orig;
    int16_t  fail_tree;
    float    iou;
    float    orig_q;
} Sample;

static double now_sec(void) {
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static int cmp_gt_name(const void *a, const void *b) {
    return strcmp(((const ImageGt *)a)->name, ((const ImageGt *)b)->name);
}

static float box_iou(float r1, float c1, float s1, float r2, float c2, float s2) {
    float rmin = fmaxf(r1 - 0.5f * s1, r2 - 0.5f * s2);
    float rmax = fminf(r1 + 0.5f * s1, r2 + 0.5f * s2);
    float cmin = fmaxf(c1 - 0.5f * s1, c2 - 0.5f * s2);
    float cmax = fminf(c1 + 0.5f * s1, c2 + 0.5f * s2);
    float ir = rmax - rmin, ic = cmax - cmin;
    if (ir <= 0.0f || ic <= 0.0f) return 0.0f;
    float inter = ir * ic;
    float uni = s1 * s1 + s2 * s2 - inter;
    return uni > 0.0f ? inter / uni : 0.0f;
}

static ImageGt *load_caltech_gt(const char *path, int *out_n) {
    FILE *f = fopen(path, "r");
    if (!f) return NULL;
    int cap = 8192, n = 0, hcap = 16384;
    ImageGt *arr = (ImageGt *)calloc((size_t)cap, sizeof(ImageGt));
    int *htab = (int *)malloc((size_t)hcap * sizeof(int));
    for (int i = 0; i < hcap; ++i) htab[i] = -1;
    char line[512];
    while (fgets(line, sizeof(line), f)) {
        char imgname[64];
        double lx, ly, rx, ry, nx, ny, mx, my;
        if (sscanf(line, "%63s %lf %lf %lf %lf %lf %lf %lf %lf",
                   imgname, &lx, &ly, &rx, &ry, &nx, &ny, &mx, &my) != 9) continue;
        uint32_t h = 2166136261u;
        for (const char *p = imgname; *p; ++p) { h ^= (uint8_t)*p; h *= 16777619u; }
        int slot = (int)(h & (uint32_t)(hcap - 1)), idx = -1;
        while (htab[slot] != -1) {
            if (strcmp(arr[htab[slot]].name, imgname) == 0) { idx = htab[slot]; break; }
            slot = (slot + 1) & (hcap - 1);
        }
        if (idx == -1) {
            if (n >= cap) { cap *= 2; arr = (ImageGt *)realloc(arr, (size_t)cap * sizeof(ImageGt)); }
            idx = n++;
            memset(&arr[idx], 0, sizeof(ImageGt));
            snprintf(arr[idx].name, sizeof(arr[idx].name), "%s", imgname);
            htab[slot] = idx;
        }
        double eyedist = hypot(lx - rx, ly - ry);
        float r = (float)(0.5 * (ly + ry) + 0.25 * eyedist);
        float c = (float)(0.5 * (lx + rx));
        float s = (float)(3.0 * eyedist);
        ImageGt *g = &arr[idx];
        if (g->nboxes >= g->cap) {
            g->cap = g->cap ? g->cap * 2 : 4;
            g->boxes = (GtBox *)realloc(g->boxes, (size_t)g->cap * sizeof(GtBox));
        }
        g->boxes[g->nboxes++] = (GtBox){ r, c, s };
    }
    free(htab); fclose(f);
    qsort(arr, (size_t)n, sizeof(ImageGt), cmp_gt_name);
    *out_n = n;
    return arr;
}

static int decode_jpeg_gray(const char *path, uint8_t **out_pix, int *out_h, int *out_w) {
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
    *out_pix = pix; *out_h = h; *out_w = w;
    return 1;
}

static inline int32_t div256_floor(int32_t x) { return x >> 8; }

static inline int eval_tree6(const uint8_t *b, const int32_t *off) {
    int idx = 1;
    for (int lv = 0; lv < 6; ++lv)
        idx = (idx << 1) + (b[off[2*idx]] <= b[off[2*idx + 1]]);
    return idx - 64;
}

int main(int argc, char **argv) {
    const char *casc_path  = argc > 1 ? argv[1] : "bench/cascades/facefinder";
    const char *split_path = argc > 2 ? argv[2] : "bench/splits/caltech_train_5592.txt";
    const char *gt_path    = argc > 3 ? argv[3] : "datasets/caltechfaces/WebFaces_GroundThruth.txt";
    const char *img_dir    = argc > 4 ? argv[4] : "datasets/caltechfaces";
    const char *out_path   = argc > 5 ? argv[5] : "/tmp/caltech_calib/samples.bin";

    double t0 = now_sec();
    FILE *cf = fopen(casc_path, "rb");
    if (!cf) { perror("cascade"); return 1; }
    fseek(cf, 0, SEEK_END); long csz = ftell(cf); rewind(cf);
    uint8_t *cascade = (uint8_t *)malloc((size_t)csz);
    if (fread(cascade, 1, (size_t)csz, cf) != (size_t)csz) return 1;
    fclose(cf);

    int tdepth = ((int *)cascade)[2], ntrees = ((int *)cascade)[3];
    if (tdepth != 6 || ntrees != NTREES) { fprintf(stderr, "Unexpected cascade\n"); return 1; }
    const int8_t *ctrees = (const int8_t *)(cascade + 16);

    float thrs[NTREES];
    const float *luts[NTREES];
    for (int t = 0; t < NTREES; ++t) {
        luts[t] = (const float *)(ctrees + t * 512 + 252);
        thrs[t] = *(const float *)(ctrees + t * 512 + 508);
    }

    int ngts = 0;
    ImageGt *gts = load_caltech_gt(gt_path, &ngts);
    if (!gts) { fprintf(stderr, "Failed GT load\n"); return 1; }

    /* Load split names */
    FILE *sf = fopen(split_path, "r");
    if (!sf) { perror("split"); return 1; }
    char **names = NULL; int nimgs = 0, ncap = 8192;
    names = (char **)malloc((size_t)ncap * sizeof(char *));
    char line[256];
    while (fgets(line, sizeof(line), sf)) {
        size_t l = strlen(line);
        while (l > 0 && (line[l-1] == '\n' || line[l-1] == '\r')) line[--l] = '\0';
        if (l == 0) continue;
        if (nimgs >= ncap) { ncap *= 2; names = (char **)realloc(names, (size_t)ncap * sizeof(char *)); }
        names[nimgs++] = strdup(line);
    }
    fclose(sf);

    /* Per-thread sample buffers + reach counts */
    int nthreads = omp_get_max_threads();
    Sample **t_buf = (Sample **)calloc((size_t)nthreads, sizeof(Sample *));
    size_t *t_cnt = (size_t *)calloc((size_t)nthreads, sizeof(size_t));
    size_t *t_cap = (size_t *)calloc((size_t)nthreads, sizeof(size_t));
    uint64_t *t_reach = (uint64_t *)calloc((size_t)nthreads * NTREES, sizeof(uint64_t));

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        t_cap[tid] = 16384;
        t_buf[tid] = (Sample *)malloc(t_cap[tid] * sizeof(Sample));
        int32_t *all_offs = (int32_t *)malloc((size_t)NTREES * 128 * sizeof(int32_t));
        uint8_t ready[NTREES];
        uint64_t rng = 0x9e3779b97f4a7c15ULL ^ (uint64_t)(tid + 1) * 0xbf58476d1ce4e5b9ULL;

        #pragma omp for schedule(dynamic, 16)
        for (int idx = 0; idx < nimgs; ++idx) {
            char path[512];
            snprintf(path, sizeof(path), "%s/%s", img_dir, names[idx]);
            uint8_t *pix = NULL; int h = 0, w = 0;
            if (!decode_jpeg_gray(path, &pix, &h, &w)) continue;

            ImageGt key;
            snprintf(key.name, sizeof(key.name), "%s", names[idx]);
            const ImageGt *gt = (const ImageGt *)bsearch(&key, gts, (size_t)ngts, sizeof(ImageGt), cmp_gt_name);

            float maxsize = (float)(h < w ? h : w);
            float s = 24.0f;
            while (s <= maxsize) {
                int is = (int)s;
                memset(ready, 0, sizeof(ready));
                /* Always precompute trees 0..3 */
                for (int t = 0; t < 4; ++t) {
                    int32_t *off = all_offs + t * 128;
                    const int8_t *pt = ctrees + t * 512;
                    for (int n = 1; n < 64; ++n) {
                        const int8_t *tc = pt + 4 * (n - 1);
                        off[2*n+0] = div256_floor((int32_t)tc[0] * is) * w + div256_floor((int32_t)tc[1] * is);
                        off[2*n+1] = div256_floor((int32_t)tc[2] * is) * w + div256_floor((int32_t)tc[3] * is);
                    }
                    ready[t] = 1;
                }

                float dr = MAX(0.1f * s, 1.0f), dc = dr;
                for (float r = s * 0.5f + 1.0f; r <= h - s * 0.5f - 1.0f; r += dr) {
                    int ir = (int)r;
                    const uint8_t *rowp = pix + (size_t)ir * (size_t)w;
                    for (float c = s * 0.5f + 1.0f; c <= w - s * 0.5f - 1.0f; c += dc) {
                        int ic = (int)c;
                        const uint8_t *b = rowp + ic;
                        float q = 0.0f;
                        int fail_t = -1;
                        uint8_t leaves[NTREES];

                        for (int t = 0; t < NTREES; ++t) {
                            t_reach[(size_t)tid * NTREES + t]++;
                            if (!ready[t]) {
                                int32_t *off = all_offs + t * 128;
                                const int8_t *pt = ctrees + t * 512;
                                for (int n = 1; n < 64; ++n) {
                                    const int8_t *tc = pt + 4 * (n - 1);
                                    off[2*n+0] = div256_floor((int32_t)tc[0] * is) * w + div256_floor((int32_t)tc[1] * is);
                                    off[2*n+1] = div256_floor((int32_t)tc[2] * is) * w + div256_floor((int32_t)tc[3] * is);
                                }
                                ready[t] = 1;
                            }
                            int lf = eval_tree6(b, all_offs + t * 128);
                            leaves[t] = (uint8_t)lf;
                            q += luts[t][lf];
                            if (q <= thrs[t]) { fail_t = t; break; }
                        }

                        /* Decide whether to record this window (and finish evaluating remaining leaves) */
                        int want = 0;
                        float best_iou = 0.0f;
                        if (fail_t == -1 || fail_t >= 17) {
                            if (gt) {
                                for (int gi = 0; gi < gt->nboxes; ++gi) {
                                    float v = box_iou(r, c, s, gt->boxes[gi].r, gt->boxes[gi].c, gt->boxes[gi].s);
                                    if (v > best_iou) best_iou = v;
                                }
                            }
                            if (best_iou >= 0.50f) {
                                /* All passing TPs + all near-miss TPs surviving to tree >= 17 */
                                want = 1;
                            } else if (best_iou < 0.15f) {
                                if (fail_t == -1) {
                                    want = 1; /* ALL surviving hard FPs */
                                } else if (fail_t >= 47) {
                                    /* ~1/32 of very hard late-stage negatives */
                                    rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17;
                                    if ((rng & 31ULL) == 0) want = 1;
                                } else {
                                    /* ~1/128 of mid-stage negatives (fail_t 17..46) */
                                    rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17;
                                    if ((rng & 127ULL) == 0) want = 1;
                                }
                            }
                        } else if (fail_t >= 4) {
                            /* Small subsample of early-stage negatives (trees 4..16) for early-stage ordering/stats */
                            rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17;
                            if ((rng & 511ULL) == 0) {
                                if (gt) {
                                    for (int gi = 0; gi < gt->nboxes; ++gi) {
                                        float v = box_iou(r, c, s, gt->boxes[gi].r, gt->boxes[gi].c, gt->boxes[gi].s);
                                        if (v > best_iou) best_iou = v;
                                    }
                                }
                                if (best_iou < 0.15f) want = 1;
                            }
                        }

                        if (want) {
                            /* Finish evaluating remaining trees so all 468 leaves & full orig_q are populated */
                            if (fail_t != -1) {
                                for (int t = fail_t + 1; t < NTREES; ++t) {
                                    if (!ready[t]) {
                                        int32_t *off = all_offs + t * 128;
                                        const int8_t *pt = ctrees + t * 512;
                                        for (int n = 1; n < 64; ++n) {
                                            const int8_t *tc = pt + 4 * (n - 1);
                                            off[2*n+0] = div256_floor((int32_t)tc[0] * is) * w + div256_floor((int32_t)tc[1] * is);
                                            off[2*n+1] = div256_floor((int32_t)tc[2] * is) * w + div256_floor((int32_t)tc[3] * is);
                                        }
                                        ready[t] = 1;
                                    }
                                    int lf = eval_tree6(b, all_offs + t * 128);
                                    leaves[t] = (uint8_t)lf;
                                    q += luts[t][lf];
                                }
                            }
                            if (t_cnt[tid] >= t_cap[tid]) {
                                t_cap[tid] *= 2;
                                t_buf[tid] = (Sample *)realloc(t_buf[tid], t_cap[tid] * sizeof(Sample));
                            }
                            Sample *sp = &t_buf[tid][t_cnt[tid]++];
                            memcpy(sp->leaves, leaves, NTREES);
                            sp->label = (uint8_t)(best_iou >= 0.50f ? 1 : 0);
                            sp->passed_orig = (uint8_t)(fail_t == -1 ? 1 : 0);
                            sp->fail_tree = (int16_t)fail_t;
                            sp->iou = best_iou;
                            sp->orig_q = q - thrs[NTREES - 1];
                        }
                    }
                }
                s *= 1.1f;
            }
            free(pix);
        }
        free(all_offs);
    }

    uint64_t reach_total[NTREES] = {0};
    size_t total_samples = 0;
    size_t tp_pass = 0, tp_near = 0, fp_pass = 0, neg_late = 0, neg_early = 0;
    for (int tid = 0; tid < nthreads; ++tid) {
        total_samples += t_cnt[tid];
        for (int t = 0; t < NTREES; ++t) reach_total[t] += t_reach[(size_t)tid * NTREES + t];
        for (size_t i = 0; i < t_cnt[tid]; ++i) {
            const Sample *sp = &t_buf[tid][i];
            if (sp->label == 1) { if (sp->passed_orig) tp_pass++; else tp_near++; }
            else { if (sp->passed_orig) fp_pass++; else if (sp->fail_tree >= 17) neg_late++; else neg_early++; }
        }
    }

    FILE *of = fopen(out_path, "wb");
    if (!of) { perror("out"); return 1; }
    uint32_t hdr[4] = { 0x50494331u, NTREES, (uint32_t)total_samples, 0 };
    fwrite(hdr, 4, 4, of);
    fwrite(reach_total, sizeof(uint64_t), NTREES, of);
    for (int tid = 0; tid < nthreads; ++tid)
        if (t_cnt[tid] > 0) fwrite(t_buf[tid], sizeof(Sample), t_cnt[tid], of);
    fclose(of);

    double elapsed = now_sec() - t0;
    uint64_t total_tree_evals = 0;
    for (int t = 0; t < NTREES; ++t) total_tree_evals += reach_total[t];
    printf("Collected %zu samples in %.2f s -> %s (%.1f MB)\n",
           total_samples, elapsed, out_path, (double)(total_samples * sizeof(Sample)) / (1024.0 * 1024.0));
    printf("  TP pass=%zu  TP near-miss(t>=17)=%zu\n", tp_pass, tp_near);
    printf("  FP pass=%zu  Hard-Neg(t>=17)=%zu  Early-Neg(t=4..16)=%zu\n", fp_pass, neg_late, neg_early);
    printf("  Total windows scanned (tree 0): %llu | Total tree evals: %llu (avg %.2f trees/win)\n",
           (unsigned long long)reach_total[0], (unsigned long long)total_tree_evals,
           (double)total_tree_evals / (double)reach_total[0]);
    printf("  Stage reach profile:\n");
    int stage_starts[] = {0, 1, 2, 3, 4, 6, 9, 13, 18, 28, 48, 68, 88, 108, 128, 148, 178, 208, 238, 268, 308, 348, 388, 428};
    int stage_sizes[]  = {1, 1, 1, 1, 2, 3, 4,  5, 10, 20, 20, 20, 20,  20,  20,  30,  30,  30,  30,  40,  40,  40,  40,  40};
    for (int st = 0; st < 24; ++st) {
        int s0 = stage_starts[st], sz = stage_sizes[st];
        uint64_t st_evals = reach_total[s0] * (uint64_t)sz;
        printf("    S%02d (t=%3d..%3d, sz=%2d): reach=%10llu (%6.3f%%) | stage_evals=%5.2f%% of total\n",
               st, s0, s0 + sz - 1, sz, (unsigned long long)reach_total[s0],
               100.0 * (double)reach_total[s0] / (double)reach_total[0],
               100.0 * (double)st_evals / (double)total_tree_evals);
    }

    for (int tid = 0; tid < nthreads; ++tid) free(t_buf[tid]);
    free(t_buf); free(t_cnt); free(t_cap); free(t_reach);
    for (int i = 0; i < nimgs; ++i) free(names[i]);
    free(names); free(cascade);
    return 0;
}

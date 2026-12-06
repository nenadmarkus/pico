/*
 * exp/eval_wider_val.c — Official WIDER FACE val (Easy / Medium / Hard) AP evaluator
 * for pure pico cascades (+ optional tools/picoreg.h) and tools/picopipe.h (pico + picocnn.h).
 *
 * Implements the exact official WIDER FACE val ignore-mask matching protocol
 * (wider_eval.m / evaluation.py): IoU >= 0.50, unmatched valid GT = TP,
 * ignored GT (flag == 0 for subset) does not count as FP or TP, monotonic PR-AUC.
 */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <jpeglib.h>

#include "picornt.h"
#include "picoreg.h"
#include "picopipe.h"

typedef struct {
    float x1, y1, x2, y2;
    uint8_t flg[3]; /* 0=Easy, 1=Medium, 2=Hard */
} WiderGt;

typedef struct {
    char rel[160];
    WiderGt *gt;
    int ngt;
} WiderImg;

typedef struct {
    float x1, y1, x2, y2, score;
} PredBox;

typedef struct {
    float score;
    int32_t img_idx;
    int8_t status[3]; /* +1 = TP, -1 = FP, 0 = ignored */
} EvalEntry;

static double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static void *load_file(const char *p, size_t *sz) {
    FILE *f = fopen(p, "rb"); if (!f) { perror(p); return NULL; }
    fseek(f, 0, SEEK_END); long n = ftell(f); rewind(f);
    void *b = malloc((size_t)n);
    if (!b || fread(b, 1, (size_t)n, f) != (size_t)n) { free(b); fclose(f); return NULL; }
    fclose(f); *sz = (size_t)n; return b;
}

static int decode_jpeg_gray(const char *path, uint8_t **out_pix, int *oh, int *ow) {
    FILE *f = fopen(path, "rb"); if (!f) return 0;
    struct jpeg_decompress_struct cinfo; struct jpeg_error_mgr jerr;
    cinfo.err = jpeg_std_error(&jerr); jpeg_create_decompress(&cinfo); jpeg_stdio_src(&cinfo, f);
    if (jpeg_read_header(&cinfo, TRUE) != JPEG_HEADER_OK) { jpeg_destroy_decompress(&cinfo); fclose(f); return 0; }
    cinfo.out_color_space = JCS_GRAYSCALE; jpeg_start_decompress(&cinfo);
    int w = (int)cinfo.output_width, h = (int)cinfo.output_height;
    uint8_t *buf = (uint8_t *)malloc((size_t)w * (size_t)h);
    while ((int)cinfo.output_scanline < h) {
        JSAMPROW row = buf + (size_t)cinfo.output_scanline * (size_t)w;
        jpeg_read_scanlines(&cinfo, &row, 1);
    }
    jpeg_finish_decompress(&cinfo); jpeg_destroy_decompress(&cinfo); fclose(f);
    *out_pix = buf; *oh = h; *ow = w; return 1;
}

static float box_iou_xyxy(const PredBox *a, const WiderGt *b) {
    float ix1 = a->x1 > b->x1 ? a->x1 : b->x1;
    float iy1 = a->y1 > b->y1 ? a->y1 : b->y1;
    float ix2 = a->x2 < b->x2 ? a->x2 : b->x2;
    float iy2 = a->y2 < b->y2 ? a->y2 : b->y2;
    if (ix2 <= ix1 || iy2 <= iy1) return 0.0f;
    float inter = (ix2 - ix1) * (iy2 - iy1);
    float aa = (a->x2 - a->x1) * (a->y2 - a->y1);
    float ba = (b->x2 - b->x1) * (b->y2 - b->y1);
    float u = aa + ba - inter;
    return u > 0.0f ? inter / u : 0.0f;
}

static int cmp_pred_desc(const void *a, const void *b) {
    float sa = ((const PredBox *)a)->score, sb = ((const PredBox *)b)->score;
    return (sb > sa) - (sb < sa);
}

static int cmp_entry_desc(const void *a, const void *b) {
    float sa = ((const EvalEntry *)a)->score, sb = ((const EvalEntry *)b)->score;
    return (sb > sa) - (sb < sa);
}

static WiderImg *load_wider_gt(const char *gt_path, int *out_nimgs, int n_valid[3]) {
    FILE *f = fopen(gt_path, "r"); if (!f) { perror(gt_path); return NULL; }
    WiderImg *imgs = (WiderImg *)calloc(4096, sizeof(WiderImg));
    int ni = 0;
    n_valid[0] = n_valid[1] = n_valid[2] = 0;
    char rel[160];
    int nb = 0;
    while (fscanf(f, "%159s %d", rel, &nb) == 2) {
        snprintf(imgs[ni].rel, sizeof(imgs[ni].rel), "%s", rel);
        imgs[ni].ngt = nb;
        imgs[ni].gt = nb > 0 ? (WiderGt *)malloc((size_t)nb * sizeof(WiderGt)) : NULL;
        for (int k = 0; k < nb; ++k) {
            float x, y, w, h;
            int fe, fm, fh;
            if (fscanf(f, "%f %f %f %f %d %d %d", &x, &y, &w, &h, &fe, &fm, &fh) != 7) break;
            imgs[ni].gt[k].x1 = x;
            imgs[ni].gt[k].y1 = y;
            imgs[ni].gt[k].x2 = x + w;
            imgs[ni].gt[k].y2 = y + h;
            imgs[ni].gt[k].flg[0] = (uint8_t)fe;
            imgs[ni].gt[k].flg[1] = (uint8_t)fm;
            imgs[ni].gt[k].flg[2] = (uint8_t)fh;
            n_valid[0] += fe; n_valid[1] += fm; n_valid[2] += fh;
        }
        ni++;
    }
    fclose(f);
    *out_nimgs = ni;
    return imgs;
}

static double compute_ap_and_save(
    const EvalEntry *entries, size_t n, int sub, int n_gt, const char *save_path)
{
    double *rec = (double *)malloc((n + 2) * sizeof(double));
    double *prec = (double *)malloc((n + 2) * sizeof(double));
    size_t m = 0;
    long long tp = 0, fp = 0;
    for (size_t i = 0; i < n; ++i) {
        int8_t st = entries[i].status[sub];
        if (st == 0) continue;
        if (st > 0) tp++; else fp++;
        rec[m] = (double)tp / (double)n_gt;
        prec[m] = (double)tp / (double)(tp + fp);
        m++;
    }
    if (m == 0) { free(rec); free(prec); return 0.0; }
    /* Monotonic precision envelope (right-to-left max) */
    for (size_t i = m - 1; i > 0; --i)
        if (prec[i - 1] < prec[i]) prec[i - 1] = prec[i];
    double ap = rec[0] * prec[0];
    for (size_t i = 1; i < m; ++i)
        ap += (rec[i] - rec[i - 1]) * prec[i];

    if (save_path) {
        FILE *fo = fopen(save_path, "w");
        if (fo) {
            /* Subsample ~150 points smoothly along recall for compact HTML plotting */
            double last_r = -1.0;
            for (size_t i = 0; i < m; ++i) {
                if (i == 0 || i == m - 1 || rec[i] - last_r >= 0.005) {
                    fprintf(fo, "%.5f %.5f\n", rec[i], prec[i]);
                    last_r = rec[i];
                }
            }
            fclose(fo);
        }
    }
    free(rec); free(prec);
    return ap;
}

int main(int argc, char **argv) {
    const char *gt_path = "datasets/wider_face/wider_face_split/wider_val_official_gt.txt";
    const char *img_root = "datasets/wider_face/WIDER_val/images";
    const char *cas_path = "core/facefinder";
    const char *reg_path = NULL;
    const char *cnn1_path = NULL;
    const char *cnn2_path = NULL;
    const char *save_prefix = NULL;
    const char *label = "run";
    int max_trees = 0;
    float thr_shift = 0.0f;
    float minsize = 20.0f, scalefactor = 1.1f, stridefactor = 0.1f;
    float pad_frac = 0.0f, peak_nms = 0.0f, prune_thr = -2.5f;
    int top_k = 250, pass2 = 0, limit_imgs = 0;

    for (int i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "--cascade") && i+1 < argc) cas_path = argv[++i];
        else if (!strcmp(argv[i], "--reg") && i+1 < argc) reg_path = argv[++i];
        else if (!strcmp(argv[i], "--cnn1") && i+1 < argc) cnn1_path = argv[++i];
        else if (!strcmp(argv[i], "--cnn2") && i+1 < argc) cnn2_path = argv[++i];
        else if (!strcmp(argv[i], "--max-trees") && i+1 < argc) max_trees = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--thr-shift") && i+1 < argc) thr_shift = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--minsize") && i+1 < argc) minsize = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--scalefactor") && i+1 < argc) scalefactor = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--pad-frac") && i+1 < argc) pad_frac = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--peak-nms") && i+1 < argc) peak_nms = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--top-k") && i+1 < argc) top_k = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--prune-thr") && i+1 < argc) prune_thr = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--pass2") && i+1 < argc) pass2 = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--save-pr") && i+1 < argc) save_prefix = argv[++i];
        else if (!strcmp(argv[i], "--label") && i+1 < argc) label = argv[++i];
        else if (!strcmp(argv[i], "--limit") && i+1 < argc) limit_imgs = atoi(argv[++i]);
    }

    size_t csz = 0, rsz = 0, m1sz = 0, m2sz = 0;
    void *cas_raw = load_file(cas_path, &csz);
    if (!cas_raw) return 1;
    void *cas = malloc(csz);
    picopipe_patch_cascade(cas_raw, csz, cas, csz, max_trees, thr_shift, 18);
    void *reg = reg_path ? load_file(reg_path, &rsz) : NULL;
    void *cnn1 = cnn1_path ? load_file(cnn1_path, &m1sz) : NULL;
    void *cnn2 = cnn2_path ? load_file(cnn2_path, &m2sz) : NULL;

    int nimgs = 0, n_valid[3];
    WiderImg *imgs = load_wider_gt(gt_path, &nimgs, n_valid);
    if (!imgs) return 1;
    if (limit_imgs > 0 && limit_imgs < nimgs) nimgs = limit_imgs;

    PredBox **preds_per_img = (PredBox **)calloc((size_t)nimgs, sizeof(PredBox *));
    int *npreds_per_img = (int *)calloc((size_t)nimgs, sizeof(int));
    double *img_ms = (double *)calloc((size_t)nimgs, sizeof(double));

    PicoPipeConfig cfg = picopipe_cfg_fast();
    cfg.minsize = minsize; cfg.scalefactor = scalefactor; cfg.stridefactor = stridefactor;
    cfg.pad_frac = pad_frac; cfg.peak_nms_iou = peak_nms; cfg.top_k = top_k;
    cfg.prune_thr = prune_thr; cfg.pass2 = pass2;
    cfg.pass2_blend = pass2 ? 0.50f : 0.0f;
    cfg.q_blend = pass2 ? 0.05f : 0.08f;
    cfg.min_score = -8.0f;

    double t_wall0 = now_s();
    #pragma omp parallel
    {
        PicoPipeWork work;
        int work_ok = cnn1 ? picopipe_work_init(&work, 2400, 1400, pad_frac, cnn1, cnn2) : 0;
        float *rcsq = (float *)malloc(PICOPIPE_MAX_RAW * 4u * sizeof(float));
        PicoPipeDet dets[512];

        #pragma omp for schedule(dynamic, 8)
        for (int i = 0; i < nimgs; ++i) {
            char jp[512];
            snprintf(jp, sizeof(jp), "%s/%s", img_root, imgs[i].rel);
            uint8_t *pix = NULL; int h = 0, w = 0;
            if (!decode_jpeg_gray(jp, &pix, &h, &w)) continue;

            double t0 = now_s();
            if (cnn1 && work_ok) {
                /* Ensure work pad buffer fits tall WIDER panoramas */
                int mn = h < w ? h : w;
                int pad = pad_frac > 0.0f ? (int)(pad_frac * (float)mn + 0.5f) : 0;
                if (pad_frac > 0.0f && pad < 16) pad = 16;
                size_t need = (size_t)(h + 2 * pad) * (size_t)(w + 2 * pad);
                if (need > work.pad_cap) {
                    free(work.pad_buf);
                    work.pad_buf = (uint8_t *)malloc(need);
                    work.pad_cap = work.pad_buf ? need : 0;
                }
                int nd = picopipe_detect(&cfg, cas, cnn1, cnn2, pix, h, w, w, &work, dets, 512);
                img_ms[i] = 1000.0 * (now_s() - t0);
                if (nd > 0) {
                    PredBox *pb = (PredBox *)malloc((size_t)nd * sizeof(PredBox));
                    for (int k = 0; k < nd; ++k) {
                        pb[k].x1 = dets[k].c - 0.5f * dets[k].w;
                        pb[k].y1 = dets[k].r - 0.5f * dets[k].h;
                        pb[k].x2 = dets[k].c + 0.5f * dets[k].w;
                        pb[k].y2 = dets[k].r + 0.5f * dets[k].h;
                        pb[k].score = dets[k].score;
                    }
                    preds_per_img[i] = pb;
                    npreds_per_img[i] = nd;
                }
            } else {
                int nd = find_objects(rcsq, PICOPIPE_MAX_RAW, cas, 0.0f, pix, h, w, w,
                                      scalefactor, stridefactor, minsize, (float)(h < w ? h : w));
                nd = cluster_detections(rcsq, nd);
                img_ms[i] = 1000.0 * (now_s() - t0);
                if (nd > 0) {
                    PredBox *pb = (PredBox *)malloc((size_t)nd * sizeof(PredBox));
                    for (int k = 0; k < nd; ++k) {
                        float r = rcsq[4*k+0], c = rcsq[4*k+1], s = rcsq[4*k+2], q = rcsq[4*k+3];
                        float bh = s, bw = s;
                        if (reg) {
                            picoreg_refine(reg, pix, h, w, w, &r, &c, &bh, &bw);
                        }
                        pb[k].x1 = c - 0.5f * bw; pb[k].y1 = r - 0.5f * bh;
                        pb[k].x2 = c + 0.5f * bw; pb[k].y2 = r + 0.5f * bh;
                        pb[k].score = q;
                    }
                    qsort(pb, (size_t)nd, sizeof(PredBox), cmp_pred_desc);
                    preds_per_img[i] = pb;
                    npreds_per_img[i] = nd;
                }
            }
            free(pix);
        }
        free(rcsq);
        if (work_ok) picopipe_work_free(&work);
    }
    double wall_s = now_s() - t_wall0;

    /* Match predictions per image under exact WIDER FACE val Easy/Medium/Hard ignore protocol */
    size_t tot_preds = 0;
    double sum_ms = 0.0;
    for (int i = 0; i < nimgs; ++i) { tot_preds += (size_t)npreds_per_img[i]; sum_ms += img_ms[i]; }
    EvalEntry *entries = (EvalEntry *)malloc((tot_preds + 1) * sizeof(EvalEntry));
    size_t epos = 0;

    for (int i = 0; i < nimgs; ++i) {
        int nd = npreds_per_img[i], ng = imgs[i].ngt;
        const PredBox *pb = preds_per_img[i];
        const WiderGt *gt = imgs[i].gt;
        uint8_t *matched[3];
        for (int s = 0; s < 3; ++s) matched[s] = ng > 0 ? (uint8_t *)calloc((size_t)ng, 1) : NULL;

        for (int k = 0; k < nd; ++k) {
            EvalEntry en;
            en.score = pb[k].score;
            en.img_idx = i;
            /* Official protocol: find highest-IoU GT box (across ALL boxes including ignored ones) */
            float best_iou = 0.0f;
            int best_g = -1;
            for (int g = 0; g < ng; ++g) {
                float ov = box_iou_xyxy(&pb[k], &gt[g]);
                if (ov > best_iou) { best_iou = ov; best_g = g; }
            }
            for (int s = 0; s < 3; ++s) {
                if (best_g >= 0 && best_iou >= 0.50f) {
                    if (gt[best_g].flg[s] == 0) {
                        en.status[s] = 0; /* ignored face for this subset */
                    } else if (!matched[s][best_g]) {
                        matched[s][best_g] = 1;
                        en.status[s] = +1;
                    } else {
                        en.status[s] = -1; /* duplicate */
                    }
                } else {
                    en.status[s] = -1;
                }
            }
            entries[epos++] = en;
        }
        for (int s = 0; s < 3; ++s) free(matched[s]);
        free(preds_per_img[i]);
    }

    qsort(entries, epos, sizeof(EvalEntry), cmp_entry_desc);
    double ap[3];
    const char *snames[3] = { "easy", "medium", "hard" };
    for (int s = 0; s < 3; ++s) {
        char sp[512];
        if (save_prefix) snprintf(sp, sizeof(sp), "%s_%s.txt", save_prefix, snames[s]);
        ap[s] = compute_ap_and_save(entries, epos, s, n_valid[s], save_prefix ? sp : NULL);
    }

    printf("WIDER-val [%s] (%d imgs, preds=%zu [%.1f/img], wall=%.1fs, 1-core=%.2f ms/img): "
           "Easy=%.2f%% | Medium=%.2f%% | Hard=%.2f%%\n",
           label, nimgs, epos, (double)epos / nimgs, wall_s, sum_ms / nimgs,
           100.0 * ap[0], 100.0 * ap[1], 100.0 * ap[2]);

    free(entries); free(preds_per_img); free(npreds_per_img); free(img_ms);
    for (int i = 0; i < nimgs; ++i) free(imgs[i].gt);
    free(imgs); free(cas_raw); free(cas); free(reg); free(cnn1); free(cnn2);
    return 0;
}

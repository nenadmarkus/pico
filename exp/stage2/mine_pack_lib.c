/*
 * exp/stage2/mine_pack_lib.c — Fast OpenMP proposal miner callable via ctypes from Python.
 * Compile on GPU host:
 *   gcc -std=c11 -O3 -fopenmp -shared -fPIC -I. picornt.c mine_pack_lib.c -lm -o libmine.so
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "picornt.h"

#define V6_SENTINEL (-1073741824)
#define MAX_DETS_IMG 4096

typedef struct {
    int32_t img_idx;
    float r, c, s, q;
} MinedProp;

static int cmp_q_desc(const void *a, const void *b) {
    float qa = ((const MinedProp *)a)->q;
    float qb = ((const MinedProp *)b)->q;
    return (qb > qa) - (qb < qa);
}

static float sq_iou(const MinedProp *a, const MinedProp *b) {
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

static int peak_nms_mine(MinedProp *arr, int n, float nms_iou, int max_keep) {
    if (n <= 1) return n;
    qsort(arr, (size_t)n, sizeof(MinedProp), cmp_q_desc);
    uint8_t *sup = (uint8_t *)calloc((size_t)n, 1);
    int kept = 0;
    for (int i = 0; i < n && kept < max_keep; ++i) {
        if (sup[i]) continue;
        double sr = arr[i].r, sc = arr[i].c, ss = arr[i].s, sw = 1.0;
        for (int j = i + 1; j < n; ++j) {
            if (sup[j]) continue;
            float ov = sq_iou(&arr[i], &arr[j]);
            if (ov > nms_iou) {
                sup[j] = 1;
                if (ov > 0.65f) { sr += arr[j].r; sc += arr[j].c; ss += arr[j].s; sw += 1.0; }
            }
        }
        arr[kept] = arr[i];
        arr[kept].r = (float)(sr / sw);
        arr[kept].c = (float)(sc / sw);
        arr[kept].s = (float)(ss / sw);
        kept++;
    }
    free(sup);
    return kept;
}

/*
 * Run Stage-1 cascade (with optional max_trees & thr_shift) over nimgs grayscale images in parallel.
 * Writes up to max_total MinedProp records into out_props; returns total count written.
 */
int32_t mine_proposals_batch(
    const uint8_t *cas_in, int32_t cas_bytes,
    int32_t max_trees, float thr_shift, int32_t thr_start,
    float minsize, float scalefactor, float stridefactor,
    int32_t top_k_per_img,
    int32_t nimgs,
    const uint8_t *const *img_ptrs,
    const int32_t *hs,
    const int32_t *ws,
    MinedProp *out_props,
    int32_t max_total)
{
    uint8_t *cas = (uint8_t *)malloc((size_t)cas_bytes);
    if (!cas) return -1;
    memcpy(cas, cas_in, (size_t)cas_bytes);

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

    MinedProp **per_img = (MinedProp **)calloc((size_t)nimgs, sizeof(MinedProp *));
    int32_t *counts = (int32_t *)calloc((size_t)nimgs, sizeof(int32_t));

    #pragma omp parallel
    {
        float *rcsq = (float *)malloc(4u * MAX_DETS_IMG * sizeof(float));
        MinedProp *tmp = (MinedProp *)malloc((size_t)MAX_DETS_IMG * sizeof(MinedProp));

        #pragma omp for schedule(dynamic, 16)
        for (int i = 0; i < nimgs; ++i) {
            int h = hs[i], w = ws[i];
            float mx = (float)(h < w ? h : w);
            int nd = find_objects(rcsq, MAX_DETS_IMG, cas, 0.0f,
                                  (void *)img_ptrs[i], h, w, w,
                                  scalefactor, stridefactor, minsize, mx);
            for (int d = 0; d < nd; ++d) {
                tmp[d].img_idx = i;
                tmp[d].r = rcsq[4 * d + 0];
                tmp[d].c = rcsq[4 * d + 1];
                tmp[d].s = rcsq[4 * d + 2];
                tmp[d].q = rcsq[4 * d + 3];
            }
            nd = peak_nms_mine(tmp, nd, 0.50f, top_k_per_img);
            if (nd > 0) {
                per_img[i] = (MinedProp *)malloc((size_t)nd * sizeof(MinedProp));
                memcpy(per_img[i], tmp, (size_t)nd * sizeof(MinedProp));
                counts[i] = nd;
            }
        }
        free(rcsq);
        free(tmp);
    }

    int32_t total = 0;
    for (int i = 0; i < nimgs; ++i) {
        int c = counts[i];
        if (c > 0) {
            int copy_n = (total + c <= max_total) ? c : (max_total - total);
            if (copy_n > 0) {
                memcpy(out_props + total, per_img[i], (size_t)copy_n * sizeof(MinedProp));
                total += copy_n;
            }
            free(per_img[i]);
        }
    }
    free(per_img);
    free(counts);
    free(cas);
    return total;
}

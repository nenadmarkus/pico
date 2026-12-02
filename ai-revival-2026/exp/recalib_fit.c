/*
 * exp/recalib_fit.c — Drop-in cascade recalibration optimizer (pure C11 + OpenMP).
 *
 * Fits ONLY on /tmp/caltech_calib/samples.bin (collected from caltech_train_5592).
 * Outputs drop-in v3 pico cascade binaries compatible with picornt_original.c,
 * picornt_exact.c, and picornt.c.
 *
 * Modes:
 *   stats     : Print positive score quantile envelope & stage diagnostics.
 *   soft      : Exp A1 — Per-tree data-driven soft-cascade thresholds (thr[start..467]).
 *   reorder   : Exp A2 — Greedy intra-stage (or global) tree reordering + per-tree thresholds.
 *   treew     : Exp B1 — Convex L2-regularized per-tree scalar re-weighting (w[fit_start..467]).
 *   leaves    : Exp B2 — Convex L2-regularized leaf weight refitting (dlut[fit_start..467][64]).
 *   prune     : Exp C2 — Prefix/importance tree pruning to K trees (smaller + faster binary).
 */

#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <omp.h>

#define NTREES 468

typedef struct {
    uint8_t  leaves[NTREES];
    uint8_t  label;
    uint8_t  passed_orig;
    int16_t  fail_tree;
    float    iou;
    float    orig_q;
} Sample;

static const int STAGE_STARTS[24] = {0,1,2,3,4,6,9,13,18,28,48,68,88,108,128,148,178,208,238,268,308,348,388,428};
static const int STAGE_SIZES[24]  = {1,1,1,1,2,3,4, 5,10,20,20,20,20, 20, 20, 30, 30, 30, 30, 40, 40, 40, 40, 40};

static double now_sec(void) {
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static int cmp_float(const void *a, const void *b) {
    float fa = *(const float *)a, fb = *(const float *)b;
    return (fa > fb) - (fa < fb);
}

static float quantile_sorted(const float *arr, size_t n, double q) {
    if (n == 0) return -15.0f;
    if (q <= 0.0) return arr[0];
    if (q >= 1.0) return arr[n - 1];
    size_t idx = (size_t)(q * (double)(n - 1));
    return arr[idx];
}

typedef struct {
    uint8_t header[16];
    uint8_t tree_bytes[NTREES][512];
} Cascade;

static int load_cascade(const char *path, Cascade *c) {
    FILE *f = fopen(path, "rb");
    if (!f) { perror(path); return 0; }
    if (fread(c->header, 1, 16, f) != 16) { fclose(f); return 0; }
    if (fread(c->tree_bytes, 512, NTREES, f) != NTREES) { fclose(f); return 0; }
    fclose(f);
    return 1;
}

static int save_cascade(const char *path, const Cascade *c, int ntrees_out) {
    FILE *f = fopen(path, "wb");
    if (!f) { perror(path); return 0; }
    uint8_t hdr[16];
    memcpy(hdr, c->header, 16);
    *(int32_t *)(hdr + 12) = ntrees_out;
    fwrite(hdr, 1, 16, f);
    fwrite(c->tree_bytes, 512, (size_t)ntrees_out, f);
    fclose(f);
    return 1;
}

static inline float *tree_lut(Cascade *c, int t) { return (float *)(c->tree_bytes[t] + 252); }
static inline float  tree_thr(const Cascade *c, int t) { return *(const float *)(c->tree_bytes[t] + 508); }
static inline void   set_tree_thr(Cascade *c, int t, float v) { *(float *)(c->tree_bytes[t] + 508) = v; }

/* Compute per-tree positive quantile thresholds given current tree order & leaf values.
   Keep original thresholds as floor unless allow_lower=1. */
static void calibrate_soft_thresholds(
    Cascade *c, const Sample *pos, size_t npos, const int *perm,
    int start_t, double q_pct, float margin, int keep_orig_floor, float final_thr_override, int use_final_override)
{
    float *q_acc = (float *)calloc(npos, sizeof(float));
    float *tmp   = (float *)malloc(npos * sizeof(float));

    for (int t = 0; t < NTREES; ++t) {
        const float *lut = tree_lut(c, t);
        int orig_t = perm ? perm[t] : t;
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < npos; ++i)
            q_acc[i] += lut[pos[i].leaves[orig_t]];

        if (t >= start_t) {
            memcpy(tmp, q_acc, npos * sizeof(float));
            qsort(tmp, npos, sizeof(float), cmp_float);
            float cand = quantile_sorted(tmp, npos, q_pct) - margin;
            float cur = tree_thr(c, t);
            if (keep_orig_floor && cur > -14.5f && cur > cand) cand = cur;
            set_tree_thr(c, t, cand);
        }
    }
    if (use_final_override) set_tree_thr(c, NTREES - 1, final_thr_override);
    free(q_acc); free(tmp);
}

/* Estimate expected tree evaluations per scanned window using reach_count[0..4] + sampled negatives */
static void print_soft_stats(const Cascade *c, const Sample *pos, size_t npos,
                             const Sample *neg, size_t nneg, const int *perm)
{
    size_t pos_surv = 0, neg_surv = 0;
    double neg_trees_sum = 0.0;
    #pragma omp parallel for reduction(+:pos_surv)
    for (size_t i = 0; i < npos; ++i) {
        float q = 0.0f;
        int ok = 1;
        for (int t = 0; t < NTREES; ++t) {
            int ot = perm ? perm[t] : t;
            q += ((const float *)(c->tree_bytes[t] + 252))[pos[i].leaves[ot]];
            if (q <= tree_thr(c, t)) { ok = 0; break; }
        }
        pos_surv += (size_t)ok;
    }
    #pragma omp parallel for reduction(+:neg_surv,neg_trees_sum)
    for (size_t i = 0; i < nneg; ++i) {
        float q = 0.0f;
        int ok = 1, evals = 0;
        for (int t = 0; t < NTREES; ++t) {
            int ot = perm ? perm[t] : t;
            q += ((const float *)(c->tree_bytes[t] + 252))[neg[i].leaves[ot]];
            evals++;
            if (q <= tree_thr(c, t)) { ok = 0; break; }
        }
        neg_surv += (size_t)ok;
        neg_trees_sum += (double)evals;
    }
    printf("  Train check: TP_pass_surv=%.3f%% (%zu/%zu) | Neg_surv=%.3f%% (%zu/%zu) | AvgTrees(hard_neg)=%.2f\n",
           100.0 * (double)pos_surv / (double)npos, pos_surv, npos,
           100.0 * (double)neg_surv / (double)nneg, neg_surv, nneg,
           neg_trees_sum / (double)nneg);
}

/* Greedy intra-stage (or global >= start_stage) reordering by negative rejection power */
static void greedy_reorder_stages(
    Cascade *c, const Cascade *orig,
    const Sample *pos, size_t npos,
    const Sample *neg, size_t nneg,
    int *perm, int global_from_t, double q_pct, float margin)
{
    for (int t = 0; t < NTREES; ++t) perm[t] = t;

    float *pos_q = (float *)calloc(npos, sizeof(float));
    float *neg_q = (float *)calloc(nneg, sizeof(float));
    uint8_t *neg_alive = (uint8_t *)malloc(nneg);
    memset(neg_alive, 1, nneg);
    float *tmp = (float *)malloc(npos * sizeof(float));

    /* Advance prefix up to stage 4 (trees 0..3 stay fixed) */
    for (int t = 0; t < 4; ++t) {
        const float *lut = (const float *)(orig->tree_bytes[t] + 252);
        float thr = tree_thr(orig, t);
        #pragma omp parallel for
        for (size_t i = 0; i < npos; ++i) pos_q[i] += lut[pos[i].leaves[t]];
        #pragma omp parallel for
        for (size_t i = 0; i < nneg; ++i) {
            if (neg_alive[i]) {
                neg_q[i] += lut[neg[i].leaves[t]];
                if (neg_q[i] <= thr) neg_alive[i] = 0;
            }
        }
    }

    /* Build blocks to reorder */
    int nblocks = 0, b_start[32], b_len[32];
    if (global_from_t > 0) {
        for (int st = 4; st < 24; ++st) {
            if (STAGE_STARTS[st] < global_from_t) {
                b_start[nblocks] = STAGE_STARTS[st];
                b_len[nblocks]   = STAGE_SIZES[st];
                nblocks++;
            }
        }
        b_start[nblocks] = global_from_t;
        b_len[nblocks]   = NTREES - global_from_t;
        nblocks++;
    } else {
        for (int st = 4; st < 24; ++st) {
            b_start[nblocks] = STAGE_STARTS[st];
            b_len[nblocks]   = STAGE_SIZES[st];
            nblocks++;
        }
    }

    uint8_t used[NTREES] = {0};
    for (int t = 0; t < 4; ++t) used[t] = 1;

    for (int bi = 0; bi < nblocks; ++bi) {
        int s0 = b_start[bi], sz = b_len[bi];
        /* Collect alive negatives for this block (subsample to <= 20000 for speed) */
        size_t *alive_idx = (size_t *)malloc(nneg * sizeof(size_t));
        size_t nalive = 0;
        for (size_t i = 0; i < nneg; ++i) if (neg_alive[i]) alive_idx[nalive++] = i;
        size_t stride = nalive > 20000 ? nalive / 20000 : 1;

        for (int step = 0; step < sz; ++step) {
            int out_t = s0 + step;
            int best_ot = -1;
            double best_score = -1e30;
            float best_thr = -15.0f;

            /* Subsample pos to <= 16384 for fast quantile estimate inside greedy selection */
            size_t p_stride = npos > 16384 ? npos / 16384 : 1;
            size_t np_sub = (npos + p_stride - 1) / p_stride;

            for (int cand = s0; cand < s0 + sz; ++cand) {
                if (used[cand]) continue;
                const float *lut = (const float *)(orig->tree_bytes[cand] + 252);
                size_t k = 0;
                for (size_t i = 0; i < npos; i += p_stride)
                    tmp[k++] = pos_q[i] + lut[pos[i].leaves[cand]];
                qsort(tmp, k, sizeof(float), cmp_float);
                float thr = quantile_sorted(tmp, k, q_pct) - margin;

                /* Score = fraction of alive negatives killed + small tie-breaker on margin */
                size_t killed = 0, tested = 0;
                double sum_margin = 0.0;
                for (size_t j = 0; j < nalive; j += stride) {
                    size_t ni = alive_idx[j];
                    float nq = neg_q[ni] + lut[neg[ni].leaves[cand]];
                    tested++;
                    if (nq <= thr) killed++;
                    sum_margin += (double)(thr - nq);
                }
                double sc = tested > 0 ? ((double)killed / (double)tested) + 1e-4 * (sum_margin / (double)tested) : 0.0;
                if (sc > best_score) {
                    best_score = sc;
                    best_ot = cand;
                    best_thr = thr;
                }
            }

            used[best_ot] = 1;
            perm[out_t] = best_ot;
            memcpy(c->tree_bytes[out_t], orig->tree_bytes[best_ot], 512);

            /* Exact threshold on full pos set */
            const float *lut = (const float *)(orig->tree_bytes[best_ot] + 252);
            #pragma omp parallel for
            for (size_t i = 0; i < npos; ++i) pos_q[i] += lut[pos[i].leaves[best_ot]];
            memcpy(tmp, pos_q, npos * sizeof(float));
            qsort(tmp, npos, sizeof(float), cmp_float);
            best_thr = quantile_sorted(tmp, npos, q_pct) - margin;

            /* Preserve original stage-end threshold floor when doing intra-stage reordering */
            if (global_from_t == 0 && step == sz - 1) {
                float othr = tree_thr(orig, out_t);
                if (othr > best_thr) best_thr = othr;
            }
            set_tree_thr(c, out_t, best_thr);

            /* Update alive negatives */
            size_t new_nalive = 0;
            for (size_t j = 0; j < nalive; ++j) {
                size_t ni = alive_idx[j];
                neg_q[ni] += lut[neg[ni].leaves[best_ot]];
                if (neg_q[ni] <= best_thr) neg_alive[ni] = 0;
                else alive_idx[new_nalive++] = ni;
            }
            nalive = new_nalive;
            stride = nalive > 20000 ? nalive / 20000 : 1;
            (void)np_sub;
        }
        free(alive_idx);
    }

    free(pos_q); free(neg_q); free(neg_alive); free(tmp);
}

/* Exp B1: L2-regularized logistic regression over per-tree scalar weights w[fit_start..467] */
static void fit_tree_weights(
    Cascade *c, const Cascade *orig,
    const Sample *train, const float *sweight, size_t ntrain,
    int fit_start, double lambda, int iters, double lr)
{
    double w[NTREES], v[NTREES], y_w[NTREES], g[NTREES];
    double bias = 0.0, v_b = 0.0, y_b = 0.0;
    for (int t = 0; t < NTREES; ++t) { w[t] = 1.0; v[t] = 0.0; y_w[t] = 1.0; }

    /* Precompute frozen prefix score (trees 0..fit_start-1) and final_thr */
    float final_thr = tree_thr(orig, NTREES - 1);
    float *base_q = (float *)calloc(ntrain, sizeof(float));
    #pragma omp parallel for
    for (size_t i = 0; i < ntrain; ++i) {
        float q = -final_thr;
        for (int t = 0; t < fit_start; ++t)
            q += ((const float *)(orig->tree_bytes[t] + 252))[train[i].leaves[t]];
        base_q[i] = q;
    }

    double sum_sw = 0.0;
    for (size_t i = 0; i < ntrain; ++i) sum_sw += (double)sweight[i];

    int nthreads = omp_get_max_threads();
    double *g_thr = (double *)calloc((size_t)nthreads * (NTREES + 1), sizeof(double));

    for (int it = 0; it < iters; ++it) {
        double mu = (double)it / (double)(it + 3);
        for (int t = fit_start; t < NTREES; ++t) y_w[t] = w[t] + mu * v[t];
        y_b = bias + mu * v_b;

        memset(g_thr, 0, (size_t)nthreads * (NTREES + 1) * sizeof(double));
        double loss = 0.0;

        #pragma omp parallel reduction(+:loss)
        {
            int tid = omp_get_thread_num();
            double *gt = g_thr + (size_t)tid * (NTREES + 1);
            #pragma omp for schedule(static)
            for (size_t i = 0; i < ntrain; ++i) {
                double z = (double)base_q[i] + y_b;
                const uint8_t *lf = train[i].leaves;
                for (int t = fit_start; t < NTREES; ++t)
                    z += y_w[t] * (double)((const float *)(orig->tree_bytes[t] + 252))[lf[t]];
                double y = train[i].label ? 1.0 : 0.0;
                double sw = (double)sweight[i] / sum_sw;
                double p = 1.0 / (1.0 + exp(-z));
                /* Numerically stable log-loss */
                double ll = z > 0.0 ? (log1p(exp(-z)) + (1.0 - y) * z) : (log1p(exp(z)) - y * z);
                loss += sw * ll;
                double d = sw * (p - y);
                gt[NTREES] += d;
                for (int t = fit_start; t < NTREES; ++t)
                    gt[t] += d * (double)((const float *)(orig->tree_bytes[t] + 252))[lf[t]];
            }
        }

        double gb = 0.0;
        for (int t = fit_start; t < NTREES; ++t) g[t] = 0.0;
        for (int tid = 0; tid < nthreads; ++tid) {
            const double *gt = g_thr + (size_t)tid * (NTREES + 1);
            gb += gt[NTREES];
            for (int t = fit_start; t < NTREES; ++t) g[t] += gt[t];
        }
        double reg = 0.0;
        for (int t = fit_start; t < NTREES; ++t) {
            g[t] += lambda * (y_w[t] - 1.0);
            reg += 0.5 * lambda * (y_w[t] - 1.0) * (y_w[t] - 1.0);
        }

        for (int t = fit_start; t < NTREES; ++t) {
            double nw = y_w[t] - lr * g[t];
            if (nw < 0.0) nw = 0.0; /* keep non-negative tree weights */
            v[t] = nw - w[t];
            w[t] = nw;
        }
        double nb = y_b - lr * gb;
        v_b = nb - bias;
        bias = nb;

        if (it == 0 || (it + 1) % 50 == 0 || it == iters - 1)
            printf("    [treew it=%3d] loss=%.5f reg=%.5f total=%.5f bias=%.3f\n",
                   it + 1, loss, reg, loss + reg, bias);
    }

    /* Apply weights to cascade copy */
    memcpy(c, orig, sizeof(Cascade));
    double wmin = 1e9, wmax = -1e9, wmean = 0.0;
    int wzero = 0;
    for (int t = fit_start; t < NTREES; ++t) {
        float *lut = tree_lut(c, t);
        for (int l = 0; l < 64; ++l) lut[l] = (float)((double)lut[l] * w[t]);
        if (w[t] < wmin) wmin = w[t];
        if (w[t] > wmax) wmax = w[t];
        wmean += w[t];
        if (w[t] < 0.05) wzero++;
    }
    printf("  Fitted treew[%d..467]: min=%.3f mean=%.3f max=%.3f near_zero(<0.05)=%d\n",
           fit_start, wmin, wmean / (NTREES - fit_start), wmax, wzero);

    free(base_q); free(g_thr);
}

/* Exp B2: Convex L2-regularized leaf weight refitting (dlut[fit_start..467][64]) */
static void fit_leaf_weights(
    Cascade *c, const Cascade *orig,
    const Sample *train, const float *sweight, size_t ntrain,
    int fit_start, double lambda, int iters, double lr)
{
    int nfit = NTREES - fit_start;
    size_t nparam = (size_t)nfit * 64;
    double *dw  = (double *)calloc(nparam, sizeof(double));
    double *vel = (double *)calloc(nparam, sizeof(double));
    double *yw  = (double *)calloc(nparam, sizeof(double));
    double *g   = (double *)calloc(nparam, sizeof(double));
    double bias = 0.0, vb = 0.0, yb = 0.0;

    float final_thr = tree_thr(orig, NTREES - 1);
    float *orig_z = (float *)malloc(ntrain * sizeof(float));
    #pragma omp parallel for
    for (size_t i = 0; i < ntrain; ++i) {
        float q = -final_thr;
        for (int t = 0; t < NTREES; ++t)
            q += ((const float *)(orig->tree_bytes[t] + 252))[train[i].leaves[t]];
        orig_z[i] = q;
    }

    double sum_sw = 0.0;
    for (size_t i = 0; i < ntrain; ++i) sum_sw += (double)sweight[i];

    int nthreads = omp_get_max_threads();
    double *g_thr = (double *)calloc((size_t)nthreads * (nparam + 1), sizeof(double));
    double *dw_best = (double *)calloc(nparam, sizeof(double));
    double best_total = 1e30, best_bias = 0.0;
    double step = lr;
    int mom_k = 0;

    for (int it = 0; it < iters; ++it) {
        double mu = (double)mom_k / (double)(mom_k + 3);
        #pragma omp parallel for
        for (size_t p = 0; p < nparam; ++p) yw[p] = dw[p] + mu * vel[p];
        yb = bias + mu * vb;

        memset(g_thr, 0, (size_t)nthreads * (nparam + 1) * sizeof(double));
        double loss = 0.0;

        #pragma omp parallel reduction(+:loss)
        {
            int tid = omp_get_thread_num();
            double *gt = g_thr + (size_t)tid * (nparam + 1);
            #pragma omp for schedule(static)
            for (size_t i = 0; i < ntrain; ++i) {
                double z = (double)orig_z[i] + yb;
                const uint8_t *lf = train[i].leaves;
                for (int t = 0; t < nfit; ++t)
                    z += yw[(size_t)t * 64 + lf[fit_start + t]];
                double y = train[i].label ? 1.0 : 0.0;
                double sw = (double)sweight[i] / sum_sw;
                double prob = 1.0 / (1.0 + exp(-z));
                double ll = z > 0.0 ? (log1p(exp(-z)) + (1.0 - y) * z) : (log1p(exp(z)) - y * z);
                loss += sw * ll;
                double d = sw * (prob - y);
                gt[nparam] += d;
                for (int t = 0; t < nfit; ++t)
                    gt[(size_t)t * 64 + lf[fit_start + t]] += d;
            }
        }

        double gb = 0.0;
        for (int tid = 0; tid < nthreads; ++tid) gb += g_thr[(size_t)tid * (nparam + 1) + nparam];
        double reg = 0.0;
        #pragma omp parallel for reduction(+:reg)
        for (size_t p = 0; p < nparam; ++p) {
            double sum = 0.0;
            for (int tid = 0; tid < nthreads; ++tid) sum += g_thr[(size_t)tid * (nparam + 1) + p];
            g[p] = sum + lambda * yw[p];
            reg += 0.5 * lambda * yw[p] * yw[p];
        }
        double tot = loss + reg;

        /* Monotone restart & step-size guard for guaranteed convex convergence */
        if (tot < best_total) {
            best_total = tot;
            best_bias = yb;
            memcpy(dw_best, yw, nparam * sizeof(double));
            mom_k++;
        } else if (tot > best_total + 1e-6) {
            /* Overshot: restore best point, zero momentum, halve step */
            memcpy(dw, dw_best, nparam * sizeof(double));
            memset(vel, 0, nparam * sizeof(double));
            bias = best_bias; vb = 0.0;
            step *= 0.5;
            mom_k = 0;
            continue;
        }

        #pragma omp parallel for
        for (size_t p = 0; p < nparam; ++p) {
            double nd = yw[p] - step * g[p];
            vel[p] = nd - dw[p];
            dw[p] = nd;
        }
        double nb = yb - step * gb;
        vb = nb - bias;
        bias = nb;

        if (it == 0 || (it + 1) % 50 == 0 || it == iters - 1)
            printf("    [leaves it=%3d step=%.4f] loss=%.5f reg=%.5f total=%.5f bias=%.3f\n",
                   it + 1, step, loss, reg, tot, bias);
    }

    memcpy(dw, dw_best, nparam * sizeof(double));
    bias = best_bias;
    free(dw_best);

    memcpy(c, orig, sizeof(Cascade));
    double max_abs = 0.0, l2_norm = 0.0;
    for (int t = 0; t < nfit; ++t) {
        float *lut = tree_lut(c, fit_start + t);
        for (int l = 0; l < 64; ++l) {
            double d = dw[(size_t)t * 64 + l];
            lut[l] += (float)d;
            if (fabs(d) > max_abs) max_abs = fabs(d);
            l2_norm += d * d;
        }
    }
    printf("  Fitted leaves[%d..467]: max|dlut|=%.4f rms(dlut)=%.4f bias=%.3f\n",
           fit_start, max_abs, sqrt(l2_norm / (double)nparam), bias);

    free(dw); free(vel); free(yw); free(g); free(orig_z); free(g_thr);
}

int main(int argc, char **argv) {
    if (argc < 4) {
        fprintf(stderr, "Usage: %s samples.bin orig_cascade mode [args...]\n", argv[0]);
        fprintf(stderr, "  stats\n");
        fprintf(stderr, "  soft    out.bin start_t q_pct margin\n");
        fprintf(stderr, "  reorder out.bin global_from_t q_pct margin\n");
        fprintf(stderr, "  treew   out.bin fit_start lambda fp_weight soft_q soft_margin\n");
        fprintf(stderr, "  leaves  out.bin fit_start lambda fp_weight soft_q soft_margin [final_thr_delta]\n");
        fprintf(stderr, "  prune   out.bin ntrees_keep\n");
        return 1;
    }

    const char *samp_path = argv[1];
    const char *orig_path = argv[2];
    const char *mode      = argv[3];

    double t0 = now_sec();
    Cascade orig, out;
    if (!load_cascade(orig_path, &orig)) return 1;
    memcpy(&out, &orig, sizeof(Cascade));

    FILE *sf = fopen(samp_path, "rb");
    if (!sf) { perror(samp_path); return 1; }
    uint32_t hdr[4];
    uint64_t reach[NTREES];
    if (fread(hdr, 4, 4, sf) != 4 || hdr[0] != 0x50494331u) { fprintf(stderr, "Bad samples\n"); return 1; }
    if (fread(reach, sizeof(uint64_t), NTREES, sf) != NTREES) return 1;
    size_t nall = hdr[2];

    /* Stream-filter into compact in-memory subsets so we don't need 1.3 GB for every run:
       pos_pass (all ~68k), pos_near (all ~129k), fp_pass (all ~4.5k),
       neg_sub (~150k stratified across early/mid/late hard negatives). */
    Sample *pos_pass = (Sample *)malloc(80000 * sizeof(Sample));
    Sample *pos_near = (Sample *)malloc(140000 * sizeof(Sample));
    Sample *neg_sub  = (Sample *)malloc(200000 * sizeof(Sample));
    size_t n_pp = 0, n_pn = 0, n_ns = 0, n_fp = 0;

    Sample chunk[4096];
    size_t rem = nall;
    uint64_t seen_mid = 0, seen_late = 0;
    while (rem > 0) {
        size_t rd = rem > 4096 ? 4096 : rem;
        if (fread(chunk, sizeof(Sample), rd, sf) != rd) break;
        rem -= rd;
        for (size_t i = 0; i < rd; ++i) {
            const Sample *s = &chunk[i];
            if (s->label == 1) {
                if (s->passed_orig) {
                    if (n_pp < 80000) pos_pass[n_pp++] = *s;
                } else {
                    if (n_pn < 140000) pos_near[n_pn++] = *s;
                }
            } else {
                if (s->passed_orig) {
                    if (n_ns < 200000) { neg_sub[n_ns++] = *s; n_fp++; }
                } else if (s->fail_tree < 17) {
                    if (n_ns < 200000) neg_sub[n_ns++] = *s;
                } else if (s->fail_tree < 47) {
                    if ((seen_mid++ % 4) == 0 && n_ns < 200000) neg_sub[n_ns++] = *s;
                } else {
                    if ((seen_late++ % 20) == 0 && n_ns < 200000) neg_sub[n_ns++] = *s;
                }
            }
        }
    }
    fclose(sf);
    printf("Loaded in %.2f s: pos_pass=%zu pos_near=%zu neg_sub=%zu (fp_pass=%zu)\n",
           now_sec() - t0, n_pp, n_pn, n_ns, n_fp);

    if (strcmp(mode, "stats") == 0) {
        float *q_acc = (float *)calloc(n_pp, sizeof(float));
        float *tmp   = (float *)malloc(n_pp * sizeof(float));
        printf("Positive passing trajectory quantiles (n=%zu):\n", n_pp);
        printf("  tree | orig_thr |    min |   0.1%% |   0.2%% |   0.5%% |   1.0%% |   5.0%% | median\n");
        for (int t = 0; t < NTREES; ++t) {
            const float *lut = tree_lut(&orig, t);
            for (size_t i = 0; i < n_pp; ++i) q_acc[i] += lut[pos_pass[i].leaves[t]];
            if (t <= 8 || t == 12 || t == 17 || t == 22 || t == 27 || t == 37 || t == 47 ||
                t == 67 || t == 87 || t == 107 || t == 147 || t == 207 || t == 307 || t == 407 || t == 467) {
                memcpy(tmp, q_acc, n_pp * sizeof(float));
                qsort(tmp, n_pp, sizeof(float), cmp_float);
                printf("  %4d | %8.3f | %6.2f | %6.2f | %6.2f | %6.2f | %6.2f | %6.2f | %6.2f\n",
                       t, tree_thr(&orig, t),
                       quantile_sorted(tmp, n_pp, 0.0),
                       quantile_sorted(tmp, n_pp, 0.001),
                       quantile_sorted(tmp, n_pp, 0.002),
                       quantile_sorted(tmp, n_pp, 0.005),
                       quantile_sorted(tmp, n_pp, 0.010),
                       quantile_sorted(tmp, n_pp, 0.050),
                       quantile_sorted(tmp, n_pp, 0.500));
            }
        }
        print_soft_stats(&orig, pos_pass, n_pp, neg_sub, n_ns, NULL);
        free(q_acc); free(tmp);
    }
    else if (strcmp(mode, "soft") == 0) {
        const char *out_path = argv[4];
        int start_t = atoi(argv[5]);
        double q_pct = atof(argv[6]);
        float margin = (float)atof(argv[7]);
        calibrate_soft_thresholds(&out, pos_pass, n_pp, NULL, start_t, q_pct, margin, 1, 0.0f, 0);
        print_soft_stats(&out, pos_pass, n_pp, neg_sub, n_ns, NULL);
        save_cascade(out_path, &out, NTREES);
        printf("Saved %s\n", out_path);
    }
    else if (strcmp(mode, "reorder") == 0) {
        const char *out_path = argv[4];
        int global_from_t = atoi(argv[5]);
        double q_pct = atof(argv[6]);
        float margin = (float)atof(argv[7]);
        int perm[NTREES];
        greedy_reorder_stages(&out, &orig, pos_pass, n_pp, neg_sub, n_ns, perm, global_from_t, q_pct, margin);
        print_soft_stats(&out, pos_pass, n_pp, neg_sub, n_ns, perm);
        save_cascade(out_path, &out, NTREES);
        printf("Saved %s\n", out_path);
    }
    else if (strcmp(mode, "treew") == 0 || strcmp(mode, "leaves") == 0) {
        const char *out_path = argv[4];
        int fit_start = atoi(argv[5]);
        double lambda = atof(argv[6]);
        float fp_weight = (float)atof(argv[7]);
        double soft_q = atof(argv[8]);
        float soft_margin = (float)atof(argv[9]);
        float final_thr_delta = argc > 10 ? (float)atof(argv[10]) : 0.0f;

        /* Build balanced training set: pos_pass + hard late negs + upweighted passing FPs */
        size_t max_tr = n_pp + n_ns;
        Sample *tr = (Sample *)malloc(max_tr * sizeof(Sample));
        float  *sw = (float *)malloc(max_tr * sizeof(float));
        size_t ntr = 0;

        for (size_t i = 0; i < n_pp; ++i) {
            tr[ntr] = pos_pass[i];
            sw[ntr] = 1.0f;
            ntr++;
        }
        /* Weight negatives so total neg weight ~= total pos weight, with passing FPs heavily emphasized */
        double n_hard_late = 0.0;
        for (size_t i = 0; i < n_ns; ++i)
            if (!neg_sub[i].passed_orig && neg_sub[i].fail_tree >= fit_start) n_hard_late += 1.0;
        float w_fp = fp_weight;
        float w_late = (float)((double)n_pp * 0.5 / (n_hard_late > 1.0 ? n_hard_late : 1.0));
        for (size_t i = 0; i < n_ns; ++i) {
            if (neg_sub[i].passed_orig) {
                tr[ntr] = neg_sub[i]; sw[ntr] = w_fp; ntr++;
            } else if (neg_sub[i].fail_tree >= fit_start) {
                tr[ntr] = neg_sub[i]; sw[ntr] = w_late; ntr++;
            }
        }
        printf("Training %s on n=%zu (pos=%zu, fp_pass=%zu [w=%.2f], late_neg=%.0f [w=%.3f], lambda=%g)\n",
               mode, ntr, n_pp, n_fp, w_fp, n_hard_late, w_late, lambda);

        if (strcmp(mode, "treew") == 0)
            fit_tree_weights(&out, &orig, tr, sw, ntr, fit_start, lambda, 200, 1.5);
        else
            fit_leaf_weights(&out, &orig, tr, sw, ntr, fit_start, lambda, 250, 0.25);

        /* Recalibrate thresholds to match new score scale, and optionally apply A1 soft thresholds from t=4 */
        if (soft_q >= 0.0) {
            float new_final_thr = tree_thr(&orig, NTREES - 1) + final_thr_delta;
            int thr_start = (soft_q > 0.0) ? 4 : fit_start;
            calibrate_soft_thresholds(&out, pos_pass, n_pp, NULL, thr_start, soft_q, soft_margin,
                                      (thr_start == 4 ? 0 : 0),
                                      new_final_thr, final_thr_delta != 0.0f ? 1 : 0);
            /* Restore exact original thresholds on 0..fit_start-1 only if soft_q == 0 (pure accuracy test) */
            if (soft_q > 0.0) {
                /* Keep original floor on S00..S07 stage-ends so early stages never weaken */
                for (int t = 4; t < fit_start; ++t) {
                    float othr = tree_thr(&orig, t);
                    if (othr > -14.5f && othr > tree_thr(&out, t)) set_tree_thr(&out, t, othr);
                }
            }
        }
        print_soft_stats(&out, pos_pass, n_pp, neg_sub, n_ns, NULL);
        save_cascade(out_path, &out, NTREES);
        printf("Saved %s\n", out_path);
        free(tr); free(sw);
    }
    else if (strcmp(mode, "prune") == 0) {
        const char *out_path = argv[4];
        int keep_k = atoi(argv[5]);
        if (keep_k < 1 || keep_k > NTREES) { fprintf(stderr, "Bad keep_k\n"); return 1; }
        /* Ensure last kept tree has a real stage threshold */
        if (tree_thr(&out, keep_k - 1) <= -14.5f) {
            calibrate_soft_thresholds(&out, pos_pass, n_pp, NULL, keep_k - 1, 0.002, 0.25f, 0, 0.0f, 0);
        }
        save_cascade(out_path, &out, keep_k);
        printf("Saved pruned %d-tree cascade -> %s (%d bytes)\n", keep_k, out_path, 16 + keep_k * 512);
    }

    free(pos_pass); free(pos_near); free(neg_sub);
    return 0;
}

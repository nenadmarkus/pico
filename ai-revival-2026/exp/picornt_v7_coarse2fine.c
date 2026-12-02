/*
 * Experiment v7: Coarse-to-Fine Spatial Grid Screening + Local Fine Refinement
 * built on top of v6's two-tier 8-wide pipeline.
 *
 * Algorithmic idea:
 *   Instead of running Trees 0..REFINE_TREE on every (ri, ci) grid point, scan a
 *   coarse subgrid:
 *     - C2F_MODE == 1 (checkerboard): (ri + ci) % 2 == 0  (2x fewer coarse windows)
 *     - C2F_MODE == 2 (2x2 stride):   ri % 2 == 0 && ci % 2 == 0 (4x fewer coarse windows)
 *   Any coarse window surviving past REFINE_TREE queues its immediate missing fine
 *   neighbors (4-connected for checkerboard, 8-connected for 2x2), deduplicated via
 *   a tiny stack bitset, and evaluates all queued fine neighbors batched through
 *   the full cascade (0..ntrees-1).
 *
 * Pure portable C11, zero heap allocations, zero SIMD intrinsics.
 */

#include <stddef.h>
#include <stdint.h>
#include <string.h>
#include "picornt.h"

#define MAX(a, b) ((a)>(b)?(a):(b))
#define MIN(a, b) ((a)<(b)?(a):(b))

#ifndef C2F_MODE
#define C2F_MODE 2        /* 1 = checkerboard (2x), 2 = 2x2 coarse grid (4x) */
#endif

#ifndef REFINE_TREE
#define REFINE_TREE 9     /* Tree index after which coarse survivors trigger fine neighbor eval */
#endif

#define TIER1_TREES       4
#define T1_FLUSH          256
#define T1_CAP            (T1_FLUSH + 16)
#define S3_FLUSH          1024
#define S3_CAP            (S3_FLUSH + T1_CAP)
#define MAX_GRID_DIM      2048
#define BITSET_BYTES      8192  /* Supports up to 65,536 grid cells per scale */
#define REFINE_Q_CAP      4096

#if defined(__GNUC__) || defined(__clang__)
static inline int32_t div256_floor(int32_t x)   { return x >> 8; }
static inline int32_t div65536_floor(int32_t x) { return x >> 16; }
#else
static inline int32_t div256_floor(int32_t x)   { return (int32_t)(((uint32_t)(x + (1 << 24))) >> 8) - (1 << 16); }
static inline int32_t div65536_floor(int32_t x) { return (int32_t)(((uint32_t)(x + (1 << 30))) >> 16) - (1 << 14); }
#endif

static inline void precompute_tree6_upright(
	int32_t* restrict off, const int8_t* restrict ptree, int s, int ldim)
{
	for(int idx = 1; idx < 64; ++idx)
	{
		const int8_t* tc = ptree + 4*(idx - 1);
		int dr1 = div256_floor((int32_t)tc[0] * s);
		int dc1 = div256_floor((int32_t)tc[1] * s);
		int dr2 = div256_floor((int32_t)tc[2] * s);
		int dc2 = div256_floor((int32_t)tc[3] * s);
		off[2*idx + 0] = dr1 * ldim + dc1;
		off[2*idx + 1] = dr2 * ldim + dc2;
	}
}

static inline void precompute_tree6_rotated(
	int32_t* restrict off, const int8_t* restrict ptree, int qcos, int qsin, int ldim)
{
	for(int idx = 1; idx < 64; ++idx)
	{
		const int8_t* tc = ptree + 4*(idx - 1);
		int dr1 = div65536_floor(qcos * (int32_t)tc[0] - qsin * (int32_t)tc[1]);
		int dc1 = div65536_floor(qsin * (int32_t)tc[0] + qcos * (int32_t)tc[1]);
		int dr2 = div65536_floor(qcos * (int32_t)tc[2] - qsin * (int32_t)tc[3]);
		int dc2 = div65536_floor(qsin * (int32_t)tc[2] + qcos * (int32_t)tc[3]);
		off[2*idx + 0] = dr1 * ldim + dc1;
		off[2*idx + 1] = dr2 * ldim + dc2;
	}
}

#define TREE_STEP(b, idx, off) \
	((idx) = ((idx) << 1) + ((b)[(off)[2*(idx)]] <= (b)[(off)[2*(idx) + 1]]))

static inline int eval_tree6_1x(const uint8_t* restrict b, const int32_t* restrict off)
{
	int idx = 2 + (b[off[2]] <= b[off[3]]);
	TREE_STEP(b, idx, off);
	TREE_STEP(b, idx, off);
	TREE_STEP(b, idx, off);
	TREE_STEP(b, idx, off);
	TREE_STEP(b, idx, off);
	return idx - 64;
}

static inline void eval_tree6_4x(
	const uint8_t* restrict b0, const uint8_t* restrict b1,
	const uint8_t* restrict b2, const uint8_t* restrict b3,
	const int32_t* restrict off,
	int* l0, int* l1, int* l2, int* l3)
{
	int32_t r0 = off[2], r1 = off[3];
	int i0 = 2 + (b0[r0] <= b0[r1]);
	int i1 = 2 + (b1[r0] <= b1[r1]);
	int i2 = 2 + (b2[r0] <= b2[r1]);
	int i3 = 2 + (b3[r0] <= b3[r1]);

	TREE_STEP(b0, i0, off); TREE_STEP(b1, i1, off); TREE_STEP(b2, i2, off); TREE_STEP(b3, i3, off);
	TREE_STEP(b0, i0, off); TREE_STEP(b1, i1, off); TREE_STEP(b2, i2, off); TREE_STEP(b3, i3, off);
	TREE_STEP(b0, i0, off); TREE_STEP(b1, i1, off); TREE_STEP(b2, i2, off); TREE_STEP(b3, i3, off);
	TREE_STEP(b0, i0, off); TREE_STEP(b1, i1, off); TREE_STEP(b2, i2, off); TREE_STEP(b3, i3, off);
	TREE_STEP(b0, i0, off); TREE_STEP(b1, i1, off); TREE_STEP(b2, i2, off); TREE_STEP(b3, i3, off);

	*l0 = i0 - 64; *l1 = i1 - 64; *l2 = i2 - 64; *l3 = i3 - 64;
}

static inline void eval_tree6_8x(
	const uint8_t* restrict b0, const uint8_t* restrict b1,
	const uint8_t* restrict b2, const uint8_t* restrict b3,
	const uint8_t* restrict b4, const uint8_t* restrict b5,
	const uint8_t* restrict b6, const uint8_t* restrict b7,
	const int32_t* restrict off,
	int* l0, int* l1, int* l2, int* l3,
	int* l4, int* l5, int* l6, int* l7)
{
	int32_t r0 = off[2], r1 = off[3];
	int i0 = 2 + (b0[r0] <= b0[r1]);
	int i1 = 2 + (b1[r0] <= b1[r1]);
	int i2 = 2 + (b2[r0] <= b2[r1]);
	int i3 = 2 + (b3[r0] <= b3[r1]);
	int i4 = 2 + (b4[r0] <= b4[r1]);
	int i5 = 2 + (b5[r0] <= b5[r1]);
	int i6 = 2 + (b6[r0] <= b6[r1]);
	int i7 = 2 + (b7[r0] <= b7[r1]);

	TREE_STEP(b0, i0, off); TREE_STEP(b1, i1, off); TREE_STEP(b2, i2, off); TREE_STEP(b3, i3, off);
	TREE_STEP(b4, i4, off); TREE_STEP(b5, i5, off); TREE_STEP(b6, i6, off); TREE_STEP(b7, i7, off);

	TREE_STEP(b0, i0, off); TREE_STEP(b1, i1, off); TREE_STEP(b2, i2, off); TREE_STEP(b3, i3, off);
	TREE_STEP(b4, i4, off); TREE_STEP(b5, i5, off); TREE_STEP(b6, i6, off); TREE_STEP(b7, i7, off);

	TREE_STEP(b0, i0, off); TREE_STEP(b1, i1, off); TREE_STEP(b2, i2, off); TREE_STEP(b3, i3, off);
	TREE_STEP(b4, i4, off); TREE_STEP(b5, i5, off); TREE_STEP(b6, i6, off); TREE_STEP(b7, i7, off);

	TREE_STEP(b0, i0, off); TREE_STEP(b1, i1, off); TREE_STEP(b2, i2, off); TREE_STEP(b3, i3, off);
	TREE_STEP(b4, i4, off); TREE_STEP(b5, i5, off); TREE_STEP(b6, i6, off); TREE_STEP(b7, i7, off);

	TREE_STEP(b0, i0, off); TREE_STEP(b1, i1, off); TREE_STEP(b2, i2, off); TREE_STEP(b3, i3, off);
	TREE_STEP(b4, i4, off); TREE_STEP(b5, i5, off); TREE_STEP(b6, i6, off); TREE_STEP(b7, i7, off);

	*l0 = i0 - 64; *l1 = i1 - 64; *l2 = i2 - 64; *l3 = i3 - 64;
	*l4 = i4 - 64; *l5 = i5 - 64; *l6 = i6 - 64; *l7 = i7 - 64;
}

#define DIRECT_STEP_UP(base, idx, tcodes, s, ldim) do { \
	const int8_t* _tc = (tcodes) + 4*(idx); \
	int32_t _o1 = div256_floor((int32_t)_tc[0] * (s)) * (ldim) + div256_floor((int32_t)_tc[1] * (s)); \
	int32_t _o2 = div256_floor((int32_t)_tc[2] * (s)) * (ldim) + div256_floor((int32_t)_tc[3] * (s)); \
	(idx) = ((idx) << 1) + ((base)[_o1] <= (base)[_o2]); \
} while(0)

#define DIRECT_STEP_ROT(base, idx, tcodes, qcos, qsin, ldim) do { \
	const int8_t* _tc = (tcodes) + 4*(idx); \
	int32_t _o1 = div65536_floor((qcos)*(int32_t)_tc[0] - (qsin)*(int32_t)_tc[1]) * (ldim) \
	            + div65536_floor((qsin)*(int32_t)_tc[0] + (qcos)*(int32_t)_tc[1]); \
	int32_t _o2 = div65536_floor((qcos)*(int32_t)_tc[2] - (qsin)*(int32_t)_tc[3]) * (ldim) \
	            + div65536_floor((qsin)*(int32_t)_tc[2] + (qcos)*(int32_t)_tc[3]); \
	(idx) = ((idx) << 1) + ((base)[_o1] <= (base)[_o2]); \
} while(0)

static inline int eval_tree6_direct_up_1x(
	const uint8_t* restrict base, const int8_t* restrict ptree, int s, int ldim)
{
	const int8_t* tcodes = ptree - 4;
	int idx = 1;
	DIRECT_STEP_UP(base, idx, tcodes, s, ldim);
	DIRECT_STEP_UP(base, idx, tcodes, s, ldim);
	DIRECT_STEP_UP(base, idx, tcodes, s, ldim);
	DIRECT_STEP_UP(base, idx, tcodes, s, ldim);
	DIRECT_STEP_UP(base, idx, tcodes, s, ldim);
	DIRECT_STEP_UP(base, idx, tcodes, s, ldim);
	return idx - 64;
}

static inline int eval_tree6_direct_rot_1x(
	const uint8_t* restrict base, const int8_t* restrict ptree, int qcos, int qsin, int ldim)
{
	const int8_t* tcodes = ptree - 4;
	int idx = 1;
	DIRECT_STEP_ROT(base, idx, tcodes, qcos, qsin, ldim);
	DIRECT_STEP_ROT(base, idx, tcodes, qcos, qsin, ldim);
	DIRECT_STEP_ROT(base, idx, tcodes, qcos, qsin, ldim);
	DIRECT_STEP_ROT(base, idx, tcodes, qcos, qsin, ldim);
	DIRECT_STEP_ROT(base, idx, tcodes, qcos, qsin, ldim);
	DIRECT_STEP_ROT(base, idx, tcodes, qcos, qsin, ldim);
	return idx - 64;
}

static inline void eval_tree6_direct_up_2x(
	const uint8_t* restrict b0, const uint8_t* restrict b1,
	const int8_t* restrict ptree, int s, int ldim,
	int* l0, int* l1)
{
	const int8_t* tcodes = ptree - 4;
	int32_t r0 = div256_floor((int32_t)ptree[0] * s) * ldim + div256_floor((int32_t)ptree[1] * s);
	int32_t r1 = div256_floor((int32_t)ptree[2] * s) * ldim + div256_floor((int32_t)ptree[3] * s);
	int i0 = 2 + (b0[r0] <= b0[r1]);
	int i1 = 2 + (b1[r0] <= b1[r1]);

	DIRECT_STEP_UP(b0, i0, tcodes, s, ldim); DIRECT_STEP_UP(b1, i1, tcodes, s, ldim);
	DIRECT_STEP_UP(b0, i0, tcodes, s, ldim); DIRECT_STEP_UP(b1, i1, tcodes, s, ldim);
	DIRECT_STEP_UP(b0, i0, tcodes, s, ldim); DIRECT_STEP_UP(b1, i1, tcodes, s, ldim);
	DIRECT_STEP_UP(b0, i0, tcodes, s, ldim); DIRECT_STEP_UP(b1, i1, tcodes, s, ldim);
	DIRECT_STEP_UP(b0, i0, tcodes, s, ldim); DIRECT_STEP_UP(b1, i1, tcodes, s, ldim);
	*l0 = i0 - 64; *l1 = i1 - 64;
}

static inline void eval_tree6_direct_rot_2x(
	const uint8_t* restrict b0, const uint8_t* restrict b1,
	const int8_t* restrict ptree, int qcos, int qsin, int ldim,
	int* l0, int* l1)
{
	const int8_t* tcodes = ptree - 4;
	int32_t r0 = div65536_floor(qcos*(int32_t)ptree[0] - qsin*(int32_t)ptree[1]) * ldim
	           + div65536_floor(qsin*(int32_t)ptree[0] + qcos*(int32_t)ptree[1]);
	int32_t r1 = div65536_floor(qcos*(int32_t)ptree[2] - qsin*(int32_t)ptree[3]) * ldim
	           + div65536_floor(qsin*(int32_t)ptree[2] + qcos*(int32_t)ptree[3]);
	int i0 = 2 + (b0[r0] <= b0[r1]);
	int i1 = 2 + (b1[r0] <= b1[r1]);

	DIRECT_STEP_ROT(b0, i0, tcodes, qcos, qsin, ldim); DIRECT_STEP_ROT(b1, i1, tcodes, qcos, qsin, ldim);
	DIRECT_STEP_ROT(b0, i0, tcodes, qcos, qsin, ldim); DIRECT_STEP_ROT(b1, i1, tcodes, qcos, qsin, ldim);
	DIRECT_STEP_ROT(b0, i0, tcodes, qcos, qsin, ldim); DIRECT_STEP_ROT(b1, i1, tcodes, qcos, qsin, ldim);
	DIRECT_STEP_ROT(b0, i0, tcodes, qcos, qsin, ldim); DIRECT_STEP_ROT(b1, i1, tcodes, qcos, qsin, ldim);
	DIRECT_STEP_ROT(b0, i0, tcodes, qcos, qsin, ldim); DIRECT_STEP_ROT(b1, i1, tcodes, qcos, qsin, ldim);
	*l0 = i0 - 64; *l1 = i1 - 64;
}

/* Batch carries pixel offset bp, score bq, and packed grid index bg ((ri<<16)|ci). */
static int apply_precomp_tree_g(
	int n,
	uint32_t* restrict bp, uint32_t* restrict bg, float* restrict bq,
	const uint8_t* restrict pix,
	const int32_t* restrict off, const float* restrict lut, float thr)
{
	if(thr <= -14.5f)
	{
		int any_rej = 0;
		int k = 0;
		for(; k + 7 < n; k += 8)
		{
			int l0, l1, l2, l3, l4, l5, l6, l7;
			eval_tree6_8x(pix + bp[k+0], pix + bp[k+1], pix + bp[k+2], pix + bp[k+3],
			              pix + bp[k+4], pix + bp[k+5], pix + bp[k+6], pix + bp[k+7],
			              off, &l0, &l1, &l2, &l3, &l4, &l5, &l6, &l7);
			float q0 = bq[k+0] + lut[l0], q1 = bq[k+1] + lut[l1];
			float q2 = bq[k+2] + lut[l2], q3 = bq[k+3] + lut[l3];
			float q4 = bq[k+4] + lut[l4], q5 = bq[k+5] + lut[l5];
			float q6 = bq[k+6] + lut[l6], q7 = bq[k+7] + lut[l7];
			bq[k+0] = q0; bq[k+1] = q1; bq[k+2] = q2; bq[k+3] = q3;
			bq[k+4] = q4; bq[k+5] = q5; bq[k+6] = q6; bq[k+7] = q7;
			any_rej |= (q0 <= thr) | (q1 <= thr) | (q2 <= thr) | (q3 <= thr)
			         | (q4 <= thr) | (q5 <= thr) | (q6 <= thr) | (q7 <= thr);
		}
		for(; k + 3 < n; k += 4)
		{
			int l0, l1, l2, l3;
			eval_tree6_4x(pix + bp[k+0], pix + bp[k+1], pix + bp[k+2], pix + bp[k+3],
			              off, &l0, &l1, &l2, &l3);
			float q0 = bq[k+0] + lut[l0], q1 = bq[k+1] + lut[l1];
			float q2 = bq[k+2] + lut[l2], q3 = bq[k+3] + lut[l3];
			bq[k+0] = q0; bq[k+1] = q1; bq[k+2] = q2; bq[k+3] = q3;
			any_rej |= (q0 <= thr) | (q1 <= thr) | (q2 <= thr) | (q3 <= thr);
		}
		for(; k < n; ++k)
		{
			float q0 = bq[k] + lut[eval_tree6_1x(pix + bp[k], off)];
			bq[k] = q0;
			any_rej |= (q0 <= thr);
		}
		if(!any_rej)
			return n;

		int out = 0;
		for(int j = 0; j < n; ++j)
		{
			int keep = (bq[j] > thr);
			bp[out] = bp[j]; bg[out] = bg[j]; bq[out] = bq[j];
			out += keep;
		}
		return out;
	}
	else
	{
		int out = 0;
		int k = 0;
		for(; k + 7 < n; k += 8)
		{
			int l0, l1, l2, l3, l4, l5, l6, l7;
			eval_tree6_8x(pix + bp[k+0], pix + bp[k+1], pix + bp[k+2], pix + bp[k+3],
			              pix + bp[k+4], pix + bp[k+5], pix + bp[k+6], pix + bp[k+7],
			              off, &l0, &l1, &l2, &l3, &l4, &l5, &l6, &l7);
			float q0 = bq[k+0] + lut[l0]; bp[out] = bp[k+0]; bg[out] = bg[k+0]; bq[out] = q0; out += (q0 > thr);
			float q1 = bq[k+1] + lut[l1]; bp[out] = bp[k+1]; bg[out] = bg[k+1]; bq[out] = q1; out += (q1 > thr);
			float q2 = bq[k+2] + lut[l2]; bp[out] = bp[k+2]; bg[out] = bg[k+2]; bq[out] = q2; out += (q2 > thr);
			float q3 = bq[k+3] + lut[l3]; bp[out] = bp[k+3]; bg[out] = bg[k+3]; bq[out] = q3; out += (q3 > thr);
			float q4 = bq[k+4] + lut[l4]; bp[out] = bp[k+4]; bg[out] = bg[k+4]; bq[out] = q4; out += (q4 > thr);
			float q5 = bq[k+5] + lut[l5]; bp[out] = bp[k+5]; bg[out] = bg[k+5]; bq[out] = q5; out += (q5 > thr);
			float q6 = bq[k+6] + lut[l6]; bp[out] = bp[k+6]; bg[out] = bg[k+6]; bq[out] = q6; out += (q6 > thr);
			float q7 = bq[k+7] + lut[l7]; bp[out] = bp[k+7]; bg[out] = bg[k+7]; bq[out] = q7; out += (q7 > thr);
		}
		for(; k + 3 < n; k += 4)
		{
			int l0, l1, l2, l3;
			eval_tree6_4x(pix + bp[k+0], pix + bp[k+1], pix + bp[k+2], pix + bp[k+3],
			              off, &l0, &l1, &l2, &l3);
			float q0 = bq[k+0] + lut[l0]; bp[out] = bp[k+0]; bg[out] = bg[k+0]; bq[out] = q0; out += (q0 > thr);
			float q1 = bq[k+1] + lut[l1]; bp[out] = bp[k+1]; bg[out] = bg[k+1]; bq[out] = q1; out += (q1 > thr);
			float q2 = bq[k+2] + lut[l2]; bp[out] = bp[k+2]; bg[out] = bg[k+2]; bq[out] = q2; out += (q2 > thr);
			float q3 = bq[k+3] + lut[l3]; bp[out] = bp[k+3]; bg[out] = bg[k+3]; bq[out] = q3; out += (q3 > thr);
		}
		for(; k < n; ++k)
		{
			float q0 = bq[k] + lut[eval_tree6_1x(pix + bp[k], off)];
			bp[out] = bp[k]; bg[out] = bg[k]; bq[out] = q0; out += (q0 > thr);
		}
		return out;
	}
}

typedef struct {
	int n_rows, n_cols;
	const float* row_r;
	const float* col_c;
	const int32_t* row_ir;
	const int32_t* col_ic;
	uint8_t* visited;      /* bitset of already-queued fine neighbors */
	uint32_t* ref_pix;
	uint32_t* ref_g;
	int nref;
	int enable_refine;
} RefineCtx;

static inline void enqueue_neighbor(RefineCtx* ctx, int ri, int ci, int ldim)
{
	if(ri < 0 || ri >= ctx->n_rows || ci < 0 || ci >= ctx->n_cols)
		return;
#if C2F_MODE == 1
	if(((ri + ci) & 1) == 0) return; /* already evaluated on checkerboard */
#else
	if(((ri | ci) & 1) == 0) return; /* already evaluated on 2x2 coarse grid */
#endif
	int idx = ri * ctx->n_cols + ci;
	uint8_t mask = (uint8_t)(1u << (idx & 7));
	if(ctx->visited[idx >> 3] & mask)
		return;
	ctx->visited[idx >> 3] |= mask;
	if(ctx->nref < REFINE_Q_CAP)
	{
		ctx->ref_pix[ctx->nref] = (uint32_t)ctx->row_ir[ri] * (uint32_t)ldim + (uint32_t)ctx->col_ic[ci];
		ctx->ref_g[ctx->nref] = ((uint32_t)ri << 16) | (uint32_t)ci;
		ctx->nref++;
	}
}

static inline void enqueue_neighbors_for_cell(RefineCtx* ctx, uint32_t g, int ldim)
{
	int ri = (int)(g >> 16);
	int ci = (int)(g & 0xFFFFu);
#if C2F_MODE == 1
	enqueue_neighbor(ctx, ri - 1, ci, ldim);
	enqueue_neighbor(ctx, ri + 1, ci, ldim);
	enqueue_neighbor(ctx, ri, ci - 1, ldim);
	enqueue_neighbor(ctx, ri, ci + 1, ldim);
#else
	enqueue_neighbor(ctx, ri - 1, ci - 1, ldim);
	enqueue_neighbor(ctx, ri - 1, ci,     ldim);
	enqueue_neighbor(ctx, ri - 1, ci + 1, ldim);
	enqueue_neighbor(ctx, ri,     ci - 1, ldim);
	enqueue_neighbor(ctx, ri,     ci + 1, ldim);
	enqueue_neighbor(ctx, ri + 1, ci - 1, ldim);
	enqueue_neighbor(ctx, ri + 1, ci,     ldim);
	enqueue_neighbor(ctx, ri + 1, ci + 1, ldim);
#endif
}

static void flush_tier2(
	int n,
	uint32_t* restrict bp, uint32_t* restrict bg, float* restrict bq,
	const uint8_t* restrict pix,
	const int8_t* restrict cascade_trees,
	int start_ti, int ntrees,
	int is_rot, int is, int qcos, int qsin, int ldim, float s,
	RefineCtx* rctx,
	float* restrict rcsq, int* restrict ndetections, int maxndetections)
{
	const int tree_stride = 512;
	int32_t tmp_off[128];

	int ti = start_ti;
	const int8_t* ptree = cascade_trees + ti * tree_stride;
	int triggered = !rctx->enable_refine;

	while(n >= 4 && ti < ntrees)
	{
		if(!triggered && ti >= REFINE_TREE)
		{
			for(int k = 0; k < n; ++k)
				enqueue_neighbors_for_cell(rctx, bg[k], ldim);
			triggered = 1;
		}

		if(is_rot)
			precompute_tree6_rotated(tmp_off, ptree, qcos, qsin, ldim);
		else
			precompute_tree6_upright(tmp_off, ptree, is, ldim);

		const float* restrict lut = (const float*)(ptree + 252);
		const float thr = *(const float*)(ptree + 508);
		n = apply_precomp_tree_g(n, bp, bg, bq, pix, tmp_off, lut, thr);
		ti++;
		ptree += tree_stride;
	}

	while(n >= 2 && ti < ntrees)
	{
		if(!triggered && ti >= REFINE_TREE)
		{
			for(int k = 0; k < n; ++k)
				enqueue_neighbors_for_cell(rctx, bg[k], ldim);
			triggered = 1;
		}

		const float* restrict lut = (const float*)(ptree + 252);
		const float thr = *(const float*)(ptree + 508);

		int l0, l1;
		if(!is_rot)
			eval_tree6_direct_up_2x(pix + bp[0], pix + bp[1], ptree, is, ldim, &l0, &l1);
		else
			eval_tree6_direct_rot_2x(pix + bp[0], pix + bp[1], ptree, qcos, qsin, ldim, &l0, &l1);

		float q0 = bq[0] + lut[l0];
		float q1 = bq[1] + lut[l1];
		int out = 0;
		bp[out] = bp[0]; bg[out] = bg[0]; bq[out] = q0; out += (q0 > thr);
		bp[out] = bp[1]; bg[out] = bg[1]; bq[out] = q1; out += (q1 > thr);

		if(n == 3)
		{
			int l2 = !is_rot
				? eval_tree6_direct_up_1x(pix + bp[2], ptree, is, ldim)
				: eval_tree6_direct_rot_1x(pix + bp[2], ptree, qcos, qsin, ldim);
			float q2 = bq[2] + lut[l2];
			bp[out] = bp[2]; bg[out] = bg[2]; bq[out] = q2; out += (q2 > thr);
		}
		n = out;
		ti++;
		ptree += tree_stride;
	}

	if(n == 1)
	{
		const uint8_t* restrict base = pix + bp[0];
		float acc = bq[0];
		float thr = *(const float*)(cascade_trees + (ti - 1) * tree_stride + 508);
		const int8_t* pt = cascade_trees + ti * tree_stride;
		int passed = 1;

		for(int i = ti; i < ntrees; ++i)
		{
			if(!triggered && i >= REFINE_TREE)
			{
				enqueue_neighbors_for_cell(rctx, bg[0], ldim);
				triggered = 1;
			}
			const float* lut = (const float*)(pt + 252);
			thr = *(const float*)(pt + 508);
			int lf = !is_rot
				? eval_tree6_direct_up_1x(base, pt, is, ldim)
				: eval_tree6_direct_rot_1x(base, pt, qcos, qsin, ldim);
			acc += lut[lf];
			if(acc <= thr) { passed = 0; break; }
			pt += tree_stride;
		}

		if(passed)
		{
			if(!triggered) enqueue_neighbors_for_cell(rctx, bg[0], ldim);
			if(*ndetections < maxndetections)
			{
				int ri = (int)(bg[0] >> 16);
				int ci = (int)(bg[0] & 0xFFFFu);
				int nd = (*ndetections)++;
				rcsq[4*nd + 0] = rctx->row_r[ri];
				rcsq[4*nd + 1] = rctx->col_c[ci];
				rcsq[4*nd + 2] = s;
				rcsq[4*nd + 3] = acc - thr;
			}
		}
	}
	else if(n > 1)
	{
		float thr = *(const float*)(cascade_trees + (ntrees - 1) * tree_stride + 508);
		for(int k = 0; k < n; ++k)
		{
			if(!triggered) enqueue_neighbors_for_cell(rctx, bg[k], ldim);
			if(*ndetections < maxndetections)
			{
				int ri = (int)(bg[k] >> 16);
				int ci = (int)(bg[k] & 0xFFFFu);
				int nd = (*ndetections)++;
				rcsq[4*nd + 0] = rctx->row_r[ri];
				rcsq[4*nd + 1] = rctx->col_c[ci];
				rcsq[4*nd + 2] = s;
				rcsq[4*nd + 3] = bq[k] - thr;
			}
		}
	}
}

static inline void flush_tier1(
	int n1,
	uint32_t* restrict t1_pix, uint32_t* restrict t1_g, float* restrict t1_q,
	uint32_t* restrict s3_pix, uint32_t* restrict s3_g, float* restrict s3_q, int* restrict ns3,
	const uint8_t* restrict pix,
	const int8_t* restrict cascade_trees,
	int t1_end, int ntrees,
	int32_t t1_offs[][128], uint8_t* restrict t1_ready,
	int is_rot, int is, int qcos, int qsin, int ldim, float s,
	RefineCtx* rctx,
	float* restrict rcsq, int* restrict ndetections, int maxndetections)
{
	const int tree_stride = 512;
	int n = n1;
	for(int ti = 1; ti < t1_end && n > 0; ++ti)
	{
		const int8_t* ptree = cascade_trees + ti * tree_stride;
		if(!t1_ready[ti])
		{
			if(is_rot)
				precompute_tree6_rotated(t1_offs[ti], ptree, qcos, qsin, ldim);
			else
				precompute_tree6_upright(t1_offs[ti], ptree, is, ldim);
			t1_ready[ti] = 1;
		}
		const float* restrict lut = (const float*)(ptree + 252);
		const float thr = *(const float*)(ptree + 508);
		n = apply_precomp_tree_g(n, t1_pix, t1_g, t1_q, pix, t1_offs[ti], lut, thr);
	}

	if(n > 0)
	{
		int dst = *ns3;
		for(int k = 0; k < n; ++k)
		{
			s3_pix[dst] = t1_pix[k];
			s3_g[dst] = t1_g[k];
			s3_q[dst] = t1_q[k];
			dst++;
		}
		*ns3 = dst;

		if(dst >= S3_FLUSH)
		{
			flush_tier2(dst, s3_pix, s3_g, s3_q,
			            pix, cascade_trees, t1_end, ntrees,
			            is_rot, is, qcos, qsin, ldim, s, rctx,
			            rcsq, ndetections, maxndetections);
			*ns3 = 0;
		}
	}
}

int run_cascade(void* cascade, float* o, int r, int c, int s, void* vppixels, int nrows, int ncols, int ldim)
{
	const uint8_t* pixels = (const uint8_t*)vppixels;
	int tdepth = ((int*)cascade)[2];
	int ntrees = ((int*)cascade)[3];
	r = r*256; c = c*256;
	if( (r+128*s)/256>=nrows || (r-128*s)/256<0 || (c+128*s)/256>=ncols || (c-128*s)/256<0 )
		return -1;
	int offset = ((1<<tdepth)-1)*(int)sizeof(int32_t) + (1<<tdepth)*(int)sizeof(float) + (int)sizeof(float);
	const int8_t* ptree = (const int8_t*)cascade + 2*sizeof(float) + 2*sizeof(int);
	float acc = 0.0f, thr = 0.0f;
	for(int i=0; i<ntrees; ++i)
	{
		const int8_t* tcodes = ptree - 4;
		const float* lut = (const float*)(ptree + ((1<<tdepth)-1)*sizeof(int32_t));
		thr = *(const float*)(ptree + ((1<<tdepth)-1)*sizeof(int32_t) + (1<<tdepth)*sizeof(float));
		int idx = 1;
		for(int j=0; j<tdepth; ++j)
			idx = 2*idx + (pixels[(r+tcodes[4*idx+0]*s)/256*ldim+(c+tcodes[4*idx+1]*s)/256]<=pixels[(r+tcodes[4*idx+2]*s)/256*ldim+(c+tcodes[4*idx+3]*s)/256]);
		acc += lut[idx-(1<<tdepth)];
		if(acc<=thr) return -1;
		ptree += offset;
	}
	*o = acc - thr;
	return +1;
}

int run_rotated_cascade(void* cascade, float* o, int r, int c, int s, float a, void* vppixels, int nrows, int ncols, int ldim)
{
	static const int qcostable[32+1] = {256, 251, 236, 212, 181, 142, 97, 49, 0, -49, -97, -142, -181, -212, -236, -251, -256, -251, -236, -212, -181, -142, -97, -49, 0, 49, 97, 142, 181, 212, 236, 251, 256};
	static const int qsintable[32+1] = {0, 49, 97, 142, 181, 212, 236, 251, 256, 251, 236, 212, 181, 142, 97, 49, 0, -49, -97, -142, -181, -212, -236, -251, -256, -251, -236, -212, -181, -142, -97, -49, 0};
	const uint8_t* pixels = (const uint8_t*)vppixels;
	int tdepth = ((int*)cascade)[2];
	int ntrees = ((int*)cascade)[3];
	r = r*65536; c = c*65536;
	if( (r+46341*s)/65536>=nrows || (r-46341*s)/65536<0 || (c+46341*s)/65536>=ncols || (c-46341*s)/65536<0 )
		return -1;
	int offset = ((1<<tdepth)-1)*(int)sizeof(int32_t) + (1<<tdepth)*(int)sizeof(float) + (int)sizeof(float);
	const int8_t* ptree = (const int8_t*)cascade + 2*sizeof(float) + 2*sizeof(int);
	float acc = 0.0f, thr = 0.0f;
	int qsin = s*qsintable[(int)(32*a)];
	int qcos = s*qcostable[(int)(32*a)];
	for(int i=0; i<ntrees; ++i)
	{
		const int8_t* tcodes = ptree - 4;
		const float* lut = (const float*)(ptree + ((1<<tdepth)-1)*sizeof(int32_t));
		thr = *(const float*)(ptree + ((1<<tdepth)-1)*sizeof(int32_t) + (1<<tdepth)*sizeof(float));
		int idx = 1;
		for(int j=0; j<tdepth; ++j)
		{
			int r1 = (r + qcos*tcodes[4*idx+0] - qsin*tcodes[4*idx+1])/65536;
			int c1 = (c + qsin*tcodes[4*idx+0] + qcos*tcodes[4*idx+1])/65536;
			int r2 = (r + qcos*tcodes[4*idx+2] - qsin*tcodes[4*idx+3])/65536;
			int c2 = (c + qsin*tcodes[4*idx+2] + qcos*tcodes[4*idx+3])/65536;
			idx = 2*idx + (pixels[r1*ldim+c1]<=pixels[r2*ldim+c2]);
		}
		acc += lut[idx-(1<<tdepth)];
		if(acc<=thr) return -1;
		ptree += offset;
	}
	*o = acc - thr;
	return +1;
}

int find_objects
(
	float rcsq[], int maxndetections,
	void* cascade, float angle,
	void* pixels, int nrows, int ncols, int ldim,
	float scalefactor, float stridefactor, float minsize, float maxsize
)
{
	static const int qcostable[32+1] = {256, 251, 236, 212, 181, 142, 97, 49, 0, -49, -97, -142, -181, -212, -236, -251, -256, -251, -236, -212, -181, -142, -97, -49, 0, 49, 97, 142, 181, 212, 236, 251, 256};
	static const int qsintable[32+1] = {0, 49, 97, 142, 181, 212, 236, 251, 256, 251, 236, 212, 181, 142, 97, 49, 0, -49, -97, -142, -181, -212, -236, -251, -256, -251, -236, -212, -181, -142, -97, -49, 0};

	const uint8_t* restrict pix = (const uint8_t*)pixels;
	int tdepth = ((int*)cascade)[2];
	int ntrees = ((int*)cascade)[3];

	if(tdepth != 6 || ntrees <= 0 || (uint64_t)nrows * (uint64_t)ldim > 0x7FFFFFFFu)
	{
		float s = minsize;
		int ndetections = 0;
		while(s <= maxsize)
		{
			float dr = MAX(stridefactor*s, 1.0f);
			float dc = dr;
			for(float r=s/2+1; r<=nrows-s/2-1; r+=dr)
				for(float c=s/2+1; c<=ncols-s/2-1; c+=dc)
				{
					float q;
					int t = (0.0f == angle)
						? run_cascade(cascade, &q, (int)r, (int)c, (int)s, pixels, nrows, ncols, ldim)
						: run_rotated_cascade(cascade, &q, (int)r, (int)c, (int)s, angle, pixels, nrows, ncols, ldim);
					if(t == 1 && ndetections < maxndetections)
					{
						rcsq[4*ndetections+0] = r;
						rcsq[4*ndetections+1] = c;
						rcsq[4*ndetections+2] = s;
						rcsq[4*ndetections+3] = q;
						++ndetections;
					}
				}
			s *= scalefactor;
		}
		return ndetections;
	}

	const int8_t* cascade_trees = (const int8_t*)cascade + 16;
	int t1_end = ntrees < TIER1_TREES ? ntrees : TIER1_TREES;

	const float* restrict lut0 = (const float*)(cascade_trees + 252);
	const float thr0 = *(const float*)(cascade_trees + 508);
	uint64_t pass_mask0 = 0;
	for(int lf = 0; lf < 64; ++lf)
		if(lut0[lf] > thr0)
			pass_mask0 |= ((uint64_t)1 << lf);

	int32_t t1_offs[TIER1_TREES][128];
	uint8_t t1_ready[TIER1_TREES];

	uint32_t t1_pix[T1_CAP], t1_g[T1_CAP];
	float    t1_q[T1_CAP];

	uint32_t s3_pix[S3_CAP], s3_g[S3_CAP];
	float    s3_q[S3_CAP];

	float   row_r[MAX_GRID_DIM], col_c[MAX_GRID_DIM];
	int32_t row_ir[MAX_GRID_DIM], col_ic[MAX_GRID_DIM];
	uint8_t visited[BITSET_BYTES];
	uint32_t ref_pix[REFINE_Q_CAP], ref_g[REFINE_Q_CAP];

	int ndetections = 0;
	float s = minsize;
	int is_rot = (angle != 0.0f);
	int aidx = is_rot ? (int)(32.0f * angle) : 0;

	while(s <= maxsize)
	{
		int is = (int)s;
		float dr = MAX(stridefactor*s, 1.0f);
		float dc = dr;

		int qcos = is_rot ? is * qcostable[aidx] : 0;
		int qsin = is_rot ? is * qsintable[aidx] : 0;

		int safe_min = is_rot ? ((46341 * is + 65535) / 65536) : ((128 * is + 255) / 256);
		int safe_max_r = is_rot ? (nrows - 1 - (46341 * is) / 65536) : (nrows - 1 - (128 * is) / 256);
		int safe_max_c = is_rot ? (ncols - 1 - (46341 * is) / 65536) : (ncols - 1 - (128 * is) / 256);

		float r_end = (float)nrows - s/2 - 1;
		float c_end = (float)ncols - s/2 - 1;

		int n_rows = 0, n_cols = 0;
		for(float r = s/2 + 1; r <= r_end && n_rows < MAX_GRID_DIM; r += dr)
		{
			int ir = (int)r;
			if(ir < safe_min) continue;
			if(ir > safe_max_r) break;
			row_r[n_rows] = r;
			row_ir[n_rows] = ir;
			n_rows++;
		}
		for(float c = s/2 + 1; c <= c_end && n_cols < MAX_GRID_DIM; c += dc)
		{
			int ic = (int)c;
			if(ic < safe_min) continue;
			if(ic > safe_max_c) break;
			col_c[n_cols] = c;
			col_ic[n_cols] = ic;
			n_cols++;
		}

		if(n_rows == 0 || n_cols == 0)
		{
			s = scalefactor * s;
			continue;
		}

		/* Use coarse-to-fine when grid fits in bitset and has at least 4x4 windows */
		int use_c2f = (n_rows >= 4 && n_cols >= 4 && (n_rows * n_cols) <= BITSET_BYTES * 8);
		if(use_c2f)
			memset(visited, 0, (size_t)((n_rows * n_cols + 7) >> 3));

		RefineCtx rctx = {
			n_rows, n_cols, row_r, col_c, row_ir, col_ic,
			visited, ref_pix, ref_g, 0, use_c2f
		};

		for(int i = 0; i < t1_end; ++i) t1_ready[i] = 0;
		if(is_rot)
			precompute_tree6_rotated(t1_offs[0], cascade_trees, qcos, qsin, ldim);
		else
			precompute_tree6_upright(t1_offs[0], cascade_trees, is, ldim);
		t1_ready[0] = 1;
		const int32_t* restrict off0 = t1_offs[0];

		int n1 = 0, ns3 = 0;

		/* PASS 1: Coarse subgrid scan (or full scan if grid is tiny) */
		int r_step = (use_c2f && C2F_MODE == 2) ? 2 : 1;
		int c_step = use_c2f ? 2 : 1;

		for(int ri = 0; ri < n_rows; ri += r_step)
		{
			uint32_t row_off = (uint32_t)row_ir[ri] * (uint32_t)ldim;
			const uint8_t* restrict row_ptr = pix + row_off;
			uint32_t rg = (uint32_t)ri << 16;

			int c_start = (use_c2f && C2F_MODE == 1) ? (ri & 1) : 0;
			int ci = c_start;

			for(; ci + 7*c_step < n_cols; ci += 8*c_step)
			{
				int c0 = ci,          c1 = ci + c_step,   c2 = ci + 2*c_step, c3 = ci + 3*c_step;
				int c4 = ci + 4*c_step, c5 = ci + 5*c_step, c6 = ci + 6*c_step, c7 = ci + 7*c_step;
				int l0, l1, l2, l3, l4, l5, l6, l7;
				eval_tree6_8x(row_ptr + col_ic[c0], row_ptr + col_ic[c1],
				              row_ptr + col_ic[c2], row_ptr + col_ic[c3],
				              row_ptr + col_ic[c4], row_ptr + col_ic[c5],
				              row_ptr + col_ic[c6], row_ptr + col_ic[c7],
				              off0, &l0, &l1, &l2, &l3, &l4, &l5, &l6, &l7);

				t1_pix[n1] = row_off + (uint32_t)col_ic[c0]; t1_g[n1] = rg | (uint32_t)c0; t1_q[n1] = lut0[l0]; n1 += (int)((pass_mask0 >> l0) & 1);
				t1_pix[n1] = row_off + (uint32_t)col_ic[c1]; t1_g[n1] = rg | (uint32_t)c1; t1_q[n1] = lut0[l1]; n1 += (int)((pass_mask0 >> l1) & 1);
				t1_pix[n1] = row_off + (uint32_t)col_ic[c2]; t1_g[n1] = rg | (uint32_t)c2; t1_q[n1] = lut0[l2]; n1 += (int)((pass_mask0 >> l2) & 1);
				t1_pix[n1] = row_off + (uint32_t)col_ic[c3]; t1_g[n1] = rg | (uint32_t)c3; t1_q[n1] = lut0[l3]; n1 += (int)((pass_mask0 >> l3) & 1);
				t1_pix[n1] = row_off + (uint32_t)col_ic[c4]; t1_g[n1] = rg | (uint32_t)c4; t1_q[n1] = lut0[l4]; n1 += (int)((pass_mask0 >> l4) & 1);
				t1_pix[n1] = row_off + (uint32_t)col_ic[c5]; t1_g[n1] = rg | (uint32_t)c5; t1_q[n1] = lut0[l5]; n1 += (int)((pass_mask0 >> l5) & 1);
				t1_pix[n1] = row_off + (uint32_t)col_ic[c6]; t1_g[n1] = rg | (uint32_t)c6; t1_q[n1] = lut0[l6]; n1 += (int)((pass_mask0 >> l6) & 1);
				t1_pix[n1] = row_off + (uint32_t)col_ic[c7]; t1_g[n1] = rg | (uint32_t)c7; t1_q[n1] = lut0[l7]; n1 += (int)((pass_mask0 >> l7) & 1);

				if(n1 >= T1_FLUSH)
				{
					flush_tier1(n1, t1_pix, t1_g, t1_q, s3_pix, s3_g, s3_q, &ns3,
					            pix, cascade_trees, t1_end, ntrees,
					            t1_offs, t1_ready, is_rot, is, qcos, qsin, ldim, s, &rctx,
					            rcsq, &ndetections, maxndetections);
					n1 = 0;
				}
			}
			for(; ci + 3*c_step < n_cols; ci += 4*c_step)
			{
				int c0 = ci, c1 = ci + c_step, c2 = ci + 2*c_step, c3 = ci + 3*c_step;
				int l0, l1, l2, l3;
				eval_tree6_4x(row_ptr + col_ic[c0], row_ptr + col_ic[c1],
				              row_ptr + col_ic[c2], row_ptr + col_ic[c3],
				              off0, &l0, &l1, &l2, &l3);

				t1_pix[n1] = row_off + (uint32_t)col_ic[c0]; t1_g[n1] = rg | (uint32_t)c0; t1_q[n1] = lut0[l0]; n1 += (int)((pass_mask0 >> l0) & 1);
				t1_pix[n1] = row_off + (uint32_t)col_ic[c1]; t1_g[n1] = rg | (uint32_t)c1; t1_q[n1] = lut0[l1]; n1 += (int)((pass_mask0 >> l1) & 1);
				t1_pix[n1] = row_off + (uint32_t)col_ic[c2]; t1_g[n1] = rg | (uint32_t)c2; t1_q[n1] = lut0[l2]; n1 += (int)((pass_mask0 >> l2) & 1);
				t1_pix[n1] = row_off + (uint32_t)col_ic[c3]; t1_g[n1] = rg | (uint32_t)c3; t1_q[n1] = lut0[l3]; n1 += (int)((pass_mask0 >> l3) & 1);

				if(n1 >= T1_FLUSH)
				{
					flush_tier1(n1, t1_pix, t1_g, t1_q, s3_pix, s3_g, s3_q, &ns3,
					            pix, cascade_trees, t1_end, ntrees,
					            t1_offs, t1_ready, is_rot, is, qcos, qsin, ldim, s, &rctx,
					            rcsq, &ndetections, maxndetections);
					n1 = 0;
				}
			}
			for(; ci < n_cols; ci += c_step)
			{
				int l0 = eval_tree6_1x(row_ptr + col_ic[ci], off0);
				t1_pix[n1] = row_off + (uint32_t)col_ic[ci]; t1_g[n1] = rg | (uint32_t)ci; t1_q[n1] = lut0[l0]; n1 += (int)((pass_mask0 >> l0) & 1);
				if(n1 >= T1_FLUSH)
				{
					flush_tier1(n1, t1_pix, t1_g, t1_q, s3_pix, s3_g, s3_q, &ns3,
					            pix, cascade_trees, t1_end, ntrees,
					            t1_offs, t1_ready, is_rot, is, qcos, qsin, ldim, s, &rctx,
					            rcsq, &ndetections, maxndetections);
					n1 = 0;
				}
			}
		}

		if(n1 > 0)
		{
			flush_tier1(n1, t1_pix, t1_g, t1_q, s3_pix, s3_g, s3_q, &ns3,
			            pix, cascade_trees, t1_end, ntrees,
			            t1_offs, t1_ready, is_rot, is, qcos, qsin, ldim, s, &rctx,
			            rcsq, &ndetections, maxndetections);
			n1 = 0;
		}
		if(ns3 > 0)
		{
			flush_tier2(ns3, s3_pix, s3_g, s3_q,
			            pix, cascade_trees, t1_end, ntrees,
			            is_rot, is, qcos, qsin, ldim, s, &rctx,
			            rcsq, &ndetections, maxndetections);
			ns3 = 0;
		}

		/* PASS 2: Evaluate all queued fine neighbors batched through Trees 0..ntrees-1 */
		if(rctx.nref > 0)
		{
			rctx.enable_refine = 0;
			int k = 0;
			for(; k + 7 < rctx.nref; k += 8)
			{
				int l0, l1, l2, l3, l4, l5, l6, l7;
				eval_tree6_8x(pix + ref_pix[k+0], pix + ref_pix[k+1], pix + ref_pix[k+2], pix + ref_pix[k+3],
				              pix + ref_pix[k+4], pix + ref_pix[k+5], pix + ref_pix[k+6], pix + ref_pix[k+7],
				              off0, &l0, &l1, &l2, &l3, &l4, &l5, &l6, &l7);
				t1_pix[n1] = ref_pix[k+0]; t1_g[n1] = ref_g[k+0]; t1_q[n1] = lut0[l0]; n1 += (int)((pass_mask0 >> l0) & 1);
				t1_pix[n1] = ref_pix[k+1]; t1_g[n1] = ref_g[k+1]; t1_q[n1] = lut0[l1]; n1 += (int)((pass_mask0 >> l1) & 1);
				t1_pix[n1] = ref_pix[k+2]; t1_g[n1] = ref_g[k+2]; t1_q[n1] = lut0[l2]; n1 += (int)((pass_mask0 >> l2) & 1);
				t1_pix[n1] = ref_pix[k+3]; t1_g[n1] = ref_g[k+3]; t1_q[n1] = lut0[l3]; n1 += (int)((pass_mask0 >> l3) & 1);
				t1_pix[n1] = ref_pix[k+4]; t1_g[n1] = ref_g[k+4]; t1_q[n1] = lut0[l4]; n1 += (int)((pass_mask0 >> l4) & 1);
				t1_pix[n1] = ref_pix[k+5]; t1_g[n1] = ref_g[k+5]; t1_q[n1] = lut0[l5]; n1 += (int)((pass_mask0 >> l5) & 1);
				t1_pix[n1] = ref_pix[k+6]; t1_g[n1] = ref_g[k+6]; t1_q[n1] = lut0[l6]; n1 += (int)((pass_mask0 >> l6) & 1);
				t1_pix[n1] = ref_pix[k+7]; t1_g[n1] = ref_g[k+7]; t1_q[n1] = lut0[l7]; n1 += (int)((pass_mask0 >> l7) & 1);
				if(n1 >= T1_FLUSH)
				{
					flush_tier1(n1, t1_pix, t1_g, t1_q, s3_pix, s3_g, s3_q, &ns3,
					            pix, cascade_trees, t1_end, ntrees,
					            t1_offs, t1_ready, is_rot, is, qcos, qsin, ldim, s, &rctx,
					            rcsq, &ndetections, maxndetections);
					n1 = 0;
				}
			}
			for(; k < rctx.nref; ++k)
			{
				int l0 = eval_tree6_1x(pix + ref_pix[k], off0);
				t1_pix[n1] = ref_pix[k]; t1_g[n1] = ref_g[k]; t1_q[n1] = lut0[l0]; n1 += (int)((pass_mask0 >> l0) & 1);
				if(n1 >= T1_FLUSH)
				{
					flush_tier1(n1, t1_pix, t1_g, t1_q, s3_pix, s3_g, s3_q, &ns3,
					            pix, cascade_trees, t1_end, ntrees,
					            t1_offs, t1_ready, is_rot, is, qcos, qsin, ldim, s, &rctx,
					            rcsq, &ndetections, maxndetections);
					n1 = 0;
				}
			}
			if(n1 > 0)
			{
				flush_tier1(n1, t1_pix, t1_g, t1_q, s3_pix, s3_g, s3_q, &ns3,
				            pix, cascade_trees, t1_end, ntrees,
				            t1_offs, t1_ready, is_rot, is, qcos, qsin, ldim, s, &rctx,
				            rcsq, &ndetections, maxndetections);
			}
			if(ns3 > 0)
			{
				flush_tier2(ns3, s3_pix, s3_g, s3_q,
				            pix, cascade_trees, t1_end, ntrees,
				            is_rot, is, qcos, qsin, ldim, s, &rctx,
				            rcsq, &ndetections, maxndetections);
			}
		}

		s = scalefactor * s;
	}

	return ndetections;
}

/* Clustering & temporal memory (unchanged from core/picornt.c) */
float get_overlap(float r1, float c1, float s1, float r2, float c2, float s2)
{
	float overr = MAX(0, MIN(r1+s1/2, r2+s2/2) - MAX(r1-s1/2, r2-s2/2));
	float overc = MAX(0, MIN(c1+s1/2, c2+s2/2) - MAX(c1-s1/2, c2-s2/2));
	return overr*overc/(s1*s1+s2*s2-overr*overc);
}

void ccdfs(int a[], int i, float rcsq[], int n)
{
	for(int j=0; j<n; ++j)
		if(a[j]==0 && get_overlap(rcsq[4*i+0], rcsq[4*i+1], rcsq[4*i+2], rcsq[4*j+0], rcsq[4*j+1], rcsq[4*j+2])>0.3f)
		{
			a[j] = a[i];
			ccdfs(a, j, rcsq, n);
		}
}

int find_connected_components(int a[], float rcsq[], int n)
{
	if(!n) return 0;
	for(int i=0; i<n; ++i) a[i] = 0;
	int cc = 1;
	for(int i=0; i<n; ++i)
		if(a[i] == 0)
		{
			a[i] = cc;
			ccdfs(a, i, rcsq, n);
			++cc;
		}
	return cc - 1;
}

int cluster_detections(float rcsq[], int n)
{
	int a[4096];
	int ncc = find_connected_components(a, rcsq, n);
	if(!ncc) return 0;

	int idx = 0;
	for(int cc=1; cc<=ncc; ++cc)
	{
		int k = 0;
		float sumqs=0.0f, sumrs=0.0f, sumcs=0.0f, sumss=0.0f;
		for(int i=0; i<n; ++i)
			if(a[i] == cc)
			{
				sumrs += rcsq[4*i+0];
				sumcs += rcsq[4*i+1];
				sumss += rcsq[4*i+2];
				sumqs += rcsq[4*i+3];
				++k;
			}
		rcsq[4*idx+0] = sumrs/k;
		rcsq[4*idx+1] = sumcs/k;
		rcsq[4*idx+2] = sumss/k;
		rcsq[4*idx+3] = sumqs;
		++idx;
	}
	return idx;
}

int update_memory
(
	int* slot,
	float memory[], int counts[], int nmemslots, int maxslotsize,
	float rcsq[], int ndets, int maxndets
)
{
	counts[*slot] = ndets;
	for(int i=0; i<counts[*slot]; ++i)
	{
		memory[*slot*4*maxslotsize + 4*i + 0] = rcsq[4*i + 0];
		memory[*slot*4*maxslotsize + 4*i + 1] = rcsq[4*i + 1];
		memory[*slot*4*maxslotsize + 4*i + 2] = rcsq[4*i + 2];
		memory[*slot*4*maxslotsize + 4*i + 3] = rcsq[4*i + 3];
	}
	*slot = (*slot + 1)%nmemslots;

	ndets = 0;
	for(int i=0; i<nmemslots; ++i)
		for(int j=0; j<counts[i]; ++j)
		{
			if(ndets >= maxndets) return ndets;
			rcsq[4*ndets + 0] = memory[i*4*maxslotsize + 4*j + 0];
			rcsq[4*ndets + 1] = memory[i*4*maxslotsize + 4*j + 1];
			rcsq[4*ndets + 2] = memory[i*4*maxslotsize + 4*j + 2];
			rcsq[4*ndets + 3] = memory[i*4*maxslotsize + 4*j + 3];
			++ndets;
		}
	return ndets;
}

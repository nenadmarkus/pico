/*
 * Experiment v8: Intra-Stage Soft-Cascade Early Exits (WaldBoost-style envelope)
 * built directly on v6's clean two-tier 8-wide pipeline.
 *
 * Algorithmic idea:
 *   444 of 468 trees in `facefinder` have sentinel thr = -15.0f (stages of 10-40 trees
 *   with zero intermediate rejection checks). Once per call, we compute each tree's
 *   remaining maximum possible leaf gain within its stage:
 *       rem_max[i] = sum_{j = i+1 .. stage_end} max_leaf(tree j)
 *   and derive an intermediate soft-cascade exit threshold:
 *       soft_thr[i] = stage_thr - SOFT_ALPHA * rem_max[i]
 *   - SOFT_ALPHA = 1.0f is mathematically 100% lossless (cannot possibly pass stage_end).
 *   - SOFT_ALPHA < 1.0f (e.g. 0.25..0.40) prunes hopeless windows mid-stage while
 *     preserving full fine-grid spatial density.
 *
 * Pure portable C11, zero heap allocations, zero SIMD intrinsics, ~20 LOC added over v6.
 */

#include <stddef.h>
#include <stdint.h>
#include "picornt.h"

#define MAX(a, b) ((a)>(b)?(a):(b))
#define MIN(a, b) ((a)<(b)?(a):(b))

#ifndef SOFT_ALPHA
#define SOFT_ALPHA 0.00f  /* 1.0f = provably exact; 0.0f = check stage_thr every tree */
#endif

#ifndef SOFT_BIAS
#define SOFT_BIAS  0.0f   /* Additive threshold shift for operating-point pruning */
#endif

#ifndef SOFT_START_TREE
#define SOFT_START_TREE 0 /* First tree index to apply SOFT_BIAS */
#endif

#define TIER1_TREES       4
#define T1_FLUSH          256
#define T1_CAP            (T1_FLUSH + 16)
#define S3_FLUSH          1024
#define S3_CAP            (S3_FLUSH + T1_CAP)
#define MAX_COL_CACHE     4096
#define MAX_SOFT_TREES    1024

#if defined(__GNUC__) || defined(__clang__)
static inline int32_t div256_floor(int32_t x)   { return x >> 8; }
static inline int32_t div65536_floor(int32_t x) { return x >> 16; }
#else
static inline int32_t div256_floor(int32_t x)   { return (int32_t)(((uint32_t)(x + (1 << 24))) >> 8) - (1 << 16); }
static inline int32_t div65536_floor(int32_t x) { return (int32_t)(((uint32_t)(x + (1 << 30))) >> 16) - (1 << 14); }
#endif

/* Derive per-tree soft-cascade exit thresholds directly from cascade weights & stage thrs. */
static void build_soft_thresholds(const int8_t* cascade_trees, int ntrees, float* soft_thr)
{
	const int tree_stride = 512;
	int n = ntrees < MAX_SOFT_TREES ? ntrees : MAX_SOFT_TREES;

	/* Backward pass within each stage */
	float stage_thr = -15.0f;
	float rem_max = 0.0f;

	for(int i = n - 1; i >= 0; --i)
	{
		const int8_t* ptree = cascade_trees + i * tree_stride;
		const float* lut = (const float*)(ptree + 252);
		float thr = *(const float*)(ptree + 508);

		if(thr > -14.5f)
		{
			stage_thr = thr;
			rem_max = 0.0f;
			soft_thr[i] = thr + (i >= SOFT_START_TREE ? (float)(SOFT_BIAS) : 0.0f);
		}
		else
		{
			float cand = stage_thr - (float)(SOFT_ALPHA) * rem_max + (i >= SOFT_START_TREE ? (float)(SOFT_BIAS) : 0.0f);
			soft_thr[i] = cand > thr ? cand : thr;
		}

		float mx = lut[0];
		for(int lf = 1; lf < 64; ++lf)
			if(lut[lf] > mx) mx = lut[lf];
		if(mx > 0.0f)
			rem_max += mx;
	}
}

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

static inline float recover_exact_coord(int target_i, float start, float step)
{
	float v = start;
	while((int)v < target_i)
		v += step;
	return v;
}

/* Apply one precomputed tree using soft threshold thr; updates in-place & compacts only on rejections. */
static int apply_precomp_tree(
	int n,
	uint32_t* restrict bp, float* restrict bq,
	const uint8_t* restrict pix,
	const int32_t* restrict off, const float* restrict lut, float thr, int expect_reject)
{
	if(!expect_reject)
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
			bp[out] = bp[j]; bq[out] = bq[j];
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
			float q0 = bq[k+0] + lut[l0]; bp[out] = bp[k+0]; bq[out] = q0; out += (q0 > thr);
			float q1 = bq[k+1] + lut[l1]; bp[out] = bp[k+1]; bq[out] = q1; out += (q1 > thr);
			float q2 = bq[k+2] + lut[l2]; bp[out] = bp[k+2]; bq[out] = q2; out += (q2 > thr);
			float q3 = bq[k+3] + lut[l3]; bp[out] = bp[k+3]; bq[out] = q3; out += (q3 > thr);
			float q4 = bq[k+4] + lut[l4]; bp[out] = bp[k+4]; bq[out] = q4; out += (q4 > thr);
			float q5 = bq[k+5] + lut[l5]; bp[out] = bp[k+5]; bq[out] = q5; out += (q5 > thr);
			float q6 = bq[k+6] + lut[l6]; bp[out] = bp[k+6]; bq[out] = q6; out += (q6 > thr);
			float q7 = bq[k+7] + lut[l7]; bp[out] = bp[k+7]; bq[out] = q7; out += (q7 > thr);
		}
		for(; k + 3 < n; k += 4)
		{
			int l0, l1, l2, l3;
			eval_tree6_4x(pix + bp[k+0], pix + bp[k+1], pix + bp[k+2], pix + bp[k+3],
			              off, &l0, &l1, &l2, &l3);
			float q0 = bq[k+0] + lut[l0]; bp[out] = bp[k+0]; bq[out] = q0; out += (q0 > thr);
			float q1 = bq[k+1] + lut[l1]; bp[out] = bp[k+1]; bq[out] = q1; out += (q1 > thr);
			float q2 = bq[k+2] + lut[l2]; bp[out] = bp[k+2]; bq[out] = q2; out += (q2 > thr);
			float q3 = bq[k+3] + lut[l3]; bp[out] = bp[k+3]; bq[out] = q3; out += (q3 > thr);
		}
		for(; k < n; ++k)
		{
			float q0 = bq[k] + lut[eval_tree6_1x(pix + bp[k], off)];
			bp[out] = bp[k]; bq[out] = q0; out += (q0 > thr);
		}
		return out;
	}
}

static void flush_tier2(
	int n,
	uint32_t* restrict bp, float* restrict bq,
	const uint8_t* restrict pix,
	const int8_t* restrict cascade_trees,
	const float* restrict soft_thr,
	int start_ti, int ntrees,
	int is_rot, int is, int qcos, int qsin, int ldim, float s, float dr, float dc,
	float* restrict rcsq, int* restrict ndetections, int maxndetections)
{
	const int tree_stride = 512;
	int32_t tmp_off[128];

	int ti = start_ti;
	const int8_t* ptree = cascade_trees + ti * tree_stride;

	while(n >= 4 && ti < ntrees)
	{
		if(is_rot)
			precompute_tree6_rotated(tmp_off, ptree, qcos, qsin, ldim);
		else
			precompute_tree6_upright(tmp_off, ptree, is, ldim);

		const float* restrict lut = (const float*)(ptree + 252);
		float orig_thr = *(const float*)(ptree + 508);
		float thr = (ti < MAX_SOFT_TREES) ? soft_thr[ti] : orig_thr;
		/* Single-pass branchless compaction whenever threshold is active (low alpha or stage end) */
		int expect_rej = (orig_thr > -14.5f) || (thr > -4.0f);
		n = apply_precomp_tree(n, bp, bq, pix, tmp_off, lut, thr, expect_rej);
		ti++;
		ptree += tree_stride;
	}

	while(n >= 2 && ti < ntrees)
	{
		const float* restrict lut = (const float*)(ptree + 252);
		float thr = (ti < MAX_SOFT_TREES) ? soft_thr[ti] : *(const float*)(ptree + 508);

		int l0, l1;
		if(!is_rot)
			eval_tree6_direct_up_2x(pix + bp[0], pix + bp[1], ptree, is, ldim, &l0, &l1);
		else
			eval_tree6_direct_rot_2x(pix + bp[0], pix + bp[1], ptree, qcos, qsin, ldim, &l0, &l1);

		float q0 = bq[0] + lut[l0];
		float q1 = bq[1] + lut[l1];
		int out = 0;
		bp[out] = bp[0]; bq[out] = q0; out += (q0 > thr);
		bp[out] = bp[1]; bq[out] = q1; out += (q1 > thr);

		if(n == 3)
		{
			int l2 = !is_rot
				? eval_tree6_direct_up_1x(pix + bp[2], ptree, is, ldim)
				: eval_tree6_direct_rot_1x(pix + bp[2], ptree, qcos, qsin, ldim);
			float q2 = bq[2] + lut[l2];
			bp[out] = bp[2]; bq[out] = q2; out += (q2 > thr);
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

		if(!is_rot)
		{
			for(int i = ti; i < ntrees; ++i)
			{
				const float* lut = (const float*)(pt + 252);
				thr = (i < MAX_SOFT_TREES) ? soft_thr[i] : *(const float*)(pt + 508);
				acc += lut[eval_tree6_direct_up_1x(base, pt, is, ldim)];
				if(acc <= thr) { passed = 0; break; }
				pt += tree_stride;
			}
		}
		else
		{
			for(int i = ti; i < ntrees; ++i)
			{
				const float* lut = (const float*)(pt + 252);
				thr = (i < MAX_SOFT_TREES) ? soft_thr[i] : *(const float*)(pt + 508);
				acc += lut[eval_tree6_direct_rot_1x(base, pt, qcos, qsin, ldim)];
				if(acc <= thr) { passed = 0; break; }
				pt += tree_stride;
			}
		}

		if(passed && *ndetections < maxndetections)
		{
			float final_thr = *(const float*)(cascade_trees + (ntrees - 1) * tree_stride + 508);
			int ir = (int)(bp[0] / (uint32_t)ldim);
			int ic = (int)(bp[0] % (uint32_t)ldim);
			float start = s/2 + 1;
			int nd = (*ndetections)++;
			rcsq[4*nd + 0] = recover_exact_coord(ir, start, dr);
			rcsq[4*nd + 1] = recover_exact_coord(ic, start, dc);
			rcsq[4*nd + 2] = s;
			rcsq[4*nd + 3] = acc - final_thr;
		}
	}
	else if(n > 1)
	{
		float final_thr = *(const float*)(cascade_trees + (ntrees - 1) * tree_stride + 508);
		float start = s/2 + 1;
		for(int k = 0; k < n; ++k)
		{
			if(*ndetections < maxndetections)
			{
				int ir = (int)(bp[k] / (uint32_t)ldim);
				int ic = (int)(bp[k] % (uint32_t)ldim);
				int nd = (*ndetections)++;
				rcsq[4*nd + 0] = recover_exact_coord(ir, start, dr);
				rcsq[4*nd + 1] = recover_exact_coord(ic, start, dc);
				rcsq[4*nd + 2] = s;
				rcsq[4*nd + 3] = bq[k] - final_thr;
			}
		}
	}
}

static inline void flush_tier1(
	int n1,
	uint32_t* restrict t1_pix, float* restrict t1_q,
	uint32_t* restrict s3_pix, float* restrict s3_q, int* restrict ns3,
	const uint8_t* restrict pix,
	const int8_t* restrict cascade_trees,
	const float* restrict soft_thr,
	int t1_end, int ntrees,
	int32_t t1_offs[][128], uint8_t* restrict t1_ready,
	int is_rot, int is, int qcos, int qsin, int ldim, float s, float dr, float dc,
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
		float orig_thr = *(const float*)(ptree + 508);
		float thr = (ti < MAX_SOFT_TREES) ? soft_thr[ti] : orig_thr;
		n = apply_precomp_tree(n, t1_pix, t1_q, pix, t1_offs[ti], lut, thr, orig_thr > -14.5f);
	}

	if(n > 0)
	{
		int dst = *ns3;
		for(int k = 0; k < n; ++k)
		{
			s3_pix[dst] = t1_pix[k];
			s3_q[dst] = t1_q[k];
			dst++;
		}
		*ns3 = dst;

		if(dst >= S3_FLUSH)
		{
			flush_tier2(dst, s3_pix, s3_q,
			            pix, cascade_trees, soft_thr, t1_end, ntrees,
			            is_rot, is, qcos, qsin, ldim, s, dr, dc,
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

	float soft_thr[MAX_SOFT_TREES];
	build_soft_thresholds(cascade_trees, ntrees, soft_thr);

	const float* restrict lut0 = (const float*)(cascade_trees + 252);
	const float thr0 = soft_thr[0];
	uint64_t pass_mask0 = 0;
	for(int lf = 0; lf < 64; ++lf)
		if(lut0[lf] > thr0)
			pass_mask0 |= ((uint64_t)1 << lf);

	int32_t t1_offs[TIER1_TREES][128];
	uint8_t t1_ready[TIER1_TREES];

	uint32_t t1_pix[T1_CAP];
	float    t1_q[T1_CAP];

	uint32_t s3_pix[S3_CAP];
	float    s3_q[S3_CAP];

	int32_t col_ic[MAX_COL_CACHE];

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
		int orig_min = is_rot ? ((46341 * is) / 65536) : ((128 * is) / 256);

		float r_end = (float)nrows - s/2 - 1;
		float c_end = (float)ncols - s/2 - 1;

		int n_cols = 0;
		int has_left_border = 0;
		float c_first_interior = s/2 + 1;
		for(float c = s/2 + 1; c <= c_end; c += dc)
		{
			int ic = (int)c;
			if(ic < orig_min) continue;
			if(ic > safe_max_c) break;
			if(ic < safe_min) { has_left_border = 1; continue; }
			if(n_cols == 0) c_first_interior = c;
			if(n_cols < MAX_COL_CACHE) col_ic[n_cols++] = ic;
			else { n_cols = -1; break; }
		}

		for(int i = 0; i < t1_end; ++i) t1_ready[i] = 0;
		int n1 = 0, ns3 = 0;

		for(float r = s/2 + 1; r <= r_end; r += dr)
		{
			int ir = (int)r;
			if(ir < orig_min || ir > safe_max_r)
				continue;

			uint32_t row_off = (uint32_t)ir * (uint32_t)ldim;
			const uint8_t* restrict row_ptr = pix + row_off;

			if(ir < safe_min || n_cols < 0)
			{
				for(float c = s/2 + 1; c <= c_end; c += dc)
				{
					int ic = (int)c;
					if(ic < orig_min || ic > safe_max_c) continue;
					float q;
					int t = is_rot
						? run_rotated_cascade(cascade, &q, ir, ic, is, angle, pixels, nrows, ncols, ldim)
						: run_cascade(cascade, &q, ir, ic, is, pixels, nrows, ncols, ldim);
					if(t == 1 && ndetections < maxndetections)
					{
						rcsq[4*ndetections+0] = r;
						rcsq[4*ndetections+1] = c;
						rcsq[4*ndetections+2] = s;
						rcsq[4*ndetections+3] = q;
						++ndetections;
					}
				}
				continue;
			}

			if(has_left_border)
			{
				for(float c = s/2 + 1; c < c_first_interior && c <= c_end; c += dc)
				{
					int ic = (int)c;
					if(ic >= orig_min && ic < safe_min && ic <= safe_max_c)
					{
						float q;
						int t = is_rot
							? run_rotated_cascade(cascade, &q, ir, ic, is, angle, pixels, nrows, ncols, ldim)
							: run_cascade(cascade, &q, ir, ic, is, pixels, nrows, ncols, ldim);
						if(t == 1 && ndetections < maxndetections)
						{
							rcsq[4*ndetections+0] = r;
							rcsq[4*ndetections+1] = c;
							rcsq[4*ndetections+2] = s;
							rcsq[4*ndetections+3] = q;
							++ndetections;
						}
					}
				}
			}

			if(n_cols == 0) continue;

			if(!t1_ready[0])
			{
				if(is_rot)
					precompute_tree6_rotated(t1_offs[0], cascade_trees, qcos, qsin, ldim);
				else
					precompute_tree6_upright(t1_offs[0], cascade_trees, is, ldim);
				t1_ready[0] = 1;
			}

			const int32_t* restrict off0 = t1_offs[0];
			int ci = 0;

			for(; ci + 7 < n_cols; ci += 8)
			{
				int l0, l1, l2, l3, l4, l5, l6, l7;
				eval_tree6_8x(row_ptr + col_ic[ci+0], row_ptr + col_ic[ci+1],
				              row_ptr + col_ic[ci+2], row_ptr + col_ic[ci+3],
				              row_ptr + col_ic[ci+4], row_ptr + col_ic[ci+5],
				              row_ptr + col_ic[ci+6], row_ptr + col_ic[ci+7],
				              off0, &l0, &l1, &l2, &l3, &l4, &l5, &l6, &l7);

				t1_pix[n1] = row_off + (uint32_t)col_ic[ci+0]; t1_q[n1] = lut0[l0]; n1 += (int)((pass_mask0 >> l0) & 1);
				t1_pix[n1] = row_off + (uint32_t)col_ic[ci+1]; t1_q[n1] = lut0[l1]; n1 += (int)((pass_mask0 >> l1) & 1);
				t1_pix[n1] = row_off + (uint32_t)col_ic[ci+2]; t1_q[n1] = lut0[l2]; n1 += (int)((pass_mask0 >> l2) & 1);
				t1_pix[n1] = row_off + (uint32_t)col_ic[ci+3]; t1_q[n1] = lut0[l3]; n1 += (int)((pass_mask0 >> l3) & 1);
				t1_pix[n1] = row_off + (uint32_t)col_ic[ci+4]; t1_q[n1] = lut0[l4]; n1 += (int)((pass_mask0 >> l4) & 1);
				t1_pix[n1] = row_off + (uint32_t)col_ic[ci+5]; t1_q[n1] = lut0[l5]; n1 += (int)((pass_mask0 >> l5) & 1);
				t1_pix[n1] = row_off + (uint32_t)col_ic[ci+6]; t1_q[n1] = lut0[l6]; n1 += (int)((pass_mask0 >> l6) & 1);
				t1_pix[n1] = row_off + (uint32_t)col_ic[ci+7]; t1_q[n1] = lut0[l7]; n1 += (int)((pass_mask0 >> l7) & 1);

				if(n1 >= T1_FLUSH)
				{
					flush_tier1(n1, t1_pix, t1_q, s3_pix, s3_q, &ns3,
					            pix, cascade_trees, soft_thr, t1_end, ntrees,
					            t1_offs, t1_ready, is_rot, is, qcos, qsin, ldim, s, dr, dc,
					            rcsq, &ndetections, maxndetections);
					n1 = 0;
				}
			}
			for(; ci + 3 < n_cols; ci += 4)
			{
				int l0, l1, l2, l3;
				eval_tree6_4x(row_ptr + col_ic[ci+0], row_ptr + col_ic[ci+1],
				              row_ptr + col_ic[ci+2], row_ptr + col_ic[ci+3],
				              off0, &l0, &l1, &l2, &l3);

				t1_pix[n1] = row_off + (uint32_t)col_ic[ci+0]; t1_q[n1] = lut0[l0]; n1 += (int)((pass_mask0 >> l0) & 1);
				t1_pix[n1] = row_off + (uint32_t)col_ic[ci+1]; t1_q[n1] = lut0[l1]; n1 += (int)((pass_mask0 >> l1) & 1);
				t1_pix[n1] = row_off + (uint32_t)col_ic[ci+2]; t1_q[n1] = lut0[l2]; n1 += (int)((pass_mask0 >> l2) & 1);
				t1_pix[n1] = row_off + (uint32_t)col_ic[ci+3]; t1_q[n1] = lut0[l3]; n1 += (int)((pass_mask0 >> l3) & 1);

				if(n1 >= T1_FLUSH)
				{
					flush_tier1(n1, t1_pix, t1_q, s3_pix, s3_q, &ns3,
					            pix, cascade_trees, soft_thr, t1_end, ntrees,
					            t1_offs, t1_ready, is_rot, is, qcos, qsin, ldim, s, dr, dc,
					            rcsq, &ndetections, maxndetections);
					n1 = 0;
				}
			}
			for(; ci < n_cols; ++ci)
			{
				int ic = col_ic[ci];
				int l0 = eval_tree6_1x(row_ptr + ic, off0);
				t1_pix[n1] = row_off + (uint32_t)ic; t1_q[n1] = lut0[l0]; n1 += (int)((pass_mask0 >> l0) & 1);
				if(n1 >= T1_FLUSH)
				{
					flush_tier1(n1, t1_pix, t1_q, s3_pix, s3_q, &ns3,
					            pix, cascade_trees, soft_thr, t1_end, ntrees,
					            t1_offs, t1_ready, is_rot, is, qcos, qsin, ldim, s, dr, dc,
					            rcsq, &ndetections, maxndetections);
					n1 = 0;
				}
			}
		}

		if(n1 > 0)
		{
			flush_tier1(n1, t1_pix, t1_q, s3_pix, s3_q, &ns3,
			            pix, cascade_trees, soft_thr, t1_end, ntrees,
			            t1_offs, t1_ready, is_rot, is, qcos, qsin, ldim, s, dr, dc,
			            rcsq, &ndetections, maxndetections);
		}
		if(ns3 > 0)
		{
			flush_tier2(ns3, s3_pix, s3_q,
			            pix, cascade_trees, soft_thr, t1_end, ntrees,
			            is_rot, is, qcos, qsin, ldim, s, dr, dc,
			            rcsq, &ndetections, maxndetections);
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

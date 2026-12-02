/*
 * Experiment v4: Two-tier cascade pipeline + 2.5 KB L1 offset scratch (works
 * for all 468 trees) + branchless arithmetic shift + 4-wide ILP everywhere
 * (both precomputed and direct).
 * Pure portable C11, zero heap allocations, 100% bit-exact with core/picornt.c.
 */

#include <stddef.h>
#include <stdint.h>
#include "picornt.h"

#define MAX(a, b) ((a)>(b)?(a):(b))
#define MIN(a, b) ((a)<(b)?(a):(b))

#define TIER1_TREES       4
#define T1_FLUSH          256
#define T1_CAP            (T1_FLUSH + 16)
#define S3_FLUSH          1024
#define S3_CAP            (S3_FLUSH + T1_CAP)
#define PRECOMP_MIN_BATCH 10

/*
 * Portable branchless floor division by 256 and 65536.
 * Inputs are bounded well within [-1<<23, 1<<23] (for /256) and [-1<<30, 1<<30] (for /65536).
 * Adding a power-of-2 bias makes the operand strictly non-negative before shifting right.
 */
static inline int32_t div256_floor(int32_t x)
{
	return (int32_t)(((uint32_t)(x + (1 << 24))) >> 8) - (1 << 16);
}

static inline int32_t div65536_floor(int32_t x)
{
	return (int32_t)(((uint32_t)(x + (1 << 30))) >> 16) - (1 << 14);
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

static inline int eval_tree6_1x(const uint8_t* restrict b, const int32_t* restrict off)
{
	int idx = 2 + (b[off[2]] <= b[off[3]]);
	idx = (idx << 1) + (b[off[2*idx]] <= b[off[2*idx + 1]]);
	idx = (idx << 1) + (b[off[2*idx]] <= b[off[2*idx + 1]]);
	idx = (idx << 1) + (b[off[2*idx]] <= b[off[2*idx + 1]]);
	idx = (idx << 1) + (b[off[2*idx]] <= b[off[2*idx + 1]]);
	idx = (idx << 1) + (b[off[2*idx]] <= b[off[2*idx + 1]]);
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

	i0 = (i0 << 1) + (b0[off[2*i0]] <= b0[off[2*i0 + 1]]);
	i1 = (i1 << 1) + (b1[off[2*i1]] <= b1[off[2*i1 + 1]]);
	i2 = (i2 << 1) + (b2[off[2*i2]] <= b2[off[2*i2 + 1]]);
	i3 = (i3 << 1) + (b3[off[2*i3]] <= b3[off[2*i3 + 1]]);

	i0 = (i0 << 1) + (b0[off[2*i0]] <= b0[off[2*i0 + 1]]);
	i1 = (i1 << 1) + (b1[off[2*i1]] <= b1[off[2*i1 + 1]]);
	i2 = (i2 << 1) + (b2[off[2*i2]] <= b2[off[2*i2 + 1]]);
	i3 = (i3 << 1) + (b3[off[2*i3]] <= b3[off[2*i3 + 1]]);

	i0 = (i0 << 1) + (b0[off[2*i0]] <= b0[off[2*i0 + 1]]);
	i1 = (i1 << 1) + (b1[off[2*i1]] <= b1[off[2*i1 + 1]]);
	i2 = (i2 << 1) + (b2[off[2*i2]] <= b2[off[2*i2 + 1]]);
	i3 = (i3 << 1) + (b3[off[2*i3]] <= b3[off[2*i3 + 1]]);

	i0 = (i0 << 1) + (b0[off[2*i0]] <= b0[off[2*i0 + 1]]);
	i1 = (i1 << 1) + (b1[off[2*i1]] <= b1[off[2*i1 + 1]]);
	i2 = (i2 << 1) + (b2[off[2*i2]] <= b2[off[2*i2 + 1]]);
	i3 = (i3 << 1) + (b3[off[2*i3]] <= b3[off[2*i3 + 1]]);

	i0 = (i0 << 1) + (b0[off[2*i0]] <= b0[off[2*i0 + 1]]);
	i1 = (i1 << 1) + (b1[off[2*i1]] <= b1[off[2*i1 + 1]]);
	i2 = (i2 << 1) + (b2[off[2*i2]] <= b2[off[2*i2 + 1]]);
	i3 = (i3 << 1) + (b3[off[2*i3]] <= b3[off[2*i3 + 1]]);

	*l0 = i0 - 64;
	*l1 = i1 - 64;
	*l2 = i2 - 64;
	*l3 = i3 - 64;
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

static inline void eval_tree6_direct_up_4x(
	const uint8_t* restrict b0, const uint8_t* restrict b1,
	const uint8_t* restrict b2, const uint8_t* restrict b3,
	const int8_t* restrict ptree, int s, int ldim,
	int* l0, int* l1, int* l2, int* l3)
{
	const int8_t* tcodes = ptree - 4;
	int32_t r0 = div256_floor((int32_t)ptree[0] * s) * ldim + div256_floor((int32_t)ptree[1] * s);
	int32_t r1 = div256_floor((int32_t)ptree[2] * s) * ldim + div256_floor((int32_t)ptree[3] * s);
	int i0 = 2 + (b0[r0] <= b0[r1]);
	int i1 = 2 + (b1[r0] <= b1[r1]);
	int i2 = 2 + (b2[r0] <= b2[r1]);
	int i3 = 2 + (b3[r0] <= b3[r1]);

	for(int lv = 1; lv < 6; ++lv)
	{
		DIRECT_STEP_UP(b0, i0, tcodes, s, ldim);
		DIRECT_STEP_UP(b1, i1, tcodes, s, ldim);
		DIRECT_STEP_UP(b2, i2, tcodes, s, ldim);
		DIRECT_STEP_UP(b3, i3, tcodes, s, ldim);
	}
	*l0 = i0 - 64; *l1 = i1 - 64; *l2 = i2 - 64; *l3 = i3 - 64;
}

static inline void eval_tree6_direct_rot_4x(
	const uint8_t* restrict b0, const uint8_t* restrict b1,
	const uint8_t* restrict b2, const uint8_t* restrict b3,
	const int8_t* restrict ptree, int qcos, int qsin, int ldim,
	int* l0, int* l1, int* l2, int* l3)
{
	const int8_t* tcodes = ptree - 4;
	int32_t r0 = div65536_floor(qcos*(int32_t)ptree[0] - qsin*(int32_t)ptree[1]) * ldim
	           + div65536_floor(qsin*(int32_t)ptree[0] + qcos*(int32_t)ptree[1]);
	int32_t r1 = div65536_floor(qcos*(int32_t)ptree[2] - qsin*(int32_t)ptree[3]) * ldim
	           + div65536_floor(qsin*(int32_t)ptree[2] + qcos*(int32_t)ptree[3]);
	int i0 = 2 + (b0[r0] <= b0[r1]);
	int i1 = 2 + (b1[r0] <= b1[r1]);
	int i2 = 2 + (b2[r0] <= b2[r1]);
	int i3 = 2 + (b3[r0] <= b3[r1]);

	for(int lv = 1; lv < 6; ++lv)
	{
		DIRECT_STEP_ROT(b0, i0, tcodes, qcos, qsin, ldim);
		DIRECT_STEP_ROT(b1, i1, tcodes, qcos, qsin, ldim);
		DIRECT_STEP_ROT(b2, i2, tcodes, qcos, qsin, ldim);
		DIRECT_STEP_ROT(b3, i3, tcodes, qcos, qsin, ldim);
	}
	*l0 = i0 - 64; *l1 = i1 - 64; *l2 = i2 - 64; *l3 = i3 - 64;
}

/* Apply one tree (already precomputed in off[]) to a batch [0..n-1], returning survivor count. */
static inline int apply_precomp_tree(
	int n,
	uint32_t* restrict bp, float* restrict br, float* restrict bc, float* restrict bq,
	const uint8_t* restrict pix,
	const int32_t* restrict off, const float* restrict lut, float thr)
{
	if(thr <= -14.5f)
	{
		int any_rej = 0;
		int k = 0;
		for(; k + 3 < n; k += 4)
		{
			int l0, l1, l2, l3;
			eval_tree6_4x(pix + bp[k+0], pix + bp[k+1], pix + bp[k+2], pix + bp[k+3],
			              off, &l0, &l1, &l2, &l3);
			float q0 = bq[k+0] + lut[l0];
			float q1 = bq[k+1] + lut[l1];
			float q2 = bq[k+2] + lut[l2];
			float q3 = bq[k+3] + lut[l3];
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
			bp[out] = bp[j]; br[out] = br[j]; bc[out] = bc[j]; bq[out] = bq[j];
			out += keep;
		}
		return out;
	}
	else
	{
		int out = 0;
		int k = 0;
		for(; k + 3 < n; k += 4)
		{
			uint32_t p0 = bp[k+0], p1 = bp[k+1], p2 = bp[k+2], p3 = bp[k+3];
			float r0 = br[k+0], r1 = br[k+1], r2 = br[k+2], r3 = br[k+3];
			float c0 = bc[k+0], c1 = bc[k+1], c2 = bc[k+2], c3 = bc[k+3];
			int l0, l1, l2, l3;
			eval_tree6_4x(pix + p0, pix + p1, pix + p2, pix + p3,
			              off, &l0, &l1, &l2, &l3);
			float q0 = bq[k+0] + lut[l0];
			float q1 = bq[k+1] + lut[l1];
			float q2 = bq[k+2] + lut[l2];
			float q3 = bq[k+3] + lut[l3];

			bp[out] = p0; br[out] = r0; bc[out] = c0; bq[out] = q0; out += (q0 > thr);
			bp[out] = p1; br[out] = r1; bc[out] = c1; bq[out] = q1; out += (q1 > thr);
			bp[out] = p2; br[out] = r2; bc[out] = c2; bq[out] = q2; out += (q2 > thr);
			bp[out] = p3; br[out] = r3; bc[out] = c3; bq[out] = q3; out += (q3 > thr);
		}
		for(; k < n; ++k)
		{
			uint32_t p0 = bp[k];
			float r0 = br[k], c0 = bc[k];
			float q0 = bq[k] + lut[eval_tree6_1x(pix + p0, off)];
			bp[out] = p0; br[out] = r0; bc[out] = c0; bq[out] = q0; out += (q0 > thr);
		}
		return out;
	}
}

/* Tier 2: Flush pooled Stage-3 survivors through Trees start_ti .. ntrees-1. */
static void flush_tier2(
	int n,
	uint32_t* restrict bp, float* restrict br, float* restrict bc, float* restrict bq,
	const uint8_t* restrict pix,
	const int8_t* restrict cascade_trees,
	int start_ti, int ntrees,
	int is_rot, int is, int qcos, int qsin, int ldim, float s,
	float* restrict rcsq, int* restrict ndetections, int maxndetections)
{
	const int tree_stride = 512;
	int32_t tmp_off[128]; /* 512 bytes in L1, reused across all deep trees! */

	int ti = start_ti;
	const int8_t* ptree = cascade_trees + ti * tree_stride;

	/* High-count batched loop: precompute 1 tree into tmp_off when n >= PRECOMP_MIN_BATCH */
	while(n >= PRECOMP_MIN_BATCH && ti < ntrees)
	{
		if(is_rot)
			precompute_tree6_rotated(tmp_off, ptree, qcos, qsin, ldim);
		else
			precompute_tree6_upright(tmp_off, ptree, is, ldim);

		const float* restrict lut = (const float*)(ptree + 252);
		const float thr = *(const float*)(ptree + 508);
		n = apply_precomp_tree(n, bp, br, bc, bq, pix, tmp_off, lut, thr);
		ti++;
		ptree += tree_stride;
	}

	/* Medium-count batched loop (4 <= n < 10): 4-wide direct without 63-node precomp */
	while(n >= 4 && ti < ntrees)
	{
		const float* restrict lut = (const float*)(ptree + 252);
		const float thr = *(const float*)(ptree + 508);

		int any_rej = 0;
		int k = 0;
		for(; k + 3 < n; k += 4)
		{
			int l0, l1, l2, l3;
			if(!is_rot)
				eval_tree6_direct_up_4x(pix + bp[k+0], pix + bp[k+1], pix + bp[k+2], pix + bp[k+3],
				                        ptree, is, ldim, &l0, &l1, &l2, &l3);
			else
				eval_tree6_direct_rot_4x(pix + bp[k+0], pix + bp[k+1], pix + bp[k+2], pix + bp[k+3],
				                         ptree, qcos, qsin, ldim, &l0, &l1, &l2, &l3);
			float q0 = bq[k+0] + lut[l0];
			float q1 = bq[k+1] + lut[l1];
			float q2 = bq[k+2] + lut[l2];
			float q3 = bq[k+3] + lut[l3];
			bq[k+0] = q0; bq[k+1] = q1; bq[k+2] = q2; bq[k+3] = q3;
			any_rej |= (q0 <= thr) | (q1 <= thr) | (q2 <= thr) | (q3 <= thr);
		}
		for(; k < n; ++k)
		{
			int l0 = !is_rot
				? eval_tree6_direct_up_1x(pix + bp[k], ptree, is, ldim)
				: eval_tree6_direct_rot_1x(pix + bp[k], ptree, qcos, qsin, ldim);
			float q0 = bq[k] + lut[l0];
			bq[k] = q0;
			any_rej |= (q0 <= thr);
		}
		if(any_rej)
		{
			int out = 0;
			for(int j = 0; j < n; ++j)
			{
				int keep = (bq[j] > thr);
				bp[out] = bp[j]; br[out] = br[j]; bc[out] = bc[j]; bq[out] = bq[j];
				out += keep;
			}
			n = out;
		}
		ti++;
		ptree += tree_stride;
	}

	/* Small tail (1..3 survivors): finish scalarly through remaining trees */
	for(int k = 0; k < n; ++k)
	{
		const uint8_t* restrict base = pix + bp[k];
		float acc = bq[k];
		float thr = *(const float*)(cascade_trees + (ti - 1) * tree_stride + 508);
		const int8_t* pt = cascade_trees + ti * tree_stride;
		int passed = 1;

		if(!is_rot)
		{
			for(int i = ti; i < ntrees; ++i)
			{
				const float* lut = (const float*)(pt + 252);
				thr = *(const float*)(pt + 508);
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
				thr = *(const float*)(pt + 508);
				acc += lut[eval_tree6_direct_rot_1x(base, pt, qcos, qsin, ldim)];
				if(acc <= thr) { passed = 0; break; }
				pt += tree_stride;
			}
		}

		if(passed && *ndetections < maxndetections)
		{
			int nd = (*ndetections)++;
			rcsq[4*nd + 0] = br[k];
			rcsq[4*nd + 1] = bc[k];
			rcsq[4*nd + 2] = s;
			rcsq[4*nd + 3] = acc - thr;
		}
	}
}

/* Tier 1 flush: run Trees 1..t1_end-1 on Tree-0 survivors, appending to Stage-3 buffer. */
static inline void flush_tier1(
	int n1,
	uint32_t* restrict t1_pix, float* restrict t1_r, float* restrict t1_c, float* restrict t1_q,
	uint32_t* restrict s3_pix, float* restrict s3_r, float* restrict s3_c, float* restrict s3_q,
	int* restrict ns3,
	const uint8_t* restrict pix,
	const int8_t* restrict cascade_trees,
	int t1_end, int ntrees,
	int32_t t1_offs[][128], uint8_t* restrict t1_ready,
	int is_rot, int is, int qcos, int qsin, int ldim, float s,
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
		n = apply_precomp_tree(n, t1_pix, t1_r, t1_c, t1_q, pix, t1_offs[ti], lut, thr);
	}

	if(n > 0)
	{
		int dst = *ns3;
		for(int k = 0; k < n; ++k)
		{
			s3_pix[dst] = t1_pix[k];
			s3_r[dst] = t1_r[k];
			s3_c[dst] = t1_c[k];
			s3_q[dst] = t1_q[k];
			dst++;
		}
		*ns3 = dst;

		if(dst >= S3_FLUSH)
		{
			flush_tier2(dst, s3_pix, s3_r, s3_c, s3_q,
			            pix, cascade_trees, t1_end, ntrees,
			            is_rot, is, qcos, qsin, ldim, s,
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

	r = r*256;
	c = c*256;

	if( (r+128*s)/256>=nrows || (r-128*s)/256<0 || (c+128*s)/256>=ncols || (c-128*s)/256<0 )
		return -1;

	int offset = ((1<<tdepth)-1)*(int)sizeof(int32_t) + (1<<tdepth)*(int)sizeof(float) + (int)sizeof(float);
	const int8_t* ptree = (const int8_t*)cascade + 2*sizeof(float) + 2*sizeof(int);

	float acc = 0.0f;
	float thr = 0.0f;

	for(int i=0; i<ntrees; ++i)
	{
		const int8_t* tcodes = ptree - 4;
		const float* lut = (const float*)(ptree + ((1<<tdepth)-1)*sizeof(int32_t));
		thr = *(const float*)(ptree + ((1<<tdepth)-1)*sizeof(int32_t) + (1<<tdepth)*sizeof(float));

		int idx = 1;
		for(int j=0; j<tdepth; ++j)
			idx = 2*idx + (pixels[(r+tcodes[4*idx+0]*s)/256*ldim+(c+tcodes[4*idx+1]*s)/256]<=pixels[(r+tcodes[4*idx+2]*s)/256*ldim+(c+tcodes[4*idx+3]*s)/256]);

		acc += lut[idx-(1<<tdepth)];
		if(acc<=thr)
			return -1;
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

	r = r*65536;
	c = c*65536;

	if( (r+46341*s)/65536>=nrows || (r-46341*s)/65536<0 || (c+46341*s)/65536>=ncols || (c-46341*s)/65536<0 )
		return -1;

	int offset = ((1<<tdepth)-1)*(int)sizeof(int32_t) + (1<<tdepth)*(int)sizeof(float) + (int)sizeof(float);
	const int8_t* ptree = (const int8_t*)cascade + 2*sizeof(float) + 2*sizeof(int);

	float acc = 0.0f;
	float thr = 0.0f;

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
		if(acc<=thr)
			return -1;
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

	/* Precompute 64-bit Tree-0 pass bitmask once per call */
	const float* restrict lut0 = (const float*)(cascade_trees + 252);
	const float thr0 = *(const float*)(cascade_trees + 508);
	uint64_t pass_mask0 = 0;
	for(int lf = 0; lf < 64; ++lf)
		if(lut0[lf] > thr0)
			pass_mask0 |= ((uint64_t)1 << lf);

	/* Only 2 KB persistent offset scratch for Tier-1 trees (0..3) */
	int32_t t1_offs[TIER1_TREES][128];
	uint8_t t1_ready[TIER1_TREES];

	/* Tier-1 (Tree-0 survivors) and Tier-2 (Stage-3 survivors) stack buffers */
	uint32_t t1_pix[T1_CAP];
	float    t1_r[T1_CAP], t1_c[T1_CAP], t1_q[T1_CAP];

	uint32_t s3_pix[S3_CAP];
	float    s3_r[S3_CAP], s3_c[S3_CAP], s3_q[S3_CAP];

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

		for(int i = 0; i < t1_end; ++i) t1_ready[i] = 0;
		int n1 = 0;
		int ns3 = 0;

		for(float r = s/2 + 1; r <= r_end; r += dr)
		{
			int ir = (int)r;
			if(ir < orig_min || ir > safe_max_r)
				continue;

			uint32_t row_off = (uint32_t)ir * (uint32_t)ldim;
			const uint8_t* restrict row_ptr = pix + row_off;

			if(ir < safe_min)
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

			if(!t1_ready[0])
			{
				if(is_rot)
					precompute_tree6_rotated(t1_offs[0], cascade_trees, qcos, qsin, ldim);
				else
					precompute_tree6_upright(t1_offs[0], cascade_trees, is, ldim);
				t1_ready[0] = 1;
			}

			const int32_t* restrict off0 = t1_offs[0];
			float c = s/2 + 1;

			while(c <= c_end && (int)c < safe_min)
			{
				int ic = (int)c;
				if(ic >= orig_min && ic <= safe_max_c)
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
				c += dc;
			}

			while(c <= c_end)
			{
				float fc0 = c;         int ic0 = (int)fc0;
				float fc1 = fc0 + dc;  int ic1 = (int)fc1;
				float fc2 = fc1 + dc;  int ic2 = (int)fc2;
				float fc3 = fc2 + dc;  int ic3 = (int)fc3;

				if(fc3 > c_end || ic3 > safe_max_c)
					break;

				int l0, l1, l2, l3;
				eval_tree6_4x(row_ptr + ic0, row_ptr + ic1, row_ptr + ic2, row_ptr + ic3,
				              off0, &l0, &l1, &l2, &l3);

				int k0 = (int)((pass_mask0 >> l0) & 1);
				int k1 = (int)((pass_mask0 >> l1) & 1);
				int k2 = (int)((pass_mask0 >> l2) & 1);
				int k3 = (int)((pass_mask0 >> l3) & 1);

				t1_pix[n1] = row_off + (uint32_t)ic0; t1_r[n1] = r; t1_c[n1] = fc0; t1_q[n1] = lut0[l0]; n1 += k0;
				t1_pix[n1] = row_off + (uint32_t)ic1; t1_r[n1] = r; t1_c[n1] = fc1; t1_q[n1] = lut0[l1]; n1 += k1;
				t1_pix[n1] = row_off + (uint32_t)ic2; t1_r[n1] = r; t1_c[n1] = fc2; t1_q[n1] = lut0[l2]; n1 += k2;
				t1_pix[n1] = row_off + (uint32_t)ic3; t1_r[n1] = r; t1_c[n1] = fc3; t1_q[n1] = lut0[l3]; n1 += k3;

				c = fc3 + dc;

				if(n1 >= T1_FLUSH)
				{
					flush_tier1(n1, t1_pix, t1_r, t1_c, t1_q,
					            s3_pix, s3_r, s3_c, s3_q, &ns3,
					            pix, cascade_trees, t1_end, ntrees,
					            t1_offs, t1_ready, is_rot, is, qcos, qsin, ldim, s,
					            rcsq, &ndetections, maxndetections);
					n1 = 0;
				}
			}

			while(c <= c_end)
			{
				int ic = (int)c;
				if(ic > safe_max_c) break;
				int l0 = eval_tree6_1x(row_ptr + ic, off0);
				int k0 = (int)((pass_mask0 >> l0) & 1);
				t1_pix[n1] = row_off + (uint32_t)ic; t1_r[n1] = r; t1_c[n1] = c; t1_q[n1] = lut0[l0]; n1 += k0;
				c += dc;
				if(n1 >= T1_FLUSH)
				{
					flush_tier1(n1, t1_pix, t1_r, t1_c, t1_q,
					            s3_pix, s3_r, s3_c, s3_q, &ns3,
					            pix, cascade_trees, t1_end, ntrees,
					            t1_offs, t1_ready, is_rot, is, qcos, qsin, ldim, s,
					            rcsq, &ndetections, maxndetections);
					n1 = 0;
				}
			}
		}

		if(n1 > 0)
		{
			flush_tier1(n1, t1_pix, t1_r, t1_c, t1_q,
			            s3_pix, s3_r, s3_c, s3_q, &ns3,
			            pix, cascade_trees, t1_end, ntrees,
			            t1_offs, t1_ready, is_rot, is, qcos, qsin, ldim, s,
			            rcsq, &ndetections, maxndetections);
		}
		if(ns3 > 0)
		{
			flush_tier2(ns3, s3_pix, s3_r, s3_c, s3_q,
			            pix, cascade_trees, t1_end, ntrees,
			            is_rot, is, qcos, qsin, ldim, s,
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

/*
 *  This code is released under the MIT License.
 *  Original implementation Copyright (c) 2013 Nenad Markus
 *  (https://github.com/nenadmarkus/pico, arXiv:1305.4537)
 *
 *  picornt_exact.c — Minimal, 100% bit-exact pure-C11 speedup of picornt_original.c.
 *
 *  Design & Provenance (see docs/speed_experiments.md & bench/results/):
 *    1. Per-scale flat pixel offset precomputation (exp/picornt_v1_precomp.c):
 *       For fixed scale s and stride ldim, (r + tc*s)/256*ldim + (c + tc*s)/256
 *       simplifies to base[off] on all interior windows (bit-exact; 1-px rotated
 *       borders fall back to the exact scalar path).
 *    2. Branchless survivor compaction & Tree-0 64-bit pass mask
 *       (exp/picornt_v2_batch.c, exp/picornt_v3_scalebatch.c):
 *       Eliminates 50/50 early-stage branch mispredictions and skips float LUT
 *       comparisons on Tree-0 rejections.
 *    3. Two-tier survivor pooling (exp/picornt_v4_twotier.c, exp/picornt_v6_clean.c):
 *       Tier 1 (trees 0..3) keeps a 2 KB persistent L1 offset table; Tier 2 pools
 *       Stage-3 survivors across the scale and reuses a single 512 B L1 offset
 *       buffer for all deep trees (4..ntrees-1) whenever batch size n >= 4.
 *    4. Compact 8-byte survivors & cached column indices (exp/picornt_v5_8wide.c):
 *       Carries only (uint32_t pix_off, float q) through the cascade; exact float
 *       (r, c) is recovered only for final detections (valid since dr, dc >= 1.0f).
 *    5. Compact 8-wide ILP tree traversal (exp/picornt_v5_8wide.c, exp/picornt_v12_multiview.c):
 *       Evaluates 8 windows level-by-level in a tight loop (lv = 1..5) to hide
 *       6-step serial load latency while keeping code size and register spills low.
 *
 *  Constraints: portable C11, zero external dependencies, zero heap allocations,
 *  zero SIMD/assembly intrinsics. Verified 0.000000 max diff via tools/compare_dets.py
 *  against core/picornt_original.c on FDDB (6,120 dets; 7.71x faster), Caltech val_500
 *  (951 dets), 640x480 upright (109 dets; 4.10x faster), and 640x480 rot8 (174 dets;
 *  4.27x faster). See docs/core_comparison.md and bench/results/core_exact_*.txt.
 */

#include <stddef.h>
#include <stdint.h>
#include "picornt.h"

#define MAX(a, b) ((a)>(b)?(a):(b))
#define MIN(a, b) ((a)<(b)?(a):(b))

#define TIER1_TREES   4
#define T1_FLUSH      256
#define T1_CAP        (T1_FLUSH + 16)
#define S3_FLUSH      1024
#define S3_CAP        (S3_FLUSH + T1_CAP)
#define MAX_COL_CACHE 4096

static const int qcostable[32+1] = {
	256, 251, 236, 212, 181, 142, 97, 49, 0, -49, -97, -142, -181, -212, -236, -251,
	-256, -251, -236, -212, -181, -142, -97, -49, 0, 49, 97, 142, 181, 212, 236, 251, 256
};
static const int qsintable[32+1] = {
	0, 49, 97, 142, 181, 212, 236, 251, 256, 251, 236, 212, 181, 142, 97, 49,
	0, -49, -97, -142, -181, -212, -236, -251, -256, -251, -236, -212, -181, -142, -97, -49, 0
};

/* Branchless floor division matching (r*256 + x)/256 - r when r*256 + x >= 0. */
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
		off[2*idx + 0] = div256_floor((int32_t)tc[0] * s) * ldim + div256_floor((int32_t)tc[1] * s);
		off[2*idx + 1] = div256_floor((int32_t)tc[2] * s) * ldim + div256_floor((int32_t)tc[3] * s);
	}
}

static inline void precompute_tree6_rotated(
	int32_t* restrict off, const int8_t* restrict ptree, int qcos, int qsin, int ldim)
{
	for(int idx = 1; idx < 64; ++idx)
	{
		const int8_t* tc = ptree + 4*(idx - 1);
		off[2*idx + 0] = div65536_floor(qcos*(int32_t)tc[0] - qsin*(int32_t)tc[1]) * ldim
		               + div65536_floor(qsin*(int32_t)tc[0] + qcos*(int32_t)tc[1]);
		off[2*idx + 1] = div65536_floor(qcos*(int32_t)tc[2] - qsin*(int32_t)tc[3]) * ldim
		               + div65536_floor(qsin*(int32_t)tc[2] + qcos*(int32_t)tc[3]);
	}
}

#define TREE_STEP(b, idx, off) \
	((idx) = ((idx) << 1) + ((b)[(off)[2*(idx)]] <= (b)[(off)[2*(idx) + 1]]))

static inline int eval_tree6_1x(const uint8_t* restrict b, const int32_t* restrict off)
{
	int idx = 2 + (b[off[2]] <= b[off[3]]);
	for(int lv = 1; lv < 6; ++lv)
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
	int i0 = 2 + (b0[r0] <= b0[r1]), i1 = 2 + (b1[r0] <= b1[r1]);
	int i2 = 2 + (b2[r0] <= b2[r1]), i3 = 2 + (b3[r0] <= b3[r1]);
	for(int lv = 1; lv < 6; ++lv)
	{
		TREE_STEP(b0, i0, off); TREE_STEP(b1, i1, off);
		TREE_STEP(b2, i2, off); TREE_STEP(b3, i3, off);
	}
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
	int i0 = 2 + (b0[r0] <= b0[r1]), i1 = 2 + (b1[r0] <= b1[r1]);
	int i2 = 2 + (b2[r0] <= b2[r1]), i3 = 2 + (b3[r0] <= b3[r1]);
	int i4 = 2 + (b4[r0] <= b4[r1]), i5 = 2 + (b5[r0] <= b5[r1]);
	int i6 = 2 + (b6[r0] <= b6[r1]), i7 = 2 + (b7[r0] <= b7[r1]);
	for(int lv = 1; lv < 6; ++lv)
	{
		TREE_STEP(b0, i0, off); TREE_STEP(b1, i1, off);
		TREE_STEP(b2, i2, off); TREE_STEP(b3, i3, off);
		TREE_STEP(b4, i4, off); TREE_STEP(b5, i5, off);
		TREE_STEP(b6, i6, off); TREE_STEP(b7, i7, off);
	}
	*l0 = i0 - 64; *l1 = i1 - 64; *l2 = i2 - 64; *l3 = i3 - 64;
	*l4 = i4 - 64; *l5 = i5 - 64; *l6 = i6 - 64; *l7 = i7 - 64;
}

static inline int eval_tree6_direct_up(
	const uint8_t* restrict base, const int8_t* restrict ptree, int s, int ldim)
{
	const int8_t* tcodes = ptree - 4;
	int idx = 1;
	for(int j = 0; j < 6; ++j)
	{
		const int8_t* tc = tcodes + 4*idx;
		int32_t o1 = div256_floor((int32_t)tc[0] * s) * ldim + div256_floor((int32_t)tc[1] * s);
		int32_t o2 = div256_floor((int32_t)tc[2] * s) * ldim + div256_floor((int32_t)tc[3] * s);
		idx = (idx << 1) + (base[o1] <= base[o2]);
	}
	return idx - 64;
}

static inline int eval_tree6_direct_rot(
	const uint8_t* restrict base, const int8_t* restrict ptree, int qcos, int qsin, int ldim)
{
	const int8_t* tcodes = ptree - 4;
	int idx = 1;
	for(int j = 0; j < 6; ++j)
	{
		const int8_t* tc = tcodes + 4*idx;
		int32_t o1 = div65536_floor(qcos*(int32_t)tc[0] - qsin*(int32_t)tc[1]) * ldim
		           + div65536_floor(qsin*(int32_t)tc[0] + qcos*(int32_t)tc[1]);
		int32_t o2 = div65536_floor(qcos*(int32_t)tc[2] - qsin*(int32_t)tc[3]) * ldim
		           + div65536_floor(qsin*(int32_t)tc[2] + qcos*(int32_t)tc[3]);
		idx = (idx << 1) + (base[o1] <= base[o2]);
	}
	return idx - 64;
}

/* Recover exact IEEE-754 float r/c from unique integer coord (valid since dr, dc >= 1.0f). */
static inline float recover_exact_coord(int target_i, float start, float step)
{
	float v = start;
	while((int)v < target_i)
		v += step;
	return v;
}

static int apply_precomp_tree(
	int n, uint32_t* restrict bp, float* restrict bq,
	const uint8_t* restrict pix,
	const int32_t* restrict off, const float* restrict lut, float thr)
{
	/* Non-stage-ending sentinel trees (-15.0f) update scores in place and skip compaction. */
	if(thr <= -14.5f)
	{
		int any_rej = 0, k = 0;
		for(; k + 7 < n; k += 8)
		{
			int l0, l1, l2, l3, l4, l5, l6, l7;
			eval_tree6_8x(pix+bp[k+0], pix+bp[k+1], pix+bp[k+2], pix+bp[k+3],
			              pix+bp[k+4], pix+bp[k+5], pix+bp[k+6], pix+bp[k+7],
			              off, &l0, &l1, &l2, &l3, &l4, &l5, &l6, &l7);
			float q0 = bq[k+0]+lut[l0], q1 = bq[k+1]+lut[l1], q2 = bq[k+2]+lut[l2], q3 = bq[k+3]+lut[l3];
			float q4 = bq[k+4]+lut[l4], q5 = bq[k+5]+lut[l5], q6 = bq[k+6]+lut[l6], q7 = bq[k+7]+lut[l7];
			bq[k+0]=q0; bq[k+1]=q1; bq[k+2]=q2; bq[k+3]=q3;
			bq[k+4]=q4; bq[k+5]=q5; bq[k+6]=q6; bq[k+7]=q7;
			any_rej |= (q0<=thr)|(q1<=thr)|(q2<=thr)|(q3<=thr)|(q4<=thr)|(q5<=thr)|(q6<=thr)|(q7<=thr);
		}
		for(; k + 3 < n; k += 4)
		{
			int l0, l1, l2, l3;
			eval_tree6_4x(pix+bp[k+0], pix+bp[k+1], pix+bp[k+2], pix+bp[k+3], off, &l0, &l1, &l2, &l3);
			float q0 = bq[k+0]+lut[l0], q1 = bq[k+1]+lut[l1], q2 = bq[k+2]+lut[l2], q3 = bq[k+3]+lut[l3];
			bq[k+0]=q0; bq[k+1]=q1; bq[k+2]=q2; bq[k+3]=q3;
			any_rej |= (q0<=thr)|(q1<=thr)|(q2<=thr)|(q3<=thr);
		}
		for(; k < n; ++k)
		{
			float q0 = bq[k] + lut[eval_tree6_1x(pix + bp[k], off)];
			bq[k] = q0;
			any_rej |= (q0 <= thr);
		}
		if(!any_rej) return n;

		int out = 0;
		for(int j = 0; j < n; ++j)
		{
			int keep = (bq[j] > thr);
			bp[out] = bp[j]; bq[out] = bq[j];
			out += keep;
		}
		return out;
	}

	int out = 0, k = 0;
	for(; k + 7 < n; k += 8)
	{
		int l0, l1, l2, l3, l4, l5, l6, l7;
		eval_tree6_8x(pix+bp[k+0], pix+bp[k+1], pix+bp[k+2], pix+bp[k+3],
		              pix+bp[k+4], pix+bp[k+5], pix+bp[k+6], pix+bp[k+7],
		              off, &l0, &l1, &l2, &l3, &l4, &l5, &l6, &l7);
		float q0 = bq[k+0]+lut[l0]; bp[out]=bp[k+0]; bq[out]=q0; out += (q0>thr);
		float q1 = bq[k+1]+lut[l1]; bp[out]=bp[k+1]; bq[out]=q1; out += (q1>thr);
		float q2 = bq[k+2]+lut[l2]; bp[out]=bp[k+2]; bq[out]=q2; out += (q2>thr);
		float q3 = bq[k+3]+lut[l3]; bp[out]=bp[k+3]; bq[out]=q3; out += (q3>thr);
		float q4 = bq[k+4]+lut[l4]; bp[out]=bp[k+4]; bq[out]=q4; out += (q4>thr);
		float q5 = bq[k+5]+lut[l5]; bp[out]=bp[k+5]; bq[out]=q5; out += (q5>thr);
		float q6 = bq[k+6]+lut[l6]; bp[out]=bp[k+6]; bq[out]=q6; out += (q6>thr);
		float q7 = bq[k+7]+lut[l7]; bp[out]=bp[k+7]; bq[out]=q7; out += (q7>thr);
	}
	for(; k + 3 < n; k += 4)
	{
		int l0, l1, l2, l3;
		eval_tree6_4x(pix+bp[k+0], pix+bp[k+1], pix+bp[k+2], pix+bp[k+3], off, &l0, &l1, &l2, &l3);
		float q0 = bq[k+0]+lut[l0]; bp[out]=bp[k+0]; bq[out]=q0; out += (q0>thr);
		float q1 = bq[k+1]+lut[l1]; bp[out]=bp[k+1]; bq[out]=q1; out += (q1>thr);
		float q2 = bq[k+2]+lut[l2]; bp[out]=bp[k+2]; bq[out]=q2; out += (q2>thr);
		float q3 = bq[k+3]+lut[l3]; bp[out]=bp[k+3]; bq[out]=q3; out += (q3>thr);
	}
	for(; k < n; ++k)
	{
		float q0 = bq[k] + lut[eval_tree6_1x(pix + bp[k], off)];
		bp[out] = bp[k]; bq[out] = q0; out += (q0 > thr);
	}
	return out;
}

static void flush_tier2(
	int n, uint32_t* restrict bp, float* restrict bq,
	const uint8_t* restrict pix, const int8_t* restrict cascade_trees,
	int start_ti, int ntrees, int is_rot,
	int is, int qcos, int qsin, int ldim, float s, float dr, float dc,
	float* restrict rcsq, int* restrict ndetections, int maxndetections)
{
	const int tree_stride = 512;
	int32_t tmp_off[128];
	int ti = start_ti;
	const int8_t* ptree = cascade_trees + ti * tree_stride;

	while(n >= 4 && ti < ntrees)
	{
		if(is_rot) precompute_tree6_rotated(tmp_off, ptree, qcos, qsin, ldim);
		else       precompute_tree6_upright(tmp_off, ptree, is, ldim);
		n = apply_precomp_tree(n, bp, bq, pix, tmp_off,
		                       (const float*)(ptree + 252), *(const float*)(ptree + 508));
		ti++; ptree += tree_stride;
	}

	/* Remaining 1..3 survivors (or ti == ntrees): finish directly without 63-node precomp */
	for(int k = 0; k < n; ++k)
	{
		const uint8_t* restrict base = pix + bp[k];
		float acc = bq[k];
		float thr = *(const float*)(cascade_trees + (ti - 1) * tree_stride + 508);
		const int8_t* pt = cascade_trees + ti * tree_stride;
		int passed = 1;

		for(int i = ti; i < ntrees; ++i)
		{
			const float* lut = (const float*)(pt + 252);
			thr = *(const float*)(pt + 508);
			int lf = !is_rot ? eval_tree6_direct_up(base, pt, is, ldim)
			                 : eval_tree6_direct_rot(base, pt, qcos, qsin, ldim);
			acc += lut[lf];
			if(acc <= thr) { passed = 0; break; }
			pt += tree_stride;
		}

		if(passed && *ndetections < maxndetections)
		{
			int ir = (int)(bp[k] / (uint32_t)ldim);
			int ic = (int)(bp[k] % (uint32_t)ldim);
			float start = s/2 + 1;
			int nd = (*ndetections)++;
			rcsq[4*nd + 0] = recover_exact_coord(ir, start, dr);
			rcsq[4*nd + 1] = recover_exact_coord(ic, start, dc);
			rcsq[4*nd + 2] = s;
			rcsq[4*nd + 3] = acc - thr;
		}
	}
}

static inline void flush_tier1(
	int n1, uint32_t* restrict t1_pix, float* restrict t1_q,
	uint32_t* restrict s3_pix, float* restrict s3_q, int* restrict ns3,
	const uint8_t* restrict pix, const int8_t* restrict cascade_trees,
	int t1_end, int ntrees, int32_t t1_offs[][128], uint8_t* restrict t1_ready,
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
			if(is_rot) precompute_tree6_rotated(t1_offs[ti], ptree, qcos, qsin, ldim);
			else       precompute_tree6_upright(t1_offs[ti], ptree, is, ldim);
			t1_ready[ti] = 1;
		}
		n = apply_precomp_tree(n, t1_pix, t1_q, pix, t1_offs[ti],
		                       (const float*)(ptree + 252), *(const float*)(ptree + 508));
	}
	if(n > 0)
	{
		int dst = *ns3;
		for(int k = 0; k < n; ++k) { s3_pix[dst] = t1_pix[k]; s3_q[dst] = t1_q[k]; dst++; }
		*ns3 = dst;
		if(dst >= S3_FLUSH)
		{
			flush_tier2(dst, s3_pix, s3_q, pix, cascade_trees, t1_end, ntrees, is_rot,
			            is, qcos, qsin, ldim, s, dr, dc, rcsq, ndetections, maxndetections);
			*ns3 = 0;
		}
	}
}

static int run_cascade_scalar(void* cascade, float* o, int r, int c, int s, void* vppixels, int nrows, int ncols, int ldim)
{
	const uint8_t* pixels = (const uint8_t*)vppixels;
	int tdepth = ((int*)cascade)[2];
	int ntrees = ((int*)cascade)[3];
	r *= 256; c *= 256;
	if((r+128*s)/256>=nrows || (r-128*s)/256<0 || (c+128*s)/256>=ncols || (c-128*s)/256<0)
		return -1;
	int offset = ((1<<tdepth)-1)*(int)sizeof(int32_t) + (1<<tdepth)*(int)sizeof(float) + (int)sizeof(float);
	const int8_t* ptree = (const int8_t*)cascade + 2*sizeof(float) + 2*sizeof(int);
	float acc = 0.0f, thr = 0.0f;
	for(int i = 0; i < ntrees; ++i)
	{
		const int8_t* tcodes = ptree - 4;
		const float* lut = (const float*)(ptree + ((1<<tdepth)-1)*sizeof(int32_t));
		thr = *(const float*)(ptree + ((1<<tdepth)-1)*sizeof(int32_t) + (1<<tdepth)*sizeof(float));
		int idx = 1;
		for(int j = 0; j < tdepth; ++j)
			idx = 2*idx + (pixels[(r+tcodes[4*idx+0]*s)/256*ldim+(c+tcodes[4*idx+1]*s)/256]
			            <= pixels[(r+tcodes[4*idx+2]*s)/256*ldim+(c+tcodes[4*idx+3]*s)/256]);
		acc += lut[idx-(1<<tdepth)];
		if(acc <= thr) return -1;
		ptree += offset;
	}
	*o = acc - thr;
	return +1;
}

static int run_rotated_cascade_scalar(void* cascade, float* o, int r, int c, int s, float a, void* vppixels, int nrows, int ncols, int ldim)
{
	const uint8_t* pixels = (const uint8_t*)vppixels;
	int tdepth = ((int*)cascade)[2];
	int ntrees = ((int*)cascade)[3];
	r *= 65536; c *= 65536;
	if((r+46341*s)/65536>=nrows || (r-46341*s)/65536<0 || (c+46341*s)/65536>=ncols || (c-46341*s)/65536<0)
		return -1;
	int offset = ((1<<tdepth)-1)*(int)sizeof(int32_t) + (1<<tdepth)*(int)sizeof(float) + (int)sizeof(float);
	const int8_t* ptree = (const int8_t*)cascade + 2*sizeof(float) + 2*sizeof(int);
	float acc = 0.0f, thr = 0.0f;
	int qsin = s*qsintable[(int)(32*a)];
	int qcos = s*qcostable[(int)(32*a)];
	for(int i = 0; i < ntrees; ++i)
	{
		const int8_t* tcodes = ptree - 4;
		const float* lut = (const float*)(ptree + ((1<<tdepth)-1)*sizeof(int32_t));
		thr = *(const float*)(ptree + ((1<<tdepth)-1)*sizeof(int32_t) + (1<<tdepth)*sizeof(float));
		int idx = 1;
		for(int j = 0; j < tdepth; ++j)
		{
			int r1 = (r + qcos*tcodes[4*idx+0] - qsin*tcodes[4*idx+1])/65536;
			int c1 = (c + qsin*tcodes[4*idx+0] + qcos*tcodes[4*idx+1])/65536;
			int r2 = (r + qcos*tcodes[4*idx+2] - qsin*tcodes[4*idx+3])/65536;
			int c2 = (c + qsin*tcodes[4*idx+2] + qcos*tcodes[4*idx+3])/65536;
			idx = 2*idx + (pixels[r1*ldim+c1] <= pixels[r2*ldim+c2]);
		}
		acc += lut[idx-(1<<tdepth)];
		if(acc <= thr) return -1;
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
	const uint8_t* restrict pix = (const uint8_t*)pixels;
	int tdepth = ((int*)cascade)[2];
	int ntrees = ((int*)cascade)[3];

	/* Generic fallback for non-depth-6 cascades or huge buffers */
	if(tdepth != 6 || ntrees <= 0 || (uint64_t)nrows * (uint64_t)ldim > 0x7FFFFFFFu)
	{
		float s = minsize;
		int ndetections = 0;
		while(s <= maxsize)
		{
			float dr = MAX(stridefactor*s, 1.0f), dc = dr;
			for(float r=s/2+1; r<=nrows-s/2-1; r+=dr)
				for(float c=s/2+1; c<=ncols-s/2-1; c+=dc)
				{
					float q;
					int t = (0.0f == angle)
						? run_cascade_scalar(cascade, &q, (int)r, (int)c, (int)s, pixels, nrows, ncols, ldim)
						: run_rotated_cascade_scalar(cascade, &q, (int)r, (int)c, (int)s, angle, pixels, nrows, ncols, ldim);
					if(t == 1 && ndetections < maxndetections)
					{
						rcsq[4*ndetections+0] = r; rcsq[4*ndetections+1] = c;
						rcsq[4*ndetections+2] = s; rcsq[4*ndetections+3] = q;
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
		if(lut0[lf] > thr0) pass_mask0 |= ((uint64_t)1 << lf);

	int32_t  t1_offs[TIER1_TREES][128];
	uint8_t  t1_ready[TIER1_TREES];
	uint32_t t1_pix[T1_CAP], s3_pix[S3_CAP];
	float    t1_q[T1_CAP],   s3_q[S3_CAP];
	int32_t  col_ic[MAX_COL_CACHE];

	int ndetections = 0;
	float s = minsize;
	int is_rot = (angle != 0.0f);
	int aidx = is_rot ? (int)(32.0f * angle) : 0;

	while(s <= maxsize)
	{
		int is = (int)s;
		float dr = MAX(stridefactor*s, 1.0f), dc = dr;
		int qcos = is_rot ? is * qcostable[aidx] : 0;
		int qsin = is_rot ? is * qsintable[aidx] : 0;

		int safe_min   = is_rot ? ((46341 * is + 65535) / 65536) : ((128 * is + 255) / 256);
		int orig_min   = is_rot ? ((46341 * is) / 65536)         : ((128 * is) / 256);
		int safe_max_r = is_rot ? (nrows - 1 - (46341 * is) / 65536) : (nrows - 1 - (128 * is) / 256);
		int safe_max_c = is_rot ? (ncols - 1 - (46341 * is) / 65536) : (ncols - 1 - (128 * is) / 256);
		float r_end = (float)nrows - s/2 - 1, c_end = (float)ncols - s/2 - 1;

		int n_cols = 0, has_left_border = 0;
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
			if(ir < orig_min || ir > safe_max_r) continue;

			/* Exact 1-px border fallback (for bit-exact rotated boundary behavior) */
			if(ir < safe_min || n_cols < 0)
			{
				for(float c = s/2 + 1; c <= c_end; c += dc)
				{
					int ic = (int)c;
					if(ic < orig_min || ic > safe_max_c) continue;
					float q;
					int t = is_rot
						? run_rotated_cascade_scalar(cascade, &q, ir, ic, is, angle, pixels, nrows, ncols, ldim)
						: run_cascade_scalar(cascade, &q, ir, ic, is, pixels, nrows, ncols, ldim);
					if(t == 1 && ndetections < maxndetections)
					{
						rcsq[4*ndetections+0] = r; rcsq[4*ndetections+1] = c;
						rcsq[4*ndetections+2] = s; rcsq[4*ndetections+3] = q;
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
							? run_rotated_cascade_scalar(cascade, &q, ir, ic, is, angle, pixels, nrows, ncols, ldim)
							: run_cascade_scalar(cascade, &q, ir, ic, is, pixels, nrows, ncols, ldim);
						if(t == 1 && ndetections < maxndetections)
						{
							rcsq[4*ndetections+0] = r; rcsq[4*ndetections+1] = c;
							rcsq[4*ndetections+2] = s; rcsq[4*ndetections+3] = q;
							++ndetections;
						}
					}
				}
			}

			if(n_cols == 0) continue;

			if(!t1_ready[0])
			{
				if(is_rot) precompute_tree6_rotated(t1_offs[0], cascade_trees, qcos, qsin, ldim);
				else       precompute_tree6_upright(t1_offs[0], cascade_trees, is, ldim);
				t1_ready[0] = 1;
			}

			uint32_t row_off = (uint32_t)ir * (uint32_t)ldim;
			const uint8_t* restrict row_ptr = pix + row_off;
			const int32_t* restrict off0 = t1_offs[0];
			int ci = 0;

			for(; ci + 7 < n_cols; ci += 8)
			{
				int l0, l1, l2, l3, l4, l5, l6, l7;
				eval_tree6_8x(row_ptr+col_ic[ci+0], row_ptr+col_ic[ci+1], row_ptr+col_ic[ci+2], row_ptr+col_ic[ci+3],
				              row_ptr+col_ic[ci+4], row_ptr+col_ic[ci+5], row_ptr+col_ic[ci+6], row_ptr+col_ic[ci+7],
				              off0, &l0, &l1, &l2, &l3, &l4, &l5, &l6, &l7);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci+0]; t1_q[n1]=lut0[l0]; n1 += (int)((pass_mask0>>l0)&1);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci+1]; t1_q[n1]=lut0[l1]; n1 += (int)((pass_mask0>>l1)&1);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci+2]; t1_q[n1]=lut0[l2]; n1 += (int)((pass_mask0>>l2)&1);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci+3]; t1_q[n1]=lut0[l3]; n1 += (int)((pass_mask0>>l3)&1);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci+4]; t1_q[n1]=lut0[l4]; n1 += (int)((pass_mask0>>l4)&1);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci+5]; t1_q[n1]=lut0[l5]; n1 += (int)((pass_mask0>>l5)&1);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci+6]; t1_q[n1]=lut0[l6]; n1 += (int)((pass_mask0>>l6)&1);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci+7]; t1_q[n1]=lut0[l7]; n1 += (int)((pass_mask0>>l7)&1);
				if(n1 >= T1_FLUSH)
				{
					flush_tier1(n1, t1_pix, t1_q, s3_pix, s3_q, &ns3, pix, cascade_trees, t1_end, ntrees,
					            t1_offs, t1_ready, is_rot, is, qcos, qsin, ldim, s, dr, dc,
					            rcsq, &ndetections, maxndetections);
					n1 = 0;
				}
			}
			for(; ci + 3 < n_cols; ci += 4)
			{
				int l0, l1, l2, l3;
				eval_tree6_4x(row_ptr+col_ic[ci+0], row_ptr+col_ic[ci+1], row_ptr+col_ic[ci+2], row_ptr+col_ic[ci+3],
				              off0, &l0, &l1, &l2, &l3);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci+0]; t1_q[n1]=lut0[l0]; n1 += (int)((pass_mask0>>l0)&1);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci+1]; t1_q[n1]=lut0[l1]; n1 += (int)((pass_mask0>>l1)&1);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci+2]; t1_q[n1]=lut0[l2]; n1 += (int)((pass_mask0>>l2)&1);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci+3]; t1_q[n1]=lut0[l3]; n1 += (int)((pass_mask0>>l3)&1);
				if(n1 >= T1_FLUSH)
				{
					flush_tier1(n1, t1_pix, t1_q, s3_pix, s3_q, &ns3, pix, cascade_trees, t1_end, ntrees,
					            t1_offs, t1_ready, is_rot, is, qcos, qsin, ldim, s, dr, dc,
					            rcsq, &ndetections, maxndetections);
					n1 = 0;
				}
			}
			for(; ci < n_cols; ++ci)
			{
				int l0 = eval_tree6_1x(row_ptr + col_ic[ci], off0);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci]; t1_q[n1]=lut0[l0]; n1 += (int)((pass_mask0>>l0)&1);
				if(n1 >= T1_FLUSH)
				{
					flush_tier1(n1, t1_pix, t1_q, s3_pix, s3_q, &ns3, pix, cascade_trees, t1_end, ntrees,
					            t1_offs, t1_ready, is_rot, is, qcos, qsin, ldim, s, dr, dc,
					            rcsq, &ndetections, maxndetections);
					n1 = 0;
				}
			}
		}

		if(n1 > 0)
			flush_tier1(n1, t1_pix, t1_q, s3_pix, s3_q, &ns3, pix, cascade_trees, t1_end, ntrees,
			            t1_offs, t1_ready, is_rot, is, qcos, qsin, ldim, s, dr, dc,
			            rcsq, &ndetections, maxndetections);
		if(ns3 > 0)
			flush_tier2(ns3, s3_pix, s3_q, pix, cascade_trees, t1_end, ntrees, is_rot,
			            is, qcos, qsin, ldim, s, dr, dc, rcsq, &ndetections, maxndetections);

		s = scalefactor * s;
	}

	return ndetections;
}

/* Exact original clustering & temporal memory from core/picornt_original.c */
static float get_overlap(float r1, float c1, float s1, float r2, float c2, float s2)
{
	float overr = MAX(0.0f, MIN(r1+s1/2, r2+s2/2) - MAX(r1-s1/2, r2-s2/2));
	float overc = MAX(0.0f, MIN(c1+s1/2, c2+s2/2) - MAX(c1-s1/2, c2-s2/2));
	return overr*overc/(s1*s1+s2*s2-overr*overc);
}

static void ccdfs(int a[], int i, float rcsq[], int n)
{
	for(int j = 0; j < n; ++j)
		if(a[j]==0 && get_overlap(rcsq[4*i+0], rcsq[4*i+1], rcsq[4*i+2], rcsq[4*j+0], rcsq[4*j+1], rcsq[4*j+2]) > 0.3f)
		{
			a[j] = a[i];
			ccdfs(a, j, rcsq, n);
		}
}

int cluster_detections(float rcsq[], int n)
{
	if(!n) return 0;
	int a[4096];
	for(int i = 0; i < n; ++i) a[i] = 0;

	int cc = 1;
	for(int i = 0; i < n; ++i)
		if(a[i] == 0) { a[i] = cc; ccdfs(a, i, rcsq, n); ++cc; }
	int ncc = cc - 1;
	if(!ncc) return 0;

	int idx = 0;
	for(int c = 1; c <= ncc; ++c)
	{
		int k = 0;
		float sumqs = 0.0f, sumrs = 0.0f, sumcs = 0.0f, sumss = 0.0f;
		for(int i = 0; i < n; ++i)
			if(a[i] == c)
			{
				sumrs += rcsq[4*i+0]; sumcs += rcsq[4*i+1];
				sumss += rcsq[4*i+2]; sumqs += rcsq[4*i+3];
				++k;
			}
		rcsq[4*idx+0] = sumrs / k;
		rcsq[4*idx+1] = sumcs / k;
		rcsq[4*idx+2] = sumss / k;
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
	for(int i = 0; i < counts[*slot]; ++i)
		for(int t = 0; t < 4; ++t)
			memory[*slot*4*maxslotsize + 4*i + t] = rcsq[4*i + t];
	*slot = (*slot + 1) % nmemslots;

	ndets = 0;
	for(int i = 0; i < nmemslots; ++i)
		for(int j = 0; j < counts[i]; ++j)
		{
			if(ndets >= maxndets) return ndets;
			for(int t = 0; t < 4; ++t)
				rcsq[4*ndets + t] = memory[i*4*maxslotsize + 4*j + t];
			++ndets;
		}
	return ndets;
}

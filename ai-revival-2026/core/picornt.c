/*
 *  This code is released under the MIT License.
 *  Original implementation Copyright (c) 2013 Nenad Markus
 *  (https://github.com/nenadmarkus/pico, arXiv:1305.4537)
 *
 *  picornt.c — Distilled fast + accurate pure-C11 runtime candidate.
 *
 *  Design & Provenance (all validated in docs/speed_experiments.md,
 *  docs/accuracy_experiments.md, docs/core_comparison.md, and bench/results/):
 *    1. Compact two-tier 8-wide ILP cascade kernel (from exp/picornt_v1_precomp.c
 *       through exp/picornt_v6_clean.c & exp/picornt_v12_multiview.c):
 *       Precomputes flat per-scale pixel offsets into a 2 KB L1 table (trees 0..3)
 *       and a reusable 512 B L1 table (trees 4..ntrees-1), compacts 8-byte survivors
 *       (pix_off, q) branchlessly, and evaluates 8 windows level-by-level in a tight
 *       loop to hide serial load latency without register spilling.
 *    2. Intra-stage soft-cascade early exits (from exp/picornt_v8_softexit.c &
 *       exp/picornt_v10_combo.c):
 *       Applies each stage's rejection threshold to its internal sentinel (-15.0f)
 *       trees (+ optional PICO_SOFT_BIAS, default 0.0f), pruning hopeless windows
 *       mid-stage across all scales and orientations while preserving/improving low-FP ROC.
 *    3. Lazy 2x/4x stack box pyramid for large scales (from exp/picornt_v9_pyramid.c
 *       & exp/picornt_v10_combo.c):
 *       Builds 2x2 box-averaged half/quarter-res buffers on the stack (zero heap)
 *       only when scanning scales >= 96 / 192 px, keeping large-scale taps in L1
 *       cache and anti-aliasing large faces.
 *    4. Improved clustering (from exp/picornt_v11_cluster.c & exp/picornt_v12_multiview.c):
 *       - Greedy peak-centered clustering (IoU > 0.30): avoids transitive crowd
 *         chaining and recursive DFS stack overflow.
 *       - Confidence-weighted averaging (w = q): centers boxes on high-confidence hits.
 *       - Nested-box containment decay (IoMin > 0.75, q *= 0.20): demotes small
 *         eye/nose/mouth false alarms nested inside larger face boxes.
 *    5. Optional zero-copy horizontal-flip ensemble (from exp/picornt_v12_multiview.c):
 *       Compile with -DPICO_FLIP_ENSEMBLE=1 to also evaluate the horizontally
 *       mirrored cascade (-tc_c offsets, zero image copy) for +2-3% extra FDDB recall.
 *
 *  Constraints: portable C11, zero external dependencies, zero heap allocations,
 *  zero SIMD/assembly intrinsics. Verified against core/picornt_original.c on full
 *  FDDB (8.54x faster, +8.08% @ 25 FP / +3.73% @ 50 FP / +1.82% @ 100 FP Discrete
 *  ROC), 640x480 upright (6.65x faster, 0.126 ms/img), and 640x480 rot8 (7.22x faster,
 *  0.712 ms/img). See docs/core_comparison.md and bench/results/core_*.txt.
 */

#include <stddef.h>
#include <stdint.h>
#include "picornt.h"

#define MAX(a, b) ((a)>(b)?(a):(b))
#define MIN(a, b) ((a)<(b)?(a):(b))

#ifndef PICO_SOFT_BIAS
#define PICO_SOFT_BIAS     0.0f   /* Increase (e.g. 0.35f) for extra speed over low-FP recall */
#endif
#ifndef PICO_FLIP_ENSEMBLE
#define PICO_FLIP_ENSEMBLE 0      /* Set to 1 for zero-copy horizontal-flip 2x ensemble */
#endif
#ifndef PICO_PYR_S1
#define PICO_PYR_S1        96.0f
#endif
#ifndef PICO_PYR_S2
#define PICO_PYR_S2        192.0f
#endif

#define PYR1_MAX_BYTES 131072 /* 128 KB stack scratch (covers 640x480 / 720x720) */
#define PYR2_MAX_BYTES 32768  /*  32 KB stack scratch */

#define TIER1_TREES    4
#define T1_FLUSH       256
#define T1_CAP         (T1_FLUSH + 16)
#define S3_FLUSH       1024
#define S3_CAP         (S3_FLUSH + T1_CAP)
#define MAX_COL_CACHE  4096
#define MAX_SOFT_TREES 1024

static const int qcostable[32+1] = {
	256, 251, 236, 212, 181, 142, 97, 49, 0, -49, -97, -142, -181, -212, -236, -251,
	-256, -251, -236, -212, -181, -142, -97, -49, 0, 49, 97, 142, 181, 212, 236, 251, 256
};
static const int qsintable[32+1] = {
	0, 49, 97, 142, 181, 212, 236, 251, 256, 251, 236, 212, 181, 142, 97, 49,
	0, -49, -97, -142, -181, -212, -236, -251, -256, -251, -236, -212, -181, -142, -97, -49, 0
};

#if defined(__GNUC__) || defined(__clang__)
static inline int32_t div256_floor(int32_t x)   { return x >> 8; }
static inline int32_t div65536_floor(int32_t x) { return x >> 16; }
#else
static inline int32_t div256_floor(int32_t x)   { return (int32_t)(((uint32_t)(x + (1 << 24))) >> 8) - (1 << 16); }
static inline int32_t div65536_floor(int32_t x) { return (int32_t)(((uint32_t)(x + (1 << 30))) >> 16) - (1 << 14); }
#endif

static void downsample_2x(const uint8_t* restrict src, int sldim, uint8_t* restrict dst, int dh, int dw)
{
	for(int y = 0; y < dh; ++y)
	{
		const uint8_t* restrict r0 = src + (size_t)(2*y) * (size_t)sldim;
		const uint8_t* restrict r1 = r0 + (size_t)sldim;
		uint8_t* restrict out = dst + (size_t)y * (size_t)dw;
		for(int x = 0; x < dw; ++x)
			out[x] = (uint8_t)(((uint32_t)r0[2*x] + r0[2*x+1] + r1[2*x] + r1[2*x+1] + 2u) >> 2);
	}
}

/* Propagate each stage's exit threshold backward onto its internal -15.0f trees. */
static void build_soft_thresholds(const int8_t* cascade_trees, int ntrees, float* soft_thr)
{
	int n = ntrees < MAX_SOFT_TREES ? ntrees : MAX_SOFT_TREES;
	float stage_thr = -15.0f;
	for(int i = n - 1; i >= 0; --i)
	{
		float thr = *(const float*)(cascade_trees + i * 512 + 508);
		if(thr > -14.5f) stage_thr = thr;
		float cand = stage_thr + (float)(PICO_SOFT_BIAS);
		soft_thr[i] = cand > thr ? cand : thr;
	}
}

static inline void precompute_tree6_upright(
	int32_t* restrict off, const int8_t* restrict ptree, int s, int ldim, int flip_sign)
{
	for(int idx = 1; idx < 64; ++idx)
	{
		const int8_t* tc = ptree + 4*(idx - 1);
		off[2*idx + 0] = div256_floor((int32_t)tc[0] * s) * ldim + div256_floor((int32_t)tc[1] * flip_sign * s);
		off[2*idx + 1] = div256_floor((int32_t)tc[2] * s) * ldim + div256_floor((int32_t)tc[3] * flip_sign * s);
	}
}

static inline void precompute_tree6_rotated(
	int32_t* restrict off, const int8_t* restrict ptree, int qcos, int qsin, int ldim, int flip_sign)
{
	for(int idx = 1; idx < 64; ++idx)
	{
		const int8_t* tc = ptree + 4*(idx - 1);
		int32_t c1 = (int32_t)tc[1] * flip_sign, c2 = (int32_t)tc[3] * flip_sign;
		off[2*idx + 0] = div65536_floor(qcos*(int32_t)tc[0] - qsin*c1) * ldim
		               + div65536_floor(qsin*(int32_t)tc[0] + qcos*c1);
		off[2*idx + 1] = div65536_floor(qcos*(int32_t)tc[2] - qsin*c2) * ldim
		               + div65536_floor(qsin*(int32_t)tc[2] + qcos*c2);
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
	const uint8_t* restrict base, const int8_t* restrict ptree, int s, int ldim, int fs)
{
	const int8_t* tcodes = ptree - 4;
	int idx = 1;
	for(int j = 0; j < 6; ++j)
	{
		const int8_t* tc = tcodes + 4*idx;
		int32_t o1 = div256_floor((int32_t)tc[0] * s) * ldim + div256_floor((int32_t)tc[1] * fs * s);
		int32_t o2 = div256_floor((int32_t)tc[2] * s) * ldim + div256_floor((int32_t)tc[3] * fs * s);
		idx = (idx << 1) + (base[o1] <= base[o2]);
	}
	return idx - 64;
}

static inline int eval_tree6_direct_rot(
	const uint8_t* restrict base, const int8_t* restrict ptree, int qcos, int qsin, int ldim, int fs)
{
	const int8_t* tcodes = ptree - 4;
	int idx = 1;
	for(int j = 0; j < 6; ++j)
	{
		const int8_t* tc = tcodes + 4*idx;
		int32_t c1 = (int32_t)tc[1] * fs, c2 = (int32_t)tc[3] * fs;
		int32_t o1 = div65536_floor(qcos*(int32_t)tc[0] - qsin*c1) * ldim
		           + div65536_floor(qsin*(int32_t)tc[0] + qcos*c1);
		int32_t o2 = div65536_floor(qcos*(int32_t)tc[2] - qsin*c2) * ldim
		           + div65536_floor(qsin*(int32_t)tc[2] + qcos*c2);
		idx = (idx << 1) + (base[o1] <= base[o2]);
	}
	return idx - 64;
}

static inline float recover_exact_coord(int target_i, float start, float step)
{
	float v = start;
	while((int)v < target_i) v += step;
	return v;
}

static int apply_precomp_tree(
	int n, uint32_t* restrict bp, float* restrict bq,
	const uint8_t* restrict pix,
	const int32_t* restrict off, const float* restrict lut, float thr)
{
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
	const float* restrict soft_thr,
	int start_ti, int ntrees, int is_rot, int flip_sign,
	int is, int qcos, int qsin, int ldim, float s_lvl, float dr, float dc, float pyr_scale,
	float* restrict rcsq, int* restrict ndetections, int maxndetections)
{
	const int tree_stride = 512;
	int32_t tmp_off[128];
	int ti = start_ti;
	const int8_t* ptree = cascade_trees + ti * tree_stride;

	while(n >= 4 && ti < ntrees)
	{
		if(is_rot) precompute_tree6_rotated(tmp_off, ptree, qcos, qsin, ldim, flip_sign);
		else       precompute_tree6_upright(tmp_off, ptree, is, ldim, flip_sign);
		float thr = (ti < MAX_SOFT_TREES) ? soft_thr[ti] : *(const float*)(ptree + 508);
		n = apply_precomp_tree(n, bp, bq, pix, tmp_off, (const float*)(ptree + 252), thr);
		ti++; ptree += tree_stride;
	}

	float final_thr = *(const float*)(cascade_trees + (ntrees - 1) * tree_stride + 508);
	for(int k = 0; k < n; ++k)
	{
		const uint8_t* restrict base = pix + bp[k];
		float acc = bq[k];
		const int8_t* pt = cascade_trees + ti * tree_stride;
		int passed = 1;

		for(int i = ti; i < ntrees; ++i)
		{
			const float* lut = (const float*)(pt + 252);
			float thr = (i < MAX_SOFT_TREES) ? soft_thr[i] : *(const float*)(pt + 508);
			int lf = !is_rot ? eval_tree6_direct_up(base, pt, is, ldim, flip_sign)
			                 : eval_tree6_direct_rot(base, pt, qcos, qsin, ldim, flip_sign);
			acc += lut[lf];
			if(acc <= thr) { passed = 0; break; }
			pt += tree_stride;
		}

		if(passed && *ndetections < maxndetections)
		{
			int ir = (int)(bp[k] / (uint32_t)ldim);
			int ic = (int)(bp[k] % (uint32_t)ldim);
			float start = s_lvl/2 + 1;
			int nd = (*ndetections)++;
			rcsq[4*nd + 0] = pyr_scale * recover_exact_coord(ir, start, dr);
			rcsq[4*nd + 1] = pyr_scale * recover_exact_coord(ic, start, dc);
			rcsq[4*nd + 2] = pyr_scale * s_lvl;
			rcsq[4*nd + 3] = acc - final_thr;
		}
	}
}

static inline void flush_tier1(
	int n1, uint32_t* restrict t1_pix, float* restrict t1_q,
	uint32_t* restrict s3_pix, float* restrict s3_q, int* restrict ns3,
	const uint8_t* restrict pix, const int8_t* restrict cascade_trees,
	const float* restrict soft_thr,
	int t1_end, int ntrees, int32_t t1_offs[][128], uint8_t* restrict t1_ready,
	int is_rot, int flip_sign, int is, int qcos, int qsin, int ldim,
	float s_lvl, float dr, float dc, float pyr_scale,
	float* restrict rcsq, int* restrict ndetections, int maxndetections)
{
	const int tree_stride = 512;
	int n = n1;
	for(int ti = 1; ti < t1_end && n > 0; ++ti)
	{
		const int8_t* ptree = cascade_trees + ti * tree_stride;
		if(!t1_ready[ti])
		{
			if(is_rot) precompute_tree6_rotated(t1_offs[ti], ptree, qcos, qsin, ldim, flip_sign);
			else       precompute_tree6_upright(t1_offs[ti], ptree, is, ldim, flip_sign);
			t1_ready[ti] = 1;
		}
		float thr = (ti < MAX_SOFT_TREES) ? soft_thr[ti] : *(const float*)(ptree + 508);
		n = apply_precomp_tree(n, t1_pix, t1_q, pix, t1_offs[ti], (const float*)(ptree + 252), thr);
	}
	if(n > 0)
	{
		int dst = *ns3;
		for(int k = 0; k < n; ++k) { s3_pix[dst] = t1_pix[k]; s3_q[dst] = t1_q[k]; dst++; }
		*ns3 = dst;
		if(dst >= S3_FLUSH)
		{
			flush_tier2(dst, s3_pix, s3_q, pix, cascade_trees, soft_thr, t1_end, ntrees,
			            is_rot, flip_sign, is, qcos, qsin, ldim, s_lvl, dr, dc, pyr_scale,
			            rcsq, ndetections, maxndetections);
			*ns3 = 0;
		}
	}
}

static int run_cascade_scalar(void* cascade, float* o, int r, int c, int s, void* vppixels, int nrows, int ncols, int ldim)
{
	const uint8_t* pixels = (const uint8_t*)vppixels;
	int tdepth = ((int*)cascade)[2], ntrees = ((int*)cascade)[3];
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
	int tdepth = ((int*)cascade)[2], ntrees = ((int*)cascade)[3];
	r *= 65536; c *= 65536;
	if((r+46341*s)/65536>=nrows || (r-46341*s)/65536<0 || (c+46341*s)/65536>=ncols || (c-46341*s)/65536<0)
		return -1;
	int offset = ((1<<tdepth)-1)*(int)sizeof(int32_t) + (1<<tdepth)*(int)sizeof(float) + (int)sizeof(float);
	const int8_t* ptree = (const int8_t*)cascade + 2*sizeof(float) + 2*sizeof(int);
	float acc = 0.0f, thr = 0.0f;
	int qsin = s*qsintable[(int)(32*a)], qcos = s*qcostable[(int)(32*a)];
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

static int find_objects_view(
	float rcsq[], int maxndetections,
	const int8_t* cascade_trees, int ntrees, const float* soft_thr, uint64_t pass_mask0,
	float angle, int flip_sign,
	const uint8_t* orig_pix, int nrows, int ncols, int ldim,
	uint8_t* pyr1, int h1, int w1, int can_pyr1, int* built_pyr1,
	uint8_t* pyr2, int h2, int w2, int can_pyr2, int* built_pyr2,
	float scalefactor, float stridefactor, float minsize, float maxsize)
{
	int t1_end = ntrees < TIER1_TREES ? ntrees : TIER1_TREES;
	const float* restrict lut0 = (const float*)(cascade_trees + 252);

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
		const uint8_t* restrict pix = orig_pix;
		int nr = nrows, nc = ncols, ld = ldim;
		float s_lvl = s, pyr_scale = 1.0f;

		if(s >= (float)(PICO_PYR_S2) && can_pyr2)
		{
			if(!*built_pyr1) { downsample_2x(orig_pix, ldim, pyr1, h1, w1); *built_pyr1 = 1; }
			if(!*built_pyr2) { downsample_2x(pyr1, w1, pyr2, h2, w2); *built_pyr2 = 1; }
			pix = pyr2; nr = h2; nc = w2; ld = w2;
			s_lvl = s * 0.25f; pyr_scale = 4.0f;
		}
		else if(s >= (float)(PICO_PYR_S1) && can_pyr1)
		{
			if(!*built_pyr1) { downsample_2x(orig_pix, ldim, pyr1, h1, w1); *built_pyr1 = 1; }
			pix = pyr1; nr = h1; nc = w1; ld = w1;
			s_lvl = s * 0.5f; pyr_scale = 2.0f;
		}

		int is = (int)s_lvl;
		float dr = MAX(stridefactor * s_lvl, 1.0f), dc = dr;
		int qcos = is_rot ? is * qcostable[aidx] : 0;
		int qsin = is_rot ? is * qsintable[aidx] : 0;

		int safe_min   = is_rot ? ((46341 * is + 65535) / 65536) : ((128 * is + 255) / 256);
		int safe_max_r = is_rot ? (nr - 1 - (46341 * is) / 65536) : (nr - 1 - (128 * is) / 256);
		int safe_max_c = is_rot ? (nc - 1 - (46341 * is) / 65536) : (nc - 1 - (128 * is) / 256);
		float r_end = (float)nr - s_lvl/2 - 1, c_end = (float)nc - s_lvl/2 - 1;

		int n_cols = 0;
		for(float c = s_lvl/2 + 1; c <= c_end && n_cols < MAX_COL_CACHE; c += dc)
		{
			int ic = (int)c;
			if(ic < safe_min) continue;
			if(ic > safe_max_c) break;
			col_ic[n_cols++] = ic;
		}
		if(n_cols == 0) { s *= scalefactor; continue; }

		for(int i = 0; i < t1_end; ++i) t1_ready[i] = 0;
		int n1 = 0, ns3 = 0;

		for(float r = s_lvl/2 + 1; r <= r_end; r += dr)
		{
			int ir = (int)r;
			if(ir < safe_min || ir > safe_max_r) continue;

			if(!t1_ready[0])
			{
				if(is_rot) precompute_tree6_rotated(t1_offs[0], cascade_trees, qcos, qsin, ld, flip_sign);
				else       precompute_tree6_upright(t1_offs[0], cascade_trees, is, ld, flip_sign);
				t1_ready[0] = 1;
			}

			uint32_t row_off = (uint32_t)ir * (uint32_t)ld;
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
					flush_tier1(n1, t1_pix, t1_q, s3_pix, s3_q, &ns3, pix, cascade_trees, soft_thr,
					            t1_end, ntrees, t1_offs, t1_ready, is_rot, flip_sign,
					            is, qcos, qsin, ld, s_lvl, dr, dc, pyr_scale,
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
					flush_tier1(n1, t1_pix, t1_q, s3_pix, s3_q, &ns3, pix, cascade_trees, soft_thr,
					            t1_end, ntrees, t1_offs, t1_ready, is_rot, flip_sign,
					            is, qcos, qsin, ld, s_lvl, dr, dc, pyr_scale,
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
					flush_tier1(n1, t1_pix, t1_q, s3_pix, s3_q, &ns3, pix, cascade_trees, soft_thr,
					            t1_end, ntrees, t1_offs, t1_ready, is_rot, flip_sign,
					            is, qcos, qsin, ld, s_lvl, dr, dc, pyr_scale,
					            rcsq, &ndetections, maxndetections);
					n1 = 0;
				}
			}
		}

		if(n1 > 0)
			flush_tier1(n1, t1_pix, t1_q, s3_pix, s3_q, &ns3, pix, cascade_trees, soft_thr,
			            t1_end, ntrees, t1_offs, t1_ready, is_rot, flip_sign,
			            is, qcos, qsin, ld, s_lvl, dr, dc, pyr_scale,
			            rcsq, &ndetections, maxndetections);
		if(ns3 > 0)
			flush_tier2(ns3, s3_pix, s3_q, pix, cascade_trees, soft_thr, t1_end, ntrees,
			            is_rot, flip_sign, is, qcos, qsin, ld, s_lvl, dr, dc, pyr_scale,
			            rcsq, &ndetections, maxndetections);

		s = scalefactor * s;
	}

	return ndetections;
}

int find_objects
(
	float rcsq[], int maxndetections,
	void* cascade, float angle,
	void* pixels, int nrows, int ncols, int ldim,
	float scalefactor, float stridefactor, float minsize, float maxsize
)
{
	int tdepth = ((int*)cascade)[2];
	int ntrees = ((int*)cascade)[3];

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
	float soft_thr[MAX_SOFT_TREES];
	build_soft_thresholds(cascade_trees, ntrees, soft_thr);

	const float* restrict lut0 = (const float*)(cascade_trees + 252);
	uint64_t pass_mask0 = 0;
	for(int lf = 0; lf < 64; ++lf)
		if(lut0[lf] > soft_thr[0]) pass_mask0 |= ((uint64_t)1 << lf);

	uint8_t pyr1[PYR1_MAX_BYTES];
	uint8_t pyr2[PYR2_MAX_BYTES];
	int h1 = nrows >> 1, w1 = ncols >> 1;
	int h2 = h1 >> 1,    w2 = w1 >> 1;
	int can_pyr1 = (h1 >= 24 && w1 >= 24 && (size_t)h1 * (size_t)w1 <= PYR1_MAX_BYTES);
	int can_pyr2 = (can_pyr1 && h2 >= 24 && w2 >= 24 && (size_t)h2 * (size_t)w2 <= PYR2_MAX_BYTES);
	int built_pyr1 = 0, built_pyr2 = 0;

	int nd = find_objects_view(
		rcsq, maxndetections, cascade_trees, ntrees, soft_thr, pass_mask0,
		angle, +1, (const uint8_t*)pixels, nrows, ncols, ldim,
		pyr1, h1, w1, can_pyr1, &built_pyr1, pyr2, h2, w2, can_pyr2, &built_pyr2,
		scalefactor, stridefactor, minsize, maxsize);

#if PICO_FLIP_ENSEMBLE
	if(nd < maxndetections)
	{
		nd += find_objects_view(
			&rcsq[4*nd], maxndetections - nd, cascade_trees, ntrees, soft_thr, pass_mask0,
			angle, -1, (const uint8_t*)pixels, nrows, ncols, ldim,
			pyr1, h1, w1, can_pyr1, &built_pyr1, pyr2, h2, w2, can_pyr2, &built_pyr2,
			scalefactor, stridefactor, minsize, maxsize);
	}
#endif

	return nd;
}

/* Improved clustering: peak-centered greedy grouping (IoU > 0.30) + q-weighted average + IoMin decay */
static inline float det_iou(float r1, float c1, float s1, float r2, float c2, float s2)
{
	float overr = MAX(0.0f, MIN(r1+0.5f*s1, r2+0.5f*s2) - MAX(r1-0.5f*s1, r2-0.5f*s2));
	float overc = MAX(0.0f, MIN(c1+0.5f*s1, c2+0.5f*s2) - MAX(c1-0.5f*s1, c2-0.5f*s2));
	float inter = overr * overc;
	float uni = s1*s1 + s2*s2 - inter;
	return uni > 0.0f ? inter / uni : 0.0f;
}

static inline float det_iomin(float r1, float c1, float s1, float r2, float c2, float s2)
{
	float overr = MAX(0.0f, MIN(r1+0.5f*s1, r2+0.5f*s2) - MAX(r1-0.5f*s1, r2-0.5f*s2));
	float overc = MAX(0.0f, MIN(c1+0.5f*s1, c2+0.5f*s2) - MAX(c1-0.5f*s1, c2-0.5f*s2));
	float m = MIN(s1*s1, s2*s2);
	return m > 0.0f ? (overr * overc) / m : 0.0f;
}

int cluster_detections(float rcsq[], int n)
{
	if(n <= 0) return 0;
	if(n > 4096) n = 4096;

	int order[4096];
	uint8_t used[4096];
	for(int i = 0; i < n; ++i) { order[i] = i; used[i] = 0; }

	/* Shellsort indices by descending raw confidence q */
	for(int gap = n >> 1; gap > 0; gap >>= 1)
		for(int i = gap; i < n; ++i)
		{
			int tmp = order[i];
			float qtmp = rcsq[4*tmp+3];
			int j = i;
			while(j >= gap && rcsq[4*order[j-gap]+3] < qtmp)
			{
				order[j] = order[j-gap];
				j -= gap;
			}
			order[j] = tmp;
		}

	float out[4 * 4096];
	int nout = 0;

	for(int oi = 0; oi < n; ++oi)
	{
		int p = order[oi];
		if(used[p]) continue;
		used[p] = 1;

		float rp = rcsq[4*p+0], cp = rcsq[4*p+1], sp = rcsq[4*p+2], qp = rcsq[4*p+3];
		float wp = qp > 1e-6f ? qp : 1e-6f;
		float sumw = wp, sumr = wp*rp, sumc = wp*cp, sums = wp*sp, sumq = qp;

		for(int oj = oi + 1; oj < n; ++oj)
		{
			int j = order[oj];
			if(used[j]) continue;
			if(det_iou(rp, cp, sp, rcsq[4*j+0], rcsq[4*j+1], rcsq[4*j+2]) > 0.30f)
			{
				used[j] = 1;
				float qj = rcsq[4*j+3];
				float wj = qj > 1e-6f ? qj : 1e-6f;
				sumw += wj; sumr += wj*rcsq[4*j+0]; sumc += wj*rcsq[4*j+1]; sums += wj*rcsq[4*j+2];
				sumq += qj;
			}
		}

		out[4*nout+0] = sumr / sumw;
		out[4*nout+1] = sumc / sumw;
		out[4*nout+2] = sums / sumw;
		out[4*nout+3] = sumq;
		++nout;
	}

	/* Sort clusters by descending score and demote nested boxes (IoMin > 0.75) */
	for(int i = 0; i < nout - 1; ++i)
	{
		int best = i;
		for(int j = i + 1; j < nout; ++j)
			if(out[4*j+3] > out[4*best+3]) best = j;
		if(best != i)
			for(int t = 0; t < 4; ++t) { float tmp = out[4*i+t]; out[4*i+t] = out[4*best+t]; out[4*best+t] = tmp; }

		float ri = out[4*i+0], ci = out[4*i+1], si = out[4*i+2];
		for(int j = i + 1; j < nout; ++j)
			if(det_iomin(ri, ci, si, out[4*j+0], out[4*j+1], out[4*j+2]) > 0.75f)
				out[4*j+3] *= 0.20f;
	}

	for(int i = 0; i < 4 * nout; ++i) rcsq[i] = out[i];
	return nout;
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

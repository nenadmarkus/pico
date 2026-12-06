/*
 *  This code is released under the MIT License.
 *  Original implementation Copyright (c) 2013 Nenad Markus
 *  (https://github.com/nenadmarkus/pico, arXiv:1305.4537)
 *
 *  core/picornt.c — Unified v6 Pure-C11 Runtime (thresholded comparisons + int16 LUTs).
 *
 *  v6 binary layout (little-endian, all fields 4-byte aligned, tdepth = 6):
 *    Header (24 bytes):
 *      int32_t version   = 6
 *      int8_t  bbox[4]   (canonical object box)
 *      int32_t tdepth    = 6
 *      int32_t ntrees
 *      int32_t scale     (fixed-point leaf scale, default 4096 = Q12)
 *      int32_t lut_bits  = 16
 *    Per tree (448 bytes; 209,688 bytes total for 468 trees):
 *      [  0..251]  63 x int8_t[4] tcodes  (relative pixel pair coordinates)
 *      [252..315]  64 x int8_t    tau     (indexed by 1-based node idx 1..63; tau[0]=0)
 *      [316..443]  64 x int16_t   lut     (quantized leaf outputs: round(v * scale))
 *      [444..447]  1  x int32_t   thr     (quantized threshold; V6_SENTINEL for internal)
 *
 *  Key design notes:
 *    - Each precomputed node packs (o0:28 | o1:28 | tau:8) into one uint64_t,
 *      covering signed pixel offsets up to +-134M pixels (>100 MP images) with
 *      a single L1 load per tree level.
 *    - Leaf accumulation and threshold checks are 100% int32_t (zero FPU ops in
 *      the hot detection loop); scores are converted back to float once per
 *      emitted detection.
 *    - PICO_SOFT_BIAS (default 0.0f) fills V6_SENTINEL internal trees with the
 *      stage-end threshold (accelerating ported legacy cascades like
 *      facefinder_2013) while leaving per-tree calibrated thresholds untouched.
 *
 *  Constraints: portable C11, zero external dependencies, zero heap allocations,
 *  zero SIMD/assembly intrinsics.
 */

#include <stddef.h>
#include <stdint.h>
#include "picornt.h"

#define MAX(a, b) ((a)>(b)?(a):(b))
#define MIN(a, b) ((a)<(b)?(a):(b))

#ifndef PICO_SOFT_BIAS
#define PICO_SOFT_BIAS     0.0f
#endif
#ifndef PICO_FLIP_ENSEMBLE
#define PICO_FLIP_ENSEMBLE 0
#endif
#ifndef PICO_PYR_S1
#define PICO_PYR_S1        96.0f
#endif
#ifndef PICO_PYR_S2
#define PICO_PYR_S2        192.0f
#endif
#ifndef PICO_BORDER_MIN_FRAC
#define PICO_BORDER_MIN_FRAC 0.15f /* window center approaches up to frac*s of edge (0.50 = off) */
#endif
#ifndef PICO_BORDER_MIN_S
#define PICO_BORDER_MIN_S 0.0f /* skip clamped border ring below this scale */
#endif

#define PYR1_MAX_BYTES  131072
#define PYR2_MAX_BYTES  32768

#define TIER1_TREES     4
#define T1_FLUSH        256
#define T1_CAP          (T1_FLUSH + 16)
#define S3_FLUSH        1024
#define S3_CAP          (S3_FLUSH + T1_CAP)
#define MAX_COL_CACHE   4096
#define MAX_SOFT_TREES  1024

#define V6_HEADER_BYTES 24
#define V6_TAU_OFF      252
#define V6_LUT_OFF      316
#define V6_THR_OFF      444
#define V6_TREE_STRIDE  448
#define V6_SENTINEL     (-1073741824) /* -(1 << 30): internal non-exit sentinel */
#define V6_MAX_PIXELS   134217727u    /* 2^27 - 1: signed 28-bit offset bound */

static const int qcostable[32+1] = {
	256, 251, 236, 212, 181, 142, 97, 49, 0, -49, -97, -142, -181, -212, -236, -251,
	-256, -251, -236, -212, -181, -142, -97, -49, 0, 49, 97, 142, 181, 212, 236, 251, 256
};
static const int qsintable[32+1] = {
	0, 49, 97, 142, 181, 212, 236, 251, 256, 251, 236, 212, 181, 142, 97, 49,
	0, -49, -97, -142, -181, -212, -236, -251, -256, -251, -236, -212, -181, -142, -97, -49, 0
};

/* Arithmetic floor division by 256 and 65536 (matches 2013 pico >> 8 / >> 16). */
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

static void build_soft_thresholds(
	const int8_t* cascade_trees, int ntrees, int32_t scale, int32_t* soft_thr)
{
	int n = ntrees < MAX_SOFT_TREES ? ntrees : MAX_SOFT_TREES;
	int32_t bias_q = (int32_t)((float)(PICO_SOFT_BIAS) * (float)scale);
	int32_t stage_thr = V6_SENTINEL;
	for(int i = n - 1; i >= 0; --i)
	{
		int32_t thr = *(const int32_t*)(cascade_trees + (size_t)i * V6_TREE_STRIDE + V6_THR_OFF);
		if(thr > (V6_SENTINEL / 2)) stage_thr = thr;
		int32_t cand = (stage_thr > (V6_SENTINEL / 2)) ? (stage_thr + bias_q) : V6_SENTINEL;
		soft_thr[i] = cand > thr ? cand : thr;
	}
}

/* Pack signed 28-bit pixel offsets (o0, o1) and int8_t tau into one uint64_t. */
static inline uint64_t pack_off_tau(int32_t o0, int32_t o1, int8_t tau)
{
	return ((uint64_t)((uint32_t)o0 & 0x0FFFFFFFu))
	     | ((uint64_t)((uint32_t)o1 & 0x0FFFFFFFu) << 28)
	     | ((uint64_t)(uint8_t)tau << 56);
}

static inline void precompute_tree6_upright(
	uint64_t* restrict pt, const int8_t* restrict ptree, int s, int ldim, int flip_sign)
{
	const int8_t* tau = ptree + V6_TAU_OFF;
	pt[0] = 0;
	for(int idx = 1; idx < 64; ++idx)
	{
		const int8_t* tc = ptree + 4*(idx - 1);
		int32_t o0 = div256_floor((int32_t)tc[0] * s) * ldim + div256_floor((int32_t)tc[1] * flip_sign * s);
		int32_t o1 = div256_floor((int32_t)tc[2] * s) * ldim + div256_floor((int32_t)tc[3] * flip_sign * s);
		pt[idx] = pack_off_tau(o0, o1, tau[idx]);
	}
}

static inline void precompute_tree6_rotated(
	uint64_t* restrict pt, const int8_t* restrict ptree, int qcos, int qsin, int ldim, int flip_sign)
{
	const int8_t* tau = ptree + V6_TAU_OFF;
	pt[0] = 0;
	for(int idx = 1; idx < 64; ++idx)
	{
		const int8_t* tc = ptree + 4*(idx - 1);
		int32_t c1 = (int32_t)tc[1] * flip_sign, c2 = (int32_t)tc[3] * flip_sign;
		int32_t o0 = div65536_floor(qcos*(int32_t)tc[0] - qsin*c1) * ldim
		           + div65536_floor(qsin*(int32_t)tc[0] + qcos*c1);
		int32_t o1 = div65536_floor(qcos*(int32_t)tc[2] - qsin*c2) * ldim
		           + div65536_floor(qsin*(int32_t)tc[2] + qcos*c2);
		pt[idx] = pack_off_tau(o0, o1, tau[idx]);
	}
}

static inline void unpack_entry(uint64_t e, int64_t* o0, int64_t* o1, int32_t* tau)
{
#if defined(__GNUC__) || defined(__clang__)
	*o0  = ((int64_t)(e << 36)) >> 36;
	*o1  = ((int64_t)(e << 8))  >> 36;
	*tau = (int32_t)(((int64_t)e) >> 56);
#else
	uint32_t u0 = (uint32_t)(e & 0x0FFFFFFFu);
	uint32_t u1 = (uint32_t)((e >> 28) & 0x0FFFFFFFu);
	*o0  = (int64_t)(int32_t)((u0 ^ 0x08000000u) - 0x08000000u);
	*o1  = (int64_t)(int32_t)((u1 ^ 0x08000000u) - 0x08000000u);
	*tau = (int32_t)(int8_t)(e >> 56);
#endif
}

static inline int tree_step_packed(const uint8_t* restrict b, int idx, const uint64_t* restrict pt)
{
	int64_t o0, o1; int32_t t;
	unpack_entry(pt[idx], &o0, &o1, &t);
	return (idx << 1) + ((int32_t)b[o0] - (int32_t)b[o1] <= t);
}
#define TREE_STEP(b, idx, pt) ((idx) = tree_step_packed((b), (idx), (pt)))

static inline int eval_tree6_1x(const uint8_t* restrict b, const uint64_t* restrict pt)
{
	int64_t r0, r1; int32_t t0;
	unpack_entry(pt[1], &r0, &r1, &t0);
	int idx = 2 + ((int32_t)b[r0] - (int32_t)b[r1] <= t0);
	for(int lv = 1; lv < 6; ++lv)
		TREE_STEP(b, idx, pt);
	return idx - 64;
}

static inline void eval_tree6_4x(
	const uint8_t* restrict b0, const uint8_t* restrict b1,
	const uint8_t* restrict b2, const uint8_t* restrict b3,
	const uint64_t* restrict pt,
	int* l0, int* l1, int* l2, int* l3)
{
	int64_t r0, r1; int32_t t0;
	unpack_entry(pt[1], &r0, &r1, &t0);
	int i0 = 2 + ((int32_t)b0[r0] - (int32_t)b0[r1] <= t0);
	int i1 = 2 + ((int32_t)b1[r0] - (int32_t)b1[r1] <= t0);
	int i2 = 2 + ((int32_t)b2[r0] - (int32_t)b2[r1] <= t0);
	int i3 = 2 + ((int32_t)b3[r0] - (int32_t)b3[r1] <= t0);
	for(int lv = 1; lv < 6; ++lv)
	{
		TREE_STEP(b0, i0, pt); TREE_STEP(b1, i1, pt);
		TREE_STEP(b2, i2, pt); TREE_STEP(b3, i3, pt);
	}
	*l0 = i0 - 64; *l1 = i1 - 64; *l2 = i2 - 64; *l3 = i3 - 64;
}

static inline void eval_tree6_8x(
	const uint8_t* restrict b0, const uint8_t* restrict b1,
	const uint8_t* restrict b2, const uint8_t* restrict b3,
	const uint8_t* restrict b4, const uint8_t* restrict b5,
	const uint8_t* restrict b6, const uint8_t* restrict b7,
	const uint64_t* restrict pt,
	int* l0, int* l1, int* l2, int* l3,
	int* l4, int* l5, int* l6, int* l7)
{
	int64_t r0, r1; int32_t t0;
	unpack_entry(pt[1], &r0, &r1, &t0);
	int i0 = 2 + ((int32_t)b0[r0] - (int32_t)b0[r1] <= t0);
	int i1 = 2 + ((int32_t)b1[r0] - (int32_t)b1[r1] <= t0);
	int i2 = 2 + ((int32_t)b2[r0] - (int32_t)b2[r1] <= t0);
	int i3 = 2 + ((int32_t)b3[r0] - (int32_t)b3[r1] <= t0);
	int i4 = 2 + ((int32_t)b4[r0] - (int32_t)b4[r1] <= t0);
	int i5 = 2 + ((int32_t)b5[r0] - (int32_t)b5[r1] <= t0);
	int i6 = 2 + ((int32_t)b6[r0] - (int32_t)b6[r1] <= t0);
	int i7 = 2 + ((int32_t)b7[r0] - (int32_t)b7[r1] <= t0);
	for(int lv = 1; lv < 6; ++lv)
	{
		TREE_STEP(b0, i0, pt); TREE_STEP(b1, i1, pt);
		TREE_STEP(b2, i2, pt); TREE_STEP(b3, i3, pt);
		TREE_STEP(b4, i4, pt); TREE_STEP(b5, i5, pt);
		TREE_STEP(b6, i6, pt); TREE_STEP(b7, i7, pt);
	}
	*l0 = i0 - 64; *l1 = i1 - 64; *l2 = i2 - 64; *l3 = i3 - 64;
	*l4 = i4 - 64; *l5 = i5 - 64; *l6 = i6 - 64; *l7 = i7 - 64;
}

static inline int eval_tree6_direct_up(
	const uint8_t* restrict base, const int8_t* restrict ptree, int s, int ldim, int fs)
{
	const int8_t* tcodes = ptree - 4;
	const int8_t* tau = ptree + V6_TAU_OFF;
	int idx = 1;
	for(int j = 0; j < 6; ++j)
	{
		const int8_t* tc = tcodes + 4*idx;
		int32_t o1 = div256_floor((int32_t)tc[0] * s) * ldim + div256_floor((int32_t)tc[1] * fs * s);
		int32_t o2 = div256_floor((int32_t)tc[2] * s) * ldim + div256_floor((int32_t)tc[3] * fs * s);
		idx = (idx << 1) + ((int32_t)base[o1] - (int32_t)base[o2] <= (int32_t)tau[idx]);
	}
	return idx - 64;
}

static inline int eval_tree6_direct_rot(
	const uint8_t* restrict base, const int8_t* restrict ptree, int qcos, int qsin, int ldim, int fs)
{
	const int8_t* tcodes = ptree - 4;
	const int8_t* tau = ptree + V6_TAU_OFF;
	int idx = 1;
	for(int j = 0; j < 6; ++j)
	{
		const int8_t* tc = tcodes + 4*idx;
		int32_t c1 = (int32_t)tc[1] * fs, c2 = (int32_t)tc[3] * fs;
		int32_t o1 = div65536_floor(qcos*(int32_t)tc[0] - qsin*c1) * ldim
		           + div65536_floor(qsin*(int32_t)tc[0] + qcos*c1);
		int32_t o2 = div65536_floor(qcos*(int32_t)tc[2] - qsin*c2) * ldim
		           + div65536_floor(qsin*(int32_t)tc[2] + qcos*c2);
		idx = (idx << 1) + ((int32_t)base[o1] - (int32_t)base[o2] <= (int32_t)tau[idx]);
	}
	return idx - 64;
}

static inline int eval_tree6_clamped_up(
	const uint8_t* restrict pix, int nr, int nc, int ld, int ir, int ic,
	const int8_t* restrict ptree, int s, int fs)
{
	const int8_t* tcodes = ptree - 4;
	const int8_t* tau = ptree + V6_TAU_OFF;
	int idx = 1;
	for(int j = 0; j < 6; ++j)
	{
		const int8_t* tc = tcodes + 4*idx;
		int r1 = ir + div256_floor((int32_t)tc[0] * s);
		int c1 = ic + div256_floor((int32_t)tc[1] * fs * s);
		int r2 = ir + div256_floor((int32_t)tc[2] * s);
		int c2 = ic + div256_floor((int32_t)tc[3] * fs * s);
		r1 = r1 < 0 ? 0 : (r1 >= nr ? nr - 1 : r1);
		c1 = c1 < 0 ? 0 : (c1 >= nc ? nc - 1 : c1);
		r2 = r2 < 0 ? 0 : (r2 >= nr ? nr - 1 : r2);
		c2 = c2 < 0 ? 0 : (c2 >= nc ? nc - 1 : c2);
		idx = (idx << 1) + ((int32_t)pix[(size_t)r1*(size_t)ld + (size_t)c1]
		                  - (int32_t)pix[(size_t)r2*(size_t)ld + (size_t)c2] <= (int32_t)tau[idx]);
	}
	return idx - 64;
}

static inline int eval_tree6_clamped_rot(
	const uint8_t* restrict pix, int nr, int nc, int ld, int ir, int ic,
	const int8_t* restrict ptree, int qcos, int qsin, int fs)
{
	const int8_t* tcodes = ptree - 4;
	const int8_t* tau = ptree + V6_TAU_OFF;
	int idx = 1;
	for(int j = 0; j < 6; ++j)
	{
		const int8_t* tc = tcodes + 4*idx;
		int32_t x1 = (int32_t)tc[1] * fs, x2 = (int32_t)tc[3] * fs;
		int r1 = ir + div65536_floor(qcos*(int32_t)tc[0] - qsin*x1);
		int c1 = ic + div65536_floor(qsin*(int32_t)tc[0] + qcos*x1);
		int r2 = ir + div65536_floor(qcos*(int32_t)tc[2] - qsin*x2);
		int c2 = ic + div65536_floor(qsin*(int32_t)tc[2] + qcos*x2);
		r1 = r1 < 0 ? 0 : (r1 >= nr ? nr - 1 : r1);
		c1 = c1 < 0 ? 0 : (c1 >= nc ? nc - 1 : c1);
		r2 = r2 < 0 ? 0 : (r2 >= nr ? nr - 1 : r2);
		c2 = c2 < 0 ? 0 : (c2 >= nc ? nc - 1 : c2);
		idx = (idx << 1) + ((int32_t)pix[(size_t)r1*(size_t)ld + (size_t)c1]
		                  - (int32_t)pix[(size_t)r2*(size_t)ld + (size_t)c2] <= (int32_t)tau[idx]);
	}
	return idx - 64;
}

static void scan_border_window(
	const uint8_t* restrict pix, int nr, int nc, int ld,
	float r, float c, float s_lvl, float pyr_scale,
	const int8_t* cascade_trees, int ntrees, const int32_t* soft_thr, float inv_scale,
	int is_rot, int flip_sign, int is, int qcos, int qsin,
	float* restrict rcsq, int* restrict ndetections, int maxndetections)
{
	int ir = (int)r, ic = (int)c;
	int32_t acc = 0;
	const int8_t* pt = cascade_trees;
	for(int i = 0; i < ntrees; ++i)
	{
		int32_t thr = (i < MAX_SOFT_TREES) ? soft_thr[i] : *(const int32_t*)(pt + V6_THR_OFF);
		int lf = !is_rot ? eval_tree6_clamped_up(pix, nr, nc, ld, ir, ic, pt, is, flip_sign)
		                 : eval_tree6_clamped_rot(pix, nr, nc, ld, ir, ic, pt, qcos, qsin, flip_sign);
		acc += (int32_t)((const int16_t*)(pt + V6_LUT_OFF))[lf];
		if(acc <= thr) return;
		pt += V6_TREE_STRIDE;
	}
	if(*ndetections < maxndetections)
	{
		int32_t final_thr = *(const int32_t*)(cascade_trees + (size_t)(ntrees - 1) * V6_TREE_STRIDE + V6_THR_OFF);
		int nd = (*ndetections)++;
		rcsq[4*nd + 0] = pyr_scale * r;
		rcsq[4*nd + 1] = pyr_scale * c;
		rcsq[4*nd + 2] = pyr_scale * s_lvl;
		rcsq[4*nd + 3] = (float)(acc - final_thr) * inv_scale;
	}
}

static inline float recover_exact_coord(int target_i, float start, float step)
{
	float v = start;
	while((int)v < target_i) v += step;
	return v;
}

/* Zero-FPU pure-integer scoring & branchless survivor compaction (int16_t LUT). */
static int apply_precomp_tree_q16(
	int n, uint32_t* restrict bp, int32_t* restrict bq,
	const uint8_t* restrict pix,
	const uint64_t* restrict pt, const int16_t* restrict lut, int32_t thr)
{
	int out = 0, k = 0;
	for(; k + 7 < n; k += 8)
	{
		int l0, l1, l2, l3, l4, l5, l6, l7;
		eval_tree6_8x(pix+bp[k+0], pix+bp[k+1], pix+bp[k+2], pix+bp[k+3],
		              pix+bp[k+4], pix+bp[k+5], pix+bp[k+6], pix+bp[k+7],
		              pt, &l0, &l1, &l2, &l3, &l4, &l5, &l6, &l7);
		int32_t q0 = bq[k+0]+lut[l0]; bp[out]=bp[k+0]; bq[out]=q0; out += (q0>thr);
		int32_t q1 = bq[k+1]+lut[l1]; bp[out]=bp[k+1]; bq[out]=q1; out += (q1>thr);
		int32_t q2 = bq[k+2]+lut[l2]; bp[out]=bp[k+2]; bq[out]=q2; out += (q2>thr);
		int32_t q3 = bq[k+3]+lut[l3]; bp[out]=bp[k+3]; bq[out]=q3; out += (q3>thr);
		int32_t q4 = bq[k+4]+lut[l4]; bp[out]=bp[k+4]; bq[out]=q4; out += (q4>thr);
		int32_t q5 = bq[k+5]+lut[l5]; bp[out]=bp[k+5]; bq[out]=q5; out += (q5>thr);
		int32_t q6 = bq[k+6]+lut[l6]; bp[out]=bp[k+6]; bq[out]=q6; out += (q6>thr);
		int32_t q7 = bq[k+7]+lut[l7]; bp[out]=bp[k+7]; bq[out]=q7; out += (q7>thr);
	}
	for(; k + 3 < n; k += 4)
	{
		int l0, l1, l2, l3;
		eval_tree6_4x(pix+bp[k+0], pix+bp[k+1], pix+bp[k+2], pix+bp[k+3], pt, &l0, &l1, &l2, &l3);
		int32_t q0 = bq[k+0]+lut[l0]; bp[out]=bp[k+0]; bq[out]=q0; out += (q0>thr);
		int32_t q1 = bq[k+1]+lut[l1]; bp[out]=bp[k+1]; bq[out]=q1; out += (q1>thr);
		int32_t q2 = bq[k+2]+lut[l2]; bp[out]=bp[k+2]; bq[out]=q2; out += (q2>thr);
		int32_t q3 = bq[k+3]+lut[l3]; bp[out]=bp[k+3]; bq[out]=q3; out += (q3>thr);
	}
	for(; k < n; ++k)
	{
		int32_t q0 = bq[k] + lut[eval_tree6_1x(pix + bp[k], pt)];
		bp[out] = bp[k]; bq[out] = q0; out += (q0 > thr);
	}
	return out;
}

static void flush_tier2(
	int n, uint32_t* restrict bp, int32_t* restrict bq,
	const uint8_t* restrict pix, const int8_t* restrict cascade_trees,
	const int32_t* restrict soft_thr, float inv_scale,
	int start_ti, int ntrees, int is_rot, int flip_sign,
	int is, int qcos, int qsin, int ldim, float s_lvl, float dr, float dc, float pyr_scale,
	float* restrict rcsq, int* restrict ndetections, int maxndetections)
{
	uint64_t tmp_pt[64];
	int ti = start_ti;
	const int8_t* ptree = cascade_trees + (size_t)ti * V6_TREE_STRIDE;

	while(n >= 4 && ti < ntrees)
	{
		if(is_rot) precompute_tree6_rotated(tmp_pt, ptree, qcos, qsin, ldim, flip_sign);
		else       precompute_tree6_upright(tmp_pt, ptree, is, ldim, flip_sign);
		int32_t thr = (ti < MAX_SOFT_TREES) ? soft_thr[ti] : *(const int32_t*)(ptree + V6_THR_OFF);
		n = apply_precomp_tree_q16(n, bp, bq, pix, tmp_pt, (const int16_t*)(ptree + V6_LUT_OFF), thr);
		ti++; ptree += V6_TREE_STRIDE;
	}

	int32_t final_thr = *(const int32_t*)(cascade_trees + (size_t)(ntrees - 1) * V6_TREE_STRIDE + V6_THR_OFF);
	for(int k = 0; k < n; ++k)
	{
		const uint8_t* restrict base = pix + bp[k];
		int32_t acc = bq[k];
		const int8_t* pt = cascade_trees + (size_t)ti * V6_TREE_STRIDE;
		int passed = 1;

		for(int i = ti; i < ntrees; ++i)
		{
			int32_t thr = (i < MAX_SOFT_TREES) ? soft_thr[i] : *(const int32_t*)(pt + V6_THR_OFF);
			int lf = !is_rot ? eval_tree6_direct_up(base, pt, is, ldim, flip_sign)
			                 : eval_tree6_direct_rot(base, pt, qcos, qsin, ldim, flip_sign);
			acc += (int32_t)((const int16_t*)(pt + V6_LUT_OFF))[lf];
			if(acc <= thr) { passed = 0; break; }
			pt += V6_TREE_STRIDE;
		}

		if(passed && *ndetections < maxndetections)
		{
			int ir = (int)(bp[k] / (uint32_t)ldim);
			int ic = (int)(bp[k] % (uint32_t)ldim);
			float start = s_lvl / 2.0f + 1.0f;
			int nd = (*ndetections)++;
			rcsq[4*nd + 0] = pyr_scale * recover_exact_coord(ir, start, dr);
			rcsq[4*nd + 1] = pyr_scale * recover_exact_coord(ic, start, dc);
			rcsq[4*nd + 2] = pyr_scale * s_lvl;
			rcsq[4*nd + 3] = (float)(acc - final_thr) * inv_scale;
		}
	}
}

static inline void flush_tier1(
	int n1, uint32_t* restrict t1_pix, int32_t* restrict t1_q,
	uint32_t* restrict s3_pix, int32_t* restrict s3_q, int* restrict ns3,
	const uint8_t* restrict pix, const int8_t* restrict cascade_trees,
	const int32_t* restrict soft_thr, float inv_scale,
	int t1_end, int ntrees, uint64_t t1_pts[][64], uint8_t* restrict t1_ready,
	int is_rot, int flip_sign, int is, int qcos, int qsin, int ldim,
	float s_lvl, float dr, float dc, float pyr_scale,
	float* restrict rcsq, int* restrict ndetections, int maxndetections)
{
	int n = n1;
	for(int ti = 1; ti < t1_end && n > 0; ++ti)
	{
		const int8_t* ptree = cascade_trees + (size_t)ti * V6_TREE_STRIDE;
		if(!t1_ready[ti])
		{
			if(is_rot) precompute_tree6_rotated(t1_pts[ti], ptree, qcos, qsin, ldim, flip_sign);
			else       precompute_tree6_upright(t1_pts[ti], ptree, is, ldim, flip_sign);
			t1_ready[ti] = 1;
		}
		int32_t thr = (ti < MAX_SOFT_TREES) ? soft_thr[ti] : *(const int32_t*)(ptree + V6_THR_OFF);
		n = apply_precomp_tree_q16(n, t1_pix, t1_q, pix, t1_pts[ti], (const int16_t*)(ptree + V6_LUT_OFF), thr);
	}
	if(n > 0)
	{
		int dst = *ns3;
		for(int k = 0; k < n; ++k) { s3_pix[dst] = t1_pix[k]; s3_q[dst] = t1_q[k]; dst++; }
		*ns3 = dst;
		if(dst >= S3_FLUSH)
		{
			flush_tier2(dst, s3_pix, s3_q, pix, cascade_trees, soft_thr, inv_scale,
			            t1_end, ntrees, is_rot, flip_sign, is, qcos, qsin, ldim, s_lvl, dr, dc, pyr_scale,
			            rcsq, ndetections, maxndetections);
			*ns3 = 0;
		}
	}
}

static int find_objects_view(
	float rcsq[], int maxndetections,
	const int8_t* cascade_trees, int ntrees, const int32_t* soft_thr, uint64_t pass_mask0,
	float inv_scale, float angle, int flip_sign,
	const uint8_t* orig_pix, int nrows, int ncols, int ldim,
	uint8_t* pyr1, int h1, int w1, int can_pyr1, int* built_pyr1,
	uint8_t* pyr2, int h2, int w2, int can_pyr2, int* built_pyr2,
	float scalefactor, float stridefactor, float minsize, float maxsize)
{
	int t1_end = ntrees < TIER1_TREES ? ntrees : TIER1_TREES;
	int32_t lut0_i32[64];
	const int16_t* l16 = (const int16_t*)(cascade_trees + V6_LUT_OFF);
	for(int i = 0; i < 64; ++i) lut0_i32[i] = (int32_t)l16[i];

	uint64_t t1_pts[TIER1_TREES][64];
	uint8_t  t1_ready[TIER1_TREES];
	uint32_t t1_pix[T1_CAP], s3_pix[S3_CAP];
	int32_t  t1_q[T1_CAP],   s3_q[S3_CAP];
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

		/* Tight bounds guaranteeing every tree pixel access stays within [0, nr) x [0, nc). */
		int safe_min   = is_rot ? ((46341 * is + 65535) / 65536) : ((128 * is + 255) / 256);
		int safe_max_r = is_rot ? (nr - 1 - (46341 * is) / 65536) : (nr - 1 - (128 * is) / 256);
		int safe_max_c = is_rot ? (nc - 1 - (46341 * is) / 65536) : (nc - 1 - (128 * is) / 256);
		float r_end = (float)nr - s_lvl / 2.0f - 1.0f;
		float c_end = (float)nc - s_lvl / 2.0f - 1.0f;

		int n_cols = 0;
		for(float c = s_lvl / 2.0f + 1.0f; c <= c_end && n_cols < MAX_COL_CACHE; c += dc)
		{
			int ic = (int)c;
			if(ic < safe_min) continue;
			if(ic > safe_max_c) break;
			col_ic[n_cols++] = ic;
		}
		if(n_cols > 0)
		{
			for(int i = 0; i < t1_end; ++i) t1_ready[i] = 0;
			int n1 = 0, ns3 = 0;

			for(float r = s_lvl / 2.0f + 1.0f; r <= r_end; r += dr)
		{
			int ir = (int)r;
			if(ir < safe_min || ir > safe_max_r) continue;

			if(!t1_ready[0])
			{
				if(is_rot) precompute_tree6_rotated(t1_pts[0], cascade_trees, qcos, qsin, ld, flip_sign);
				else       precompute_tree6_upright(t1_pts[0], cascade_trees, is, ld, flip_sign);
				t1_ready[0] = 1;
			}

			uint32_t row_off = (uint32_t)ir * (uint32_t)ld;
			const uint8_t* restrict row_ptr = pix + row_off;
			const uint64_t* restrict pt0 = t1_pts[0];
			int ci = 0;

			for(; ci + 7 < n_cols; ci += 8)
			{
				int l0, l1, l2, l3, l4, l5, l6, l7;
				eval_tree6_8x(row_ptr+col_ic[ci+0], row_ptr+col_ic[ci+1], row_ptr+col_ic[ci+2], row_ptr+col_ic[ci+3],
				              row_ptr+col_ic[ci+4], row_ptr+col_ic[ci+5], row_ptr+col_ic[ci+6], row_ptr+col_ic[ci+7],
				              pt0, &l0, &l1, &l2, &l3, &l4, &l5, &l6, &l7);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci+0]; t1_q[n1]=lut0_i32[l0]; n1 += (int)((pass_mask0>>l0)&1);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci+1]; t1_q[n1]=lut0_i32[l1]; n1 += (int)((pass_mask0>>l1)&1);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci+2]; t1_q[n1]=lut0_i32[l2]; n1 += (int)((pass_mask0>>l2)&1);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci+3]; t1_q[n1]=lut0_i32[l3]; n1 += (int)((pass_mask0>>l3)&1);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci+4]; t1_q[n1]=lut0_i32[l4]; n1 += (int)((pass_mask0>>l4)&1);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci+5]; t1_q[n1]=lut0_i32[l5]; n1 += (int)((pass_mask0>>l5)&1);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci+6]; t1_q[n1]=lut0_i32[l6]; n1 += (int)((pass_mask0>>l6)&1);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci+7]; t1_q[n1]=lut0_i32[l7]; n1 += (int)((pass_mask0>>l7)&1);
				if(n1 >= T1_FLUSH)
				{
					flush_tier1(n1, t1_pix, t1_q, s3_pix, s3_q, &ns3, pix, cascade_trees, soft_thr,
					            inv_scale, t1_end, ntrees, t1_pts, t1_ready, is_rot, flip_sign,
					            is, qcos, qsin, ld, s_lvl, dr, dc, pyr_scale,
					            rcsq, &ndetections, maxndetections);
					n1 = 0;
				}
			}
			for(; ci + 3 < n_cols; ci += 4)
			{
				int l0, l1, l2, l3;
				eval_tree6_4x(row_ptr+col_ic[ci+0], row_ptr+col_ic[ci+1], row_ptr+col_ic[ci+2], row_ptr+col_ic[ci+3],
				              pt0, &l0, &l1, &l2, &l3);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci+0]; t1_q[n1]=lut0_i32[l0]; n1 += (int)((pass_mask0>>l0)&1);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci+1]; t1_q[n1]=lut0_i32[l1]; n1 += (int)((pass_mask0>>l1)&1);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci+2]; t1_q[n1]=lut0_i32[l2]; n1 += (int)((pass_mask0>>l2)&1);
				t1_pix[n1]=row_off+(uint32_t)col_ic[ci+3]; t1_q[n1]=lut0_i32[l3]; n1 += (int)((pass_mask0>>l3)&1);
				if(n1 >= T1_FLUSH)
				{
					flush_tier1(n1, t1_pix, t1_q, s3_pix, s3_q, &ns3, pix, cascade_trees, soft_thr,
					            inv_scale, t1_end, ntrees, t1_pts, t1_ready, is_rot, flip_sign,
					            is, qcos, qsin, ld, s_lvl, dr, dc, pyr_scale,
					            rcsq, &ndetections, maxndetections);
					n1 = 0;
				}
			}
			for(; ci < n_cols; ++ci)
			{
				int lf = eval_tree6_1x(row_ptr + col_ic[ci], pt0);
				t1_pix[n1] = row_off + (uint32_t)col_ic[ci];
				t1_q[n1]   = lut0_i32[lf];
				n1 += (int)((pass_mask0 >> lf) & 1);
				if(n1 >= T1_FLUSH)
				{
					flush_tier1(n1, t1_pix, t1_q, s3_pix, s3_q, &ns3, pix, cascade_trees, soft_thr,
					            inv_scale, t1_end, ntrees, t1_pts, t1_ready, is_rot, flip_sign,
					            is, qcos, qsin, ld, s_lvl, dr, dc, pyr_scale,
					            rcsq, &ndetections, maxndetections);
					n1 = 0;
				}
			}
		}

		if(n1 > 0)
		{
			flush_tier1(n1, t1_pix, t1_q, s3_pix, s3_q, &ns3, pix, cascade_trees, soft_thr,
			            inv_scale, t1_end, ntrees, t1_pts, t1_ready, is_rot, flip_sign,
			            is, qcos, qsin, ld, s_lvl, dr, dc, pyr_scale,
			            rcsq, &ndetections, maxndetections);
		}
			if(ns3 > 0)
			{
				flush_tier2(ns3, s3_pix, s3_q, pix, cascade_trees, soft_thr, inv_scale,
				            t1_end, ntrees, is_rot, flip_sign, is, qcos, qsin, ld, s_lvl, dr, dc, pyr_scale,
				            rcsq, &ndetections, maxndetections);
			}
		}

		/* Optional zero-copy border-clamped ring (window centers in [b_start, nr - b_start] outside safe interior). */
		if((float)(PICO_BORDER_MIN_FRAC) < 0.499f && s >= (float)(PICO_BORDER_MIN_S))
		{
			float b_margin = (float)(PICO_BORDER_MIN_FRAC) * s_lvl;
			float b_r0 = b_margin, b_r1 = (float)nr - b_margin;
			float b_c0 = b_margin, b_c1 = (float)nc - b_margin;
			for(float r = b_r0; r <= b_r1; r += dr)
			{
				int ir = (int)r;
				int r_in = (ir >= safe_min && ir <= safe_max_r && r >= s_lvl / 2.0f + 1.0f && r <= r_end);
				for(float c = b_c0; c <= b_c1; c += dc)
				{
					int ic = (int)c;
					if(r_in && ic >= safe_min && ic <= safe_max_c && c >= s_lvl / 2.0f + 1.0f && c <= c_end)
						continue;
					scan_border_window(pix, nr, nc, ld, r, c, s_lvl, pyr_scale,
					                   cascade_trees, ntrees, soft_thr, inv_scale,
					                   is_rot, flip_sign, is, qcos, qsin,
					                   rcsq, &ndetections, maxndetections);
				}
			}
		}

		s *= scalefactor;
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
	if(!cascade || !pixels || !rcsq || maxndetections <= 0 || nrows <= 0 || ncols <= 0 || ldim < ncols)
		return 0;
	if(scalefactor <= 1.0f || stridefactor <= 0.0f || minsize <= 0.0f || maxsize < minsize)
		return 0;
	if((uint64_t)nrows * (uint64_t)ldim > V6_MAX_PIXELS)
		return 0;

	const int32_t* hdr = (const int32_t*)cascade;
	int ver       = hdr[0];
	int tdepth    = hdr[2];
	int ntrees    = hdr[3];
	int32_t scale = hdr[4];
	int lut_bits  = hdr[5];
	if(ver != 6 || tdepth != 6 || ntrees <= 0 || scale <= 0 || lut_bits != 16)
		return 0;

	if(angle < 0.0f || angle > 1.0f)
		return 0;

	const int8_t* cascade_trees = (const int8_t*)cascade + V6_HEADER_BYTES;
	int32_t soft_thr[MAX_SOFT_TREES];
	build_soft_thresholds(cascade_trees, ntrees, scale, soft_thr);

	int32_t thr0 = soft_thr[0];
	uint64_t pass_mask0 = 0;
	const int16_t* lut0 = (const int16_t*)(cascade_trees + V6_LUT_OFF);
	for(int lf = 0; lf < 64; ++lf)
		if((int32_t)lut0[lf] > thr0) pass_mask0 |= (1ULL << lf);

	uint8_t pyr1[PYR1_MAX_BYTES];
	uint8_t pyr2[PYR2_MAX_BYTES];
	int h1 = nrows / 2, w1 = ncols / 2;
	int h2 = h1 / 2,    w2 = w1 / 2;
	int can_pyr1 = (h1 >= 24 && w1 >= 24 && (size_t)h1 * (size_t)w1 <= PYR1_MAX_BYTES);
	int can_pyr2 = (can_pyr1 && h2 >= 24 && w2 >= 24 && (size_t)h2 * (size_t)w2 <= PYR2_MAX_BYTES);
	int built_pyr1 = 0, built_pyr2 = 0;
	float inv_scale = 1.0f / (float)scale;

	int nd = find_objects_view(
		rcsq, maxndetections, cascade_trees, ntrees, soft_thr, pass_mask0, inv_scale,
		angle, +1, (const uint8_t*)pixels, nrows, ncols, ldim,
		pyr1, h1, w1, can_pyr1, &built_pyr1, pyr2, h2, w2, can_pyr2, &built_pyr2,
		scalefactor, stridefactor, minsize, maxsize);

#if PICO_FLIP_ENSEMBLE
	if(nd < maxndetections)
	{
		nd += find_objects_view(
			&rcsq[4*nd], maxndetections - nd, cascade_trees, ntrees, soft_thr, pass_mask0, inv_scale,
			angle, -1, (const uint8_t*)pixels, nrows, ncols, ldim,
			pyr1, h1, w1, can_pyr1, &built_pyr1, pyr2, h2, w2, can_pyr2, &built_pyr2,
			scalefactor, stridefactor, minsize, maxsize);
	}
#endif

	return nd;
}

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

/* Peak-centered q-weighted clustering with nested-box IoMin soft suppression. */
int cluster_detections(float rcsq[], int n)
{
	if(!rcsq || n <= 0) return 0;
	if(n > 4096) n = 4096;

	int order[4096];
	uint8_t used[4096];
	for(int i = 0; i < n; ++i) { order[i] = i; used[i] = 0; }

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
	if(!slot || !memory || !counts || !rcsq || nmemslots <= 0 || maxslotsize <= 0 || maxndets <= 0)
		return 0;
	if(*slot < 0 || *slot >= nmemslots) *slot = 0;
	if(ndets < 0) ndets = 0;
	if(ndets > maxslotsize) ndets = maxslotsize;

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

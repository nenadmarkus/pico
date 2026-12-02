/*
 * Experiment v12: Multi-View Accuracy Boosters + Improved Clustering (built on v6).
 *
 * Explores three orthogonal recall/precision boosters using our 6x pure-C speed budget:
 *   1. Zero-copy horizontal-flip cascade evaluation (USE_FLIP=1): negates column
 *      test offsets (-tc_c) during per-scale precomputation (zero image copy!),
 *      doubling tree ensemble diversity for asymmetric lighting & yaw.
 *   2. Slight-tilt multi-angle scanning (TILT_STEP > 0): automatically scans
 *      0, +TILT_STEP/32, and (32-TILT_STEP)/32 (e.g., +-11.25 deg or +-22.5 deg)
 *      when called with angle == 0.0f, catching tilted faces missed by upright scans.
 *   3. Improved clustering: confidence-weighted averaging (W1), optional peak-centered
 *      clustering (CLUST_MODE), and optional nested-box containment suppression (IOMIN_THR).
 *
 * Pure portable C11, zero heap allocations, zero SIMD intrinsics.
 */

#include <stddef.h>
#include <stdint.h>
#include "picornt.h"

#define MAX(a, b) ((a)>(b)?(a):(b))
#define MIN(a, b) ((a)<(b)?(a):(b))

#ifndef USE_FLIP
#define USE_FLIP    1     /* 1 = evaluate both normal and horizontally-mirrored cascade */
#endif
#ifndef TILT_STEP
#define TILT_STEP   0     /* 0 = upright only; 1 = +-11.25 deg; 2 = +-22.5 deg */
#endif
#ifndef CLUST_MODE
#define CLUST_MODE  0     /* 0 = CC (IoU > CLUST_IOU), 1 = peak-centered */
#endif
#ifndef CLUST_IOU
#define CLUST_IOU   0.30f
#endif
#ifndef IOMIN_THR
#define IOMIN_THR   0.0f  /* >0: decay/suppress weaker box nested inside stronger box */
#endif
#ifndef IOMIN_DECAY
#define IOMIN_DECAY 0.25f /* score multiplier for nested weaker box */
#endif

#define TIER1_TREES       4
#define T1_FLUSH          256
#define T1_CAP            (T1_FLUSH + 16)
#define S3_FLUSH          1024
#define S3_CAP            (S3_FLUSH + T1_CAP)
#define MAX_COL_CACHE     4096

#if defined(__GNUC__) || defined(__clang__)
static inline int32_t div256_floor(int32_t x)   { return x >> 8; }
static inline int32_t div65536_floor(int32_t x) { return x >> 16; }
#else
static inline int32_t div256_floor(int32_t x)   { return (int32_t)(((uint32_t)(x + (1 << 24))) >> 8) - (1 << 16); }
static inline int32_t div65536_floor(int32_t x) { return (int32_t)(((uint32_t)(x + (1 << 30))) >> 16) - (1 << 14); }
#endif

/* Precompute flat offsets; flip_sign = +1 (normal) or -1 (zero-copy horizontal mirror). */
static inline void precompute_tree6_upright(
	int32_t* restrict off, const int8_t* restrict ptree, int s, int ldim, int flip_sign)
{
	for(int idx = 1; idx < 64; ++idx)
	{
		const int8_t* tc = ptree + 4*(idx - 1);
		int dr1 = div256_floor((int32_t)tc[0] * s);
		int dc1 = div256_floor((int32_t)tc[1] * flip_sign * s);
		int dr2 = div256_floor((int32_t)tc[2] * s);
		int dc2 = div256_floor((int32_t)tc[3] * flip_sign * s);
		off[2*idx + 0] = dr1 * ldim + dc1;
		off[2*idx + 1] = dr2 * ldim + dc2;
	}
}

static inline void precompute_tree6_rotated(
	int32_t* restrict off, const int8_t* restrict ptree, int qcos, int qsin, int ldim, int flip_sign)
{
	for(int idx = 1; idx < 64; ++idx)
	{
		const int8_t* tc = ptree + 4*(idx - 1);
		int c1_t = (int32_t)tc[1] * flip_sign;
		int c2_t = (int32_t)tc[3] * flip_sign;
		int dr1 = div65536_floor(qcos * (int32_t)tc[0] - qsin * c1_t);
		int dc1 = div65536_floor(qsin * (int32_t)tc[0] + qcos * c1_t);
		int dr2 = div65536_floor(qcos * (int32_t)tc[2] - qsin * c2_t);
		int dc2 = div65536_floor(qsin * (int32_t)tc[2] + qcos * c2_t);
		off[2*idx + 0] = dr1 * ldim + dc1;
		off[2*idx + 1] = dr2 * ldim + dc2;
	}
}

#define TREE_STEP(b, idx, off) \
	((idx) = ((idx) << 1) + ((b)[(off)[2*(idx)]] <= (b)[(off)[2*(idx) + 1]]))

static inline int eval_tree6_1x(const uint8_t* restrict b, const int32_t* restrict off)
{
	int idx = 2 + (b[off[2]] <= b[off[3]]);
	TREE_STEP(b, idx, off); TREE_STEP(b, idx, off); TREE_STEP(b, idx, off);
	TREE_STEP(b, idx, off); TREE_STEP(b, idx, off);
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
	int* l0, int* l1, int* l2, int* l3, int* l4, int* l5, int* l6, int* l7)
{
	int32_t r0 = off[2], r1 = off[3];
	int i0 = 2 + (b0[r0] <= b0[r1]), i1 = 2 + (b1[r0] <= b1[r1]);
	int i2 = 2 + (b2[r0] <= b2[r1]), i3 = 2 + (b3[r0] <= b3[r1]);
	int i4 = 2 + (b4[r0] <= b4[r1]), i5 = 2 + (b5[r0] <= b5[r1]);
	int i6 = 2 + (b6[r0] <= b6[r1]), i7 = 2 + (b7[r0] <= b7[r1]);
	for(int lv = 1; lv < 6; ++lv)
	{
		TREE_STEP(b0, i0, off); TREE_STEP(b1, i1, off); TREE_STEP(b2, i2, off); TREE_STEP(b3, i3, off);
		TREE_STEP(b4, i4, off); TREE_STEP(b5, i5, off); TREE_STEP(b6, i6, off); TREE_STEP(b7, i7, off);
	}
	*l0 = i0 - 64; *l1 = i1 - 64; *l2 = i2 - 64; *l3 = i3 - 64;
	*l4 = i4 - 64; *l5 = i5 - 64; *l6 = i6 - 64; *l7 = i7 - 64;
}

#define DIRECT_STEP_UP(base, idx, tcodes, s, ldim, fs) do { \
	const int8_t* _tc = (tcodes) + 4*(idx); \
	int32_t _o1 = div256_floor((int32_t)_tc[0]*(s))*(ldim) + div256_floor((int32_t)_tc[1]*(fs)*(s)); \
	int32_t _o2 = div256_floor((int32_t)_tc[2]*(s))*(ldim) + div256_floor((int32_t)_tc[3]*(fs)*(s)); \
	(idx) = ((idx) << 1) + ((base)[_o1] <= (base)[_o2]); \
} while(0)

#define DIRECT_STEP_ROT(base, idx, tcodes, qcos, qsin, ldim, fs) do { \
	const int8_t* _tc = (tcodes) + 4*(idx); \
	int32_t _c1 = (int32_t)_tc[1]*(fs), _c2 = (int32_t)_tc[3]*(fs); \
	int32_t _o1 = div65536_floor((qcos)*(int32_t)_tc[0] - (qsin)*_c1)*(ldim) + div65536_floor((qsin)*(int32_t)_tc[0] + (qcos)*_c1); \
	int32_t _o2 = div65536_floor((qcos)*(int32_t)_tc[2] - (qsin)*_c2)*(ldim) + div65536_floor((qsin)*(int32_t)_tc[2] + (qcos)*_c2); \
	(idx) = ((idx) << 1) + ((base)[_o1] <= (base)[_o2]); \
} while(0)

static inline int eval_tree6_direct_up_1x(const uint8_t* restrict base, const int8_t* restrict ptree, int s, int ldim, int fs)
{
	const int8_t* tcodes = ptree - 4;
	int idx = 1;
	for(int j = 0; j < 6; ++j) DIRECT_STEP_UP(base, idx, tcodes, s, ldim, fs);
	return idx - 64;
}

static inline int eval_tree6_direct_rot_1x(const uint8_t* restrict base, const int8_t* restrict ptree, int qcos, int qsin, int ldim, int fs)
{
	const int8_t* tcodes = ptree - 4;
	int idx = 1;
	for(int j = 0; j < 6; ++j) DIRECT_STEP_ROT(base, idx, tcodes, qcos, qsin, ldim, fs);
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
		for(; k < n; ++k) { float q0 = bq[k] + lut[eval_tree6_1x(pix+bp[k], off)]; bq[k] = q0; any_rej |= (q0<=thr); }
		if(!any_rej) return n;
		int out = 0;
		for(int j = 0; j < n; ++j) { int keep = (bq[j]>thr); bp[out]=bp[j]; bq[out]=bq[j]; out += keep; }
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
	for(; k < n; ++k) { float q0 = bq[k] + lut[eval_tree6_1x(pix+bp[k], off)]; bp[out]=bp[k]; bq[out]=q0; out += (q0>thr); }
	return out;
}

static void flush_tier2(
	int n, uint32_t* restrict bp, float* restrict bq,
	const uint8_t* restrict pix, const int8_t* restrict cascade_trees,
	int start_ti, int ntrees, int is_rot, int flip_sign,
	int is, int qcos, int qsin, int ldim, float s, float dr, float dc,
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
		n = apply_precomp_tree(n, bp, bq, pix, tmp_off, (const float*)(ptree + 252), *(const float*)(ptree + 508));
		ti++; ptree += tree_stride;
	}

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
			int lf = !is_rot ? eval_tree6_direct_up_1x(base, pt, is, ldim, flip_sign)
			                 : eval_tree6_direct_rot_1x(base, pt, qcos, qsin, ldim, flip_sign);
			acc += lut[lf];
			if(acc <= thr) { passed = 0; break; }
			pt += tree_stride;
		}
		if(passed && *ndetections < maxndetections)
		{
			int ir = (int)(bp[k] / (uint32_t)ldim), ic = (int)(bp[k] % (uint32_t)ldim);
			float start = s/2 + 1;
			int nd = (*ndetections)++;
			rcsq[4*nd+0] = recover_exact_coord(ir, start, dr);
			rcsq[4*nd+1] = recover_exact_coord(ic, start, dc);
			rcsq[4*nd+2] = s;
			rcsq[4*nd+3] = acc - thr;
		}
	}
}

static inline void flush_tier1(
	int n1, uint32_t* restrict t1_pix, float* restrict t1_q,
	uint32_t* restrict s3_pix, float* restrict s3_q, int* restrict ns3,
	const uint8_t* restrict pix, const int8_t* restrict cascade_trees,
	int t1_end, int ntrees, int32_t t1_offs[][128], uint8_t* restrict t1_ready,
	int is_rot, int flip_sign, int is, int qcos, int qsin, int ldim, float s, float dr, float dc,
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
		n = apply_precomp_tree(n, t1_pix, t1_q, pix, t1_offs[ti], (const float*)(ptree + 252), *(const float*)(ptree + 508));
	}
	if(n > 0)
	{
		int dst = *ns3;
		for(int k = 0; k < n; ++k) { s3_pix[dst] = t1_pix[k]; s3_q[dst] = t1_q[k]; dst++; }
		*ns3 = dst;
		if(dst >= S3_FLUSH)
		{
			flush_tier2(dst, s3_pix, s3_q, pix, cascade_trees, t1_end, ntrees, is_rot, flip_sign,
			            is, qcos, qsin, ldim, s, dr, dc, rcsq, ndetections, maxndetections);
			*ns3 = 0;
		}
	}
}

static int find_objects_single_view(
	float rcsq[], int maxndetections,
	void* cascade, float angle, int flip_sign,
	void* pixels, int nrows, int ncols, int ldim,
	float scalefactor, float stridefactor, float minsize, float maxsize)
{
	static const int qcostable[32+1] = {256, 251, 236, 212, 181, 142, 97, 49, 0, -49, -97, -142, -181, -212, -236, -251, -256, -251, -236, -212, -181, -142, -97, -49, 0, 49, 97, 142, 181, 212, 236, 251, 256};
	static const int qsintable[32+1] = {0, 49, 97, 142, 181, 212, 236, 251, 256, 251, 236, 212, 181, 142, 97, 49, 0, -49, -97, -142, -181, -212, -236, -251, -256, -251, -236, -212, -181, -142, -97, -49, 0};

	const uint8_t* restrict pix = (const uint8_t*)pixels;
	int ntrees = ((int*)cascade)[3];
	const int8_t* cascade_trees = (const int8_t*)cascade + 16;
	int t1_end = ntrees < TIER1_TREES ? ntrees : TIER1_TREES;

	const float* restrict lut0 = (const float*)(cascade_trees + 252);
	const float thr0 = *(const float*)(cascade_trees + 508);
	uint64_t pass_mask0 = 0;
	for(int lf = 0; lf < 64; ++lf)
		if(lut0[lf] > thr0) pass_mask0 |= ((uint64_t)1 << lf);

	int32_t t1_offs[TIER1_TREES][128];
	uint8_t t1_ready[TIER1_TREES];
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
		int safe_min = is_rot ? ((46341 * is + 65535) / 65536) : ((128 * is + 255) / 256);
		int safe_max_r = is_rot ? (nrows - 1 - (46341 * is) / 65536) : (nrows - 1 - (128 * is) / 256);
		int safe_max_c = is_rot ? (ncols - 1 - (46341 * is) / 65536) : (ncols - 1 - (128 * is) / 256);
		float r_end = (float)nrows - s/2 - 1, c_end = (float)ncols - s/2 - 1;

		int n_cols = 0;
		for(float c = s/2 + 1; c <= c_end && n_cols < MAX_COL_CACHE; c += dc)
		{
			int ic = (int)c;
			if(ic < safe_min) continue;
			if(ic > safe_max_c) break;
			col_ic[n_cols++] = ic;
		}
		if(n_cols == 0) { s *= scalefactor; continue; }

		for(int i = 0; i < t1_end; ++i) t1_ready[i] = 0;
		int n1 = 0, ns3 = 0;

		for(float r = s/2 + 1; r <= r_end; r += dr)
		{
			int ir = (int)r;
			if(ir < safe_min || ir > safe_max_r) continue;
			uint32_t row_off = (uint32_t)ir * (uint32_t)ldim;
			const uint8_t* restrict row_ptr = pix + row_off;

			if(!t1_ready[0])
			{
				if(is_rot) precompute_tree6_rotated(t1_offs[0], cascade_trees, qcos, qsin, ldim, flip_sign);
				else       precompute_tree6_upright(t1_offs[0], cascade_trees, is, ldim, flip_sign);
				t1_ready[0] = 1;
			}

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
					            t1_offs, t1_ready, is_rot, flip_sign, is, qcos, qsin, ldim, s, dr, dc,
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
					            t1_offs, t1_ready, is_rot, flip_sign, is, qcos, qsin, ldim, s, dr, dc,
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
					            t1_offs, t1_ready, is_rot, flip_sign, is, qcos, qsin, ldim, s, dr, dc,
					            rcsq, &ndetections, maxndetections);
					n1 = 0;
				}
			}
		}

		if(n1 > 0)
			flush_tier1(n1, t1_pix, t1_q, s3_pix, s3_q, &ns3, pix, cascade_trees, t1_end, ntrees,
			            t1_offs, t1_ready, is_rot, flip_sign, is, qcos, qsin, ldim, s, dr, dc,
			            rcsq, &ndetections, maxndetections);
		if(ns3 > 0)
			flush_tier2(ns3, s3_pix, s3_q, pix, cascade_trees, t1_end, ntrees, is_rot, flip_sign,
			            is, qcos, qsin, ldim, s, dr, dc, rcsq, &ndetections, maxndetections);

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
	int nd = 0;
	nd += find_objects_single_view(rcsq, maxndetections, cascade, angle, +1,
	                               pixels, nrows, ncols, ldim, scalefactor, stridefactor, minsize, maxsize);
#if USE_FLIP
	if(nd < maxndetections)
		nd += find_objects_single_view(&rcsq[4*nd], maxndetections - nd, cascade, angle, -1,
		                               pixels, nrows, ncols, ldim, scalefactor, stridefactor, minsize, maxsize);
#endif
#if TILT_STEP > 0
	if(angle == 0.0f)
	{
		float a_pos = (float)(TILT_STEP) / 32.0f;
		float a_neg = (float)(32 - TILT_STEP) / 32.0f;
		if(nd < maxndetections)
			nd += find_objects_single_view(&rcsq[4*nd], maxndetections - nd, cascade, a_pos, +1,
			                               pixels, nrows, ncols, ldim, scalefactor, stridefactor, minsize, maxsize);
		if(nd < maxndetections)
			nd += find_objects_single_view(&rcsq[4*nd], maxndetections - nd, cascade, a_neg, +1,
			                               pixels, nrows, ncols, ldim, scalefactor, stridefactor, minsize, maxsize);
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

int cluster_detections(float rcsq[], int n)
{
	if(n <= 0) return 0;
	if(n > 4096) n = 4096;

	float out[4 * 4096];
	int nout = 0;

#if CLUST_MODE == 0
	int a[4096], stack[4096];
	for(int i = 0; i < n; ++i) a[i] = 0;
	int cc = 0;
	for(int i = 0; i < n; ++i)
	{
		if(a[i] != 0) continue;
		++cc; a[i] = cc;
		int top = 0; stack[top++] = i;
		float sumw = 0.0f, sumr = 0.0f, sumc = 0.0f, sums = 0.0f, sumq = 0.0f;
		while(top > 0)
		{
			int u = stack[--top];
			float ru = rcsq[4*u+0], cu = rcsq[4*u+1], su = rcsq[4*u+2], qu = rcsq[4*u+3];
			float w = qu > 1e-6f ? qu : 1e-6f;
			sumw += w; sumr += w*ru; sumc += w*cu; sums += w*su; sumq += qu;
			for(int j = 0; j < n; ++j)
				if(a[j] == 0 && det_iou(ru, cu, su, rcsq[4*j+0], rcsq[4*j+1], rcsq[4*j+2]) > (float)(CLUST_IOU))
				{ a[j] = cc; stack[top++] = j; }
		}
		out[4*nout+0] = sumr / sumw;
		out[4*nout+1] = sumc / sumw;
		out[4*nout+2] = sums / sumw;
		out[4*nout+3] = sumq;
		++nout;
	}
#else
	int order[4096]; uint8_t used[4096];
	for(int i = 0; i < n; ++i) { order[i] = i; used[i] = 0; }
	for(int gap = n >> 1; gap > 0; gap >>= 1)
		for(int i = gap; i < n; ++i)
		{
			int tmp = order[i]; float qtmp = rcsq[4*tmp+3]; int j = i;
			while(j >= gap && rcsq[4*order[j-gap]+3] < qtmp) { order[j] = order[j-gap]; j -= gap; }
			order[j] = tmp;
		}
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
			if(det_iou(rp, cp, sp, rcsq[4*j+0], rcsq[4*j+1], rcsq[4*j+2]) > (float)(CLUST_IOU))
			{
				used[j] = 1;
				float qj = rcsq[4*j+3], wj = qj > 1e-6f ? qj : 1e-6f;
				sumw += wj; sumr += wj*rcsq[4*j+0]; sumc += wj*rcsq[4*j+1]; sums += wj*rcsq[4*j+2]; sumq += qj;
			}
		}
		out[4*nout+0] = sumr / sumw;
		out[4*nout+1] = sumc / sumw;
		out[4*nout+2] = sums / sumw;
		out[4*nout+3] = sumq;
		++nout;
	}
#endif

	/* Optional nested-box suppression (kills small nose/eye false positives inside a larger face) */
	if((float)(IOMIN_THR) > 0.0f && nout > 1)
	{
		for(int i = 0; i < nout - 1; ++i)
		{
			int best = i;
			for(int j = i + 1; j < nout; ++j)
				if(out[4*j+3] > out[4*best+3]) best = j;
			if(best != i)
				for(int t = 0; t < 4; ++t) { float tmp = out[4*i+t]; out[4*i+t] = out[4*best+t]; out[4*best+t] = tmp; }
			float ri = out[4*i+0], ci = out[4*i+1], si = out[4*i+2];
			for(int j = i + 1; j < nout; ++j)
			{
				if(det_iomin(ri, ci, si, out[4*j+0], out[4*j+1], out[4*j+2]) > (float)(IOMIN_THR))
					out[4*j+3] *= (float)(IOMIN_DECAY);
			}
		}
	}

	for(int i = 0; i < 4 * nout; ++i) rcsq[i] = out[i];
	return nout;
}

int update_memory(int* slot, float memory[], int counts[], int nmemslots, int maxslotsize, float rcsq[], int ndets, int maxndets)
{
	counts[*slot] = ndets;
	for(int i=0; i<counts[*slot]; ++i)
		for(int t=0; t<4; ++t) memory[*slot*4*maxslotsize + 4*i + t] = rcsq[4*i + t];
	*slot = (*slot + 1)%nmemslots;
	ndets = 0;
	for(int i=0; i<nmemslots; ++i)
		for(int j=0; j<counts[i]; ++j)
		{
			if(ndets >= maxndets) return ndets;
			for(int t=0; t<4; ++t) rcsq[4*ndets + t] = memory[i*4*maxslotsize + 4*j + t];
			++ndets;
		}
	return ndets;
}

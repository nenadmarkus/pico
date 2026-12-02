/*
 * Experiment v3: Scale-wide (multi-row) survivor batching + smart lazy tree
 * precomputation (only when batch >= 8) + 4-wide ILP interleaving + Tree-0
 * 64-bit pass mask + in-place non-rejecting tree fast path.
 * Pure portable C11, zero heap allocations, 100% bit-exact with core/picornt.c.
 */

#include <stddef.h>
#include <stdint.h>
#include "picornt.h"

#define MAX(a, b) ((a)>(b)?(a):(b))
#define MIN(a, b) ((a)<(b)?(a):(b))

#define MAX_PRECOMP_TREES 64
#define BATCH_FLUSH       256
#define BATCH_CAP         (BATCH_FLUSH + 16)
#define PRECOMP_MIN_BATCH 8

static inline int32_t div256_floor(int32_t x)
{
	return (x >= 0) ? (x >> 8) : -(((-x) + 255) >> 8);
}

static inline int32_t div65536_floor(int32_t x)
{
	return (x >= 0) ? (x >> 16) : -(((-x) + 65535) >> 16);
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

static inline int eval_tree6_direct_upright(
	const uint8_t* restrict base, const int8_t* restrict ptree, int s, int ldim)
{
	const int8_t* tcodes = ptree - 4;
	int idx = 1;
	for(int j = 0; j < 6; ++j)
	{
		const int8_t* tc = tcodes + 4*idx;
		int o1 = div256_floor((int32_t)tc[0] * s) * ldim + div256_floor((int32_t)tc[1] * s);
		int o2 = div256_floor((int32_t)tc[2] * s) * ldim + div256_floor((int32_t)tc[3] * s);
		idx = (idx << 1) + (base[o1] <= base[o2]);
	}
	return idx - 64;
}

static inline int eval_tree6_direct_rotated(
	const uint8_t* restrict base, const int8_t* restrict ptree, int qcos, int qsin, int ldim)
{
	const int8_t* tcodes = ptree - 4;
	int idx = 1;
	for(int j = 0; j < 6; ++j)
	{
		const int8_t* tc = tcodes + 4*idx;
		int dr1 = div65536_floor(qcos * (int32_t)tc[0] - qsin * (int32_t)tc[1]);
		int dc1 = div65536_floor(qsin * (int32_t)tc[0] + qcos * (int32_t)tc[1]);
		int dr2 = div65536_floor(qcos * (int32_t)tc[2] - qsin * (int32_t)tc[3]);
		int dc2 = div65536_floor(qsin * (int32_t)tc[2] + qcos * (int32_t)tc[3]);
		idx = (idx << 1) + (base[dr1 * ldim + dc1] <= base[dr2 * ldim + dc2]);
	}
	return idx - 64;
}

/* Flush a batch of Tree-0 survivors through Trees 1..ntrees-1. */
static void flush_survivors(
	int nsurv,
	size_t* restrict surv_pix,
	float* restrict surv_r,
	float* restrict surv_c,
	float* restrict surv_q,
	const uint8_t* restrict pix,
	const int8_t* restrict cascade_trees,
	int ntrees,
	int precomp_cap,
	int32_t tree_offs[][128],
	uint8_t* restrict tree_ready,
	int is_rot, int is, int qcos, int qsin, int ldim, float s,
	float* restrict rcsq, int* restrict ndetections, int maxndetections)
{
	const int tree_stride = 512;
	int ti = 1;
	const int8_t* ptree = cascade_trees + tree_stride;

	/* Batched 4-wide evaluation while enough survivors remain */
	while(nsurv >= 4 && ti < precomp_cap)
	{
		if(!tree_ready[ti])
		{
			if(nsurv < PRECOMP_MIN_BATCH)
				break;
			if(is_rot)
				precompute_tree6_rotated(tree_offs[ti], ptree, qcos, qsin, ldim);
			else
				precompute_tree6_upright(tree_offs[ti], ptree, is, ldim);
			tree_ready[ti] = 1;
		}

		const int32_t* restrict off = tree_offs[ti];
		const float* restrict lut = (const float*)(ptree + 252);
		const float thr = *(const float*)(ptree + 508);

		if(thr <= -14.5f)
		{
			/* Non-stage-ending tree: update surv_q in place; compact only if any rejected */
			int any_rej = 0;
			int k = 0;
			for(; k + 3 < nsurv; k += 4)
			{
				int l0, l1, l2, l3;
				eval_tree6_4x(pix + surv_pix[k+0], pix + surv_pix[k+1],
				              pix + surv_pix[k+2], pix + surv_pix[k+3],
				              off, &l0, &l1, &l2, &l3);
				float q0 = surv_q[k+0] + lut[l0];
				float q1 = surv_q[k+1] + lut[l1];
				float q2 = surv_q[k+2] + lut[l2];
				float q3 = surv_q[k+3] + lut[l3];
				surv_q[k+0] = q0; surv_q[k+1] = q1; surv_q[k+2] = q2; surv_q[k+3] = q3;
				any_rej |= (q0 <= thr) | (q1 <= thr) | (q2 <= thr) | (q3 <= thr);
			}
			for(; k < nsurv; ++k)
			{
				float q0 = surv_q[k] + lut[eval_tree6_1x(pix + surv_pix[k], off)];
				surv_q[k] = q0;
				any_rej |= (q0 <= thr);
			}
			if(any_rej)
			{
				int out = 0;
				for(int j = 0; j < nsurv; ++j)
				{
					int keep = (surv_q[j] > thr);
					surv_pix[out] = surv_pix[j];
					surv_r[out] = surv_r[j];
					surv_c[out] = surv_c[j];
					surv_q[out] = surv_q[j];
					out += keep;
				}
				nsurv = out;
			}
		}
		else
		{
			int out = 0;
			int k = 0;
			for(; k + 3 < nsurv; k += 4)
			{
				size_t p0 = surv_pix[k+0], p1 = surv_pix[k+1], p2 = surv_pix[k+2], p3 = surv_pix[k+3];
				float fr0 = surv_r[k+0], fr1 = surv_r[k+1], fr2 = surv_r[k+2], fr3 = surv_r[k+3];
				float fc0 = surv_c[k+0], fc1 = surv_c[k+1], fc2 = surv_c[k+2], fc3 = surv_c[k+3];
				int l0, l1, l2, l3;
				eval_tree6_4x(pix + p0, pix + p1, pix + p2, pix + p3,
				              off, &l0, &l1, &l2, &l3);
				float q0 = surv_q[k+0] + lut[l0];
				float q1 = surv_q[k+1] + lut[l1];
				float q2 = surv_q[k+2] + lut[l2];
				float q3 = surv_q[k+3] + lut[l3];

				surv_pix[out] = p0; surv_r[out] = fr0; surv_c[out] = fc0; surv_q[out] = q0; out += (q0 > thr);
				surv_pix[out] = p1; surv_r[out] = fr1; surv_c[out] = fc1; surv_q[out] = q1; out += (q1 > thr);
				surv_pix[out] = p2; surv_r[out] = fr2; surv_c[out] = fc2; surv_q[out] = q2; out += (q2 > thr);
				surv_pix[out] = p3; surv_r[out] = fr3; surv_c[out] = fc3; surv_q[out] = q3; out += (q3 > thr);
			}
			for(; k < nsurv; ++k)
			{
				size_t p0 = surv_pix[k];
				float fr0 = surv_r[k], fc0 = surv_c[k];
				float q0 = surv_q[k] + lut[eval_tree6_1x(pix + p0, off)];
				surv_pix[out] = p0; surv_r[out] = fr0; surv_c[out] = fc0; surv_q[out] = q0; out += (q0 > thr);
			}
			nsurv = out;
		}

		ti++;
		ptree += tree_stride;
	}

	/* Finish remaining few survivors scalarly (only precomputed trees use offsets) */
	for(int k = 0; k < nsurv; ++k)
	{
		const uint8_t* restrict base = pix + surv_pix[k];
		float acc = surv_q[k];
		float thr = *(const float*)(cascade_trees + (ti - 1) * tree_stride + 508);
		const int8_t* pt = cascade_trees + ti * tree_stride;
		int passed = 1;

		for(int i = ti; i < ntrees; ++i)
		{
			const float* lut = (const float*)(pt + 252);
			thr = *(const float*)(pt + 508);

			int leaf;
			if(i < precomp_cap && tree_ready[i])
				leaf = eval_tree6_1x(base, tree_offs[i]);
			else if(!is_rot)
				leaf = eval_tree6_direct_upright(base, pt, is, ldim);
			else
				leaf = eval_tree6_direct_rotated(base, pt, qcos, qsin, ldim);

			acc += lut[leaf];
			if(acc <= thr)
			{
				passed = 0;
				break;
			}
			pt += tree_stride;
		}

		if(passed && *ndetections < maxndetections)
		{
			int nd = (*ndetections)++;
			rcsq[4*nd + 0] = surv_r[k];
			rcsq[4*nd + 1] = surv_c[k];
			rcsq[4*nd + 2] = s;
			rcsq[4*nd + 3] = acc - thr;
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

	if(tdepth != 6 || ntrees <= 0)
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
	int precomp_cap = ntrees < MAX_PRECOMP_TREES ? ntrees : MAX_PRECOMP_TREES;

	/* Precompute 64-bit Tree-0 pass bitmask once per call */
	const float* restrict lut0 = (const float*)(cascade_trees + 252);
	const float thr0 = *(const float*)(cascade_trees + 508);
	uint64_t pass_mask0 = 0;
	for(int lf = 0; lf < 64; ++lf)
		if(lut0[lf] > thr0)
			pass_mask0 |= ((uint64_t)1 << lf);

	int32_t tree_offs[MAX_PRECOMP_TREES][128];
	uint8_t tree_ready[MAX_PRECOMP_TREES];

	/* Scale-wide survivor buffers (all stack, L1-resident) */
	size_t surv_pix[BATCH_CAP];
	float  surv_r[BATCH_CAP];
	float  surv_c[BATCH_CAP];
	float  surv_q[BATCH_CAP];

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

		for(int i = 0; i < precomp_cap; ++i) tree_ready[i] = 0;
		int nsurv = 0;

		for(float r = s/2 + 1; r <= r_end; r += dr)
		{
			int ir = (int)r;
			if(ir < orig_min || ir > safe_max_r)
				continue;

			size_t row_off = (size_t)ir * (size_t)ldim;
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

			if(!tree_ready[0])
			{
				if(is_rot)
					precompute_tree6_rotated(tree_offs[0], cascade_trees, qcos, qsin, ldim);
				else
					precompute_tree6_upright(tree_offs[0], cascade_trees, is, ldim);
				tree_ready[0] = 1;
			}

			const int32_t* restrict off0 = tree_offs[0];
			float c = s/2 + 1;

			/* Rare left-border fallback for rotated cascade */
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

			/* Main 4-wide Tree-0 scan along row r */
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

				surv_pix[nsurv] = row_off + (size_t)ic0; surv_r[nsurv] = r; surv_c[nsurv] = fc0; surv_q[nsurv] = lut0[l0]; nsurv += k0;
				surv_pix[nsurv] = row_off + (size_t)ic1; surv_r[nsurv] = r; surv_c[nsurv] = fc1; surv_q[nsurv] = lut0[l1]; nsurv += k1;
				surv_pix[nsurv] = row_off + (size_t)ic2; surv_r[nsurv] = r; surv_c[nsurv] = fc2; surv_q[nsurv] = lut0[l2]; nsurv += k2;
				surv_pix[nsurv] = row_off + (size_t)ic3; surv_r[nsurv] = r; surv_c[nsurv] = fc3; surv_q[nsurv] = lut0[l3]; nsurv += k3;

				c = fc3 + dc;

				if(nsurv >= BATCH_FLUSH)
				{
					flush_survivors(nsurv, surv_pix, surv_r, surv_c, surv_q,
					                pix, cascade_trees, ntrees, precomp_cap,
					                tree_offs, tree_ready, is_rot, is, qcos, qsin, ldim, s,
					                rcsq, &ndetections, maxndetections);
					nsurv = 0;
				}
			}

			/* Tail < 4 columns on row r */
			while(c <= c_end)
			{
				int ic = (int)c;
				if(ic > safe_max_c) break;
				int l0 = eval_tree6_1x(row_ptr + ic, off0);
				int k0 = (int)((pass_mask0 >> l0) & 1);
				surv_pix[nsurv] = row_off + (size_t)ic; surv_r[nsurv] = r; surv_c[nsurv] = c; surv_q[nsurv] = lut0[l0]; nsurv += k0;
				c += dc;
				if(nsurv >= BATCH_FLUSH)
				{
					flush_survivors(nsurv, surv_pix, surv_r, surv_c, surv_q,
					                pix, cascade_trees, ntrees, precomp_cap,
					                tree_offs, tree_ready, is_rot, is, qcos, qsin, ldim, s,
					                rcsq, &ndetections, maxndetections);
					nsurv = 0;
				}
			}
		}

		if(nsurv > 0)
		{
			flush_survivors(nsurv, surv_pix, surv_r, surv_c, surv_q,
			                pix, cascade_trees, ntrees, precomp_cap,
			                tree_offs, tree_ready, is_rot, is, qcos, qsin, ldim, s,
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

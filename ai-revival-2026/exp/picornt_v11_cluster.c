/*
 * Experiment v11: Clustering & Scoring Improvements (built on v6_clean).
 *
 * Keeps find_objects 100% bit-exact with core/picornt.c and explores minimal,
 * general improvements to cluster_detections:
 *   - CLUST_MODE:  0 = original single-linkage connected components (IoU > CLUST_IOU)
 *                  1 = greedy peak-centered clustering (no transitive crowd chaining)
 *   - CLUST_IOU:   overlap threshold for grouping raw detections (default 0.30f)
 *   - WEIGHT_POW:  box averaging weight: 0 = unweighted, 1 = q-weighted, 2 = q^2-weighted
 *   - SCORE_MODE:  0 = sum(q), 1 = sum(q^1.5), 2 = sum(q^2), 3 = sum(q) + max(q)
 *   - SOFTNMS_IOU: post-cluster Soft-NMS overlap threshold (0.0f = disabled)
 *   - SOFTNMS_SIG: Soft-NMS decay factor (e.g. 0.5f -> linear/gaussian decay)
 *
 * Pure portable C11, zero heap allocations.
 */

#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include "picornt.h"

#ifndef CLUST_MODE
#define CLUST_MODE  1
#endif
#ifndef CLUST_IOU
#define CLUST_IOU   0.45f
#endif
#ifndef WEIGHT_POW
#define WEIGHT_POW  1
#endif
#ifndef SCORE_MODE
#define SCORE_MODE  0
#endif
#ifndef SOFTNMS_IOU
#define SOFTNMS_IOU 0.0f
#endif

/* Reuse v6's bit-exact find_objects without duplicating 700 lines! */
#define cluster_detections _v6_orig_cluster_detections
#define get_overlap        _v6_orig_get_overlap
#define ccdfs              _v6_orig_ccdfs
#define find_connected_components _v6_orig_find_connected_components
#include "picornt_v6_clean.c"
#undef cluster_detections
#undef get_overlap
#undef ccdfs
#undef find_connected_components

static inline float det_iou(float r1, float c1, float s1, float r2, float c2, float s2)
{
	float overr = MAX(0.0f, MIN(r1 + 0.5f*s1, r2 + 0.5f*s2) - MAX(r1 - 0.5f*s1, r2 - 0.5f*s2));
	float overc = MAX(0.0f, MIN(c1 + 0.5f*s1, c2 + 0.5f*s2) - MAX(c1 - 0.5f*s1, c2 - 0.5f*s2));
	float inter = overr * overc;
	float uni = s1*s1 + s2*s2 - inter;
	return uni > 0.0f ? inter / uni : 0.0f;
}

static inline float box_weight(float q)
{
#if WEIGHT_POW == 0
	(void)q;
	return 1.0f;
#elif WEIGHT_POW == 1
	return q > 1e-6f ? q : 1e-6f;
#else
	float w = q > 1e-6f ? q : 1e-6f;
	return w * w;
#endif
}

static inline float score_contrib(float q)
{
#if SCORE_MODE == 0
	return q;
#elif SCORE_MODE == 1
	return q > 0.0f ? q * sqrtf(q) : 0.0f;
#elif SCORE_MODE == 2
	return q > 0.0f ? q * q : 0.0f;
#else
	return q;
#endif
}

int cluster_detections(float rcsq[], int n)
{
	if(n <= 0) return 0;
	if(n > 4096) n = 4096;

	float out[4 * 4096];
	int nout = 0;

#if CLUST_MODE == 0
	/* Connected components with configurable IoU, weighting, and scoring */
	int a[4096];
	int stack[4096];
	for(int i = 0; i < n; ++i) a[i] = 0;

	int cc = 0;
	for(int i = 0; i < n; ++i)
	{
		if(a[i] != 0) continue;
		++cc;
		a[i] = cc;
		int top = 0;
		stack[top++] = i;

		float sumw = 0.0f, sumr = 0.0f, sumc = 0.0f, sums = 0.0f, sumq = 0.0f, maxq = 0.0f;
		while(top > 0)
		{
			int u = stack[--top];
			float ru = rcsq[4*u+0], cu = rcsq[4*u+1], su = rcsq[4*u+2], qu = rcsq[4*u+3];
			float w = box_weight(qu);
			sumw += w;
			sumr += w * ru;
			sumc += w * cu;
			sums += w * su;
			sumq += score_contrib(qu);
			if(qu > maxq) maxq = qu;

			for(int j = 0; j < n; ++j)
			{
				if(a[j] == 0 && det_iou(ru, cu, su, rcsq[4*j+0], rcsq[4*j+1], rcsq[4*j+2]) > (float)(CLUST_IOU))
				{
					a[j] = cc;
					stack[top++] = j;
				}
			}
		}

		out[4*nout+0] = sumr / sumw;
		out[4*nout+1] = sumc / sumw;
		out[4*nout+2] = sums / sumw;
#if SCORE_MODE == 3
		out[4*nout+3] = sumq + 2.0f * maxq;
#else
		out[4*nout+3] = sumq;
#endif
		++nout;
	}
#else
	/* Greedy peak-centered clustering: sort indices by descending q, merge only direct neighbors */
	int order[4096];
	uint8_t used[4096];
	for(int i = 0; i < n; ++i) { order[i] = i; used[i] = 0; }

	/* Insertion sort is fast for typical n <= 50; shellsort handles large n in O(n log^2 n) */
	for(int gap = n >> 1; gap > 0; gap >>= 1)
	{
		for(int i = gap; i < n; ++i)
		{
			int tmp = order[i];
			float qtmp = rcsq[4*tmp+3];
			int j = i;
			while(j >= gap && rcsq[4*order[j - gap]+3] < qtmp)
			{
				order[j] = order[j - gap];
				j -= gap;
			}
			order[j] = tmp;
		}
	}

	for(int oi = 0; oi < n; ++oi)
	{
		int p = order[oi];
		if(used[p]) continue;
		used[p] = 1;

		float rp = rcsq[4*p+0], cp = rcsq[4*p+1], sp = rcsq[4*p+2], qp = rcsq[4*p+3];
		float wp = box_weight(qp);
		float sumw = wp, sumr = wp*rp, sumc = wp*cp, sums = wp*sp;
		float sumq = score_contrib(qp);
		float maxq = qp;

		for(int oj = oi + 1; oj < n; ++oj)
		{
			int j = order[oj];
			if(used[j]) continue;
			float rj = rcsq[4*j+0], cj = rcsq[4*j+1], sj = rcsq[4*j+2];
			if(det_iou(rp, cp, sp, rj, cj, sj) > (float)(CLUST_IOU))
			{
				used[j] = 1;
				float qj = rcsq[4*j+3];
				float wj = box_weight(qj);
				sumw += wj;
				sumr += wj * rj;
				sumc += wj * cj;
				sums += wj * sj;
				sumq += score_contrib(qj);
			}
		}

		out[4*nout+0] = sumr / sumw;
		out[4*nout+1] = sumc / sumw;
		out[4*nout+2] = sums / sumw;
#if SCORE_MODE == 3
		out[4*nout+3] = sumq + 2.0f * maxq;
#else
		(void)maxq;
		out[4*nout+3] = sumq;
#endif
		++nout;
	}
#endif

	/* Optional post-cluster Soft-NMS to demote duplicate/satellite boxes without dropping crowds */
	if((float)(SOFTNMS_IOU) > 0.0f && nout > 1)
	{
		/* Sort clustered boxes by descending confidence */
		for(int i = 0; i < nout - 1; ++i)
		{
			int best = i;
			for(int j = i + 1; j < nout; ++j)
				if(out[4*j+3] > out[4*best+3]) best = j;
			if(best != i)
			{
				for(int t = 0; t < 4; ++t)
				{
					float tmp = out[4*i+t];
					out[4*i+t] = out[4*best+t];
					out[4*best+t] = tmp;
				}
			}
			float ri = out[4*i+0], ci = out[4*i+1], si = out[4*i+2];
			for(int j = i + 1; j < nout; ++j)
			{
				float ov = det_iou(ri, ci, si, out[4*j+0], out[4*j+1], out[4*j+2]);
				if(ov > (float)(SOFTNMS_IOU))
					out[4*j+3] *= (1.0f - ov);
			}
		}
	}

	for(int i = 0; i < 4 * nout; ++i)
		rcsq[i] = out[i];

	return nout;
}

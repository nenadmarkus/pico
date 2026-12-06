/*
 *  This code is released under the MIT License.
 *  Original implementation Copyright (c) 2013 Nenad Markus
 *  (https://github.com/nenadmarkus/pico, arXiv:1305.4537)
 *
 *  picornt.h — Minimal C11 runtime API for pico object detection (v6 format).
 *
 *  core/picornt.c implements the unified v6 pure-C11 runtime:
 *    - Thresholded pixel comparisons: I(p1) - I(p2) <= tau (int8_t tau[64]/tree),
 *      packed into 64-bit (o0:28 | o1:28 | tau:8) entries for single-load traversal.
 *    - Fixed-point int16_t leaf LUTs + pure-integer int32_t cascade scoring
 *      (0 floating-point instructions in the hot detection loop; 448 B/tree,
 *      209.7 KB for 468 depth-6 trees, -12.5% smaller than 2013 v3).
 *    - Lazy 2x/4x stack box pyramid, soft-cascade early exits, and peak-centered
 *      q-weighted + IoMin detection clustering.
 *    - Zero external runtime dependencies, zero heap allocations, zero SIMD.
 *
 *  See README.md and docs/exp21_thresholded.md for the v6 binary specification,
 *  training/refitting pipeline, and benchmark provenance.
 */

#pragma once

/*
 * `angle` is in [0.0f, 1.0f], specifying counterclockwise in-plane rotation
 * of the cascade (0.0f = 0 rad, 1.0f = 2*pi rad).
 */

int find_objects
(
	float rcsq[], int maxndetections,
	void* cascade, float angle,
	void* pixels, int nrows, int ncols, int ldim,
	float scalefactor, float stridefactor, float minsize, float maxsize
);

int cluster_detections(float rcsq[], int n);

int update_memory
(
	int* slot,
	float memory[], int counts[], int nmemslots, int maxslotsize,
	float rcsq[], int ndets, int maxndets
);

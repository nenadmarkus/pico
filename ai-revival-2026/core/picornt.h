/*
 *  This code is released under the MIT License.
 *  Original implementation Copyright (c) 2013 Nenad Markus
 *  (https://github.com/nenadmarkus/pico, arXiv:1305.4537)
 *
 *  picornt.h — Minimal C runtime API for pico object detection.
 *
 *  Drop-in implementations sharing this exact ABI:
 *    - ../rnt/picornt.c        : Unmodified 2013 upstream baseline (369 LOC).
 *    - core/picornt_exact.c    : Minimal, 100% bit-exact pure-C11 speedup (709 LOC;
 *                                7.71x faster on FDDB, 4.10x on 640x480 upright,
 *                                4.27x on 640x480 8-angle rotated; 0.000000 diff).
 *    - core/picornt.c          : Fast + accurate pure-C11 candidate (774 LOC)
 *                                combining soft-cascade exits, lazy 2x/4x stack
 *                                box pyramid, and peak-centered q-weighted + IoMin
 *                                clustering (8.54x faster on FDDB, 6.65x on 640x480
 *                                upright, 7.22x on 640x480 rot8; +8.08% @ 25 FP and
 *                                +3.73% @ 50 FP Discrete ROC on full FDDB; optional
 *                                -DPICO_FLIP_ENSEMBLE=1 for +5.01% @ 50 FP / +2.22%
 *                                @ 400 FP at 4.20x baseline speed).
 *
 *  See docs/speed_experiments.md, docs/accuracy_experiments.md, and
 *  docs/core_comparison.md for provenance and benchmark verification.
 */

#pragma once

// * `angle` is a number between 0 and 1 that determines the counterclockwise in-plane rotation of the cascade:
//		0.0f corresponds to 0 radians and 1.0f corresponds to 2*pi radians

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

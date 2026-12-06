/*
 *  This code is released under the MIT License.
 *
 *  samples/wasm/pico_core_wasm.c — Standalone zero-import WebAssembly wrapper for
 *  ultrafast pure-tree pico (core/picornt.c + optional tools/picoreg.h).
 *
 *  Contains ZERO CNN code and requires ZERO JS/WASI runtime imports.
 */

#include <stddef.h>
#include <stdint.h>

#include "picornt.h"
#include "picoreg.h"

#define WASM_EXPORT(name) __attribute__((export_name(name)))

#define CORE_MAX_W       1280
#define CORE_MAX_H       720
#define CORE_CAS_CAP     (512 * 1024)
#define CORE_REG_CAP     (256 * 1024)
#define CORE_MAX_RAW     4096
#define CORE_MAX_OUT     256
#define CORE_MEM_SLOTS   5
#define CORE_MEM_PER_SL  512

static uint8_t g_rgba[CORE_MAX_W * CORE_MAX_H * 4];
static uint8_t g_gray[CORE_MAX_W * CORE_MAX_H];
static uint8_t g_cas[CORE_CAS_CAP];
static uint8_t g_reg[CORE_REG_CAP];
static float   g_rcsq[4 * CORE_MAX_RAW];
static float   g_mem[CORE_MEM_SLOTS * 4 * CORE_MEM_PER_SL];
static int     g_mem_counts[CORE_MEM_SLOTS];
static int     g_mem_slot = 0;
static int     g_reg_ready = 0;
static float   g_out[5 * CORE_MAX_OUT]; /* [x, y, w, h, score] per detection */

WASM_EXPORT("pico_max_w")       int      pico_max_w(void)       { return CORE_MAX_W; }
WASM_EXPORT("pico_max_h")       int      pico_max_h(void)       { return CORE_MAX_H; }
WASM_EXPORT("pico_rgba_ptr")    uint8_t *pico_rgba_ptr(void)    { return g_rgba; }
WASM_EXPORT("pico_cascade_ptr") uint8_t *pico_cascade_ptr(void) { return g_cas; }
WASM_EXPORT("pico_cascade_cap") int      pico_cascade_cap(void) { return CORE_CAS_CAP; }
WASM_EXPORT("pico_reg_ptr")     uint8_t *pico_reg_ptr(void)     { return g_reg; }
WASM_EXPORT("pico_reg_cap")     int      pico_reg_cap(void)     { return CORE_REG_CAP; }
WASM_EXPORT("pico_out_ptr")     float   *pico_out_ptr(void)     { return g_out; }

WASM_EXPORT("pico_set_reg_ready")
void pico_set_reg_ready(int ready) {
    g_reg_ready = ready ? 1 : 0;
}

WASM_EXPORT("pico_reset_memory")
void pico_reset_memory(void) {
    g_mem_slot = 0;
    for (int i = 0; i < CORE_MEM_SLOTS; ++i) g_mem_counts[i] = 0;
}

static void rgba_to_gray(const uint8_t *rgba, uint8_t *gray, int npix) {
    for (int i = 0; i < npix; ++i) {
        uint32_t r = rgba[4 * i + 0];
        uint32_t g = rgba[4 * i + 1];
        uint32_t b = rgba[4 * i + 2];
        /* Integer BT.601 luminance: (77*R + 150*G + 29*B + 128) >> 8 */
        gray[i] = (uint8_t)((77u * r + 150u * g + 29u * b + 128u) >> 8);
    }
}

WASM_EXPORT("pico_detect_rgba")
int pico_detect_rgba(
    int w, int h,
    float minsize, float scalefactor, float stridefactor,
    float q_thr, int use_reg, int use_mem)
{
    if (w <= 0 || h <= 0 || w > CORE_MAX_W || h > CORE_MAX_H) return 0;
    if (minsize < 12.0f) minsize = 12.0f;
    if (scalefactor <= 1.01f) scalefactor = 1.1f;
    if (stridefactor <= 0.01f) stridefactor = 0.1f;

    rgba_to_gray(g_rgba, g_gray, w * h);

    float maxsize = (float)(w < h ? w : h);
    int nd = find_objects(g_rcsq, CORE_MAX_RAW, g_cas, 0.0f,
                          g_gray, h, w, w,
                          scalefactor, stridefactor, minsize, maxsize);

    if (use_mem) {
        nd = update_memory(&g_mem_slot, g_mem, g_mem_counts,
                           CORE_MEM_SLOTS, CORE_MEM_PER_SL,
                           g_rcsq, nd, CORE_MAX_RAW);
    }

    nd = cluster_detections(g_rcsq, nd);

    /* Sort descending by score (small n, simple insertion sort) */
    for (int i = 1; i < nd; ++i) {
        float t0 = g_rcsq[4*i+0], t1 = g_rcsq[4*i+1], t2 = g_rcsq[4*i+2], t3 = g_rcsq[4*i+3];
        int j = i - 1;
        while (j >= 0 && g_rcsq[4*j+3] < t3) {
            g_rcsq[4*(j+1)+0] = g_rcsq[4*j+0];
            g_rcsq[4*(j+1)+1] = g_rcsq[4*j+1];
            g_rcsq[4*(j+1)+2] = g_rcsq[4*j+2];
            g_rcsq[4*(j+1)+3] = g_rcsq[4*j+3];
            --j;
        }
        g_rcsq[4*(j+1)+0] = t0; g_rcsq[4*(j+1)+1] = t1;
        g_rcsq[4*(j+1)+2] = t2; g_rcsq[4*(j+1)+3] = t3;
    }

    int nout = 0;
    const float q_scale = use_mem ? (float)CORE_MEM_SLOTS : 1.0f;
    const float eff_thr = q_thr * q_scale;
    for (int i = 0; i < nd && nout < CORE_MAX_OUT; ++i) {
        float q = g_rcsq[4 * i + 3];
        if (q < eff_thr) continue;
        float r = g_rcsq[4 * i + 0];
        float c = g_rcsq[4 * i + 1];
        float bh = g_rcsq[4 * i + 2];
        float bw = bh;
        if (use_reg && g_reg_ready) {
            picoreg_refine(g_reg, g_gray, h, w, w, &r, &c, &bh, &bw);
        }
        g_out[5 * nout + 0] = c - 0.5f * bw;
        g_out[5 * nout + 1] = r - 0.5f * bh;
        g_out[5 * nout + 2] = bw;
        g_out[5 * nout + 3] = bh;
        g_out[5 * nout + 4] = q / q_scale;
        nout++;
    }
    return nout;
}

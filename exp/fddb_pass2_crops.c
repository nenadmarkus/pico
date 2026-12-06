/*
 * exp/fddb_pass2_crops.c — Build Pass-2 iterative crop-and-refine proposals from Pass-1
 * Stage-2 CNN outputs (4-D tight box [logit, dr, dc, dlog_h, dlog_w]).
 *
 * Keeps all candidates with logit1 >= min_logit (after mild NMS), re-centers each crop on
 * Pass-1's refined tight box (nr, nc) with scale s2 = max(sqrt(nh*nw)*1.12, max(nh,nw)*0.92)
 * matching Stage2ResNet48's training scale geometry, and stores Pass-1 combined score
 * (logit1 + q_blend * q1) in PropRec.q so fddb_eval_stage2 can test Pass-2 logit, Pass-1
 * logit, or 2-pass ensemble directly via --use-cnn / --q-blend.
 */
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <jpeglib.h>

#define MIN(a,b) ((a)<(b)?(a):(b))
#define MAX(a,b) ((a)>(b)?(a):(b))

typedef struct { int32_t img_idx; float r, c, s, q; } PropRec;
typedef struct { float nr, nc, nh, nw, s2, sc, lg; } Cand;

static int cmp_cand_desc(const void *a, const void *b) {
    float sa = ((const Cand *)a)->sc, sb = ((const Cand *)b)->sc;
    return (sb > sa) - (sb < sa);
}

static int decode_jpeg_gray(const char *path, uint8_t **out_pix, int *oh, int *ow) {
    FILE *f = fopen(path, "rb");
    if (!f) return 0;
    struct jpeg_decompress_struct cinfo;
    struct jpeg_error_mgr jerr;
    cinfo.err = jpeg_std_error(&jerr);
    jpeg_create_decompress(&cinfo);
    jpeg_stdio_src(&cinfo, f);
    if (jpeg_read_header(&cinfo, TRUE) != JPEG_HEADER_OK) { jpeg_destroy_decompress(&cinfo); fclose(f); return 0; }
    cinfo.out_color_space = JCS_GRAYSCALE;
    jpeg_start_decompress(&cinfo);
    int w = (int)cinfo.output_width, h = (int)cinfo.output_height;
    uint8_t *buf = (uint8_t *)malloc((size_t)w * (size_t)h);
    while ((int)cinfo.output_scanline < h) {
        JSAMPROW row = buf + (size_t)cinfo.output_scanline * (size_t)w;
        jpeg_read_scanlines(&cinfo, &row, 1);
    }
    jpeg_finish_decompress(&cinfo);
    jpeg_destroy_decompress(&cinfo);
    fclose(f);
    *out_pix = buf; *oh = h; *ow = w;
    return 1;
}

static void extract_crop_48(const uint8_t *img, int h, int w, float r, float c, float s, float span, uint8_t out[48 * 48]) {
    float side = MAX(4.0f, s * span);
    float half = 0.5f * side;
    float r0 = r - half, c0 = c - half;
    float step = side / 47.0f;
    for (int y = 0; y < 48; ++y) {
        float fy = r0 + y * step;
        if (fy < 0.0f) fy = 0.0f;
        if (fy > (float)h - 1.001f) fy = (float)h - 1.001f;
        int y0 = (int)fy, y1 = MIN(h - 1, y0 + 1);
        float wy = fy - (float)y0;
        for (int x = 0; x < 48; ++x) {
            float fx = c0 + x * step;
            if (fx < 0.0f) fx = 0.0f;
            if (fx > (float)w - 1.001f) fx = (float)w - 1.001f;
            int x0 = (int)fx, x1 = MIN(w - 1, x0 + 1);
            float wx = fx - (float)x0;
            float v = (1.0f - wy) * ((1.0f - wx) * img[y0*w + x0] + wx * img[y0*w + x1])
                    + wy * ((1.0f - wx) * img[y1*w + x0] + wx * img[y1*w + x1]);
            int iv = (int)(v + 0.5f);
            out[y * 48 + x] = (uint8_t)(iv < 0 ? 0 : (iv > 255 ? 255 : iv));
        }
    }
}

static float box_ov(const Cand *a, const Cand *b, int iom) {
    float ax1 = a->nc - 0.5f * a->nw, ay1 = a->nr - 0.5f * a->nh;
    float ax2 = a->nc + 0.5f * a->nw, ay2 = a->nr + 0.5f * a->nh;
    float bx1 = b->nc - 0.5f * b->nw, by1 = b->nr - 0.5f * b->nh;
    float bx2 = b->nc + 0.5f * b->nw, by2 = b->nr + 0.5f * b->nh;
    float ix1 = MAX(ax1, bx1), iy1 = MAX(ay1, by1);
    float ix2 = MIN(ax2, bx2), iy2 = MIN(ay2, by2);
    if (ix2 <= ix1 || iy2 <= iy1) return 0.0f;
    float inter = (ix2 - ix1) * (iy2 - iy1);
    float aa = a->nw * a->nh, ba = b->nw * b->nh;
    if (iom) { float mn = MIN(aa, ba); return mn > 0.0f ? inter / mn : 0.0f; }
    float ua = aa + ba - inter;
    return ua > 0.0f ? inter / ua : 0.0f;
}

int main(int argc, char **argv) {
    const char *in_props = NULL, *in_scores = NULL, *out_props = NULL, *out_crops = NULL;
    const char *fddb_dir = "datasets/fddb";
    float min_logit = -3.5f, q_blend = 0.10f, nms_thr = 0.50f, iom_thr = 0.70f;
    for (int i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "--props") && i+1 < argc) in_props = argv[++i];
        else if (!strcmp(argv[i], "--scores") && i+1 < argc) in_scores = argv[++i];
        else if (!strcmp(argv[i], "--out-props") && i+1 < argc) out_props = argv[++i];
        else if (!strcmp(argv[i], "--out-crops") && i+1 < argc) out_crops = argv[++i];
        else if (!strcmp(argv[i], "--fddb") && i+1 < argc) fddb_dir = argv[++i];
        else if (!strcmp(argv[i], "--min-logit") && i+1 < argc) min_logit = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--q-blend") && i+1 < argc) q_blend = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--nms") && i+1 < argc) nms_thr = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--nms-iom") && i+1 < argc) iom_thr = (float)atof(argv[++i]);
    }
    if (!in_props || !in_scores || !out_props || !out_crops) {
        fprintf(stderr, "Usage: %s --props P1 --scores S1 --out-props P2 --out-crops C2\n", argv[0]);
        return 1;
    }

    FILE *fp = fopen(in_props, "rb"); if (!fp) { perror(in_props); return 1; }
    int32_t nprops = 0;
    if (fread(&nprops, 4, 1, fp) != 1 || nprops <= 0) return 1;
    PropRec *props = (PropRec *)malloc((size_t)nprops * sizeof(PropRec));
    if (fread(props, sizeof(PropRec), (size_t)nprops, fp) != (size_t)nprops) return 1;
    fclose(fp);

    FILE *fs = fopen(in_scores, "rb"); if (!fs) { perror(in_scores); return 1; }
    float *scores = (float *)malloc((size_t)nprops * 5u * sizeof(float));
    if (fread(scores, sizeof(float), (size_t)nprops * 5u, fs) != (size_t)nprops * 5u) return 1;
    fclose(fs);

    char (*relpaths)[128] = (char (*)[128])calloc(4096, 128);
    int nimgs = 0;
    for (int fd = 1; fd <= 10; ++fd) {
        char path[256];
        snprintf(path, sizeof(path), "%s/FDDB-folds/FDDB-fold-%02d-ellipseList.txt", fddb_dir, fd);
        FILE *f = fopen(path, "r"); if (!f) { perror(path); return 1; }
        char line[256];
        while (fgets(line, sizeof(line), f)) {
            char *nl = strchr(line, '\n'); if (nl) *nl = '\0';
            nl = strchr(line, '\r'); if (nl) *nl = '\0';
            if (!line[0]) continue;
            snprintf(relpaths[nimgs++], 128, "%.127s", line);
            if (!fgets(line, sizeof(line), f)) break;
            int nf = atoi(line);
            for (int k = 0; k < nf; ++k) if (!fgets(line, sizeof(line), f)) break;
        }
        fclose(f);
    }

    int *img_start = (int *)calloc((size_t)nimgs, sizeof(int));
    int *img_count = (int *)calloc((size_t)nimgs, sizeof(int));
    for (int p = 0; p < nprops; ++p) {
        int id = props[p].img_idx;
        if (id >= 0 && id < nimgs) img_count[id]++;
    }
    int cur = 0;
    for (int i = 0; i < nimgs; ++i) { img_start[i] = cur; cur += img_count[i]; }

    FILE *fp_out = fopen(out_props, "wb");
    FILE *fc_out = fopen(out_crops, "wb");
    int32_t total_out = 0;
    fwrite(&total_out, 4, 1, fp_out);
    uint8_t crop48[48 * 48];

    for (int i = 0; i < nimgs; ++i) {
        int nd = img_count[i];
        if (nd <= 0) continue;
        Cand *cands = (Cand *)malloc((size_t)nd * sizeof(Cand));
        int nc = 0;
        int base = img_start[i];
        for (int d = 0; d < nd; ++d) {
            int p = base + d;
            const float *sp = &scores[(size_t)p * 5u];
            float lg = sp[0];
            if (lg < min_logit) continue;
            float r = props[p].r, c = props[p].c, s = props[p].s, q = props[p].q;
            float dr = sp[1], dc = sp[2], dh = sp[3], dw = sp[4];
            if (dr < -0.6f) dr = -0.6f; else if (dr > 0.6f) dr = 0.6f;
            if (dc < -0.6f) dc = -0.6f; else if (dc > 0.6f) dc = 0.6f;
            if (dh < -0.9f) dh = -0.9f; else if (dh > 0.9f) dh = 0.9f;
            if (dw < -0.9f) dw = -0.9f; else if (dw > 0.9f) dw = 0.9f;
            float nr = r + dr * s, nc_ = c + dc * s;
            float nh = MAX(6.0f, s * expf(dh)), nw = MAX(6.0f, s * expf(dw));
            float s2 = MAX(sqrtf(nh * nw) * 1.12f, MAX(nh, nw) * 0.92f);
            cands[nc++] = (Cand){ nr, nc_, nh, nw, s2, lg + q_blend * q, lg };
        }
        if (nc == 0) { free(cands); continue; }
        qsort(cands, (size_t)nc, sizeof(Cand), cmp_cand_desc);
        int kept = 0;
        for (int a = 0; a < nc; ++a) {
            int sup = 0;
            for (int b = 0; b < kept; ++b) {
                if ((nms_thr > 0.0f && box_ov(&cands[a], &cands[b], 0) > nms_thr) ||
                    (iom_thr > 0.0f && box_ov(&cands[a], &cands[b], 1) > iom_thr)) { sup = 1; break; }
            }
            if (!sup) cands[kept++] = cands[a];
        }

        char jpath[512];
        snprintf(jpath, sizeof(jpath), "%s/originalPics/%s.jpg", fddb_dir, relpaths[i]);
        uint8_t *pix = NULL; int h = 0, w = 0;
        if (!decode_jpeg_gray(jpath, &pix, &h, &w)) { free(cands); return 1; }
        for (int k = 0; k < kept; ++k) {
            PropRec pr = { i, cands[k].nr, cands[k].nc, cands[k].s2, cands[k].sc };
            fwrite(&pr, sizeof(PropRec), 1, fp_out);
            extract_crop_48(pix, h, w, pr.r, pr.c, pr.s, 1.25f, crop48);
            fwrite(crop48, 1, 48 * 48, fc_out);
            total_out++;
        }
        free(pix);
        free(cands);
    }
    rewind(fp_out);
    fwrite(&total_out, 4, 1, fp_out);
    fclose(fp_out); fclose(fc_out);
    free(props); free(scores); free(relpaths); free(img_start); free(img_count);
    printf("Pass-2 crops: %d kept (%.2f/img, %.1f MB raw) from %d Pass-1 props (min_logit=%.2f)\n",
           total_out, (double)total_out / nimgs, (double)total_out * 2304.0 / 1e6, nprops, min_logit);
    return 0;
}

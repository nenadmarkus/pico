/*
 * exp/stage2/pack_rgb640.c — Pack 20,779 RGB 640px JPEG scenes aligned 1:1 with
 * exp/data/manifest_gray640.pack (exact same index order & (h,w) per image) for
 * Exp 4.4A (RGB Stage-2 ablation, kept strictly in exp/).
 */
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <omp.h>
#include <jpeglib.h>

typedef struct {
    uint64_t joff;
    uint32_t jlen;
    int32_t  h, w, os0, os1, is_coco;
} PackMeta;

static int decode_jpeg_rgb(const char *path, uint8_t **out, int *oh, int *ow) {
    FILE *f = fopen(path, "rb"); if (!f) return 0;
    struct jpeg_decompress_struct cinfo; struct jpeg_error_mgr jerr;
    cinfo.err = jpeg_std_error(&jerr); jpeg_create_decompress(&cinfo); jpeg_stdio_src(&cinfo, f);
    if (jpeg_read_header(&cinfo, TRUE) != JPEG_HEADER_OK) { jpeg_destroy_decompress(&cinfo); fclose(f); return 0; }
    cinfo.out_color_space = JCS_RGB;
    jpeg_start_decompress(&cinfo);
    int w = (int)cinfo.output_width, h = (int)cinfo.output_height;
    uint8_t *buf = (uint8_t *)malloc((size_t)w * (size_t)h * 3u);
    while ((int)cinfo.output_scanline < h) {
        JSAMPROW row = buf + (size_t)cinfo.output_scanline * (size_t)w * 3u;
        jpeg_read_scanlines(&cinfo, &row, 1);
    }
    jpeg_finish_decompress(&cinfo); jpeg_destroy_decompress(&cinfo); fclose(f);
    *out = buf; *oh = h; *ow = w; return 1;
}

static uint8_t *resize_rgb(const uint8_t *src, int sh, int sw, int dh, int dw) {
    if (sh == dh && sw == dw) {
        uint8_t *cp = (uint8_t *)malloc((size_t)dh * (size_t)dw * 3u);
        memcpy(cp, src, (size_t)dh * (size_t)dw * 3u);
        return cp;
    }
    uint8_t *dst = (uint8_t *)malloc((size_t)dh * (size_t)dw * 3u);
    float sy = (float)sh / (float)dh, sx = (float)sw / (float)dw;
    for (int y = 0; y < dh; ++y) {
        float fy = ((float)y + 0.5f) * sy - 0.5f;
        if (fy < 0.0f) fy = 0.0f; else if (fy > (float)(sh - 1)) fy = (float)(sh - 1);
        int y0 = (int)fy, y1 = y0 + 1 < sh ? y0 + 1 : sh - 1;
        float wy = fy - (float)y0;
        for (int x = 0; x < dw; ++x) {
            float fx = ((float)x + 0.5f) * sx - 0.5f;
            if (fx < 0.0f) fx = 0.0f; else if (fx > (float)(sw - 1)) fx = (float)(sw - 1);
            int x0 = (int)fx, x1 = x0 + 1 < sw ? x0 + 1 : sw - 1;
            float wx = fx - (float)x0;
            const uint8_t *p00 = src + ((size_t)y0 * (size_t)sw + (size_t)x0) * 3u;
            const uint8_t *p01 = src + ((size_t)y0 * (size_t)sw + (size_t)x1) * 3u;
            const uint8_t *p10 = src + ((size_t)y1 * (size_t)sw + (size_t)x0) * 3u;
            const uint8_t *p11 = src + ((size_t)y1 * (size_t)sw + (size_t)x1) * 3u;
            uint8_t *d = dst + ((size_t)y * (size_t)dw + (size_t)x) * 3u;
            for (int ch = 0; ch < 3; ++ch) {
                float v = (1.0f - wy) * ((1.0f - wx) * p00[ch] + wx * p01[ch])
                        + wy * ((1.0f - wx) * p10[ch] + wx * p11[ch]);
                int iv = (int)(v + 0.5f);
                d[ch] = (uint8_t)(iv < 0 ? 0 : (iv > 255 ? 255 : iv));
            }
        }
    }
    return dst;
}

static void encode_jpeg_rgb_mem(const uint8_t *rgb, int h, int w, int quality, uint8_t **out_buf, unsigned long *out_len) {
    struct jpeg_compress_struct cinfo; struct jpeg_error_mgr jerr;
    cinfo.err = jpeg_std_error(&jerr); jpeg_create_compress(&cinfo);
    *out_buf = NULL; *out_len = 0;
    jpeg_mem_dest(&cinfo, out_buf, out_len);
    cinfo.image_width = (JDIMENSION)w;
    cinfo.image_height = (JDIMENSION)h;
    cinfo.input_components = 3;
    cinfo.in_color_space = JCS_RGB;
    jpeg_set_defaults(&cinfo);
    jpeg_set_quality(&cinfo, quality, TRUE);
    jpeg_start_compress(&cinfo, TRUE);
    while ((int)cinfo.next_scanline < h) {
        JSAMPROW row = (JSAMPROW)(rgb + (size_t)cinfo.next_scanline * (size_t)w * 3u);
        jpeg_write_scanlines(&cinfo, &row, 1);
    }
    jpeg_finish_compress(&cinfo);
    jpeg_destroy_compress(&cinfo);
}

int main(void) {
    const char *gray_pack = "exp/data/manifest_gray640.pack";
    const char *manifest  = "exp/data/caltech_plus_wider_clean_bg.manifest";
    const char *out_pack  = "exp/data/manifest_rgb640.pack";

    FILE *fg = fopen(gray_pack, "rb"); if (!fg) { perror(gray_pack); return 1; }
    uint32_t magic = 0, ver = 0; int32_t nimgs = 0, nobjs = 0;
    if (fread(&magic, 4, 1, fg) != 1 || fread(&ver, 4, 1, fg) != 1 ||
        fread(&nimgs, 4, 1, fg) != 1 || fread(&nobjs, 4, 1, fg) != 1) return 1;
    PackMeta *metas = (PackMeta *)malloc((size_t)nimgs * sizeof(PackMeta));
    int32_t *objs = (int32_t *)malloc((size_t)nobjs * 4u * sizeof(int32_t));
    if (fread(metas, sizeof(PackMeta), (size_t)nimgs, fg) != (size_t)nimgs) return 1;
    if (fread(objs, 16, (size_t)nobjs, fg) != (size_t)nobjs) return 1;
    fclose(fg);

    char (*paths)[256] = (char (*)[256])calloc((size_t)nimgs, 256);
    FILE *fm = fopen(manifest, "r"); if (!fm) { perror(manifest); return 1; }
    char *line = (char *)malloc(262144);
    int idx = 0;
    while (fgets(line, 262144, fm) && idx < nimgs) {
        char *sp = strchr(line, ' ');
        if (sp) *sp = '\0';
        char *nl = strchr(line, '\n'); if (nl) *nl = '\0';
        if (!line[0]) continue;
        snprintf(paths[idx++], 256, "%.255s", line);
    }
    free(line);
    fclose(fm);
    if (idx != nimgs) { fprintf(stderr, "manifest count mismatch %d vs %d\n", idx, nimgs); return 1; }

    uint8_t **jbufs = (uint8_t **)calloc((size_t)nimgs, sizeof(uint8_t *));
    unsigned long *jlens = (unsigned long *)calloc((size_t)nimgs, sizeof(unsigned long));

    #pragma omp parallel for schedule(dynamic, 16)
    for (int i = 0; i < nimgs; ++i) {
        uint8_t *raw = NULL; int sh = 0, sw = 0;
        if (!decode_jpeg_rgb(paths[i], &raw, &sh, &sw)) {
            fprintf(stderr, "fail decode %s\n", paths[i]);
            continue;
        }
        uint8_t *res = resize_rgb(raw, sh, sw, metas[i].h, metas[i].w);
        free(raw);
        encode_jpeg_rgb_mem(res, metas[i].h, metas[i].w, 85, &jbufs[i], &jlens[i]);
        free(res);
    }

    uint64_t data_base = 16u + (uint64_t)nimgs * sizeof(PackMeta) + (uint64_t)nobjs * 16u;
    uint64_t cur = data_base;
    for (int i = 0; i < nimgs; ++i) {
        metas[i].joff = cur;
        metas[i].jlen = (uint32_t)jlens[i];
        cur += jlens[i];
    }

    FILE *fo = fopen(out_pack, "wb"); if (!fo) { perror(out_pack); return 1; }
    uint32_t out_ver = 2u;
    fwrite(&magic, 4, 1, fo);
    fwrite(&out_ver, 4, 1, fo);
    fwrite(&nimgs, 4, 1, fo);
    fwrite(&nobjs, 4, 1, fo);
    fwrite(metas, sizeof(PackMeta), (size_t)nimgs, fo);
    fwrite(objs, 16, (size_t)nobjs, fo);
    for (int i = 0; i < nimgs; ++i) {
        if (jbufs[i] && jlens[i] > 0) fwrite(jbufs[i], 1, jlens[i], fo);
        free(jbufs[i]);
    }
    fclose(fo);
    printf("Packed %d RGB images -> %s (%.1f MB)\n", nimgs, out_pack, (double)cur / (1024.0 * 1024.0));
    free(jbufs); free(jlens); free(paths); free(metas); free(objs);
    return 0;
}

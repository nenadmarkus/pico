/*
 * exp/stage2/extract_fddb_rgb_crops.c — Extract 48x48x3 RGB crops from FDDB for any
 * Stage-1 / Pass-2 proposal binary (Exp 4.4A RGB ablation, kept strictly in exp/).
 */
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <jpeglib.h>

typedef struct { int32_t img_idx; float r, c, s, q; } PropRec;

static int decode_jpeg_rgb(const char *path, uint8_t **out, int *oh, int *ow) {
    FILE *f = fopen(path, "rb"); if (!f) return 0;
    struct jpeg_decompress_struct cinfo; struct jpeg_error_mgr jerr;
    cinfo.err = jpeg_std_error(&jerr); jpeg_create_decompress(&cinfo); jpeg_stdio_src(&cinfo, f);
    if (jpeg_read_header(&cinfo, TRUE) != JPEG_HEADER_OK) { jpeg_destroy_decompress(&cinfo); fclose(f); return 0; }
    cinfo.out_color_space = JCS_RGB; jpeg_start_decompress(&cinfo);
    int w = (int)cinfo.output_width, h = (int)cinfo.output_height;
    uint8_t *buf = (uint8_t *)malloc((size_t)w * (size_t)h * 3u);
    while ((int)cinfo.output_scanline < h) {
        JSAMPROW row = buf + (size_t)cinfo.output_scanline * (size_t)w * 3u;
        jpeg_read_scanlines(&cinfo, &row, 1);
    }
    jpeg_finish_decompress(&cinfo); jpeg_destroy_decompress(&cinfo); fclose(f);
    *out = buf; *oh = h; *ow = w; return 1;
}

static void extract_rgb_48(const uint8_t *img, int h, int w, float r, float c, float s, uint8_t out[48 * 48 * 3]) {
    float side = s * 1.25f; if (side < 4.0f) side = 4.0f;
    float half = 0.5f * side, r0 = r - half, c0 = c - half, step = side / 47.0f;
    for (int y = 0; y < 48; ++y) {
        float fy = r0 + y * step;
        if (fy < 0.0f) fy = 0.0f; else if (fy > (float)h - 1.001f) fy = (float)h - 1.001f;
        int y0 = (int)fy, y1 = y0 + 1 < h ? y0 + 1 : h - 1;
        float wy = fy - (float)y0;
        for (int x = 0; x < 48; ++x) {
            float fx = c0 + x * step;
            if (fx < 0.0f) fx = 0.0f; else if (fx > (float)w - 1.001f) fx = (float)w - 1.001f;
            int x0 = (int)fx, x1 = x0 + 1 < w ? x0 + 1 : w - 1;
            float wx = fx - (float)x0;
            const uint8_t *p00 = img + ((size_t)y0 * (size_t)w + (size_t)x0) * 3u;
            const uint8_t *p01 = img + ((size_t)y0 * (size_t)w + (size_t)x1) * 3u;
            const uint8_t *p10 = img + ((size_t)y1 * (size_t)w + (size_t)x0) * 3u;
            const uint8_t *p11 = img + ((size_t)y1 * (size_t)w + (size_t)x1) * 3u;
            uint8_t *d = out + ((size_t)y * 48u + (size_t)x) * 3u;
            for (int ch = 0; ch < 3; ++ch) {
                float v = (1.0f - wy) * ((1.0f - wx) * p00[ch] + wx * p01[ch])
                        + wy * ((1.0f - wx) * p10[ch] + wx * p11[ch]);
                int iv = (int)(v + 0.5f);
                d[ch] = (uint8_t)(iv < 0 ? 0 : (iv > 255 ? 255 : iv));
            }
        }
    }
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "Usage: %s PROPS.bin OUT_RGB_CROPS.bin\n", argv[0]); return 1; }
    FILE *fp = fopen(argv[1], "rb"); if (!fp) { perror(argv[1]); return 1; }
    int32_t np = 0; if (fread(&np, 4, 1, fp) != 1) return 1;
    PropRec *props = (PropRec *)malloc((size_t)np * sizeof(PropRec));
    if (fread(props, sizeof(PropRec), (size_t)np, fp) != (size_t)np) return 1;
    fclose(fp);

    char (*rel)[128] = (char (*)[128])calloc(4096, 128);
    int nimgs = 0;
    for (int fd = 1; fd <= 10; ++fd) {
        char path[256]; snprintf(path, sizeof(path), "datasets/fddb/FDDB-folds/FDDB-fold-%02d-ellipseList.txt", fd);
        FILE *f = fopen(path, "r"); if (!f) return 1;
        char line[256];
        while (fgets(line, sizeof(line), f)) {
            char *nl = strchr(line, '\n'); if (nl) *nl = 0;
            nl = strchr(line, '\r'); if (nl) *nl = 0;
            if (!line[0]) continue;
            snprintf(rel[nimgs++], 128, "%.127s", line);
            if (!fgets(line, sizeof(line), f)) break;
            int nf = atoi(line);
            for (int k = 0; k < nf; ++k) if (!fgets(line, sizeof(line), f)) break;
        }
        fclose(f);
    }

    FILE *fo = fopen(argv[2], "wb"); if (!fo) { perror(argv[2]); return 1; }
    int cur_id = -1, h = 0, w = 0;
    uint8_t *rgb = NULL;
    uint8_t crop[48 * 48 * 3];
    for (int i = 0; i < np; ++i) {
        if (props[i].img_idx != cur_id) {
            free(rgb); rgb = NULL;
            cur_id = props[i].img_idx;
            char jp[512]; snprintf(jp, sizeof(jp), "datasets/fddb/originalPics/%s.jpg", rel[cur_id]);
            if (!decode_jpeg_rgb(jp, &rgb, &h, &w)) { fprintf(stderr, "fail %s\n", jp); return 1; }
        }
        extract_rgb_48(rgb, h, w, props[i].r, props[i].c, props[i].s, crop);
        fwrite(crop, 1, sizeof(crop), fo);
    }
    fclose(fo); free(rgb); free(rel); free(props);
    printf("Extracted %d RGB 48x48x3 crops -> %s (%.1f MB)\n", np, argv[2], (double)np * 6912.0 / 1e6);
    return 0;
}

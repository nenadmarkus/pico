/*
 * exp/make_rid.c — Converts a Caltech split + ground-truth file into the
 * upstream <RID> binary format expected by tools/picolrn.c and exp/picolrn_fast.c.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <jpeglib.h>

typedef struct { int r, c, s; } Box;
typedef struct { char name[64]; Box *boxes; int n, cap; } ImgGt;

static int cmp_gt(const void *a, const void *b) {
    return strcmp(((const ImgGt *)a)->name, ((const ImgGt *)b)->name);
}

static ImgGt *load_caltech_gt(const char *path, int *out_n) {
    FILE *f = fopen(path, "r");
    if (!f) return NULL;
    int cap = 8192, n = 0, hcap = 16384;
    ImgGt *arr = (ImgGt *)calloc((size_t)cap, sizeof(ImgGt));
    int *ht = (int *)malloc((size_t)hcap * sizeof(int));
    for (int i = 0; i < hcap; ++i) ht[i] = -1;
    char line[512];
    while (fgets(line, sizeof(line), f)) {
        char name[64]; double lx, ly, rx, ry, nx, ny, mx, my;
        if (sscanf(line, "%63s %lf %lf %lf %lf %lf %lf %lf %lf",
                   name, &lx, &ly, &rx, &ry, &nx, &ny, &mx, &my) != 9) continue;
        uint32_t h = 2166136261u;
        for (const char *p = name; *p; ++p) { h ^= (uint8_t)*p; h *= 16777619u; }
        int sl = (int)(h & (uint32_t)(hcap - 1)), idx = -1;
        while (ht[sl] != -1) {
            if (strcmp(arr[ht[sl]].name, name) == 0) { idx = ht[sl]; break; }
            sl = (sl + 1) & (hcap - 1);
        }
        if (idx == -1) {
            if (n >= cap) { cap *= 2; arr = (ImgGt *)realloc(arr, (size_t)cap * sizeof(ImgGt)); }
            idx = n++;
            memset(&arr[idx], 0, sizeof(ImgGt));
            snprintf(arr[idx].name, sizeof(arr[idx].name), "%s", name);
            ht[sl] = idx;
        }
        double ed = hypot(lx - rx, ly - ry);
        int r = (int)llround(0.5 * (ly + ry) + 0.25 * ed);
        int c = (int)llround(0.5 * (lx + rx));
        int s = (int)llround(3.0 * ed);
        if (s < 16) continue;
        ImgGt *g = &arr[idx];
        if (g->n >= g->cap) {
            g->cap = g->cap ? g->cap * 2 : 4;
            g->boxes = (Box *)realloc(g->boxes, (size_t)g->cap * sizeof(Box));
        }
        g->boxes[g->n++] = (Box){ r, c, s };
    }
    free(ht); fclose(f);
    qsort(arr, (size_t)n, sizeof(ImgGt), cmp_gt);
    *out_n = n;
    return arr;
}

static int decode_jpeg_gray(const char *path, uint8_t **out_pix, int *out_h, int *out_w) {
    FILE *f = fopen(path, "rb");
    if (!f) return 0;
    struct jpeg_decompress_struct cinfo;
    struct jpeg_error_mgr jerr;
    cinfo.err = jpeg_std_error(&jerr);
    jpeg_create_decompress(&cinfo);
    jpeg_stdio_src(&cinfo, f);
    if (jpeg_read_header(&cinfo, TRUE) != JPEG_HEADER_OK) {
        jpeg_destroy_decompress(&cinfo); fclose(f); return 0;
    }
    int is_cmyk = (cinfo.jpeg_color_space == JCS_CMYK || cinfo.jpeg_color_space == JCS_YCCK);
    cinfo.out_color_space = is_cmyk ? JCS_CMYK : JCS_GRAYSCALE;
    jpeg_start_decompress(&cinfo);
    int w = (int)cinfo.output_width, h = (int)cinfo.output_height;
    uint8_t *pix = (uint8_t *)malloc((size_t)w * (size_t)h);
    if (!is_cmyk) {
        while (cinfo.output_scanline < cinfo.output_height) {
            JSAMPROW row = pix + (size_t)cinfo.output_scanline * (size_t)w;
            jpeg_read_scanlines(&cinfo, &row, 1);
        }
    } else {
        uint8_t *rb = (uint8_t *)malloc((size_t)w * 4);
        while (cinfo.output_scanline < cinfo.output_height) {
            int y = (int)cinfo.output_scanline;
            JSAMPROW row = rb;
            jpeg_read_scanlines(&cinfo, &row, 1);
            uint8_t *dst = pix + (size_t)y * (size_t)w;
            for (int x = 0; x < w; ++x) {
                int r = (rb[4*x+0]*rb[4*x+3])/255, g = (rb[4*x+1]*rb[4*x+3])/255, b = (rb[4*x+2]*rb[4*x+3])/255;
                dst[x] = (uint8_t)((77*r + 150*g + 29*b) >> 8);
            }
        }
        free(rb);
    }
    jpeg_finish_decompress(&cinfo);
    jpeg_destroy_decompress(&cinfo);
    fclose(f);
    *out_pix = pix; *out_h = h; *out_w = w;
    return 1;
}

int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr, "Usage: %s split.txt gt.txt img_dir out.rid [max_imgs]\n", argv[0]);
        return 1;
    }
    int max_imgs = argc > 5 ? atoi(argv[5]) : 1000000;
    int ngts = 0;
    ImgGt *gts = load_caltech_gt(argv[2], &ngts);
    FILE *sf = fopen(argv[1], "r"), *of = fopen(argv[4], "wb");
    if (!gts || !sf || !of) return 1;

    char line[256], path[512];
    int nimgs = 0, nboxes = 0;
    while (nimgs < max_imgs && fgets(line, sizeof(line), sf)) {
        size_t l = strlen(line);
        while (l > 0 && (line[l-1] == '\n' || line[l-1] == '\r')) line[--l] = '\0';
        if (l == 0) continue;
        snprintf(path, sizeof(path), "%s/%s", argv[3], line);
        uint8_t *pix = NULL; int h = 0, w = 0;
        if (!decode_jpeg_gray(path, &pix, &h, &w)) continue;
        ImgGt key; snprintf(key.name, sizeof(key.name), "%s", line);
        const ImgGt *g = (const ImgGt *)bsearch(&key, gts, (size_t)ngts, sizeof(ImgGt), cmp_gt);
        int nb = g ? g->n : 0;
        fwrite(&h, sizeof(int), 1, of);
        fwrite(&w, sizeof(int), 1, of);
        fwrite(pix, 1, (size_t)h * (size_t)w, of);
        fwrite(&nb, sizeof(int), 1, of);
        for (int i = 0; i < nb; ++i) {
            fwrite(&g->boxes[i].r, sizeof(int), 1, of);
            fwrite(&g->boxes[i].c, sizeof(int), 1, of);
            fwrite(&g->boxes[i].s, sizeof(int), 1, of);
        }
        free(pix);
        nimgs++; nboxes += nb;
    }
    fclose(of); fclose(sf);
    printf("Wrote %d images, %d faces -> %s\n", nimgs, nboxes, argv[4]);
    return 0;
}

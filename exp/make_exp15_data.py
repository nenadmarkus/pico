#!/usr/bin/env python3
"""Generate Experiment 1.5 curriculum + native-res WIDER small-face crops + COCO-BG manifest.

Zero extra image files on disk: native-res 512x512 WIDER small-face tiles are emitted
via `CROP:x0,y0,w,h:<path>` directives decoded directly by exp/picolrn_exp15.c and
exp/picorefit_exp15.c.

Encoding in manifest (100% backward-compatible with negative-s ignore):
  - s < 0           : ignore region (never mined as hard negative, never positive)
  - 1 .. 9999       : Tier-1 ultra-clean positive (active in ALL stages, keeps early gate sharp)
  - 10000 + s       : Tier-2 curriculum positive (ignored in early stages < curr_stage,
                      activated as positive in late stages >= curr_stage and in picorefit)

Strict blind protocol:
  - Uses ONLY caltech_train_5592, WIDER_train, and datasets/coco_bg_noperson.
  - 100% blind to FDDB, caltech_val_500, and caltech_test_1000.
"""
import math
import os
import struct
import sys

from make_phase3_manifest import load_caltech_entries, load_bg_entries, write_manifest


def jpeg_size(path):
    """Fast pure-Python JPEG (width, height) reader via SOF markers."""
    with open(path, "rb") as f:
        if f.read(2) != b"\xff\xd8":
            return 0, 0
        while True:
            b = f.read(1)
            if not b:
                return 0, 0
            while b == b"\xff":
                b = f.read(1)
                if not b:
                    return 0, 0
            marker = b[0]
            if marker in (0xC0, 0xC1, 0xC2, 0xC3, 0xC5, 0xC6, 0xC7, 0xC9, 0xCA, 0xCB, 0xCD, 0xCE, 0xCF):
                f.read(3)  # length (2) + precision (1)
                h, w = struct.unpack(">HH", f.read(4))
                return w, h
            if marker in (0xD8, 0xD9) or (0xD0 <= marker <= 0xD7):
                continue
            seg_len_bytes = f.read(2)
            if len(seg_len_bytes) < 2:
                return 0, 0
            seg_len = struct.unpack(">H", seg_len_bytes)[0]
            if seg_len < 2:
                return 0, 0
            f.seek(seg_len - 2, 1)


def load_wider_curriculum_and_tiles(gt_path, img_dir, tile_size=512, max_tiles=3000):
    full_entries = []
    tile_candidates = []  # (n_small_faces, full_path, x0, y0, boxes_in_tile)

    n_t1 = 0
    n_t2 = 0
    n_ign = 0

    with open(gt_path) as f:
        while True:
            name = f.readline()
            if not name:
                break
            name = name.strip()
            if not name:
                continue
            nb = int(f.readline().strip())
            raw_boxes = []
            if nb == 0:
                f.readline()
            else:
                for _ in range(nb):
                    vals = list(map(int, f.readline().split()))
                    x, y, w, h, blur, expr, illum, inv, occ, pose = vals[:10]
                    if w <= 0 or h <= 0:
                        continue
                    r = int(round(y + 0.47 * h))
                    c = int(round(x + 0.50 * w))
                    s = int(round(0.5 * (1.01 * h + 1.14 * math.sqrt(w * h))))
                    if s < 8:
                        continue
                    if inv == 0 and pose == 0 and blur == 0 and occ == 0 and illum == 0 and s >= 28:
                        tier = 1
                    elif inv == 0 and pose == 0 and blur <= 1 and occ <= 1 and s >= 22:
                        tier = 2
                    else:
                        tier = 0
                    raw_boxes.append((r, c, s, tier))

            full_path = os.path.join(img_dir, name)
            boxes_full = []
            small_targets = []
            for r, c, s, tier in raw_boxes:
                if tier == 1:
                    boxes_full.append((r, c, s))
                    n_t1 += 1
                elif tier == 2:
                    boxes_full.append((r, c, 10000 + s))
                    n_t2 += 1
                else:
                    boxes_full.append((r, c, -s))
                    n_ign += 1
                if tier in (1, 2) and 22 <= s <= 48:
                    small_targets.append((r, c, s, tier))

            full_entries.append((full_path, boxes_full))

            if small_targets:
                W, H = jpeg_size(full_path)
                if max(W, H) > 640 and W >= tile_size and H >= tile_size:
                    covered = set()
                    t_idx = 0
                    for ti in range(len(small_targets)):
                        if ti in covered or t_idx >= 2:
                            continue
                        tr, tc, _, _ = small_targets[ti]
                        x0 = max(0, min(W - tile_size, tc - tile_size // 2))
                        y0 = max(0, min(H - tile_size, tr - tile_size // 2))
                        x1 = x0 + tile_size
                        y1 = y0 + tile_size

                        inside_small = 0
                        for tj, (sr, sc, ss, _) in enumerate(small_targets):
                            rad = ss // 2 + 2
                            if (x0 + rad) <= sc <= (x1 - rad) and (y0 + rad) <= sr <= (y1 - rad):
                                inside_small += 1
                                covered.add(tj)
                        if inside_small == 0:
                            continue

                        tile_boxes = []
                        for r, c, s, tier in raw_boxes:
                            rad = s // 2 + 2
                            if (c + s // 2) < x0 or (c - s // 2) > x1 or (r + s // 2) < y0 or (r - s // 2) > y1:
                                continue
                            nr = r - y0
                            nc = c - x0
                            if nr < 0 or nr >= tile_size or nc < 0 or nc >= tile_size:
                                continue
                            fully_in = (rad <= nc <= tile_size - rad) and (rad <= nr <= tile_size - rad)
                            if fully_in and tier == 1:
                                tile_boxes.append((nr, nc, s))
                            elif fully_in and tier == 2:
                                tile_boxes.append((nr, nc, 10000 + s))
                            else:
                                tile_boxes.append((nr, nc, -s))

                        crop_spec = f"CROP:{x0},{y0},{tile_size},{tile_size}:{full_path}"
                        tile_candidates.append((inside_small, crop_spec, tile_boxes))
                        t_idx += 1

    tile_candidates.sort(key=lambda x: (-x[0], x[1]))
    selected = tile_candidates[:max_tiles]

    tile_entries = []
    n_tile_t1 = 0
    n_tile_t2 = 0
    n_tile_ign = 0
    for _, crop_spec, tile_boxes in selected:
        tile_entries.append((crop_spec, tile_boxes))
        for _, _, s in tile_boxes:
            if s < 0:
                n_tile_ign += 1
            elif s >= 10000:
                n_tile_t2 += 1
            else:
                n_tile_t1 += 1

    print(f"WIDER full:  {len(full_entries)} imgs | T1={n_t1}, T2={n_t2}, ign={n_ign}")
    print(f"WIDER tiles: {len(tile_entries)} crops (from {len(tile_candidates)} candidates, {tile_size}x{tile_size}) | "
          f"T1={n_tile_t1}, T2={n_tile_t2}, ign={n_tile_ign}")
    return full_entries, tile_entries


if __name__ == "__main__":
    out_dir = sys.argv[1] if len(sys.argv) > 1 else "exp/data"
    max_tiles = int(sys.argv[2]) if len(sys.argv) > 2 else 3000

    cal_entries, cal_pos = load_caltech_entries(
        "bench/splits/caltech_train_5592.txt",
        "datasets/caltechfaces/WebFaces_GroundThruth.txt",
        "datasets/caltechfaces",
    )
    wider_full, wider_tiles = load_wider_curriculum_and_tiles(
        "datasets/wider_face/wider_face_split/wider_face_train_bbx_gt.txt",
        "datasets/wider_face/WIDER_train/images",
        tile_size=512,
        max_tiles=max_tiles,
    )
    bg_entries = load_bg_entries("datasets/coco_bg_noperson")

    out_manifest = os.path.join(out_dir, "exp15_curr_tiles_bg.manifest")
    all_entries = cal_entries + wider_full + wider_tiles + bg_entries
    write_manifest(out_manifest, all_entries)
    print(f"Caltech:     {len(cal_entries)} imgs | T1={cal_pos}")
    print(f"COCO BG:     {len(bg_entries)} imgs")
    print(f"TOTAL -> {out_manifest}: {len(all_entries)} images")

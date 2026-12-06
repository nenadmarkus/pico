#!/usr/bin/env python3
"""Export exact scaled 4-D tight face boxes aligned with manifest_gray640.pack.

Binary output format (tight_boxes_640.bin):
  Header: int32 nboxes
  Per box (24 bytes, struct '<iffffBBBB'):
    int32 img_idx    (0..20778 matching manifest_gray640.pack)
    float r, c, h, w (center row, center col, tight box height & width in packed 640px coords)
    uint8 is_tight   (1 = exact WIDER tight box, 0 = Caltech square box)
    uint8 blur       (WIDER blur 0..2, or 0 for Caltech)
    uint8 occlusion  (WIDER occlusion 0..2, or 0 for Caltech)
    uint8 pose       (WIDER pose 0..1, or 0 for Caltech)
"""
import argparse
import os
import struct


def jpeg_size(path):
    """Read (height, width) from a JPEG SOF header without external libraries."""
    with open(path, "rb") as f:
        data = f.read(65536)
    i = 2
    n = len(data)
    while i + 9 < n:
        if data[i] != 0xFF:
            i += 1
            continue
        while i < n and data[i] == 0xFF:
            i += 1
        if i >= n:
            break
        marker = data[i]
        i += 1
        if marker in (0xD8, 0xD9, 0x01) or (0xD0 <= marker <= 0xD7):
            continue
        if i + 2 > n:
            break
        seg_len = (data[i] << 8) | data[i + 1]
        if marker in (0xC0, 0xC1, 0xC2, 0xC3, 0xC5, 0xC6, 0xC7, 0xC9, 0xCA, 0xCB, 0xCD, 0xCE, 0xCF):
            if i + 7 <= n:
                h = (data[i + 3] << 8) | data[i + 4]
                w = (data[i + 5] << 8) | data[i + 6]
                return h, w
        i += seg_len
    # Fallback: read whole file if EXIF header exceeded 64KB
    with open(path, "rb") as f:
        data = f.read()
    i = 2
    n = len(data)
    while i + 9 < n:
        if data[i] != 0xFF:
            i += 1
            continue
        while i < n and data[i] == 0xFF:
            i += 1
        if i >= n:
            break
        marker = data[i]
        i += 1
        if marker in (0xD8, 0xD9, 0x01) or (0xD0 <= marker <= 0xD7):
            continue
        if i + 2 > n:
            break
        seg_len = (data[i] << 8) | data[i + 1]
        if marker in (0xC0, 0xC1, 0xC2, 0xC3):
            h = (data[i + 3] << 8) | data[i + 4]
            w = (data[i + 5] << 8) | data[i + 6]
            return h, w
        i += seg_len
    raise ValueError(f"Could not parse JPEG size for {path}")


def load_wider_gt(gt_path):
    gt = {}
    with open(gt_path, "r") as f:
        lines = [l.strip() for l in f]
    i = 0
    n = len(lines)
    while i < n:
        rel = lines[i]
        i += 1
        if not rel:
            continue
        cnt = int(lines[i])
        i += 1
        boxes = []
        if cnt == 0:
            i += 1
        else:
            for _ in range(cnt):
                parts = list(map(int, lines[i].split()))
                i += 1
                x1, y1, bw, bh, blur, expr, illum, invalid, occ, pose = parts[:10]
                if invalid == 0 and bw > 0 and bh > 0:
                    boxes.append((x1, y1, bw, bh, blur, occ, pose))
        gt[rel] = boxes
    return gt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pack", default="exp/data/manifest_gray640.pack")
    ap.add_argument("--manifest", default="exp/data/caltech_plus_wider_clean_bg.manifest")
    ap.add_argument("--wider-gt", default="datasets/wider_face/wider_face_split/wider_face_train_bbx_gt.txt")
    ap.add_argument("--out", default="exp/data/tight_boxes_640.bin")
    args = ap.parse_args()

    with open(args.pack, "rb") as f:
        magic, ver, nimgs, nobjs = struct.unpack("<IIii", f.read(16))
        assert magic == 0x5049434B and ver == 1
        metas = [struct.unpack("<QIiiiii", f.read(32)) for _ in range(nimgs)]
        objs = [struct.unpack("<iiii", f.read(16)) for _ in range(nobjs)]

    with open(args.manifest, "r") as f:
        mlines = [l.strip() for l in f if l.strip()]
    assert len(mlines) == nimgs

    wider_gt = load_wider_gt(args.wider_gt)
    records = []
    n_wider_imgs = 0
    n_wider_boxes = 0
    n_caltech_boxes = 0

    for idx, line in enumerate(mlines):
        path = line.split()[0]
        _, _, hp, wp, os0, os1, is_coco = metas[idx]
        if is_coco:
            continue
        marker = "WIDER_train/images/"
        if marker in path:
            rel = path.split(marker, 1)[1]
            if rel not in wider_gt:
                raise KeyError(f"Missing WIDER GT for {rel}")
            ho, wo = jpeg_size(path)
            sy = float(hp) / float(ho)
            sx = float(wp) / float(wo)
            n_wider_imgs += 1
            for (x1, y1, bw, bh, blur, occ, pose) in wider_gt[rel]:
                r = (y1 + 0.5 * bh) * sy
                c = (x1 + 0.5 * bw) * sx
                h = bh * sy
                w = bw * sx
                if h >= 4.0 and w >= 4.0:
                    records.append((idx, r, c, h, w, 1, blur, occ, pose))
                    n_wider_boxes += 1
        else:
            # Caltech: keep exact packed square boxes with is_tight=0
            for oi in range(os0, os1):
                r, c, s, iind = objs[oi]
                assert iind == idx
                records.append((idx, float(r), float(c), float(s), float(s), 0, 0, 0, 0))
                n_caltech_boxes += 1

    with open(args.out, "wb") as f:
        f.write(struct.pack("<i", len(records)))
        for rec in records:
            f.write(struct.pack("<iffffBBBB", *rec))

    print(f"Exported {len(records)} boxes ({n_wider_boxes} WIDER tight across {n_wider_imgs} imgs + {n_caltech_boxes} Caltech) -> {args.out}")
    # Quick sanity check on first WIDER image
    for rec in records:
        if rec[5] == 1:
            idx = rec[0]
            os0 = metas[idx][4]
            print(f"  Sanity idx={idx}: tight=(r={rec[1]:.1f}, c={rec[2]:.1f}, h={rec[3]:.1f}, w={rec[4]:.1f}) vs pack.objs[0]={objs[os0]}")
            break


if __name__ == "__main__":
    main()

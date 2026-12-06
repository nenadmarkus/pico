#!/usr/bin/env python3
"""Generate Phase 3 training manifests (WIDER_train and Caltech_train_5592 + WIDER_train).

Uses measured WIDER->pico square alignment (from 463 matched WIDER train faces):
  r = y + 0.47 * h
  c = x + 0.50 * w
  s = 0.5 * (1.01 * h + 1.14 * sqrt(w * h))

Clean faces (invalid==0, blur<=1, occlusion<=1, s>=24) get positive s (>0).
All other valid/blurred/occluded/tiny faces get negative -s (<0) so picolrn_fast.c
excludes them from hard-negative mining without training them as positives.
"""
import math
import os
import sys

def load_caltech_entries(split_path, gt_path, img_dir):
    gt_map = {}
    with open(gt_path) as f:
        for line in f:
            parts = line.split()
            if len(parts) != 9:
                continue
            name = parts[0]
            lx, ly, rx, ry = map(float, parts[1:5])
            ed = math.hypot(lx - rx, ly - ry)
            r = int(round(0.5 * (ly + ry) + 0.25 * ed))
            c = int(round(0.5 * (lx + rx)))
            s = int(round(3.0 * ed))
            if s >= 18:
                gt_map.setdefault(name, []).append((r, c, s))
    entries = []
    n_pos = 0
    with open(split_path) as f:
        for line in f:
            name = line.strip()
            if not name:
                continue
            boxes = gt_map.get(name, [])
            n_pos += len(boxes)
            entries.append((os.path.join(img_dir, name), boxes))
    return entries, n_pos

def load_wider_entries(gt_path, img_dir, ultra_clean=False):
    entries = []
    n_pos = 0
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
            boxes = []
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
                    if ultra_clean:
                        is_clean = (inv == 0 and pose == 0 and blur == 0 and occ == 0 and illum == 0 and s >= 28)
                    else:
                        is_clean = (inv == 0 and blur <= 1 and occ <= 1 and s >= 24)
                    if is_clean:
                        boxes.append((r, c, s))
                        n_pos += 1
                    else:
                        boxes.append((r, c, -s))
                        n_ign += 1
            entries.append((os.path.join(img_dir, name), boxes))
    return entries, n_pos, n_ign

def write_manifest(path, entries):
    with open(path, "w") as out:
        for img_path, boxes in entries:
            flat = " ".join(f"{r} {c} {s}" for (r, c, s) in boxes)
            if boxes:
                out.write(f"{img_path} {len(boxes)} {flat}\n")
            else:
                out.write(f"{img_path} 0\n")

def load_bg_entries(bg_dir):
    if not os.path.isdir(bg_dir):
        return []
    entries = []
    for fn in sorted(os.listdir(bg_dir)):
        low = fn.lower()
        if low.endswith(".jpg") or low.endswith(".jpeg"):
            entries.append((os.path.join(bg_dir, fn), []))
    return entries

if __name__ == "__main__":
    out_dir = sys.argv[1]
    bg_dir = sys.argv[2] if len(sys.argv) > 2 else "datasets/coco_bg_noperson"
    cal_entries, cal_pos = load_caltech_entries(
        "bench/splits/caltech_train_5592.txt",
        "datasets/caltechfaces/WebFaces_GroundThruth.txt",
        "datasets/caltechfaces",
    )
    wider_entries, wider_pos, wider_ign = load_wider_entries(
        "datasets/wider_face/wider_face_split/wider_face_train_bbx_gt.txt",
        "datasets/wider_face/WIDER_train/images",
    )
    wider_clean, wc_pos, wc_ign = load_wider_entries(
        "datasets/wider_face/wider_face_split/wider_face_train_bbx_gt.txt",
        "datasets/wider_face/WIDER_train/images",
        ultra_clean=True,
    )
    bg_entries = load_bg_entries(bg_dir)
    write_manifest(os.path.join(out_dir, "wider_train.manifest"), wider_entries)
    write_manifest(os.path.join(out_dir, "caltech_plus_wider.manifest"), cal_entries + wider_entries)
    write_manifest(os.path.join(out_dir, "caltech_plus_wider_clean.manifest"), cal_entries + wider_clean)
    if bg_entries:
        write_manifest(
            os.path.join(out_dir, "caltech_plus_wider_clean_bg.manifest"),
            cal_entries + wider_clean + bg_entries,
        )
    print(f"Caltech train_5592: {len(cal_entries)} imgs, {cal_pos} pos")
    print(f"WIDER train (all):  {len(wider_entries)} imgs, {wider_pos} pos, {wider_ign} ignore")
    print(f"WIDER ultra-clean:  {len(wider_clean)} imgs, {wc_pos} pos, {wc_ign} ignore")
    print(f"Zero-person BG:     {len(bg_entries)} imgs (from {bg_dir})")
    print(f"Combined clean:     {len(cal_entries)+len(wider_clean)} imgs, {cal_pos+wc_pos} pos, {wc_ign} ignore")
    if bg_entries:
        print(f"Combined clean+BG:  {len(cal_entries)+len(wider_clean)+len(bg_entries)} imgs, {cal_pos+wc_pos} pos, {wc_ign} ignore")

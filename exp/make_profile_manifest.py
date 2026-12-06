#!/usr/bin/env python3
"""Generate canonical left-facing profile manifests from WIDER_train + RetinaFace 5-point landmarks.

Strict anti-leakage protocol:
  - Uses ONLY WIDER_train (90% train split: idx % 10 != 0) + Caltech train_5592 (negative mining only).
  - Holds out 10% of WIDER_train (idx % 10 == 0) as an internal validation split for score calibration.
  - 100% blind to FDDB and Caltech test_1000.

Canonical orientation:
  - yaw_box = (nose_x - (x + 0.5*w)) / w
  - yaw_eye = (nose_x - 0.5*(eye_l_x + eye_r_x)) / w
  - Left-facing profile:  yaw_box <= -thr (kept in original image with +s)
  - Right-facing profile: yaw_box >= +thr (emitted in a FLIP:<img_path> entry with +s,
    so picolrn_fast.c flips pixels and c -> (w-1)-c, making ALL positives canonical left-facing!)
  - All frontal, opposite-direction, blurry, occluded, tiny, or unlabeled faces are marked -s (ignore)
    so hard-negative mining targets genuine background clutter rather than fighting frontal faces.
"""
import math
import os
import sys

def load_wider_gt(path):
    wf = {}
    with open(path) as f:
        lines = [l.strip() for l in f]
    i = 0
    while i < len(lines):
        img = lines[i]; i += 1
        n = int(lines[i]); i += 1
        boxes = []
        if n == 0:
            i += 1
        else:
            for _ in range(n):
                boxes.append(list(map(int, lines[i].split())))
                i += 1
        wf[img] = boxes
    return wf

def load_retinaface_lm(path):
    rf = []
    cur = None
    boxes = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith("# "):
                if cur is not None:
                    rf.append((cur, boxes))
                cur = line[2:]
                boxes = []
            else:
                boxes.append(list(map(float, line.split())))
    if cur is not None:
        rf.append((cur, boxes))
    return rf

def load_caltech_bg_entries(split_path, gt_path, img_dir):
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
            if s >= 12:
                gt_map.setdefault(name, []).append((r, c, -s))  # ignore all Caltech frontal faces
    entries = []
    with open(split_path) as f:
        for line in f:
            name = line.strip()
            if not name:
                continue
            entries.append((os.path.join(img_dir, name), gt_map.get(name, [])))
    return entries

def build_manifest(wf, rf, img_dir, cal_bg, yaw_thr, out_train, out_val=None):
    train_entries = []
    val_lines = []
    n_left = 0
    n_right = 0
    n_ign = 0
    n_flip_imgs = 0

    for idx, (img, rboxes) in enumerate(rf):
        wboxes = wf.get(img)
        if wboxes is None or len(wboxes) != len(rboxes):
            continue
        full_path = os.path.join(img_dir, img)
        is_val = (idx % 10 == 0)

        boxes_orig = []
        boxes_flip = []
        has_right = False
        val_faces = []

        for wb, rb in zip(wboxes, rboxes):
            x, y, w, h, blur, expr, illum, inv, occ, pose = wb[:10]
            if w <= 0 or h <= 0:
                continue
            r = int(round(y + 0.47 * h))
            c = int(round(x + 0.50 * w))
            s = int(round(0.5 * (1.01 * h + 1.14 * math.sqrt(w * h))))
            if s < 8:
                continue

            has_lm = (rb[4] >= 0.0)
            direction = 0  # -1 = left-facing, +1 = right-facing, 0 = ignore/frontal
            ayb = -1.0
            if has_lm and inv == 0 and blur <= 1 and occ <= 1 and s >= 24:
                ex0, ey0, ev0, ex1, ey1, ev1, nx, ny = rb[4:12]
                eyemid = 0.5 * (ex0 + ex1)
                yaw_box = (nx - (x + 0.5 * w)) / float(w)
                yaw_eye = (nx - eyemid) / float(w)
                roll = abs(math.atan2(ey1 - ey0, max(1.0, abs(ex1 - ex0)))) * 180.0 / math.pi
                if roll <= 30.0:
                    ayb = abs(yaw_box)
                    if is_val and w >= 24 and h >= 24:
                        val_faces.append((r, c, s, yaw_box, yaw_eye))
                    if yaw_box <= -yaw_thr and yaw_eye <= 0.02:
                        direction = -1
                    elif yaw_box >= yaw_thr and yaw_eye >= -0.02:
                        direction = +1

            if not is_val:
                if direction == -1:
                    boxes_orig.append((r, c, s))
                    boxes_flip.append((r, c, -s))
                    n_left += 1
                elif direction == +1:
                    boxes_orig.append((r, c, -s))
                    boxes_flip.append((r, c, s))
                    has_right = True
                    n_right += 1
                else:
                    boxes_orig.append((r, c, -s))
                    boxes_flip.append((r, c, -s))
                    n_ign += 1

        if is_val:
            if out_val is not None:
                flat = " ".join(f"{r} {c} {s} {yb:.3f} {ye:.3f}" for (r, c, s, yb, ye) in val_faces)
                val_lines.append(f"{full_path} {len(val_faces)} {flat}\n" if val_faces else f"{full_path} 0\n")
        else:
            train_entries.append((full_path, boxes_orig))
            if has_right:
                train_entries.append(("FLIP:" + full_path, boxes_flip))
                n_flip_imgs += 1

    # Add Caltech train_5592 as negative-mining background images (all faces ignored)
    all_entries = train_entries + cal_bg
    with open(out_train, "w") as out:
        for ipath, boxes in all_entries:
            if boxes:
                flat = " ".join(f"{r} {c} {s}" for (r, c, s) in boxes)
                out.write(f"{ipath} {len(boxes)} {flat}\n")
            else:
                out.write(f"{ipath} 0\n")

    if out_val is not None:
        with open(out_val, "w") as out:
            out.writelines(val_lines)

    print(f"yaw_thr={yaw_thr:.2f} -> {out_train}: {len(all_entries)} imgs "
          f"(orig+bg={len(all_entries)-n_flip_imgs}, flip={n_flip_imgs}), "
          f"pos={n_left+n_right} (L={n_left}, R_flipped={n_right}), ign={n_ign}")
    if out_val is not None:
        print(f"  internal val -> {out_val}: {len(val_lines)} imgs")

if __name__ == "__main__":
    out_dir = sys.argv[1]
    os.makedirs(out_dir, exist_ok=True)
    wf = load_wider_gt("/work/datasets/wider_face/wider_face_split/wider_face_train_bbx_gt.txt")
    rf = load_retinaface_lm("/work/datasets/wider_face/retinaface_train_label.txt")
    cal_bg = load_caltech_bg_entries(
        "/work/bench/splits/caltech_train_5592.txt",
        "/work/datasets/caltechfaces/WebFaces_GroundThruth.txt",
        "/work/datasets/caltechfaces",
    )
    img_dir = "/work/datasets/wider_face/WIDER_train/images"
    build_manifest(wf, rf, img_dir, cal_bg, 0.28,
                   os.path.join(out_dir, "profile_left_y28.manifest"),
                   os.path.join(out_dir, "wider_val10.txt"))
    build_manifest(wf, rf, img_dir, cal_bg, 0.22,
                   os.path.join(out_dir, "profile_left_y22.manifest"))

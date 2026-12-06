#!/usr/bin/env python3
"""Exp 4.1 v2 — Train a dedicated Stage-2 ConvNet verifier + 4-D tight box regressor
directly on mined Stage-1 pico proposals with partial-overlap negatives & 2-round OHEM.

Runs on GPU (2x RTX 3060) reusing cached manifest_gray640.pack.
Outputs checkpoint predicting 5 floats per 48x48 (1.25x span) grayscale crop:
  [cls_logit, dr/s, dc/s, dlog_h, dlog_w]
where tight predicted face box is:
  r_hat = r + dr * s,  c_hat = c + dc * s,  h_hat = s * exp(dlog_h),  w_hat = s * exp(dlog_w).
"""
import argparse
import ctypes
import gzip
import io
import math
import os
import struct
import time

import numpy as np
from PIL import Image
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.utils.data import Dataset, DataLoader

from teacher_model import PackReader, crop_gray_patch, SEBlock, ResBlock


class Stage2ResNet48(nn.Module):
    """Grayscale 48x48 SE-ResNet with binary face logit + 4-D tight box head [dr, dc, dlog_h, dlog_w]."""

    def __init__(self, width=64):
        super().__init__()
        w = width
        self.stem = nn.Sequential(
            nn.Conv2d(1, w, 3, stride=1, padding=1, bias=False),
            nn.BatchNorm2d(w),
            nn.SiLU(inplace=True),
        )
        self.stage1 = nn.Sequential(ResBlock(w, w, stride=1), ResBlock(w, w, stride=1))             # 48x48
        self.stage2 = nn.Sequential(ResBlock(w, w * 2, stride=2), ResBlock(w * 2, w * 2, stride=1)) # 24x24
        self.stage3 = nn.Sequential(ResBlock(w * 2, w * 4, stride=2), ResBlock(w * 4, w * 4, stride=1)) # 12x12
        self.stage4 = nn.Sequential(ResBlock(w * 4, w * 6, stride=2), ResBlock(w * 6, w * 6, stride=1)) # 6x6
        self.head_conv = nn.Sequential(
            nn.Conv2d(w * 6, w * 4, 3, stride=2, padding=1, bias=False), # 3x3
            nn.BatchNorm2d(w * 4),
            nn.SiLU(inplace=True),
        )
        # Preserve spatial 3x3 grid for accurate localization (r, c, h, w)!
        self.fc_cls = nn.Sequential(
            nn.AdaptiveAvgPool2d(1),
            nn.Flatten(),
            nn.Dropout(0.15),
            nn.Linear(w * 4, 1),
        )
        self.fc_box = nn.Sequential(
            nn.Flatten(),
            nn.Linear(w * 4 * 9, 128),
            nn.SiLU(inplace=True),
            nn.Linear(128, 4),
        )

    def forward(self, x):
        h = self.stem(x)
        h = self.stage1(h)
        h = self.stage2(h)
        h = self.stage3(h)
        h = self.stage4(h)
        h = self.head_conv(h)
        logit = self.fc_cls(h).squeeze(-1)
        box4 = self.fc_box(h)
        return logit, box4


def load_tight_boxes(path, nimgs):
    """Load tight_boxes_640.bin -> per-image arrays of (r, c, h, w, is_tight, blur, occ, pose)."""
    with open(path, "rb") as f:
        n = struct.unpack("<i", f.read(4))[0]
        raw = f.read(n * 24)
    per_img = [[] for _ in range(nimgs)]
    for rec in struct.iter_unpack("<iffffBBBB", raw):
        idx = rec[0]
        if 0 <= idx < nimgs:
            per_img[idx].append(rec[1:])  # (r, c, h, w, is_tight, blur, occ, pose)
    arrs = []
    for lst in per_img:
        if lst:
            arrs.append(np.array(lst, dtype=np.float32))
        else:
            arrs.append(np.zeros((0, 8), dtype=np.float32))
    return arrs


def mine_stage1_props(pack, lib_path, cas_path, max_trees=0, thr_shift=0.0, thr_start=18,
                      minsize=18.0, scalefactor=1.10, top_k=80):
    """Call libmine.so via ctypes to run Stage-1 pico cascade across all pack images."""
    lib = ctypes.CDLL(lib_path)

    class MinedProp(ctypes.Structure):
        _fields_ = [("img_idx", ctypes.c_int32), ("r", ctypes.c_float),
                    ("c", ctypes.c_float), ("s", ctypes.c_float), ("q", ctypes.c_float)]

    lib.mine_proposals_batch.argtypes = [
        ctypes.c_char_p, ctypes.c_int32,
        ctypes.c_int32, ctypes.c_float, ctypes.c_int32,
        ctypes.c_float, ctypes.c_float, ctypes.c_float,
        ctypes.c_int32, ctypes.c_int32,
        ctypes.POINTER(ctypes.c_void_p),
        ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(MinedProp), ctypes.c_int32,
    ]
    lib.mine_proposals_batch.restype = ctypes.c_int32

    cas_bytes = open(cas_path, "rb").read()
    nimgs = pack.nimgs
    img_ptrs = (ctypes.c_void_p * nimgs)()
    hs = (ctypes.c_int32 * nimgs)()
    ws = (ctypes.c_int32 * nimgs)()
    # Keep contiguous refs alive during call
    contig = []
    for i, im in enumerate(pack.imgs):
        im_c = np.ascontiguousarray(im, dtype=np.uint8)
        contig.append(im_c)
        img_ptrs[i] = im_c.ctypes.data
        hs[i], ws[i] = im_c.shape

    max_total = nimgs * top_k
    out_buf = (MinedProp * max_total)()
    t0 = time.time()
    n = lib.mine_proposals_batch(
        cas_bytes, len(cas_bytes),
        max_trees, thr_shift, thr_start,
        minsize, scalefactor, 0.10,
        top_k, nimgs, img_ptrs, hs, ws, out_buf, max_total,
    )
    print(f"Mined {n} Stage-1 proposals ({n/nimgs:.1f}/img) from {cas_path} (nt={max_trees}, thr={thr_shift}) in {time.time()-t0:.2f}s")
    arr = np.ctypeslib.as_array(out_buf, shape=(max_total,))[:n]
    res = np.empty((n, 5), dtype=np.float32)
    res[:, 0] = arr["img_idx"]
    res[:, 1] = arr["r"]
    res[:, 2] = arr["c"]
    res[:, 3] = arr["s"]
    res[:, 4] = arr["q"]
    return res


def box_iou_matrix(props_rcs, gt_rchw):
    """Compute IoU between square proposals (N, 3: r,c,s) and GT boxes (M, 4: r,c,h,w).
    Returns max IoU against BOTH tight rect AND equivalent pico square s_gt=max(h,w)*0.95."""
    N = len(props_rcs)
    M = len(gt_rchw)
    if N == 0 or M == 0:
        return np.zeros((N, 0), dtype=np.float32)
    pr, pc, ps = props_rcs[:, 0:1], props_rcs[:, 1:2], props_rcs[:, 2:3]
    px1, py1, px2, py2 = pc - 0.5 * ps, pr - 0.5 * ps, pc + 0.5 * ps, pr + 0.5 * ps
    pa = ps * ps

    # Use equivalent square matching pico's training geometry (side = sqrt(h*w) * 1.15, clamped to max(h,w))
    gr = gt_rchw[None, :, 0]
    gc = gt_rchw[None, :, 1]
    gh = gt_rchw[None, :, 2]
    gw = gt_rchw[None, :, 3]
    gs = np.maximum(np.sqrt(gh * gw) * 1.12, np.maximum(gh, gw) * 0.92)

    # Tight rect IoU
    gx1, gy1, gx2, gy2 = gc - 0.5 * gw, gr - 0.5 * gh, gc + 0.5 * gw, gr + 0.5 * gh
    ix1, iy1 = np.maximum(px1, gx1), np.maximum(py1, gy1)
    ix2, iy2 = np.minimum(px2, gx2), np.minimum(py2, gy2)
    inter = np.maximum(0.0, ix2 - ix1) * np.maximum(0.0, iy2 - iy1)
    iou_tight = inter / np.maximum(pa + gh * gw - inter, 1e-6)

    # Square IoU
    sx1, sy1, sx2, sy2 = gc - 0.5 * gs, gr - 0.5 * gs, gc + 0.5 * gs, gr + 0.5 * gs
    ix1, iy1 = np.maximum(px1, sx1), np.maximum(py1, sy1)
    ix2, iy2 = np.minimum(px2, sx2), np.minimum(py2, sy2)
    inter_s = np.maximum(0.0, ix2 - ix1) * np.maximum(0.0, iy2 - iy1)
    iou_sq = inter_s / np.maximum(pa + gs * gs - inter_s, 1e-6)

    return np.maximum(iou_tight, iou_sq)


def partition_mined_proposals(props, gt_per_img, train_mask):
    """Split mined Stage-1 proposals into train/val positives, partial-overlap negs, and bg negs."""
    # Group proposal indices by image
    nimgs = len(gt_per_img)
    order = np.argsort(props[:, 0], kind="stable")
    props_s = props[order]
    img_ids = props_s[:, 0].astype(np.int32)
    starts = np.searchsorted(img_ids, np.arange(nimgs), side="left")
    ends = np.searchsorted(img_ids, np.arange(nimgs), side="right")

    tr_pos, tr_part, tr_bg = [], [], []
    va_pos, va_neg = [], []

    for i in range(nimgs):
        s0, s1 = starts[i], ends[i]
        if s0 == s1:
            continue
        p = props_s[s0:s1]  # (K, 5)
        gt = gt_per_img[i]  # (M, 8)
        is_tr = bool(train_mask[i])
        if len(gt) == 0:
            # Pure background image
            rec = p[:, :4]  # (idx, r, c, s)
            if is_tr:
                tr_bg.append(rec)
            else:
                va_neg.append(rec)
            continue

        ious = box_iou_matrix(p[:, 1:4], gt[:, :4])  # (K, M)
        best_g = np.argmax(ious, axis=1)
        best_iou = ious[np.arange(len(p)), best_g]

        if is_tr:
            # Positives: IoU >= 0.45 (for box reg) & IoU >= 0.50 (for cls=1)
            m_pos = best_iou >= 0.48
            if np.any(m_pos):
                g_sel = gt[best_g[m_pos]]  # (Kp, 8): r,c,h,w,is_tight,...
                p_sel = p[m_pos]           # (Kp, 5): idx,r,c,s,q
                # Store (idx, r, c, s, gr, gc, gh, gw, is_tight, best_iou)
                rec = np.column_stack([
                    p_sel[:, 0:4], g_sel[:, 0:5], best_iou[m_pos]
                ]).astype(np.float32)
                tr_pos.append(rec)
            m_part = (best_iou >= 0.12) & (best_iou < 0.36)
            if np.any(m_part):
                tr_part.append(p[m_part, :4].astype(np.float32))
            m_bg = best_iou < 0.12
            if np.any(m_bg):
                tr_bg.append(p[m_bg, :4].astype(np.float32))
        else:
            m_pos = best_iou >= 0.50
            if np.any(m_pos):
                g_sel = gt[best_g[m_pos]]
                va_pos.append(np.column_stack([p[m_pos, :4], g_sel[:, :5]]).astype(np.float32))
            m_neg = best_iou < 0.35
            if np.any(m_neg):
                va_neg.append(p[m_neg, :4].astype(np.float32))

    cat = lambda lst, cols: np.concatenate(lst, axis=0) if lst else np.zeros((0, cols), dtype=np.float32)
    return (
        cat(tr_pos, 10), cat(tr_part, 4), cat(tr_bg, 4),
        cat(va_pos, 9), cat(va_neg, 4)
    )


def giou_loss_4d(pred_box, target_box):
    """pred_box / target_box in relative [dr, dc, dlog_h, dlog_w] space -> box coords around unit square."""
    # Predicted & target boxes in normalized proposal-size units (proposal center=(0,0), side=1)
    pr, pc = pred_box[:, 0], pred_box[:, 1]
    ph = torch.exp(pred_box[:, 2].clamp(-1.5, 1.5))
    pw = torch.exp(pred_box[:, 3].clamp(-1.5, 1.5))
    gr, gc = target_box[:, 0], target_box[:, 1]
    gh = torch.exp(target_box[:, 2].clamp(-1.5, 1.5))
    gw = torch.exp(target_box[:, 3].clamp(-1.5, 1.5))

    px1, py1, px2, py2 = pc - 0.5 * pw, pr - 0.5 * ph, pc + 0.5 * pw, pr + 0.5 * ph
    gx1, gy1, gx2, gy2 = gc - 0.5 * gw, gr - 0.5 * gh, gc + 0.5 * gw, gr + 0.5 * gh

    ix1, iy1 = torch.maximum(px1, gx1), torch.maximum(py1, gy1)
    ix2, iy2 = torch.minimum(px2, gx2), torch.minimum(py2, gy2)
    inter = (ix2 - ix1).clamp(min=0.0) * (iy2 - iy1).clamp(min=0.0)
    union = (pw * ph + gw * gh - inter).clamp(min=1e-6)
    iou = inter / union

    cx1, cy1 = torch.minimum(px1, gx1), torch.minimum(py1, gy1)
    cx2, cy2 = torch.maximum(px2, gx2), torch.maximum(py2, gy2)
    c_area = ((cx2 - cx1).clamp(min=1e-6) * (cy2 - cy1).clamp(min=1e-6))
    giou = iou - (c_area - union) / c_area
    return 1.0 - giou


class Stage2Dataset(Dataset):
    def __init__(self, pack, gt_pos_all, mined_pos, part_negs, bg_negs, hard_negs,
                 epoch_samples=260000, seed=42):
        self.pack = pack
        self.gt_pos = gt_pos_all    # (N, 6): idx, gr, gc, gh, gw, is_tight
        self.mined_pos = mined_pos  # (M, 10): idx, r, c, s, gr, gc, gh, gw, is_tight, iou
        self.part_negs = part_negs  # (P, 4): idx, r, c, s
        self.bg_negs = bg_negs      # (B, 4): idx, r, c, s
        self.hard_negs = hard_negs  # (H, 4): idx, r, c, s (updated after Round 1!)
        self.epoch_samples = epoch_samples
        self.seed = seed
        self.epoch = 0

    def __len__(self):
        return self.epoch_samples

    def _augment_patch(self, patch, rng):
        if rng.random() < 0.75:
            mean = float(patch.mean())
            alpha = float(rng.uniform(0.35, 1.45))
            beta = float(rng.uniform(-26.0, 26.0))
            patch = np.clip(mean + alpha * (patch - mean) + beta, 0.0, 255.0)
        if rng.random() < 0.25:
            patch = np.clip(patch + rng.normal(0.0, 4.0, patch.shape).astype(np.float32), 0.0, 255.0)
        return (patch * (1.0 / 127.5) - 1.0).astype(np.float32)[None, :, :]

    def __getitem__(self, item):
        rng = np.random.default_rng(self.seed + self.epoch * 1000003 + item)
        u = rng.random()
        has_hard = len(self.hard_negs) > 0

        # Sampling mix:
        #   36% positives (half real mined Stage-1 proposals + half wide-jittered GT)
        #   22% partial-overlap negatives (half real mined partial + half synthetic shifted/nested GT!)
        #   42% background negatives (in Round 2: 28% super-hard OHEM + 14% general Stage-1 bg)
        if u < 0.36:
            if len(self.mined_pos) > 0 and rng.random() < 0.55:
                m = self.mined_pos[rng.integers(0, len(self.mined_pos))]
                idx = int(m[0])
                r, c, s = float(m[1]), float(m[2]), float(m[3])
                gr, gc, gh, gw, is_tight = float(m[4]), float(m[5]), float(m[6]), float(m[7]), float(m[8])
                # Mild jitter around real proposal
                r += rng.uniform(-0.04, 0.04) * s
                c += rng.uniform(-0.04, 0.04) * s
                s = max(12.0, s * math.exp(rng.uniform(-0.05, 0.05)))
            else:
                g = self.gt_pos[rng.integers(0, len(self.gt_pos))]
                idx = int(g[0])
                gr, gc, gh, gw, is_tight = float(g[1]), float(g[2]), float(g[3]), float(g[4]), float(g[5])
                s_base = max(math.sqrt(gh * gw) * 1.12, max(gh, gw) * 0.92)
                r = gr + rng.uniform(-0.16, 0.16) * s_base
                c = gc + rng.uniform(-0.16, 0.16) * s_base
                s = max(12.0, s_base * math.exp(rng.uniform(-0.18, 0.18)))

            flip = bool(rng.random() < 0.5)
            patch = crop_gray_patch(self.pack.imgs[idx], r, c, s, out_sz=48, span=1.25, flip=flip)
            dr = (gr - r) / s
            dc = ((gc - c) / s) * (-1.0 if flip else 1.0)
            dh = math.log(max(gh, 4.0) / s)
            dw = math.log(max(gw, 4.0) / s)
            label = 1.0
            box_w = 1.0 if (is_tight > 0.5 and abs(dr) < 0.65 and abs(dc) < 0.65) else 0.0
            box_t = np.array([dr, dc, dh, dw], dtype=np.float32)
        elif u < 0.58:
            # Partial-overlap negative (crucial to kill double/nested boxes!)
            if len(self.part_negs) > 0 and rng.random() < 0.65:
                n = self.part_negs[rng.integers(0, len(self.part_negs))]
                idx, r, c, s = int(n[0]), float(n[1]), float(n[2]), float(n[3])
                r += rng.uniform(-0.04, 0.04) * s
                c += rng.uniform(-0.04, 0.04) * s
                s = max(12.0, s * math.exp(rng.uniform(-0.05, 0.05)))
            else:
                # Synthetic shifted or nested (too big / too small) crop around a real face
                g = self.gt_pos[rng.integers(0, len(self.gt_pos))]
                idx, gr, gc, gh, gw = int(g[0]), float(g[1]), float(g[2]), float(g[3]), float(g[4])
                s_base = max(math.sqrt(gh * gw) * 1.12, max(gh, gw) * 0.92)
                if rng.random() < 0.55:
                    # Shifted box (0.45..0.85 * s_base offset)
                    ang = rng.uniform(0.0, 2.0 * math.pi)
                    dist = rng.uniform(0.45, 0.85) * s_base
                    r = gr + math.sin(ang) * dist
                    c = gc + math.cos(ang) * dist
                    s = max(12.0, s_base * math.exp(rng.uniform(-0.20, 0.20)))
                else:
                    # Nested / scale-mismatched box (0.45..0.60x or 1.65..2.30x)
                    sc = rng.uniform(0.45, 0.60) if rng.random() < 0.45 else rng.uniform(1.65, 2.30)
                    r = gr + rng.uniform(-0.20, 0.20) * s_base
                    c = gc + rng.uniform(-0.20, 0.20) * s_base
                    s = max(12.0, s_base * sc)
            flip = bool(rng.random() < 0.5)
            patch = crop_gray_patch(self.pack.imgs[idx], r, c, s, out_sz=48, span=1.25, flip=flip)
            label = 0.0
            box_w = 0.0
            box_t = np.zeros(4, dtype=np.float32)
        else:
            # Stage-1 background or OHEM super-hard negative
            if has_hard and rng.random() < 0.65:
                n = self.hard_negs[rng.integers(0, len(self.hard_negs))]
            else:
                n = self.bg_negs[rng.integers(0, len(self.bg_negs))]
            idx, r, c, s = int(n[0]), float(n[1]), float(n[2]), float(n[3])
            r += rng.uniform(-0.04, 0.04) * s
            c += rng.uniform(-0.04, 0.04) * s
            s = max(12.0, s * math.exp(rng.uniform(-0.06, 0.06)))
            flip = bool(rng.random() < 0.5)
            patch = crop_gray_patch(self.pack.imgs[idx], r, c, s, out_sz=48, span=1.25, flip=flip)
            label = 0.0
            box_w = 0.0
            box_t = np.zeros(4, dtype=np.float32)

        x = self._augment_patch(patch, rng)
        return (
            torch.from_numpy(x),
            torch.tensor(label, dtype=torch.float32),
            torch.from_numpy(box_t),
            torch.tensor(box_w, dtype=torch.float32),
        )


class ArrayCropDataset(Dataset):
    def __init__(self, pack, boxes_4):
        self.pack = pack
        self.boxes = boxes_4

    def __len__(self):
        return len(self.boxes)

    def __getitem__(self, i):
        b = self.boxes[i]
        patch = crop_gray_patch(self.pack.imgs[int(b[0])], float(b[1]), float(b[2]), float(b[3]),
                                out_sz=48, span=1.25, flip=False)
        x = (patch * (1.0 / 127.5) - 1.0).astype(np.float32)[None, :, :]
        return torch.from_numpy(x)


@torch.no_grad()
def score_boxes_fast(model, pack, boxes_4, device, batch_size=2048, workers=8):
    ds = ArrayCropDataset(pack, boxes_4)
    dl = DataLoader(ds, batch_size=batch_size, shuffle=False, num_workers=workers, pin_memory=True)
    model.eval()
    lgs, bxs = [], []
    for x in dl:
        x = x.to(device, non_blocking=True)
        with torch.amp.autocast("cuda", dtype=torch.float16):
            lg, bx = model(x)
        lgs.append(lg.float().cpu().numpy())
        bxs.append(bx.float().cpu().numpy())
    return np.concatenate(lgs), np.concatenate(bxs)


def eval_val(model, pack, va_pos, va_neg, device):
    boxes = np.concatenate([va_pos[:, :4], va_neg[:, :4]], axis=0)
    labels = np.concatenate([np.ones(len(va_pos), dtype=np.float32),
                             np.zeros(len(va_neg), dtype=np.float32)])
    logits, bxs = score_boxes_fast(model, pack, boxes, device)
    order = np.argsort(-logits)
    y = labels[order]
    n_pos = max(1, int(y.sum()))
    n_neg = max(1, len(y) - n_pos)
    tp = np.cumsum(y)
    fp = np.cumsum(1.0 - y)
    tpr = tp / n_pos
    fpr = fp / n_neg
    auc = float(np.trapezoid(tpr, fpr))
    tpr_1 = float(tpr[np.searchsorted(fpr, 0.01, side="right") - 1]) if np.any(fpr <= 0.01) else 0.0
    tpr_01 = float(tpr[np.searchsorted(fpr, 0.001, side="right") - 1]) if np.any(fpr <= 0.001) else 0.0
    # Mean IoU of predicted 4-D tight box on WIDER val positives
    pos_bxs = bxs[:len(va_pos)]
    tight_m = va_pos[:, 8] > 0.5
    miou = 0.0
    if np.any(tight_m):
        vp = va_pos[tight_m]
        pb = pos_bxs[tight_m]
        pr = vp[:, 1] + pb[:, 0] * vp[:, 3]
        pc = vp[:, 2] + pb[:, 1] * vp[:, 3]
        ph = vp[:, 3] * np.exp(np.clip(pb[:, 2], -1.2, 1.2))
        pw = vp[:, 3] * np.exp(np.clip(pb[:, 3], -1.2, 1.2))
        gr, gc, gh, gw = vp[:, 4], vp[:, 5], vp[:, 6], vp[:, 7]
        ix1 = np.maximum(pc - 0.5 * pw, gc - 0.5 * gw)
        iy1 = np.maximum(pr - 0.5 * ph, gr - 0.5 * gh)
        ix2 = np.minimum(pc + 0.5 * pw, gc + 0.5 * gw)
        iy2 = np.minimum(pr + 0.5 * ph, gr + 0.5 * gh)
        inter = np.maximum(0.0, ix2 - ix1) * np.maximum(0.0, iy2 - iy1)
        miou = float(np.mean(inter / np.maximum(pw * ph + gw * gh - inter, 1e-6)))
    return auc, tpr_1, tpr_01, miou


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pack", default="manifest_gray640.pack")
    ap.add_argument("--tight-boxes", required=True)
    ap.add_argument("--libmine", default="./libmine.so")
    ap.add_argument("--cascade", required=True)
    ap.add_argument("--max-trees", type=int, default=0)
    ap.add_argument("--thr-shift", type=float, default=0.0)
    ap.add_argument("--thr-start", type=int, default=18)
    ap.add_argument("--cascade2", default="")
    ap.add_argument("--max-trees2", type=int, default=0)
    ap.add_argument("--thr-shift2", type=float, default=0.0)
    ap.add_argument("--thr-start2", type=int, default=16)
    ap.add_argument("--minsize", type=float, default=18.0)
    ap.add_argument("--top-k", type=int, default=80)
    ap.add_argument("--width", type=int, default=64)
    ap.add_argument("--epochs", type=int, default=26)
    ap.add_argument("--ohem-epoch", type=int, default=14)
    ap.add_argument("--epoch-samples", type=int, default=260000)
    ap.add_argument("--batch-size", type=int, default=512)
    ap.add_argument("--lr", type=float, default=1.5e-3)
    ap.add_argument("--out-ckpt", required=True)
    args = ap.parse_args()

    t0 = time.time()
    print(f"Loading pack {args.pack} ...")
    pack = PackReader(args.pack, workers=8)
    print(f"Loaded {pack.nimgs} imgs in {time.time()-t0:.2f}s")
    gt_per_img = load_tight_boxes(args.tight_boxes, pack.nimgs)

    train_mask = np.array([(i % 20) != 0 for i in range(pack.nimgs)], dtype=np.bool_)

    # Mine Stage-1 proposals directly on the training/val scenes!
    props = mine_stage1_props(
        pack, args.libmine, args.cascade,
        max_trees=args.max_trees, thr_shift=args.thr_shift, thr_start=args.thr_start,
        minsize=args.minsize, scalefactor=1.10, top_k=args.top_k,
    )
    if args.cascade2:
        props2 = mine_stage1_props(
            pack, args.libmine, args.cascade2,
            max_trees=args.max_trees2, thr_shift=args.thr_shift2, thr_start=args.thr_start2,
            minsize=args.minsize, scalefactor=1.10, top_k=args.top_k,
        )
        props = np.concatenate([props, props2], axis=0)
    tr_pos, tr_part, tr_bg, va_pos, va_neg = partition_mined_proposals(props, gt_per_img, train_mask)
    print(f"Train mined: pos={len(tr_pos)} | partial_neg={len(tr_part)} | bg_neg={len(tr_bg)}")
    print(f"Val   mined: pos={len(va_pos)} | neg={len(va_neg)}")

    # Build full GT positive list (train images, min side >= 12px)
    gt_list = []
    for i in range(pack.nimgs):
        if not train_mask[i]:
            continue
        g = gt_per_img[i]
        for row in g:
            if row[2] >= 12.0 and row[3] >= 12.0:
                gt_list.append((i, row[0], row[1], row[2], row[3], row[4]))
    gt_pos_all = np.array(gt_list, dtype=np.float32)
    print(f"Train GT positives (>=12px): {len(gt_pos_all)}")

    # Cap validation negs at 40k for fast per-epoch eval
    rng_v = np.random.default_rng(123)
    if len(va_neg) > 40000:
        va_neg_eval = va_neg[rng_v.choice(len(va_neg), 40000, replace=False)]
    else:
        va_neg_eval = va_neg

    device = torch.device("cuda")
    base_model = Stage2ResNet48(width=args.width).to(device)
    nparams = sum(p.numel() for p in base_model.parameters())
    print(f"Stage2ResNet48(width={args.width}): {nparams/1e6:.2f}M params | GPUs={torch.cuda.device_count()}")
    model = nn.DataParallel(base_model) if torch.cuda.device_count() > 1 else base_model

    opt = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=2e-4)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=args.epochs, eta_min=2e-5)
    scaler = torch.amp.GradScaler("cuda")

    hard_negs = np.zeros((0, 4), dtype=np.float32)
    ds = Stage2Dataset(pack, gt_pos_all, tr_pos, tr_part, tr_bg, hard_negs,
                       epoch_samples=args.epoch_samples, seed=42)

    best_score = -1.0
    for ep in range(1, args.epochs + 1):
        # Round-2 OHEM: score all mined train negatives (partial + bg) and keep top 150k hardest!
        if ep == args.ohem_epoch + 1:
            t_m = time.time()
            pool = np.concatenate([tr_part, tr_bg], axis=0)
            if len(pool) > 800000:
                pool = pool[np.random.default_rng(ep).choice(len(pool), 800000, replace=False)]
            lgs, _ = score_boxes_fast(model, pack, pool, device, batch_size=2048, workers=8)
            k_keep = min(150000, len(pool))
            top_idx = np.argpartition(-lgs, k_keep - 1)[:k_keep]
            ds.hard_negs = pool[top_idx].copy()
            n_gt0 = int(np.sum(lgs > 0.0))
            print(f"[OHEM @ ep {ep}] Scored {len(pool)} mined negs in {time.time()-t_m:.1f}s | logit>0: {n_gt0} | kept top {k_keep} (min_logit={lgs[top_idx].min():.2f})", flush=True)

        ds.epoch = ep
        dl = DataLoader(ds, batch_size=args.batch_size, shuffle=False, num_workers=8,
                        pin_memory=True, persistent_workers=False)
        model.train()
        t_ep = time.time()
        loss_cls_sum, loss_box_sum, nb = 0.0, 0.0, 0
        for x, y, box_t, box_w in dl:
            x = x.to(device, non_blocking=True)
            y = y.to(device, non_blocking=True)
            box_t = box_t.to(device, non_blocking=True)
            box_w = box_w.to(device, non_blocking=True)

            opt.zero_grad(set_to_none=True)
            with torch.amp.autocast("cuda", dtype=torch.float16):
                lg, bx = model(x)
                # Label smoothing 0.015 stabilizes extreme logit confidence
                y_sm = y * 0.985 + (1.0 - y) * 0.005
                l_cls = F.binary_cross_entropy_with_logits(lg, y_sm)
                w_sum = box_w.sum().clamp(min=1.0)
                l_l1 = F.smooth_l1_loss(bx, box_t, beta=0.1, reduction="none").sum(dim=1)
                l_giou = giou_loss_4d(bx, box_t)
                l_box = ((l_l1 + 0.8 * l_giou) * box_w).sum() / w_sum
                loss = l_cls + 1.5 * l_box

            scaler.scale(loss).backward()
            scaler.step(opt)
            scaler.update()
            loss_cls_sum += float(l_cls.item())
            loss_box_sum += float(l_box.item())
            nb += 1
        sched.step()

        auc, tpr1, tpr01, miou = eval_val(model, pack, va_pos, va_neg_eval, device)
        score = tpr01 + 0.3 * tpr1 + 0.2 * miou
        tag = ""
        if score > best_score:
            best_score = score
            torch.save({
                "width": args.width,
                "box_dim": 4,
                "state_dict": base_model.state_dict(),
                "val_auc": auc, "val_tpr1": tpr1, "val_tpr01": tpr01, "val_miou": miou,
            }, args.out_ckpt)
            tag = " *BEST*"
        print(f"Ep {ep:02d}/{args.epochs} ({time.time()-t_ep:.1f}s) lr={sched.get_last_lr()[0]:.5f} "
              f"cls={loss_cls_sum/nb:.4f} box={loss_box_sum/nb:.4f} | "
              f"val AUC={auc:.5f} TPR@1%={tpr1*100:.2f}% TPR@0.1%={tpr01*100:.2f}% box_mIoU={miou:.4f}{tag}",
              flush=True)


if __name__ == "__main__":
    main()

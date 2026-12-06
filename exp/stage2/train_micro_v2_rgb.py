#!/usr/bin/env python3
"""Exp 4.4A — RGB Stage-2 MicroV2-S Ablation (strictly in exp/, NOT promoted to tools/).
Stage-1 pico remains 100% grayscale; ONLY Stage-2 48x48 crops use 3-channel RGB.
"""
import argparse
import copy
import io
import os
import struct
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from PIL import Image
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.utils.data import DataLoader, Dataset

from teacher_model import PackReader
from train_stage2_cnn import (
    Stage2ResNet48, load_tight_boxes, mine_stage1_props,
    partition_mined_proposals, giou_loss_4d,
)
from micro_v2_models import MicroFaceNetV2, fold_bn_and_fake_quant_v2_int8
from train_micro_v2 import TeacherWithFeat, update_ema


class PackReaderRGB:
    """Loads manifest_rgb640.pack into RAM as (H, W, 3) uint8 RGB numpy arrays."""

    def __init__(self, pack_path, workers=10):
        with open(pack_path, "rb") as f:
            magic, ver, nimgs, nobjs = struct.unpack("<IIii", f.read(16))
            assert magic == 0x5049434B and ver == 2, f"Bad RGB pack: {hex(magic)} v{ver}"
            meta_bytes = f.read(nimgs * 32)
            _ = f.read(nobjs * 16)
            data_base = 16 + nimgs * 32 + nobjs * 16
            raw_jpegs = f.read()

        self.nimgs = nimgs
        self.meta = list(struct.iter_unpack("<QIiiiii", meta_bytes))

        def _dec(idx):
            joff, jlen = self.meta[idx][0], self.meta[idx][1]
            rel = joff - data_base
            im = Image.open(io.BytesIO(raw_jpegs[rel : rel + jlen])).convert("RGB")
            return np.asarray(im, dtype=np.uint8)

        with ThreadPoolExecutor(max_workers=workers) as ex:
            self.imgs = list(ex.map(_dec, range(nimgs)))


def crop_rgb_patch(img_u8, r, c, s, out_sz=48, span=1.25, flip=False):
    h, w, _ = img_u8.shape
    side = max(4.0, float(s) * span)
    half = 0.5 * side
    ys = np.linspace(r - half, r + half, out_sz, dtype=np.float32)
    xs = np.linspace(c - half, c + half, out_sz, dtype=np.float32)
    if flip:
        xs = xs[::-1].copy()
    ys = np.clip(ys, 0.0, h - 1.001)
    xs = np.clip(xs, 0.0, w - 1.001)
    y0 = ys.astype(np.int32)
    x0 = xs.astype(np.int32)
    wy = (ys - y0)[:, None, None]
    wx = (xs - x0)[None, :, None]
    y1 = np.minimum(y0 + 1, h - 1)
    x1 = np.minimum(x0 + 1, w - 1)
    p00 = img_u8[y0[:, None], x0[None, :]].astype(np.float32)
    p01 = img_u8[y0[:, None], x1[None, :]].astype(np.float32)
    p10 = img_u8[y1[:, None], x0[None, :]].astype(np.float32)
    p11 = img_u8[y1[:, None], x1[None, :]].astype(np.float32)
    return (1.0 - wy) * ((1.0 - wx) * p00 + wx * p01) + wy * ((1.0 - wx) * p10 + wx * p11)


def make_microv2_rgb(arch="microv2_s", init_gray_ckpt=None):
    m = MicroFaceNetV2(arch=arch, teacher_feat_c=256)
    old_conv = m.stem_conv
    if init_gray_ckpt and os.path.exists(init_gray_ckpt):
        ckpt = torch.load(init_gray_ckpt, map_location="cpu", weights_only=True)
        m.load_state_dict(ckpt["state_dict"], strict=True)
        w_gray = m.stem_conv.weight.data.clone()  # (Cout, 1, 3, 3)
        m.stem_conv = nn.Conv2d(3, old_conv.out_channels, 3, stride=2, padding=1, bias=False)
        # Exact luminance-preserving warm start: RGB conv equals grayscale conv at step 0!
        m.stem_conv.weight.data[:, 0:1] = w_gray * 0.299
        m.stem_conv.weight.data[:, 1:2] = w_gray * 0.587
        m.stem_conv.weight.data[:, 2:3] = w_gray * 0.114
    else:
        m.stem_conv = nn.Conv2d(3, old_conv.out_channels, 3, stride=2, padding=1, bias=False)
        nn.init.kaiming_normal_(m.stem_conv.weight, mode="fan_out", nonlinearity="relu")
    return m


class RGBStage2Dataset(Dataset):
    def __init__(self, rgb_pack, gt_pos_all, mined_pos, part_negs, bg_negs, hard_negs,
                 epoch_samples=180000, seed=440):
        self.pack = rgb_pack
        self.gt_pos = gt_pos_all
        self.mined_pos = mined_pos
        self.part_negs = part_negs
        self.bg_negs = bg_negs
        self.hard_negs = hard_negs
        self.epoch_samples = epoch_samples
        self.seed = seed
        self.epoch = 0

    def __len__(self):
        return self.epoch_samples

    def _augment(self, patch_hwc, rng):
        # 12% grayscale drop so monochrome historical photos (like some FDDB images) stay robust
        if rng.random() < 0.12:
            g = (0.299 * patch_hwc[:, :, 0] + 0.587 * patch_hwc[:, :, 1] + 0.114 * patch_hwc[:, :, 2])
            patch_hwc = np.stack([g, g, g], axis=2)
        elif rng.random() < 0.60:
            gains = rng.uniform(0.88, 1.12, size=(1, 1, 3)).astype(np.float32)
            patch_hwc = np.clip(patch_hwc * gains, 0.0, 255.0)
        if rng.random() < 0.75:
            mean = patch_hwc.mean(axis=(0, 1), keepdims=True)
            alpha = float(rng.uniform(0.38, 1.42))
            beta = float(rng.uniform(-24.0, 24.0))
            patch_hwc = np.clip(mean + alpha * (patch_hwc - mean) + beta, 0.0, 255.0)
        if rng.random() < 0.22:
            patch_hwc = np.clip(patch_hwc + rng.normal(0.0, 3.5, patch_hwc.shape).astype(np.float32), 0.0, 255.0)
        x = (patch_hwc * (1.0 / 127.5) - 1.0).transpose(2, 0, 1).astype(np.float32)
        if rng.random() < 0.22:
            eh, ew = int(rng.integers(6, 16)), int(rng.integers(6, 16))
            ey, ex = int(rng.integers(0, 48 - eh)), int(rng.integers(0, 48 - ew))
            x[:, ey:ey + eh, ex:ex + ew] = float(rng.uniform(-0.8, 0.8))
        return x

    def __getitem__(self, item):
        rng = np.random.default_rng(self.seed + self.epoch * 1000003 + item)
        u = rng.random()
        has_hard = len(self.hard_negs) > 0

        if u < 0.36:
            if len(self.mined_pos) > 0 and rng.random() < 0.55:
                m = self.mined_pos[rng.integers(0, len(self.mined_pos))]
                idx, r, c, s = int(m[0]), float(m[1]), float(m[2]), float(m[3])
                gr, gc, gh, gw, is_t = float(m[4]), float(m[5]), float(m[6]), float(m[7]), float(m[8])
                r += float(rng.uniform(-0.06, 0.06)) * s
                c += float(rng.uniform(-0.06, 0.06)) * s
                s *= float(rng.uniform(0.92, 1.08))
            else:
                g = self.gt_pos[rng.integers(0, len(self.gt_pos))]
                idx = int(g[0])
                gr, gc, gh, gw, is_t = float(g[1]), float(g[2]), float(g[3]), float(g[4]), float(g[5])
                base_s = max(gh, gw)
                if rng.random() < 0.35:
                    s = base_s * float(rng.uniform(0.90, 1.12))
                    r = gr + float(rng.uniform(-0.07, 0.07)) * base_s
                    c = gc + float(rng.uniform(-0.07, 0.07)) * base_s
                else:
                    s = base_s * float(rng.uniform(0.82, 1.24))
                    r = gr + float(rng.uniform(-0.16, 0.16)) * base_s
                    c = gc + float(rng.uniform(-0.16, 0.16)) * base_s
            y = 1.0
            dr = float(np.clip((gr - r) / s, -0.6, 0.6))
            dc = float(np.clip((gc - c) / s, -0.6, 0.6))
            dh = float(np.clip(np.log(max(gh, 4.0) / max(s, 4.0)), -0.9, 0.9))
            dw = float(np.clip(np.log(max(gw, 4.0) / max(s, 4.0)), -0.9, 0.9))
            box_t = np.array([dr, dc, dh, dw], dtype=np.float32)
            box_w = 1.0 if is_t > 0.5 else 0.35
        elif u < 0.58:
            if len(self.part_negs) > 0 and rng.random() < 0.50:
                m = self.part_negs[rng.integers(0, len(self.part_negs))]
                idx, r, c, s = int(m[0]), float(m[1]), float(m[2]), float(m[3])
            else:
                g = self.gt_pos[rng.integers(0, len(self.gt_pos))]
                idx = int(g[0])
                gr, gc, gh, gw = float(g[1]), float(g[2]), float(g[3]), float(g[4])
                base_s = max(gh, gw)
                if rng.random() < 0.65:
                    ang = float(rng.uniform(0.0, 2.0 * np.pi))
                    dist = float(rng.uniform(0.35, 0.72)) * base_s
                    s = base_s * float(rng.uniform(0.78, 1.30))
                    r = gr + dist * np.sin(ang)
                    c = gc + dist * np.cos(ang)
                else:
                    s = base_s * (float(rng.uniform(0.42, 0.60)) if rng.random() < 0.5 else float(rng.uniform(1.60, 2.25)))
                    r = gr + float(rng.uniform(-0.20, 0.20)) * base_s
                    c = gc + float(rng.uniform(-0.20, 0.20)) * base_s
            y = 0.0
            box_t = np.zeros(4, dtype=np.float32)
            box_w = 0.0
        else:
            if has_hard and rng.random() < 0.67:
                m = self.hard_negs[rng.integers(0, len(self.hard_negs))]
            else:
                m = self.bg_negs[rng.integers(0, len(self.bg_negs))]
            idx, r, c, s = int(m[0]), float(m[1]), float(m[2]), float(m[3])
            y = 0.0
            box_t = np.zeros(4, dtype=np.float32)
            box_w = 0.0

        do_flip = bool(rng.random() < 0.5)
        patch = crop_rgb_patch(self.pack.imgs[idx], r, c, s, out_sz=48, span=1.25, flip=do_flip)
        if do_flip:
            box_t[1] = -box_t[1]
        x = self._augment(patch, rng)
        return (
            torch.from_numpy(x),
            torch.tensor(y, dtype=torch.float32),
            torch.from_numpy(box_t),
            torch.tensor(box_w, dtype=torch.float32),
        )


@torch.no_grad()
def score_rgb_boxes(model, rgb_pack, boxes, device, batch_size=4096, workers=10):
    n = len(boxes)
    lgs = np.zeros(n, dtype=np.float32)
    bxs = np.zeros((n, 4), dtype=np.float32)
    model.eval()

    def _one(k):
        idx, r, c, s = int(boxes[k, 0]), float(boxes[k, 1]), float(boxes[k, 2]), float(boxes[k, 3])
        p = crop_rgb_patch(rgb_pack.imgs[idx], r, c, s, out_sz=48, span=1.25, flip=False)
        return (p * (1.0 / 127.5) - 1.0).transpose(2, 0, 1).astype(np.float32)

    with ThreadPoolExecutor(max_workers=workers) as ex:
        for s0 in range(0, n, batch_size):
            e0 = min(n, s0 + batch_size)
            arr = np.stack(list(ex.map(_one, range(s0, e0))), axis=0)
            x = torch.from_numpy(arr).to(device, non_blocking=True)
            with torch.amp.autocast("cuda", dtype=torch.float16):
                lg, bx = model(x)
            lgs[s0:e0] = lg.float().cpu().numpy()
            bxs[s0:e0] = bx.float().cpu().numpy()
    return lgs, bxs


@torch.no_grad()
def eval_val_rgb(model, rgb_pack, va_pos, va_neg, device):
    plg, pbx = score_rgb_boxes(model, rgb_pack, va_pos[:, :4], device)
    nlg, _ = score_rgb_boxes(model, rgb_pack, va_neg[:, :4], device)
    y = np.concatenate([np.ones(len(plg)), np.zeros(len(nlg))])
    sc = np.concatenate([plg, nlg])
    order = np.argsort(-sc)
    y_s = y[order]
    tp = np.cumsum(y_s)
    fp = np.cumsum(1.0 - y_s)
    tpr = tp / max(1.0, float(len(plg)))
    fpr = fp / max(1.0, float(len(nlg)))
    auc = float(np.trapezoid(tpr, fpr))
    tpr1 = float(tpr[np.searchsorted(fpr, 0.01, side="right") - 1]) if len(fpr) else 0.0
    tpr01 = float(tpr[np.searchsorted(fpr, 0.001, side="right") - 1]) if len(fpr) else 0.0

    # Box mIoU on tight positives
    tight_m = va_pos[:, 8] > 0.5
    if np.any(tight_m):
        vp = va_pos[tight_m]
        pb = pbx[tight_m]
        s = vp[:, 3]
        pr = vp[:, 1] + np.clip(pb[:, 0], -0.6, 0.6) * s
        pc = vp[:, 2] + np.clip(pb[:, 1], -0.6, 0.6) * s
        ph = s * np.exp(np.clip(pb[:, 2], -0.9, 0.9))
        pw = s * np.exp(np.clip(pb[:, 3], -0.9, 0.9))
        gr, gc, gh, gw = vp[:, 4], vp[:, 5], vp[:, 6], vp[:, 7]
        ix1 = np.maximum(pc - 0.5 * pw, gc - 0.5 * gw)
        iy1 = np.maximum(pr - 0.5 * ph, gr - 0.5 * gh)
        ix2 = np.minimum(pc + 0.5 * pw, gc + 0.5 * gw)
        iy2 = np.minimum(pr + 0.5 * ph, gr + 0.5 * gh)
        inter = np.maximum(0.0, ix2 - ix1) * np.maximum(0.0, iy2 - iy1)
        miou = float(np.mean(inter / np.maximum(1e-6, pw * ph + gw * gh - inter)))
    else:
        miou = 0.0
    return auc, tpr1, tpr01, miou


@torch.no_grad()
def score_rgb_crops_file(model, crops_path, out_bin, device, batch_size=4096):
    raw = np.fromfile(crops_path, dtype=np.uint8)
    n = len(raw) // (48 * 48 * 3)
    crops = raw.reshape(n, 48, 48, 3)
    out = np.zeros((n, 5), dtype=np.float32)
    model.eval()
    t0 = time.time()
    for s in range(0, n, batch_size):
        e = min(n, s + batch_size)
        arr = crops[s:e].transpose(0, 3, 1, 2).astype(np.float32) * (1.0 / 127.5) - 1.0
        x = torch.from_numpy(arr).to(device)
        with torch.amp.autocast("cuda", dtype=torch.float16):
            lg, bx = model(x)
        out[s:e, 0] = lg.float().cpu().numpy()
        out[s:e, 1:5] = bx.float().cpu().numpy()
    with open(out_bin, "wb") as f:
        f.write(out.tobytes())
    print(f"  Scored {n} RGB crops in {time.time()-t0:.2f}s -> {out_bin}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--epochs", type=int, default=45)
    ap.add_argument("--epoch-samples", type=int, default=180000)
    ap.add_argument("--batch-size", type=int, default=512)
    ap.add_argument("--lr", type=float, default=2.0e-3)
    ap.add_argument("--out-dir", default="micro_v2_rgb")
    ap.add_argument("--score-only", action="store_true")
    ap.add_argument("--score-crops", default="")
    ap.add_argument("--score-out", default="")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    device = torch.device("cuda")
    out_ckpt = os.path.join(args.out_dir, "microv2_s_rgb_best.pt")

    if args.score_only:
        ckpt = torch.load(out_ckpt, map_location="cpu", weights_only=True)
        m = make_microv2_rgb("microv2_s")
        m.load_state_dict(ckpt["state_dict"])
        qm = fold_bn_and_fake_quant_v2_int8(m).to(device)
        score_rgb_crops_file(qm, args.score_crops, args.score_out, device)
        return

    # 1. Mine grayscale Stage-1 proposals identically to grayscale MicroV2-S, then free gray pack
    gray_pack = PackReader("manifest_gray640.pack", workers=10)
    gt_per_img = load_tight_boxes("tight_boxes_640.bin", gray_pack.nimgs)
    train_mask = np.array([(i % 20) != 0 for i in range(gray_pack.nimgs)], dtype=np.bool_)
    props = mine_stage1_props(
        gray_pack, "./libmine.so", "facefinder",
        max_trees=240, thr_shift=-2.0, thr_start=18,
        minsize=18.0, scalefactor=1.08, top_k=80,
    )
    nimgs = gray_pack.nimgs
    del gray_pack
    tr_pos, tr_part, tr_bg, va_pos, va_neg = partition_mined_proposals(props, gt_per_img, train_mask)
    print(f"Mined train: pos={len(tr_pos)} part={len(tr_part)} bg={len(tr_bg)} | val: pos={len(va_pos)} neg={len(va_neg)}", flush=True)

    # 2. Load RGB pack into RAM
    t0 = time.time()
    rgb_pack = PackReaderRGB("manifest_rgb640.pack", workers=10)
    print(f"Loaded {rgb_pack.nimgs} RGB imgs in {time.time()-t0:.2f}s", flush=True)

    gt_list = []
    for i in range(nimgs):
        if not train_mask[i]:
            continue
        for row in gt_per_img[i]:
            if row[2] >= 12.0 and row[3] >= 12.0:
                gt_list.append([i, row[0], row[1], row[2], row[3], row[4]])
    gt_pos_all = np.array(gt_list, dtype=np.float32)
    va_neg_eval = va_neg[np.random.default_rng(7).choice(len(va_neg), min(60000, len(va_neg)), replace=False)]

    # 3. Frozen grayscale teacher (receives luminance of each RGB batch)
    t_ckpt = torch.load("stage2_r48_best.pt", map_location="cpu", weights_only=True)
    t_base = Stage2ResNet48()
    t_base.load_state_dict(t_ckpt["state_dict"])
    teacher = TeacherWithFeat(t_base).to(device).eval()
    for p in teacher.parameters():
        p.requires_grad_(False)
    luma_w = torch.tensor([0.299, 0.587, 0.114], device=device).view(1, 3, 1, 1)

    base_model = make_microv2_rgb("microv2_s", init_gray_ckpt="micro_v2/microv2_s_best.pt").to(device)
    ema_model = copy.deepcopy(base_model).eval()
    model = nn.DataParallel(base_model) if torch.cuda.device_count() > 1 else base_model

    auc0, tpr10, tpr010, miou0 = eval_val_rgb(base_model, rgb_pack, va_pos, va_neg_eval, device)
    print(f"  [RGB Init from Gray] AUC={auc0:.5f} TPR@1%={tpr10*100:.2f}% TPR@0.1%={tpr010*100:.2f}% mIoU={miou0:.4f}", flush=True)

    opt = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=2e-4)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=args.epochs, eta_min=2e-5)
    scaler = torch.amp.GradScaler("cuda")

    hard_negs = np.zeros((0, 4), dtype=np.float32)
    ds = RGBStage2Dataset(rgb_pack, gt_pos_all, tr_pos, tr_part, tr_bg, hard_negs, epoch_samples=args.epoch_samples)

    best_score = -1.0
    T = 2.0
    for ep in range(1, args.epochs + 1):
        if ep in (1, 13):
            t_m = time.time()
            pool = np.concatenate([tr_part, tr_bg], axis=0)
            if len(pool) > 700000:
                pool = pool[np.random.default_rng(ep * 17).choice(len(pool), 700000, replace=False)]
            eval_m = ema_model if ep > 16 else base_model
            lgs, _ = score_rgb_boxes(eval_m, rgb_pack, pool, device, batch_size=4096, workers=10)
            top_idx = np.argpartition(-lgs, 140000 - 1)[:140000]
            ds.hard_negs = pool[top_idx].copy()
            print(f"  [OHEM @ ep {ep}] {len(pool)} negs in {time.time()-t_m:.1f}s | logit>0: {int((lgs>0).sum())}", flush=True)

        ds.epoch = ep
        dl = DataLoader(ds, batch_size=args.batch_size, shuffle=False, num_workers=10, pin_memory=True)
        model.train()
        t_ep = time.time()
        lc, lb, lf, nb = 0.0, 0.0, 0.0, 0
        for x, y, box_t, box_w in dl:
            x = x.to(device, non_blocking=True)
            y = y.to(device, non_blocking=True)
            box_t = box_t.to(device, non_blocking=True)
            box_w = box_w.to(device, non_blocking=True)

            with torch.no_grad(), torch.amp.autocast("cuda", dtype=torch.float16):
                x_gray = (x * luma_w).sum(dim=1, keepdim=True)
                t_lg, t_bx, t_feat = teacher(x_gray)
                t_prob_T = torch.sigmoid(t_lg / T)
                t_fn = F.normalize(t_feat.float(), dim=1)

            opt.zero_grad(set_to_none=True)
            with torch.amp.autocast("cuda", dtype=torch.float16):
                s_lg, s_bx, s_proj = model(x, return_feat=True)
                y_sm = y * 0.985 + (1.0 - y) * 0.005
                l_hard = F.binary_cross_entropy_with_logits(s_lg, y_sm)
                l_kd = F.binary_cross_entropy_with_logits(s_lg / T, t_prob_T) * (T * T)
                l_cls = 0.60 * l_hard + 0.40 * l_kd

                w_sum = box_w.sum().clamp(min=1.0)
                l_l1 = F.smooth_l1_loss(s_bx, box_t, beta=0.1, reduction="none").sum(dim=1)
                l_giou = giou_loss_4d(s_bx, box_t)
                l_box_gt = ((l_l1 + 0.8 * l_giou) * box_w).sum() / w_sum
                pos_sum = y.sum().clamp(min=1.0)
                l_box_kd = (F.smooth_l1_loss(s_bx, t_bx.detach(), beta=0.1, reduction="none").sum(dim=1) * y).sum() / pos_sum
                l_box = l_box_gt + 0.40 * l_box_kd

                s_fn = F.normalize(s_proj.float(), dim=1)
                l_feat = (1.0 - (s_fn * t_fn).sum(dim=1)).mean()
                loss = l_cls + 1.5 * l_box + 1.0 * l_feat

            scaler.scale(loss).backward()
            scaler.step(opt)
            scaler.update()
            if ep >= 3:
                update_ema(ema_model, base_model, decay=0.9985)
            else:
                ema_model.load_state_dict(base_model.state_dict())
            lc += float(l_cls.item()); lb += float(l_box.item()); lf += float(l_feat.item()); nb += 1
        sched.step()

        eval_net = ema_model if ep >= 4 else base_model
        auc, tpr1, tpr01, miou = eval_val_rgb(eval_net, rgb_pack, va_pos, va_neg_eval, device)
        sc = tpr01 + 0.35 * tpr1 + 0.25 * miou
        tag = ""
        if sc > best_score:
            best_score = sc
            torch.save({
                "arch": "microv2_s_rgb", "in_sz": 48, "in_ch": 3,
                "state_dict": eval_net.state_dict(),
                "val_auc": auc, "val_tpr1": tpr1, "val_tpr01": tpr01, "val_miou": miou,
            }, out_ckpt)
            tag = " *BEST*"
        if ep <= 5 or ep % 2 == 0 or tag:
            print(f"  Ep {ep:02d}/{args.epochs} ({time.time()-t_ep:.1f}s) cls={lc/nb:.4f} box={lb/nb:.4f} | "
                  f"RGB EMA AUC={auc:.5f} TPR@1%={tpr1*100:.2f}% TPR@0.1%={tpr01*100:.2f}% mIoU={miou:.4f}{tag}", flush=True)

    ckpt = torch.load(out_ckpt, map_location="cpu", weights_only=True)
    base_model.load_state_dict(ckpt["state_dict"])
    q_model = fold_bn_and_fake_quant_v2_int8(base_model).to(device)
    qa, qt1, qt01, qm = eval_val_rgb(q_model, rgb_pack, va_pos, va_neg_eval, device)
    print(f"  [RGB INT8 Val] AUC={qa:.5f} TPR@1%={qt1*100:.2f}% TPR@0.1%={qt01*100:.2f}% mIoU={qm:.4f}", flush=True)


if __name__ == "__main__":
    main()

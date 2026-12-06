#!/usr/bin/env python3
"""Train the offline FaceTeacherCNN on GPU (2-phase self-cleaning over v6 hard negatives)."""
import argparse
import math
import os
import struct
import time

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.utils.data import Dataset, DataLoader

from teacher_model import FaceTeacherCNN, PackReader, crop_gray_patch


def box_iou_1_to_many(r, c, s, objs):
    if len(objs) == 0:
        return 0.0
    gs = np.abs(objs[:, 2]).astype(np.float32)
    rmin = np.maximum(r - 0.5 * s, objs[:, 0] - 0.5 * gs)
    rmax = np.minimum(r + 0.5 * s, objs[:, 0] + 0.5 * gs)
    cmin = np.maximum(c - 0.5 * s, objs[:, 1] - 0.5 * gs)
    cmax = np.minimum(c + 0.5 * s, objs[:, 1] + 0.5 * gs)
    dr = np.maximum(0.0, rmax - rmin)
    dc = np.maximum(0.0, cmax - cmin)
    inter = dr * dc
    uni = s * s + gs * gs - inter
    return float(np.max(inter / np.maximum(uni, 1e-6)))


def sample_random_neg(pack, img_indices, rng):
    for _ in range(20):
        idx = int(img_indices[rng.integers(0, len(img_indices))])
        h, w = pack.hw[idx]
        min_hw = min(int(h), int(w))
        if min_hw < 28:
            continue
        log_min = math.log(20.0)
        log_max = math.log(float(min_hw))
        s = math.exp(rng.uniform(log_min, log_max))
        half = 0.5 * s
        if h - half <= half + 1 or w - half <= half + 1:
            continue
        r = rng.uniform(half, h - half)
        c = rng.uniform(half, w - half)
        a, b = pack.obj_ranges[idx]
        if a == b or box_iou_1_to_many(r, c, s, pack.objs[a:b]) < 0.20:
            return idx, r, c, s
    return int(img_indices[0]), 32.0, 32.0, 28.0


class TeacherTrainDataset(Dataset):
    def __init__(self, pack, pos_list, hard_negs, img_indices, epoch_samples=200000, pos_frac=0.35, hard_frac=0.65, seed=42):
        self.pack = pack
        self.pos_list = pos_list        # (N_pos, 4): iind, r, c, s
        self.hard_negs = hard_negs      # (N_hn, 4): iind, r, c, s
        self.img_indices = img_indices  # train img ids
        self.epoch_samples = epoch_samples
        self.pos_frac = pos_frac
        self.hard_frac = hard_frac
        self.seed = seed
        self.epoch = 0

    def __len__(self):
        return self.epoch_samples

    def __getitem__(self, item):
        rng = np.random.default_rng(self.seed + self.epoch * 1000003 + item)
        u = rng.random()
        if u < self.pos_frac:
            p = self.pos_list[rng.integers(0, len(self.pos_list))]
            idx, gr, gc, gs = int(p[0]), float(p[1]), float(p[2]), float(p[3])
            # Random jitter matching pico detector box variance
            jr = rng.uniform(-0.10, 0.10) * gs
            jc = rng.uniform(-0.10, 0.10) * gs
            js = gs * math.exp(rng.uniform(-0.12, 0.12))
            r, c, s = gr + jr, gc + jc, max(12.0, js)
            flip = bool(rng.random() < 0.5)
            patch = crop_gray_patch(self.pack.imgs[idx], r, c, s, out_sz=48, span=1.25, flip=flip)
            # Aux target: (gr - r)/s, (gc - c)/s (negated if flipped), log(gs / s)
            dr_t = (gr - r) / s
            dc_t = ((gc - c) / s) * (-1.0 if flip else 1.0)
            ds_t = math.log(gs / s)
            label = 1.0
            box_t = np.array([dr_t, dc_t, ds_t], dtype=np.float32)
        else:
            if len(self.hard_negs) > 0 and rng.random() < self.hard_frac:
                n = self.hard_negs[rng.integers(0, len(self.hard_negs))]
                idx, r, c, s = int(n[0]), float(n[1]), float(n[2]), float(n[3])
                r += rng.uniform(-0.06, 0.06) * s
                c += rng.uniform(-0.06, 0.06) * s
                s = max(12.0, s * math.exp(rng.uniform(-0.08, 0.08)))
            else:
                idx, r, c, s = sample_random_neg(self.pack, self.img_indices, rng)
            flip = bool(rng.random() < 0.5)
            patch = crop_gray_patch(self.pack.imgs[idx], r, c, s, out_sz=48, span=1.25, flip=flip)
            label = 0.0
            box_t = np.zeros(3, dtype=np.float32)

        # Photometric augmentation (contrast + brightness + mild sensor noise)
        if rng.random() < 0.75:
            mean = float(patch.mean())
            alpha = float(rng.uniform(0.35, 1.40))
            beta = float(rng.uniform(-24.0, 24.0))
            patch = np.clip(mean + alpha * (patch - mean) + beta, 0.0, 255.0)
        if rng.random() < 0.25:
            patch = np.clip(patch + rng.normal(0.0, 4.0, patch.shape).astype(np.float32), 0.0, 255.0)

        x = (patch * (1.0 / 127.5) - 1.0).astype(np.float32)[None, :, :]
        return torch.from_numpy(x), torch.tensor(label, dtype=torch.float32), torch.from_numpy(box_t)


class FixedEvalDataset(Dataset):
    def __init__(self, pack, samples):
        self.pack = pack
        self.samples = samples  # (N, 5): iind, r, c, s, label

    def __len__(self):
        return len(self.samples)

    def __getitem__(self, i):
        idx, r, c, s, lbl = self.samples[i]
        patch = crop_gray_patch(self.pack.imgs[int(idx)], float(r), float(c), float(s), out_sz=48, span=1.25, flip=False)
        x = (patch * (1.0 / 127.5) - 1.0).astype(np.float32)[None, :, :]
        return torch.from_numpy(x), torch.tensor(float(lbl), dtype=torch.float32)


def compute_metrics(logits, labels):
    order = np.argsort(-logits)
    y = labels[order]
    n_pos = max(1, int(y.sum()))
    n_neg = max(1, len(y) - n_pos)
    tp = np.cumsum(y)
    fp = np.cumsum(1.0 - y)
    tpr = tp / n_pos
    fpr = fp / n_neg
    auc = float(np.trapezoid(tpr, fpr))
    # AP
    prec = tp / np.maximum(tp + fp, 1.0)
    ap = float(np.sum(prec[y > 0.5]) / n_pos)
    tpr_1 = float(tpr[np.searchsorted(fpr, 0.01, side="right") - 1]) if np.any(fpr <= 0.01) else 0.0
    tpr_01 = float(tpr[np.searchsorted(fpr, 0.001, side="right") - 1]) if np.any(fpr <= 0.001) else 0.0
    return auc, ap, tpr_1, tpr_01


@torch.no_grad()
def score_array(model, pack, boxes_4, device, batch_size=2048, workers=6):
    arr5 = np.zeros((len(boxes_4), 5), dtype=np.float32)
    arr5[:, :4] = boxes_4
    ds = FixedEvalDataset(pack, arr5)
    dl = DataLoader(ds, batch_size=batch_size, shuffle=False, num_workers=workers, pin_memory=True)
    model.eval()
    outs = []
    for x, _ in dl:
        x = x.to(device, non_blocking=True)
        with torch.amp.autocast("cuda", dtype=torch.float16):
            lg, _ = model(x)
        outs.append(lg.float().cpu().numpy())
    return np.concatenate(outs, axis=0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pack", required=True)
    ap.add_argument("--hard-negs", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--epochs", type=int, default=28)
    ap.add_argument("--clean-epoch", type=int, default=16)
    ap.add_argument("--epoch-samples", type=int, default=180000)
    ap.add_argument("--batch-size", type=int, default=512)
    ap.add_argument("--lr", type=float, default=1.5e-3)
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()

    t0 = time.time()
    print(f"Loading pack {args.pack}...")
    pack = PackReader(args.pack, workers=args.workers)
    print(f"Loaded {pack.nimgs} imgs, {pack.nobjs} boxes in {time.time() - t0:.2f} s")

    with open(args.hard_negs, "rb") as f:
        n_hn = struct.unpack("<i", f.read(4))[0]
        hn_all = np.frombuffer(f.read(n_hn * 16), dtype=np.int32).reshape(n_hn, 4).copy()
    print(f"Loaded {len(hn_all)} mined v6 hard negatives")

    # Strict image-level 95/5 split: img_idx % 20 == 0 is internal val
    pos_mask = pack.objs[:, 2] > 0
    all_pos = pack.objs[pos_mask]  # (r, c, s, iind)
    all_pos_ic = np.stack([all_pos[:, 3], all_pos[:, 0], all_pos[:, 1], all_pos[:, 2]], axis=1)

    is_val_pos = (all_pos_ic[:, 0] % 20) == 0
    train_pos = all_pos_ic[~is_val_pos]
    val_pos = all_pos_ic[is_val_pos]

    is_val_hn = (hn_all[:, 0] % 20) == 0
    train_hn = hn_all[~is_val_hn]
    val_hn = hn_all[is_val_hn]

    train_imgs = np.array([i for i in range(pack.nimgs) if (i % 20) != 0], dtype=np.int32)
    val_imgs = np.array([i for i in range(pack.nimgs) if (i % 20) == 0], dtype=np.int32)
    print(f"Split: train_pos={len(train_pos)} train_hn={len(train_hn)} | val_pos={len(val_pos)} val_hn={len(val_hn)}")

    # Build fixed val set (val_pos + val_hn + 5000 random val negs)
    rng = np.random.default_rng(123)
    val_rn = np.array([sample_random_neg(pack, val_imgs, rng) for _ in range(5000)], dtype=np.float32)
    val_samples = np.concatenate([
        np.column_stack([val_pos.astype(np.float32), np.ones(len(val_pos), dtype=np.float32)]),
        np.column_stack([val_hn.astype(np.float32), np.zeros(len(val_hn), dtype=np.float32)]),
        np.column_stack([val_rn, np.zeros(len(val_rn), dtype=np.float32)]),
    ], axis=0)
    val_ds = FixedEvalDataset(pack, val_samples)
    val_dl = DataLoader(val_ds, batch_size=1024, shuffle=False, num_workers=args.workers, pin_memory=True)

    device = torch.device("cuda")
    model = FaceTeacherCNN(emb_dim=16).to(device)
    if torch.cuda.device_count() > 1:
        print(f"Using DataParallel across {torch.cuda.device_count()} GPUs")
        model = nn.DataParallel(model)

    n_params = sum(p.numel() for p in model.parameters())
    print(f"FaceTeacherCNN params: {n_params/1e6:.2f}M")

    opt = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=2e-4)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=args.epochs, eta_min=1e-5)
    scaler = torch.amp.GradScaler("cuda")

    train_ds = TeacherTrainDataset(pack, train_pos, train_hn, train_imgs, epoch_samples=args.epoch_samples)
    best_auc = 0.0

    for ep in range(1, args.epochs + 1):
        # Self-cleaning pass after Phase 1: drop non-COCO mined hard negs with p > 0.90 (unlabeled faces!)
        if ep == args.clean_epoch + 1:
            tc0 = time.time()
            raw_m = model.module if isinstance(model, nn.DataParallel) else model
            hn_logits = score_array(raw_m, pack, train_hn, device, batch_size=2048, workers=args.workers)
            hn_probs = 1.0 / (1.0 + np.exp(-np.clip(hn_logits, -30.0, 30.0)))
            is_coco_hn = pack.is_coco[train_hn[:, 0]]
            # Only purify non-COCO images (COCO val2017 was filtered to zero-person scenes!)
            drop_mask = (~is_coco_hn) & (hn_probs > 0.90)
            kept = train_hn[~drop_mask]
            print(f"* Self-cleaning ({time.time()-tc0:.1f}s): dropped {int(drop_mask.sum())}/{len(train_hn)} "
                  f"({100.0*drop_mask.mean():.2f}%) non-COCO hard negs with p_teacher > 0.90 "
                  f"(COCO p>0.90 rate: {100.0*(hn_probs[is_coco_hn]>0.90).mean():.3f}%)")
            train_ds.hard_negs = kept

        train_ds.epoch = ep
        train_dl = DataLoader(train_ds, batch_size=args.batch_size, shuffle=False,
                              num_workers=args.workers, pin_memory=True, persistent_workers=False)
        model.train()
        ep_t0 = time.time()
        tot_loss, n_batches = 0.0, 0
        for x, y, box_t in train_dl:
            x = x.to(device, non_blocking=True)
            y = y.to(device, non_blocking=True)
            box_t = box_t.to(device, non_blocking=True)
            # Light label smoothing 0.015 for better calibration
            y_sm = y * 0.97 + 0.015
            opt.zero_grad(set_to_none=True)
            with torch.amp.autocast("cuda", dtype=torch.float16):
                logit, box_p = model(x)
                loss_cls = F.binary_cross_entropy_with_logits(logit, y_sm)
                pos_w = (y > 0.5)
                if pos_w.any():
                    loss_box = F.smooth_l1_loss(box_p[pos_w], box_t[pos_w], beta=0.05)
                else:
                    loss_box = logit.sum() * 0.0
                loss = loss_cls + 0.5 * loss_box
            scaler.scale(loss).backward()
            scaler.step(opt)
            scaler.update()
            tot_loss += float(loss.item())
            n_batches += 1
        sched.step()

        # Validation
        model.eval()
        v_logits, v_labels = [], []
        with torch.no_grad():
            for x, y in val_dl:
                x = x.to(device, non_blocking=True)
                with torch.amp.autocast("cuda", dtype=torch.float16):
                    lg, _ = model(x)
                v_logits.append(lg.float().cpu().numpy())
                v_labels.append(y.numpy())
        v_logits = np.concatenate(v_logits)
        v_labels = np.concatenate(v_labels)
        auc, ap_val, tpr1, tpr01 = compute_metrics(v_logits, v_labels)
        print(f"Ep {ep:02d}/{args.epochs} ({time.time()-ep_t0:.1f}s) | loss={tot_loss/max(1,n_batches):.4f} "
              f"lr={sched.get_last_lr()[0]:.5f} | val AUC={auc:.5f} AP={ap_val:.5f} "
              f"TPR@1%FPR={100*tpr1:.2f}% TPR@0.1%FPR={100*tpr01:.2f}%", flush=True)
        if auc > best_auc:
            best_auc = auc
            raw_m = model.module if isinstance(model, nn.DataParallel) else model
            torch.save({"state_dict": raw_m.state_dict(), "emb_dim": 16, "val_auc": auc, "epoch": ep}, args.out)

    print(f"DONE: best val AUC={best_auc:.5f} saved to {args.out} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()

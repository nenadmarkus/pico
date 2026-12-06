#!/usr/bin/env python3
"""Exp 4.4B — Pass-2-Matched Jitter + Tight Partial-Overlap + IoU-Aware Fine-Tuning
of MicroV2-S (exact .pcnn v2 compatible, 343.9 KB INT8, zero runtime cost).
"""
import argparse
import copy
import os
import time

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.utils.data import DataLoader, Dataset

from teacher_model import PackReader, crop_gray_patch
from train_stage2_cnn import (
    Stage2ResNet48, load_tight_boxes, mine_stage1_props,
    partition_mined_proposals, giou_loss_4d, score_boxes_fast, eval_val,
)
from micro_v2_models import MicroFaceNetV2, fold_bn_and_fake_quant_v2_int8
from train_micro_v2 import TeacherWithFeat, update_ema


def calc_rect_iou(r, c, s, gr, gc, gh, gw):
    ax1, ay1, ax2, ay2 = c - 0.5 * s, r - 0.5 * s, c + 0.5 * s, r + 0.5 * s
    bx1, by1, bx2, by2 = gc - 0.5 * gw, gr - 0.5 * gh, gc + 0.5 * gw, gr + 0.5 * gh
    ix1, iy1 = max(ax1, bx1), max(ay1, by1)
    ix2, iy2 = min(ax2, bx2), min(ay2, by2)
    if ix2 <= ix1 or iy2 <= iy1:
        return 0.0
    inter = (ix2 - ix1) * (iy2 - iy1)
    return inter / max(1e-6, s * s + gh * gw - inter)


class Pass2AwareDataset(Dataset):
    """Mixes standard Stage-1 proposals with Pass-2 tight-jitter positives & [0.15, 0.44] hard partial negs."""

    def __init__(self, pack, gt_pos_all, mined_pos, part_negs, bg_negs, hard_negs,
                 epoch_samples=160000, seed=441):
        self.pack = pack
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

    def _augment(self, patch, rng):
        if rng.random() < 0.70:
            mean = float(patch.mean())
            alpha = float(rng.uniform(0.40, 1.40))
            beta = float(rng.uniform(-24.0, 24.0))
            patch = np.clip(mean + alpha * (patch - mean) + beta, 0.0, 255.0)
        if rng.random() < 0.20:
            patch = np.clip(patch + rng.normal(0.0, 3.5, patch.shape).astype(np.float32), 0.0, 255.0)
        x = (patch * (1.0 / 127.5) - 1.0).astype(np.float32)[None, :, :]
        if rng.random() < 0.20:
            eh, ew = int(rng.integers(6, 15)), int(rng.integers(6, 15))
            ey, ex = int(rng.integers(0, 48 - eh)), int(rng.integers(0, 48 - ew))
            x[0, ey:ey + eh, ex:ex + ew] = float(rng.uniform(-0.8, 0.8))
        return x

    def __getitem__(self, item):
        rng = np.random.default_rng(self.seed + self.epoch * 1000003 + item)
        u = rng.random()
        has_hard = len(self.hard_negs) > 0

        if u < 0.38:
            # Positives: 45% Pass-2 tight jitter, 35% real mined Stage-1, 20% coarse jitter
            v = rng.random()
            if v < 0.45:
                # Pass-2 matched tight crop around max(gh, gw)
                g = self.gt_pos[rng.integers(0, len(self.gt_pos))]
                idx = int(g[0])
                gr, gc, gh, gw, is_t = float(g[1]), float(g[2]), float(g[3]), float(g[4]), float(g[5])
                base_s = max(gh, gw)
                s = base_s * float(rng.uniform(0.90, 1.12))
                r = gr + float(rng.uniform(-0.07, 0.07)) * base_s
                c = gc + float(rng.uniform(-0.07, 0.07)) * base_s
                iou = max(0.75, calc_rect_iou(r, c, s, gr, gc, gh, gw))
            elif v < 0.80 and len(self.mined_pos) > 0:
                m = self.mined_pos[rng.integers(0, len(self.mined_pos))]
                idx = int(m[0])
                r, c, s = float(m[1]), float(m[2]), float(m[3])
                gr, gc, gh, gw, is_t, iou = float(m[4]), float(m[5]), float(m[6]), float(m[7]), float(m[8]), float(m[9])
                r += float(rng.uniform(-0.04, 0.04)) * s
                c += float(rng.uniform(-0.04, 0.04)) * s
                s *= float(rng.uniform(0.94, 1.06))
            else:
                g = self.gt_pos[rng.integers(0, len(self.gt_pos))]
                idx = int(g[0])
                gr, gc, gh, gw, is_t = float(g[1]), float(g[2]), float(g[3]), float(g[4]), float(g[5])
                base_s = max(gh, gw)
                s = base_s * float(rng.uniform(0.80, 1.24))
                r = gr + float(rng.uniform(-0.15, 0.15)) * base_s
                c = gc + float(rng.uniform(-0.15, 0.15)) * base_s
                iou = calc_rect_iou(r, c, s, gr, gc, gh, gw)
            # IoU-aware soft positive target: sharpens ranking of well-localized faces
            y = float(np.clip(0.80 + 0.19 * (iou - 0.50) / 0.35, 0.80, 0.99))
            dr = float(np.clip((gr - r) / s, -0.6, 0.6))
            dc = float(np.clip((gc - c) / s, -0.6, 0.6))
            dh = float(np.clip(np.log(max(gh, 4.0) / max(s, 4.0)), -0.9, 0.9))
            dw = float(np.clip(np.log(max(gw, 4.0) / max(s, 4.0)), -0.9, 0.9))
            box_t = np.array([dr, dc, dh, dw], dtype=np.float32)
            box_w = 1.0 if is_t > 0.5 else 0.35
        elif u < 0.66:
            # 28% partial-overlap / mislocalized negatives (directly attacks Top-25 mislocalized FPs!)
            if rng.random() < 0.50 and len(self.part_negs) > 0:
                m = self.part_negs[rng.integers(0, len(self.part_negs))]
                idx, r, c, s = int(m[0]), float(m[1]), float(m[2]), float(m[3])
            else:
                g = self.gt_pos[rng.integers(0, len(self.gt_pos))]
                idx = int(g[0])
                gr, gc, gh, gw = float(g[1]), float(g[2]), float(g[3]), float(g[4])
                base_s = max(gh, gw)
                if rng.random() < 0.65:
                    # Shifted partial crop: IoU ~ 0.15 - 0.42
                    ang = float(rng.uniform(0.0, 2.0 * np.pi))
                    dist = float(rng.uniform(0.32, 0.65)) * base_s
                    s = base_s * float(rng.uniform(0.80, 1.30))
                    r = gr + dist * np.sin(ang)
                    c = gc + dist * np.cos(ang)
                else:
                    # Wrong-scale nested/oversized crop: IoU ~ 0.18 - 0.40
                    s = base_s * (float(rng.uniform(0.45, 0.62)) if rng.random() < 0.5 else float(rng.uniform(1.55, 2.15)))
                    r = gr + float(rng.uniform(-0.18, 0.18)) * base_s
                    c = gc + float(rng.uniform(-0.18, 0.18)) * base_s
            y = 0.004
            box_t = np.zeros(4, dtype=np.float32)
            box_w = 0.0
        else:
            # 34% hard OHEM & background negatives
            if has_hard and rng.random() < 0.70:
                m = self.hard_negs[rng.integers(0, len(self.hard_negs))]
            else:
                m = self.bg_negs[rng.integers(0, len(self.bg_negs))]
            idx, r, c, s = int(m[0]), float(m[1]), float(m[2]), float(m[3])
            y = 0.004
            box_t = np.zeros(4, dtype=np.float32)
            box_w = 0.0

        do_flip = bool(rng.random() < 0.5)
        patch = crop_gray_patch(self.pack.imgs[idx], r, c, s, out_sz=48, span=1.25, flip=do_flip)
        if do_flip:
            box_t[1] = -box_t[1]
        x = self._augment(patch, rng)
        return (
            torch.from_numpy(x),
            torch.tensor(y, dtype=torch.float32),
            torch.from_numpy(box_t),
            torch.tensor(box_w, dtype=torch.float32),
        )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--init-ckpt", default="micro_v2/microv2_s_best.pt")
    ap.add_argument("--out-ckpt", default="micro_v2/microv2_s_p2ft_best.pt")
    ap.add_argument("--epochs", type=int, default=18)
    ap.add_argument("--lr", type=float, default=4e-4)
    ap.add_argument("--epoch-samples", type=int, default=160000)
    ap.add_argument("--batch-size", type=int, default=512)
    args = ap.parse_args()

    device = torch.device("cuda")
    pack = PackReader("manifest_gray640.pack", workers=10)
    gt_per_img = load_tight_boxes("tight_boxes_640.bin", pack.nimgs)
    train_mask = np.array([(i % 20) != 0 for i in range(pack.nimgs)], dtype=np.bool_)

    props = mine_stage1_props(
        pack, "./libmine.so", "facefinder",
        max_trees=240, thr_shift=-2.0, thr_start=18,
        minsize=18.0, scalefactor=1.08, top_k=80,
    )
    tr_pos, tr_part, tr_bg, va_pos, va_neg = partition_mined_proposals(props, gt_per_img, train_mask)
    gt_list = []
    for i in range(pack.nimgs):
        if not train_mask[i]:
            continue
        for row in gt_per_img[i]:
            if row[2] >= 12.0 and row[3] >= 12.0:
                gt_list.append([i, row[0], row[1], row[2], row[3], row[4]])
    gt_pos_all = np.array(gt_list, dtype=np.float32)
    va_neg_eval = va_neg[np.random.default_rng(7).choice(len(va_neg), min(60000, len(va_neg)), replace=False)]

    t_ckpt = torch.load("stage2_r48_best.pt", map_location="cpu", weights_only=True)
    t_base = Stage2ResNet48()
    t_base.load_state_dict(t_ckpt["state_dict"])
    teacher = TeacherWithFeat(t_base).to(device).eval()
    for p in teacher.parameters():
        p.requires_grad_(False)

    init = torch.load(args.init_ckpt, map_location="cpu", weights_only=True)
    base_model = MicroFaceNetV2(arch="microv2_s", teacher_feat_c=256).to(device)
    base_model.load_state_dict(init["state_dict"])
    ema_model = copy.deepcopy(base_model).eval()
    model = nn.DataParallel(base_model) if torch.cuda.device_count() > 1 else base_model

    auc0, tpr10, tpr010, miou0 = eval_val(base_model, pack, va_pos, va_neg_eval, device)
    print(f"[Init] AUC={auc0:.5f} TPR@1%={tpr10*100:.2f}% TPR@0.1%={tpr010*100:.2f}% mIoU={miou0:.4f}", flush=True)

    # Immediate Round-0 OHEM using init model
    pool = np.concatenate([tr_part, tr_bg], axis=0)
    if len(pool) > 700000:
        pool = pool[np.random.default_rng(44).choice(len(pool), 700000, replace=False)]
    lgs, _ = score_boxes_fast(base_model, pack, pool, device, batch_size=4096, workers=10)
    top_idx = np.argpartition(-lgs, 140000 - 1)[:140000]
    hard_negs = pool[top_idx].copy()
    print(f"[OHEM init] mined {len(hard_negs)} hard negs | logit>0: {int((lgs>0).sum())}", flush=True)

    ds = Pass2AwareDataset(pack, gt_pos_all, tr_pos, tr_part, tr_bg, hard_negs, epoch_samples=args.epoch_samples)
    opt = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=2e-4)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=args.epochs, eta_min=1.5e-5)
    scaler = torch.amp.GradScaler("cuda")

    best_score = tpr010 + 0.35 * tpr10 + 0.35 * miou0
    torch.save(init, args.out_ckpt)
    T = 2.0

    for ep in range(1, args.epochs + 1):
        if ep == 10:
            lgs, _ = score_boxes_fast(ema_model, pack, pool, device, batch_size=4096, workers=10)
            top_idx = np.argpartition(-lgs, 140000 - 1)[:140000]
            ds.hard_negs = pool[top_idx].copy()
            print(f"[OHEM @ ep 10] logit>0: {int((lgs>0).sum())}", flush=True)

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
                t_lg, t_bx, t_feat = teacher(x)
                t_prob_T = torch.sigmoid(t_lg / T)
                t_fn = F.normalize(t_feat.float(), dim=1)

            opt.zero_grad(set_to_none=True)
            with torch.amp.autocast("cuda", dtype=torch.float16):
                s_lg, s_bx, s_proj = model(x, return_feat=True)
                l_hard = F.binary_cross_entropy_with_logits(s_lg, y)
                l_kd = F.binary_cross_entropy_with_logits(s_lg / T, t_prob_T) * (T * T)
                l_cls = 0.65 * l_hard + 0.35 * l_kd

                w_sum = box_w.sum().clamp(min=1.0)
                l_l1 = F.smooth_l1_loss(s_bx, box_t, beta=0.08, reduction="none").sum(dim=1)
                l_giou = giou_loss_4d(s_bx, box_t)
                l_box_gt = ((l_l1 + 1.0 * l_giou) * box_w).sum() / w_sum
                pos_m = (y > 0.5).float()
                l_box_kd = (F.smooth_l1_loss(s_bx, t_bx.detach(), beta=0.1, reduction="none").sum(dim=1) * pos_m).sum() / pos_m.sum().clamp(min=1.0)
                l_box = l_box_gt + 0.30 * l_box_kd

                s_fn = F.normalize(s_proj.float(), dim=1)
                l_feat = (1.0 - (s_fn * t_fn).sum(dim=1)).mean()
                loss = l_cls + 1.8 * l_box + 0.8 * l_feat

            scaler.scale(loss).backward()
            scaler.step(opt)
            scaler.update()
            update_ema(ema_model, base_model, decay=0.998)
            lc += float(l_cls.item()); lb += float(l_box.item()); lf += float(l_feat.item()); nb += 1
        sched.step()

        auc, tpr1, tpr01, miou = eval_val(ema_model, pack, va_pos, va_neg_eval, device)
        sc = tpr01 + 0.35 * tpr1 + 0.35 * miou
        tag = ""
        if sc > best_score:
            best_score = sc
            torch.save({
                "arch": "microv2_s", "in_sz": 48,
                "nparams": init["nparams"], "macs": init["macs"],
                "state_dict": ema_model.state_dict(),
                "val_auc": auc, "val_tpr1": tpr1, "val_tpr01": tpr01, "val_miou": miou,
            }, args.out_ckpt)
            tag = " *BEST*"
        print(f"  Ep {ep:02d}/{args.epochs} ({time.time()-t_ep:.1f}s) cls={lc/nb:.4f} box={lb/nb:.4f} | "
              f"EMA AUC={auc:.5f} TPR@1%={tpr1*100:.2f}% TPR@0.1%={tpr01*100:.2f}% mIoU={miou:.4f}{tag}", flush=True)

    ckpt = torch.load(args.out_ckpt, map_location="cpu", weights_only=True)
    base_model.load_state_dict(ckpt["state_dict"])
    q_model = fold_bn_and_fake_quant_v2_int8(base_model).to(device)
    qa, qt1, qt01, qm = eval_val(q_model, pack, va_pos, va_neg_eval, device)
    print(f"  [INT8 Val] AUC={qa:.5f} TPR@1%={qt1*100:.2f}% TPR@0.1%={qt01*100:.2f}% mIoU={qm:.4f}", flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Train MicroV2-M & MicroV2-L with:
  1. Hybrid MBConv + FullRes3x3 + HardSE + Hard-Swish architecture
  2. Spatial 3x3 Feature-Map KD + Soft Logit KD + Teacher 4-D Box KD from stage2_r48_best.pt
  3. 45-epoch cosine schedule + Model EMA (decay=0.9985) + 2-round OHEM (ep 15, ep 30) + RandomErasing
  4. Automatic BN-folded INT8 evaluation on padB and padC250.
"""
import argparse
import copy
import os
import time

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.utils.data import DataLoader

from teacher_model import PackReader
from train_stage2_cnn import (
    Stage2ResNet48, Stage2Dataset, load_tight_boxes, mine_stage1_props,
    partition_mined_proposals, giou_loss_4d, score_boxes_fast, eval_val,
)
from micro_v2_models import MicroFaceNetV2, count_v2_params_and_macs, fold_bn_and_fake_quant_v2_int8
from score_stage2_crops import load_crops


class TeacherWithFeat(nn.Module):
    """Wraps Stage2ResNet48 to also return its 3x3x256 spatial feature map."""

    def __init__(self, base):
        super().__init__()
        self.base = base

    def forward(self, x):
        h = self.base.stem(x)
        h = self.base.stage1(h)
        h = self.base.stage2(h)
        h = self.base.stage3(h)
        h = self.base.stage4(h)
        feat = self.base.head_conv(h)  # (B, 256, 3, 3)
        logit = self.base.fc_cls(feat).squeeze(-1)
        box4 = self.base.fc_box(feat)
        return logit, box4, feat


class RandomErasingStage2Dataset(Stage2Dataset):
    """Adds light RandomErasing occlusion augmentation (p=0.22) on normalized patches."""

    def _augment_patch(self, patch, rng):
        x = super()._augment_patch(patch, rng)  # (1, 48, 48) in [-1, 1]
        if rng.random() < 0.22:
            eh = int(rng.integers(6, 16))
            ew = int(rng.integers(6, 16))
            ey = int(rng.integers(0, 48 - eh))
            ex = int(rng.integers(0, 48 - ew))
            val = float(rng.uniform(-0.8, 0.8))
            x[0, ey : ey + eh, ex : ex + ew] = val
        return x


@torch.no_grad()
def update_ema(ema_m, src_m, decay=0.9985):
    for ep, sp in zip(ema_m.parameters(), src_m.parameters()):
        ep.data.mul_(decay).add_(sp.data, alpha=1.0 - decay)
    for eb, sb in zip(ema_m.buffers(), src_m.buffers()):
        eb.data.copy_(sb.data)


@torch.no_grad()
def score_eval_file(model, crops_u8, out_bin, device, batch_size=4096, tta=0):
    n = len(crops_u8)
    out = np.zeros((n, 5), dtype=np.float32)
    model.eval()
    t0 = time.time()
    for s in range(0, n, batch_size):
        e = min(n, s + batch_size)
        x = torch.from_numpy(crops_u8[s:e].astype(np.float32)).to(device) * (1.0 / 127.5) - 1.0
        with torch.amp.autocast("cuda", dtype=torch.float16):
            lg, bx = model(x)
            if tta:
                lg_f, bx_f = model(torch.flip(x, dims=[3]))
                lg = 0.5 * (lg + lg_f)
                bx_f[:, 1] = -bx_f[:, 1]
                bx = 0.5 * (bx + bx_f)
        out[s:e, 0] = lg.float().cpu().numpy()
        out[s:e, 1:5] = bx.float().cpu().numpy()
    with open(out_bin, "wb") as f:
        f.write(out.tobytes())
    print(f"  Scored {n} crops (tta={tta}) in {time.time()-t0:.2f}s -> {out_bin}", flush=True)


def train_one(arch, pack, gt_pos_all, tr_pos, tr_part, tr_bg, va_pos, va_neg_eval,
              teacher, args, device):
    base_model = MicroFaceNetV2(arch=arch, teacher_feat_c=256).to(device)
    nparams, macs = count_v2_params_and_macs(base_model)
    print(f"\n================ {arch} (params={nparams:,} [{nparams/1024:.1f} KB int8], MACs={macs/1e6:.2f}M/crop) ================",
          flush=True)
    ema_model = copy.deepcopy(base_model).eval()
    model = nn.DataParallel(base_model) if torch.cuda.device_count() > 1 else base_model

    opt = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=2e-4)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=args.epochs, eta_min=2e-5)
    scaler = torch.amp.GradScaler("cuda")

    hard_negs = np.zeros((0, 4), dtype=np.float32)
    ds = RandomErasingStage2Dataset(
        pack, gt_pos_all, tr_pos, tr_part, tr_bg, hard_negs,
        epoch_samples=args.epoch_samples, seed=303 + abs(hash(arch)) % 1000,
    )

    out_ckpt = os.path.join(args.out_dir, f"{arch}_best.pt")
    best_score = -1.0
    T = 2.0
    ohem_eps = {args.ohem1 + 1, args.ohem2 + 1}

    for ep in range(1, args.epochs + 1):
        if ep in ohem_eps:
            t_m = time.time()
            pool = np.concatenate([tr_part, tr_bg], axis=0)
            if len(pool) > 700000:
                pool = pool[np.random.default_rng(ep * 17).choice(len(pool), 700000, replace=False)]
            eval_m = ema_model if ep > 15 else model
            lgs, _ = score_boxes_fast(eval_m, pack, pool, device, batch_size=4096, workers=10)
            k_keep = min(140000, len(pool))
            top_idx = np.argpartition(-lgs, k_keep - 1)[:k_keep]
            ds.hard_negs = pool[top_idx].copy()
            print(f"  [OHEM @ ep {ep}] {len(pool)} negs in {time.time()-t_m:.1f}s | logit>0: {int((lgs>0).sum())} | min_top={lgs[top_idx].min():.2f}", flush=True)

        ds.epoch = ep
        dl = DataLoader(ds, batch_size=args.batch_size, shuffle=False, num_workers=10, pin_memory=True)
        model.train()
        t_ep = time.time()
        lc_sum, lb_sum, lf_sum, nb = 0.0, 0.0, 0.0, 0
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
                y_sm = y * 0.985 + (1.0 - y) * 0.005
                l_hard = F.binary_cross_entropy_with_logits(s_lg, y_sm)
                l_kd = F.binary_cross_entropy_with_logits(s_lg / T, t_prob_T) * (T * T)
                l_cls = 0.50 * l_hard + 0.50 * l_kd

                w_sum = box_w.sum().clamp(min=1.0)
                l_l1 = F.smooth_l1_loss(s_bx, box_t, beta=0.1, reduction="none").sum(dim=1)
                l_giou = giou_loss_4d(s_bx, box_t)
                l_box_gt = ((l_l1 + 0.8 * l_giou) * box_w).sum() / w_sum
                pos_sum = y.sum().clamp(min=1.0)
                l_box_kd = (F.smooth_l1_loss(s_bx, t_bx.detach(), beta=0.1, reduction="none").sum(dim=1) * y).sum() / pos_sum
                l_box = l_box_gt + 0.40 * l_box_kd

                # Spatial 3x3 Feature-Map KD (cosine + SmoothL1 over normalized channels)
                s_fn = F.normalize(s_proj.float(), dim=1)
                l_feat = (1.0 - (s_fn * t_fn).sum(dim=1)).mean()

                loss = l_cls + 1.5 * l_box + 1.2 * l_feat

            scaler.scale(loss).backward()
            scaler.step(opt)
            scaler.update()
            # Update EMA after warmup (ep >= 3)
            if ep >= 3:
                update_ema(ema_model, base_model, decay=0.9985)
            else:
                ema_model.load_state_dict(base_model.state_dict())

            lc_sum += float(l_cls.item())
            lb_sum += float(l_box.item())
            lf_sum += float(l_feat.item())
            nb += 1
        sched.step()

        # Evaluate EMA model on validation every epoch (or raw in ep 1-2)
        eval_net = ema_model if ep >= 4 else base_model
        auc, tpr1, tpr01, miou = eval_val(eval_net, pack, va_pos, va_neg_eval, device)
        sc = tpr01 + 0.35 * tpr1 + 0.25 * miou
        tag = ""
        if sc > best_score:
            best_score = sc
            torch.save({
                "arch": arch, "in_sz": base_model.in_sz,
                "nparams": nparams, "macs": macs,
                "state_dict": eval_net.state_dict(),
                "val_auc": auc, "val_tpr1": tpr1, "val_tpr01": tpr01, "val_miou": miou,
            }, out_ckpt)
            tag = " *BEST*"
        if ep <= 5 or ep % 2 == 0 or tag:
            print(f"  Ep {ep:02d}/{args.epochs} ({time.time()-t_ep:.1f}s) cls={lc_sum/nb:.4f} box={lb_sum/nb:.4f} feat={lf_sum/nb:.4f} | "
                  f"EMA val AUC={auc:.5f} TPR@1%={tpr1*100:.2f}% TPR@0.1%={tpr01*100:.2f}% mIoU={miou:.4f}{tag}",
                  flush=True)

    ckpt = torch.load(out_ckpt, map_location="cpu", weights_only=True)
    base_model.load_state_dict(ckpt["state_dict"])
    q_model = fold_bn_and_fake_quant_v2_int8(base_model).to(device)
    q_auc, q_tpr1, q_tpr01, q_miou = eval_val(q_model, pack, va_pos, va_neg_eval, device)
    print(f"  [INT8 BN-Folded Val] AUC={q_auc:.5f} TPR@1%={q_tpr1*100:.2f}% TPR@0.1%={q_tpr01*100:.2f}% mIoU={q_miou:.4f}", flush=True)
    return base_model, q_model


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pack", default="manifest_gray640.pack")
    ap.add_argument("--tight-boxes", default="tight_boxes_640.bin")
    ap.add_argument("--teacher-ckpt", default="stage2_r48_best.pt")
    ap.add_argument("--libmine", default="./libmine.so")
    ap.add_argument("--cascade", default="facefinder")
    ap.add_argument("--archs", default="microv2_m,microv2_l")
    ap.add_argument("--epochs", type=int, default=45)
    ap.add_argument("--ohem1", type=int, default=15)
    ap.add_argument("--ohem2", type=int, default=30)
    ap.add_argument("--epoch-samples", type=int, default=180000)
    ap.add_argument("--batch-size", type=int, default=512)
    ap.add_argument("--lr", type=float, default=2.0e-3)
    ap.add_argument("--out-dir", default="micro_v2")
    ap.add_argument("--eval-dir", default="eval_cache_v2")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    device = torch.device("cuda")

    t0 = time.time()
    pack = PackReader(args.pack, workers=10)
    print(f"Loaded {pack.nimgs} imgs in {time.time()-t0:.2f}s", flush=True)
    gt_per_img = load_tight_boxes(args.tight_boxes, pack.nimgs)
    train_mask = np.array([(i % 20) != 0 for i in range(pack.nimgs)], dtype=np.bool_)

    props = mine_stage1_props(
        pack, args.libmine, args.cascade,
        max_trees=240, thr_shift=-2.0, thr_start=18,
        minsize=18.0, scalefactor=1.08, top_k=80,
    )
    tr_pos, tr_part, tr_bg, va_pos, va_neg = partition_mined_proposals(props, gt_per_img, train_mask)
    print(f"Mined train: pos={len(tr_pos)} part={len(tr_part)} bg={len(tr_bg)} | val: pos={len(va_pos)} neg={len(va_neg)}", flush=True)

    gt_list = []
    for i in range(pack.nimgs):
        if not train_mask[i]:
            continue
        for row in gt_per_img[i]:
            if row[2] >= 12.0 and row[3] >= 12.0:
                gt_list.append((i, row[0], row[1], row[2], row[3], row[4]))
    gt_pos_all = np.array(gt_list, dtype=np.float32)

    rng_v = np.random.default_rng(123)
    va_neg_eval = va_neg[rng_v.choice(len(va_neg), 40000, replace=False)] if len(va_neg) > 40000 else va_neg

    t_ckpt = torch.load(args.teacher_ckpt, map_location="cpu", weights_only=True)
    t_base = Stage2ResNet48(width=t_ckpt.get("width", 64)).to(device)
    t_base.load_state_dict(t_ckpt["state_dict"])
    t_base.eval()
    for p in t_base.parameters():
        p.requires_grad_(False)
    t_wrap = TeacherWithFeat(t_base)
    teacher = nn.DataParallel(t_wrap) if torch.cuda.device_count() > 1 else t_wrap

    eval_sets = {}
    for name in ("padB_crops.t92", "padC250_crops.t92"):
        p = os.path.join(args.eval_dir, name)
        if os.path.exists(p):
            eval_sets[name.replace("_crops.t92", "")] = load_crops(p)
            print(f"Pre-loaded eval set {name}: {len(eval_sets[name.replace('_crops.t92', '')])} crops", flush=True)

    for arch in [a.strip() for a in args.archs.split(",") if a.strip()]:
        fp_m, q8_m = train_one(arch, pack, gt_pos_all, tr_pos, tr_part, tr_bg, va_pos, va_neg_eval,
                               teacher, args, device)
        for ename, arr in eval_sets.items():
            score_eval_file(fp_m, arr, os.path.join(args.out_dir, f"{ename}_{arch}_fp32_t0.bin"), device, tta=0)
            score_eval_file(q8_m, arr, os.path.join(args.out_dir, f"{ename}_{arch}_int8_t0.bin"), device, tta=0)
            if ename == "padB":
                score_eval_file(q8_m, arr, os.path.join(args.out_dir, f"{ename}_{arch}_int8_t1.bin"), device, tta=1)


if __name__ == "__main__":
    main()

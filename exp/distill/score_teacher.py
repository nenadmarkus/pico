#!/usr/bin/env python3
"""Fast GPU scorer for FaceTeacherCNN (single-shot or persistent --server mode).

Input binary format:
  int32 count
  count x struct { int32 iind, r, c, s, flip; }   (20 bytes/sample)
Output binary format:
  count x float32 teacher_logit                   (4 bytes/sample)
"""
import argparse
import os
import struct
import sys
import time

import numpy as np
import torch
from torch.utils.data import Dataset, DataLoader

from teacher_model import FaceTeacherCNN, PackReader, crop_gray_patch


class QueryDataset(Dataset):
    def __init__(self, pack, q_arr):
        self.pack = pack
        self.q = q_arr  # (N, 5): iind, r, c, s, flip

    def __len__(self):
        return len(self.q)

    def __getitem__(self, i):
        idx, r, c, s, fl = self.q[i]
        patch = crop_gray_patch(self.pack.imgs[int(idx)], float(r), float(c), float(s),
                                out_sz=48, span=1.25, flip=bool(fl))
        x = (patch * (1.0 / 127.5) - 1.0).astype(np.float32)[None, :, :]
        return torch.from_numpy(x)


@torch.no_grad()
def score_queries(model, pack, q_arr, device, batch_size=2048, workers=6, out_emb=None):
    ds = QueryDataset(pack, q_arr)
    dl = DataLoader(ds, batch_size=batch_size, shuffle=False, num_workers=workers, pin_memory=True)
    logits_list = []
    embs_list = [] if out_emb else None
    for x in dl:
        x = x.to(device, non_blocking=True)
        with torch.amp.autocast("cuda", dtype=torch.float16):
            if out_emb:
                lg, _, h = model(x, return_emb=True)
                embs_list.append(h.half().cpu().numpy())
            else:
                lg, _ = model(x)
        logits_list.append(lg.float().cpu().numpy())
    logits = np.concatenate(logits_list, axis=0).astype(np.float32)
    embs = np.concatenate(embs_list, axis=0) if out_emb else None
    return logits, embs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pack", required=True)
    ap.add_argument("--ckpt", required=True)
    ap.add_argument("--in-bin", default=None)
    ap.add_argument("--out-bin", default=None)
    ap.add_argument("--out-emb", default=None)
    ap.add_argument("--batch-size", type=int, default=2048)
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--server", action="store_true", help="Read 'in_path out_path' lines from stdin")
    args = ap.parse_args()

    t0 = time.time()
    pack = PackReader(args.pack, workers=args.workers)
    ckpt = torch.load(args.ckpt, map_location="cpu", weights_only=True)
    device = torch.device("cuda")
    model = FaceTeacherCNN(emb_dim=ckpt.get("emb_dim", 16)).to(device)
    model.load_state_dict(ckpt["state_dict"])
    model.eval()
    print(f"Teacher ready (val_auc={ckpt.get('val_auc', 0):.5f}) in {time.time()-t0:.2f}s", file=sys.stderr, flush=True)

    def handle(in_p, out_p, emb_p=None):
        ts = time.time()
        with open(in_p, "rb") as f:
            n = struct.unpack("<i", f.read(4))[0]
            q = np.frombuffer(f.read(n * 20), dtype=np.int32).reshape(n, 5).copy()
        logits, embs = score_queries(model, pack, q, device, args.batch_size, args.workers, out_emb=emb_p)
        with open(out_p, "wb") as f:
            f.write(logits.tobytes())
        if emb_p and embs is not None:
            with open(emb_p, "wb") as f:
                f.write(embs.tobytes())
        print(f"Scored {n} crops in {time.time()-ts:.2f}s (mean_p={float(1/(1+np.exp(-np.clip(logits,-30,30))).mean()):.3f})",
              file=sys.stderr, flush=True)

    if args.server:
        for line in sys.stdin:
            parts = line.strip().split()
            if not parts:
                continue
            if parts[0] == "QUIT":
                break
            handle(parts[0], parts[1], parts[2] if len(parts) > 2 else None)
            print("OK", flush=True)
    else:
        handle(args.in_bin, args.out_bin, args.out_emb)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Score FDDB Stage-1 crops (.u8.gz or .j92) with Stage2ResNet48.
Outputs N x 5 float32: [logit, dr/s, dc/s, dlog_h, dlog_w]."""
import argparse
import gzip
import io
import struct
import time

import numpy as np
from PIL import Image
import torch
from train_stage2_cnn import Stage2ResNet48


def load_crops(path):
    if path.endswith(".t92"):
        with open(path, "rb") as f:
            n, ntiles = struct.unpack("<II", f.read(8))
            arr = np.empty((n, 1, 48, 48), dtype=np.uint8)
            idx = 0
            for _ in range(ntiles):
                cnt, l = struct.unpack("<II", f.read(8))
                img = np.asarray(Image.open(io.BytesIO(f.read(l))), dtype=np.uint8)
                # 64 x 64 grid of 48 x 48 crops = 3072 x 3072
                grid = img.reshape(64, 48, 64, 48).transpose(0, 2, 1, 3).reshape(4096, 48, 48)
                arr[idx : idx + cnt, 0] = grid[:cnt]
                idx += cnt
        return arr
    if path.endswith(".j92"):
        with open(path, "rb") as f:
            n = struct.unpack("<I", f.read(4))[0]
            arr = np.empty((n, 1, 48, 48), dtype=np.uint8)
            for i in range(n):
                l = struct.unpack("<I", f.read(4))[0]
                arr[i, 0] = np.asarray(Image.open(io.BytesIO(f.read(l))), dtype=np.uint8)
        return arr
    with gzip.open(path, "rb") as f:
        raw = f.read()
    return np.frombuffer(raw, dtype=np.uint8).reshape(-1, 1, 48, 48)


@torch.no_grad()
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", required=True)
    ap.add_argument("--crops", required=True)
    ap.add_argument("--out-bin", required=True)
    ap.add_argument("--batch-size", type=int, default=2048)
    ap.add_argument("--tta", type=int, default=1)
    args = ap.parse_args()

    t0 = time.time()
    arr = load_crops(args.crops)
    n = len(arr)

    ckpt = torch.load(args.ckpt, map_location="cpu", weights_only=True)
    device = torch.device("cuda")
    model = Stage2ResNet48(width=ckpt.get("width", 64)).to(device)
    model.load_state_dict(ckpt["state_dict"])
    model.eval()

    out = np.zeros((n, 5), dtype=np.float32)
    t1 = time.time()
    for s in range(0, n, args.batch_size):
        e = min(n, s + args.batch_size)
        x = torch.from_numpy(arr[s:e].astype(np.float32)).to(device) * (1.0 / 127.5) - 1.0
        with torch.amp.autocast("cuda", dtype=torch.float16):
            lg, bx = model(x)
            if args.tta:
                lg_f, bx_f = model(torch.flip(x, dims=[3]))
                lg = 0.5 * (lg + lg_f)
                bx_f[:, 1] = -bx_f[:, 1]  # flip negates dc
                bx = 0.5 * (bx + bx_f)
        out[s:e, 0] = lg.float().cpu().numpy()
        out[s:e, 1:5] = bx.float().cpu().numpy()

    with open(args.out_bin, "wb") as f:
        f.write(out.tobytes())
    print(f"Scored {n} crops (tta={args.tta}) in {time.time()-t1:.2f}s GPU ({time.time()-t0:.2f}s total) -> {args.out_bin}")


if __name__ == "__main__":
    main()

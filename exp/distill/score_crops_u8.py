#!/usr/bin/env python3
"""Score a gzipped flat uint8 file of N x 48 x 48 grayscale crops on GPU with FaceTeacherCNN.
Outputs N x 4 float32: [logit, dr/s, dc/s, dlog_s] (optionally averaged with hflip TTA)."""
import argparse
import gzip
import io
import struct
import time
import numpy as np
from PIL import Image
import torch
from teacher_model import FaceTeacherCNN


def load_crops(path):
    if path.endswith(".j92"):
        with open(path, "rb") as f:
            n = struct.unpack("<I", f.read(4))[0]
            arr = np.empty((n, 1, 48, 48), dtype=np.uint8)
            for i in range(n):
                l = struct.unpack("<I", f.read(4))[0]
                buf = f.read(l)
                arr[i, 0] = np.asarray(Image.open(io.BytesIO(buf)), dtype=np.uint8)
        return arr
    with gzip.open(path, "rb") as f:
        raw = f.read()
    return np.frombuffer(raw, dtype=np.uint8).reshape(-1, 1, 48, 48)


@torch.no_grad()
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", required=True)
    ap.add_argument("--crops-gz", required=True)
    ap.add_argument("--out-bin", required=True)
    ap.add_argument("--batch-size", type=int, default=2048)
    ap.add_argument("--tta", type=int, default=1)
    args = ap.parse_args()

    t0 = time.time()
    arr = load_crops(args.crops_gz)
    n = len(arr)

    ckpt = torch.load(args.ckpt, map_location="cpu", weights_only=True)
    device = torch.device("cuda")
    model = FaceTeacherCNN(emb_dim=ckpt.get("emb_dim", 16)).to(device)
    model.load_state_dict(ckpt["state_dict"])
    model.eval()

    out = np.zeros((n, 4), dtype=np.float32)
    t1 = time.time()
    for s in range(0, n, args.batch_size):
        e = min(n, s + args.batch_size)
        x = torch.from_numpy(arr[s:e].astype(np.float32)).to(device)
        x = x * (1.0 / 127.5) - 1.0
        with torch.amp.autocast("cuda", dtype=torch.float16):
            lg, bx = model(x)
            if args.tta:
                lg_f, bx_f = model(torch.flip(x, dims=[3]))
                lg = 0.5 * (lg + lg_f)
                # Flip negates dc (index 1)
                bx_f[:, 1] = -bx_f[:, 1]
                bx = 0.5 * (bx + bx_f)
        out[s:e, 0] = lg.float().cpu().numpy()
        out[s:e, 1:4] = bx.float().cpu().numpy()

    with open(args.out_bin, "wb") as f:
        f.write(out.tobytes())
    print(f"Scored {n} crops (tta={args.tta}) in {time.time()-t1:.2f}s GPU ({time.time()-t0:.2f}s total) -> {args.out_bin}")


if __name__ == "__main__":
    main()

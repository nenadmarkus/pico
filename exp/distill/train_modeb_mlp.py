#!/usr/bin/env python3
"""Train a tiny 17 -> 32 -> 1 SiLU MLP (<600 MACs, ~2.6 KB) on summed 16-D tree embeddings
+ log1p(cascade_score) using pure numpy (runs locally in ~3 seconds, zero GPU needed)."""
import struct
import sys
import numpy as np


def silu(x):
    s = 1.0 / (1.0 + np.exp(-np.clip(x, -30.0, 30.0)))
    return x * s, s


def main():
    if len(sys.argv) < 3:
        print("Usage: train_modeb_mlp.py <feats.bin> <out_mlp.bin>")
        sys.exit(1)
    with open(sys.argv[1], "rb") as f:
        n = struct.unpack("<i", f.read(4))[0]
        arr = np.frombuffer(f.read(n * 18 * 4), dtype=np.float32).reshape(n, 18).copy()

    y = arr[:, 0].astype(np.float64)
    X_raw = arr[:, 1:18].astype(np.float64)  # 17 dims: [log1p(q), h[0..15]]
    rng = np.random.default_rng(42)
    perm = rng.permutation(n)
    nv = n // 10
    vi, ti = perm[:nv], perm[nv:]

    mean = X_raw[ti].mean(axis=0)
    std = np.maximum(X_raw[ti].std(axis=0), 1e-5)
    X_tr = (X_raw[ti] - mean) / std
    y_tr = y[ti]
    X_va = (X_raw[vi] - mean) / std
    y_va = y[vi]

    # Balanced class weights
    n_pos = max(1.0, y_tr.sum())
    n_neg = max(1.0, len(y_tr) - n_pos)
    w_pos = 0.5 / n_pos
    w_neg = 0.5 / n_neg

    D, H = 17, 32
    W1 = rng.normal(0.0, np.sqrt(2.0 / D), (D, H))
    b1 = np.zeros(H)
    W2 = rng.normal(0.0, np.sqrt(2.0 / H), (H,))
    b2 = 0.0

    # Adam optimizer
    params = [W1, b1, W2, np.array([b2])]
    m = [np.zeros_like(p) for p in params]
    v = [np.zeros_like(p) for p in params]
    lr = 5e-3
    wd = 1e-3
    bs = 2048
    step = 0
    best_loss = 1e9
    best_p = None

    for ep in range(1, 36):
        idx = rng.permutation(len(X_tr))
        for start in range(0, len(X_tr), bs):
            bi = idx[start : start + bs]
            xb, yb = X_tr[bi], y_tr[bi]
            wb = np.where(yb > 0.5, w_pos, w_neg) * len(X_tr) / len(bi)
            z1 = xb @ params[0] + params[1]
            a1, s1 = silu(z1)
            z2 = a1 @ params[2] + params[3][0]
            p = 1.0 / (1.0 + np.exp(-np.clip(z2, -30.0, 30.0)))
            dz2 = (p - yb) * wb
            gW2 = a1.T @ dz2 + wd * params[2]
            gb2 = np.array([dz2.sum()])
            da1 = np.outer(dz2, params[2])
            dz1 = da1 * (s1 * (1.0 + z1 * (1.0 - s1)))
            gW1 = xb.T @ dz1 + wd * params[0]
            gb1 = dz1.sum(axis=0)
            grads = [gW1, gb1, gW2, gb2]
            step += 1
            lr_cur = lr * 0.5 * (1.0 + np.cos(np.pi * ep / 36.0))
            for k in range(4):
                m[k] = 0.9 * m[k] + 0.1 * grads[k]
                v[k] = 0.999 * v[k] + 0.001 * (grads[k] ** 2)
                mh = m[k] / (1.0 - 0.9 ** step)
                vh = v[k] / (1.0 - 0.999 ** step)
                params[k] -= lr_cur * mh / (np.sqrt(vh) + 1e-8)

        # Val loss & AUC
        z1v = X_va @ params[0] + params[1]
        a1v, _ = silu(z1v)
        z2v = a1v @ params[2] + params[3][0]
        lv = float(np.mean(np.logaddexp(0.0, z2v) - y_va * z2v))
        if lv < best_loss:
            best_loss = lv
            best_p = [p.copy() for p in params]

    # Compare baseline log1p(q) AUC vs MLP AUC on internal val
    def calc_auc(sc, yt):
        o = np.argsort(-sc)
        ys = yt[o]
        tp = np.cumsum(ys) / max(1.0, ys.sum())
        fp = np.cumsum(1.0 - ys) / max(1.0, (1.0 - ys).sum())
        return float(np.trapezoid(tp, fp))

    auc_q = calc_auc(X_raw[vi, 0], y_va)
    z1v = X_va @ best_p[0] + best_p[1]
    a1v, _ = silu(z1v)
    z2v = a1v @ best_p[2] + best_p[3][0]
    auc_mlp = calc_auc(z2v, y_va)
    print(f"Mode B MLP (17->32->1, 609 params): val_loss={best_loss:.4f} | val AUC q-only={auc_q:.5f} -> MLP={auc_mlp:.5f}")

    # Save binary: int32 D=17, H=32, mean[17], std[17], W1[17*32], b1[32], W2[32], b2[1]
    with open(sys.argv[2], "wb") as f:
        f.write(struct.pack("<ii", D, H))
        f.write(mean.astype(np.float32).tobytes())
        f.write(std.astype(np.float32).tobytes())
        f.write(best_p[0].astype(np.float32).tobytes())
        f.write(best_p[1].astype(np.float32).tobytes())
        f.write(best_p[2].astype(np.float32).tobytes())
        f.write(struct.pack("<f", float(best_p[3][0])))
    print(f"Saved {sys.argv[2]}")


if __name__ == "__main__":
    main()

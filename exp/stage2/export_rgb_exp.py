#!/usr/bin/env python3
"""Exp 4.4A experimental RGB MicroV2-S exporter (strictly in exp/, NOT tools/)."""
import argparse
import struct
import numpy as np
import torch

from export_picocnn import fold_conv_bn, fold_lin_bn, pack_q8_layer
from micro_v2_models import MicroFaceNetV2
from train_micro_v2_rgb import make_microv2_rgb


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", default="micro_v2_rgb/microv2_s_rgb_best.pt")
    ap.add_argument("--out", default="micro_v2_rgb/microv2_s_rgb.pcnn3")
    args = ap.parse_args()

    ckpt = torch.load(args.ckpt, map_location="cpu", weights_only=True)
    m = make_microv2_rgb("microv2_s").eval()
    m.load_state_dict(ckpt["state_dict"], strict=True)

    in_sz, stem_c, mb_spec, res_spec, box_hid = MicroFaceNetV2.CONFIGS["microv2_s"]
    nblocks = len(mb_spec) + len(res_spec)
    grid_sz = m.grid_sz
    buf = bytearray()
    buf.extend(struct.pack("<IIiiiiii", 0x50434E4E, 2, in_sz, stem_c, nblocks, grid_sz, box_hid, 3))

    c = stem_c
    for cout, exp_c, st in mb_spec:
        buf.extend(struct.pack("<iiii", 0, c, cout, (exp_c & 0xFFFF) | (st << 16)))
        c = cout
    for idx, (cout, st) in enumerate(res_spec):
        blk = m.res_blocks[idx]
        se_hid = blk.se.fc1.out_features if blk.se is not None else 0
        buf.extend(struct.pack("<iiii", 1, c, cout, (st & 0xFF) | (se_hid << 8)))
        c = cout

    # RGB Stem Conv3x3(3 -> stem_c, s=2): spatial-then-channel (stem_c, 9 * 3 = 27)
    w_s, b_s = fold_conv_bn(m.stem_conv, m.stem_bn)
    pack_q8_layer(buf, np.ascontiguousarray(w_s.transpose(0, 2, 3, 1)).reshape(stem_c, 27), b_s, transpose_w=False)

    for blk in m.mb_blocks:
        w1, b1 = fold_conv_bn(blk.pw_exp, blk.bn1)
        pack_q8_layer(buf, w1.reshape(w1.shape[0], w1.shape[1]), b1, transpose_w=False)
        w2, b2 = fold_conv_bn(blk.dw, blk.bn2)
        pack_q8_layer(buf, w2.reshape(w2.shape[0], 9), b2, transpose_w=True)
        w3, b3 = fold_conv_bn(blk.pw_proj, blk.bn3)
        pack_q8_layer(buf, w3.reshape(w3.shape[0], w3.shape[1]), b3, transpose_w=False)

    for blk in m.res_blocks:
        w1, b1 = fold_conv_bn(blk.conv1, blk.bn1)
        pack_q8_layer(buf, np.ascontiguousarray(w1.transpose(0, 2, 3, 1)).reshape(w1.shape[0], -1), b1, transpose_w=False)
        w2, b2 = fold_conv_bn(blk.conv2, blk.bn2)
        pack_q8_layer(buf, np.ascontiguousarray(w2.transpose(0, 2, 3, 1)).reshape(w2.shape[0], -1), b2, transpose_w=False)
        if blk.short is not None:
            ws, bs = fold_conv_bn(blk.short, blk.bn_s)
            pack_q8_layer(buf, ws.reshape(ws.shape[0], ws.shape[1]), bs, transpose_w=False)
        if blk.se is not None:
            ws1, bs1 = fold_lin_bn(blk.se.fc1, None)
            pack_q8_layer(buf, ws1, bs1, transpose_w=False)
            ws2, bs2 = fold_lin_bn(blk.se.fc2, None)
            pack_q8_layer(buf, ws2, bs2, transpose_w=False)

    wc, bc = fold_lin_bn(m.fc_cls, None)
    pack_q8_layer(buf, wc, bc, transpose_w=False)
    wb0, bb0 = fold_lin_bn(m.fc_box0, m.bn_box0)
    wb0 = np.ascontiguousarray(wb0.reshape(box_hid, c, grid_sz, grid_sz).transpose(0, 2, 3, 1)).reshape(box_hid, -1)
    pack_q8_layer(buf, wb0, bb0, transpose_w=False)
    wb1, bb1 = fold_lin_bn(m.fc_box1, None)
    pack_q8_layer(buf, wb1, bb1, transpose_w=False)

    with open(args.out, "wb") as f:
        f.write(buf)
    print(f"Exported RGB MicroV2-S -> {args.out} ({len(buf):,} bytes = {len(buf)/1024:.1f} KB)")


if __name__ == "__main__":
    main()

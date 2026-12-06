#!/usr/bin/env python3
"""Export a trained MicroFaceNet PyTorch checkpoint into the compact, BN-folded
per-channel INT8 .pcnn binary format consumed by tools/picocnn.h.

Binary layout (.pcnn, little-endian, 4-byte aligned):
  Header (32 bytes, 8 x int32):
    uint32 magic   = 0x50434E4E ("PCNN")
    uint32 version = 1
    int32  in_sz   (24, 32, or 48)
    int32  stem_c
    int32  nblocks
    int32  grid_sz (2 or 3)
    int32  box_hid
    int32  reserved = 0
  Block table (nblocks x 3 x int32): [cin, cout, stride]
  Weights (each tensor padded to 4-byte boundary):
    - stem Conv3x3:   bias[stem_c], scale[stem_c], int8 w[stem_c, 9]
    - for each block:
        dw Conv3x3:   bias[cin], scale[cin], int8 w[9, cin]   (kernel-major for HWC vectorization!)
        pw Conv1x1:   bias[cout], scale[cout], int8 w[cout, cin]
    - fc_cls:         bias[1], scale[1], int8 w[1, out_c]
    - fc_box0:        bias[box_hid], scale[box_hid], int8 w[box_hid, grid*grid*out_c] (HWC order!)
    - fc_box1:        bias[4], scale[4], int8 w[4, box_hid]
"""
import argparse
import os
import struct
import sys
import numpy as np
import torch
import torch.nn as nn

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from micro_models import MicroFaceNet
try:
    from micro_v2_models import MicroFaceNetV2
except ImportError:
    MicroFaceNetV2 = None


def fold_conv_bn(conv, bn):
    w = conv.weight.detach().float().cpu().numpy()
    b = conv.bias.detach().float().cpu().numpy() if conv.bias is not None else np.zeros(conv.out_channels, dtype=np.float32)
    gamma = bn.weight.detach().float().cpu().numpy()
    beta = bn.bias.detach().float().cpu().numpy()
    mean = bn.running_mean.detach().float().cpu().numpy()
    var = bn.running_var.detach().float().cpu().numpy()
    inv_std = gamma / np.sqrt(var + bn.eps)
    w_f = w * inv_std.reshape(-1, 1, 1, 1)
    b_f = (b - mean) * inv_std + beta
    return w_f.astype(np.float32), b_f.astype(np.float32)


def fold_lin_bn(lin, bn=None):
    w = lin.weight.detach().float().cpu().numpy()
    b = lin.bias.detach().float().cpu().numpy() if lin.bias is not None else np.zeros(lin.out_features, dtype=np.float32)
    if bn is not None:
        gamma = bn.weight.detach().float().cpu().numpy()
        beta = bn.bias.detach().float().cpu().numpy()
        mean = bn.running_mean.detach().float().cpu().numpy()
        var = bn.running_var.detach().float().cpu().numpy()
        inv_std = gamma / np.sqrt(var + bn.eps)
        w = w * inv_std.reshape(-1, 1)
        b = (b - mean) * inv_std + beta
    return w.astype(np.float32), b.astype(np.float32)


def pack_q8_layer(out_buf, w_2d, bias, transpose_w=False):
    """Quantize w_2d (cout, fan_in) per output channel to int8 [-127, 127].
    If transpose_w=True (used for DWConv3x3), stores int8 array transposed as (fan_in, cout)."""
    cout = w_2d.shape[0]
    assert bias.shape == (cout,)
    max_abs = np.maximum(np.max(np.abs(w_2d), axis=1), 1e-8).astype(np.float32)
    scale = (max_abs / 127.0).astype(np.float32)
    q = np.clip(np.round(w_2d / scale[:, None]), -127.0, 127.0).astype(np.int8)
    if transpose_w:
        q = np.ascontiguousarray(q.T)
    else:
        q = np.ascontiguousarray(q)
    out_buf.extend(bias.astype("<f4").tobytes())
    out_buf.extend(scale.astype("<f4").tobytes())
    raw = q.tobytes()
    out_buf.extend(raw)
    pad = (-len(raw)) & 3
    if pad:
        out_buf.extend(b"\x00" * pad)


def export_v2(ckpt, ckpt_path, out_path):
    arch = ckpt["arch"]
    m = MicroFaceNetV2(arch=arch)
    m.load_state_dict(ckpt["state_dict"])
    m.eval()

    in_sz, stem_c, mb_spec, res_spec, box_hid = MicroFaceNetV2.CONFIGS[arch]
    nblocks = len(mb_spec) + len(res_spec)
    grid_sz = m.grid_sz
    buf = bytearray()
    buf.extend(struct.pack("<IIiiiiii", 0x50434E4E, 2, in_sz, stem_c, nblocks, grid_sz, box_hid, 0))

    # v2 Block descriptor table: nblocks x {int32 kind, cin, cout, param}
    #   kind=0 (MBConv): param = exp_c | (stride << 16)
    #   kind=1 (Res3x3): param = stride | (se_hid << 8)
    c = stem_c
    for cout, exp_c, st in mb_spec:
        buf.extend(struct.pack("<iiii", 0, c, cout, (exp_c & 0xFFFF) | (st << 16)))
        c = cout
    for idx, (cout, st) in enumerate(res_spec):
        blk = m.res_blocks[idx]
        se_hid = blk.se.fc1.out_features if blk.se is not None else 0
        buf.extend(struct.pack("<iiii", 1, c, cout, (st & 0xFF) | (se_hid << 8)))
        c = cout

    # Stem Conv3x3(1 -> stem_c, s=2)
    w_s, b_s = fold_conv_bn(m.stem_conv, m.stem_bn)
    pack_q8_layer(buf, w_s.reshape(stem_c, 9), b_s, transpose_w=False)

    # MBConv blocks
    for blk in m.mb_blocks:
        w1, b1 = fold_conv_bn(blk.pw_exp, blk.bn1)
        pack_q8_layer(buf, w1.reshape(w1.shape[0], w1.shape[1]), b1, transpose_w=False)
        w2, b2 = fold_conv_bn(blk.dw, blk.bn2)
        pack_q8_layer(buf, w2.reshape(w2.shape[0], 9), b2, transpose_w=True)
        w3, b3 = fold_conv_bn(blk.pw_proj, blk.bn3)
        pack_q8_layer(buf, w3.reshape(w3.shape[0], w3.shape[1]), b3, transpose_w=False)

    # FullRes3x3 + HardSE blocks: Conv3x3 weights transposed to [cout, 3, 3, cin] -> [cout, 9*cin] for HWC!
    for blk in m.res_blocks:
        w1, b1 = fold_conv_bn(blk.conv1, blk.bn1)  # (cout, cin, 3, 3)
        w1_hwc = w1.transpose(0, 2, 3, 1).reshape(w1.shape[0], -1)
        pack_q8_layer(buf, w1_hwc, b1, transpose_w=False)

        w2, b2 = fold_conv_bn(blk.conv2, blk.bn2)
        w2_hwc = w2.transpose(0, 2, 3, 1).reshape(w2.shape[0], -1)
        pack_q8_layer(buf, w2_hwc, b2, transpose_w=False)

        if blk.short is not None:
            ws, bs = fold_conv_bn(blk.short, blk.bn_s)
            pack_q8_layer(buf, ws.reshape(ws.shape[0], ws.shape[1]), bs, transpose_w=False)

        if blk.se is not None:
            w_se1, b_se1 = fold_lin_bn(blk.se.fc1)
            pack_q8_layer(buf, w_se1, b_se1, transpose_w=False)
            w_se2, b_se2 = fold_lin_bn(blk.se.fc2)
            pack_q8_layer(buf, w_se2, b_se2, transpose_w=False)

    # Heads
    w_c, b_c = fold_lin_bn(m.fc_cls)
    pack_q8_layer(buf, w_c, b_c, transpose_w=False)

    w_b0, b_b0 = fold_lin_bn(m.fc_box0, m.bn_box0)
    w_b0_hwc = w_b0.reshape(box_hid, m.out_c, grid_sz, grid_sz).transpose(0, 2, 3, 1).reshape(box_hid, -1)
    pack_q8_layer(buf, w_b0_hwc, b_b0, transpose_w=False)

    w_b1, b_b1 = fold_lin_bn(m.fc_box1)
    pack_q8_layer(buf, w_b1, b_b1, transpose_w=False)

    with open(out_path, "wb") as f:
        f.write(buf)
    print(f"Exported v2 {arch:10s} ({ckpt_path}) -> {out_path} ({len(buf):,} bytes = {len(buf)/1024:.1f} KB)")


def export_ckpt(ckpt_path, out_path):
    ckpt = torch.load(ckpt_path, map_location="cpu", weights_only=True)
    arch = ckpt["arch"]
    if MicroFaceNetV2 is not None and arch in MicroFaceNetV2.CONFIGS:
        export_v2(ckpt, ckpt_path, out_path)
        return
    m = MicroFaceNet(arch=arch)
    sd = ckpt["state_dict"]
    if "fc_box.1.running_mean" not in sd:
        # v1 checkpoint without BatchNorm1d inside fc_box
        in_sz, stem_c, spec, grid_sz, box_hid = MicroFaceNet.CONFIGS[arch]
        m.fc_box = nn.Sequential(
            nn.Linear(m.out_c * grid_sz * grid_sz, box_hid),
            nn.ReLU(inplace=True),
            nn.Linear(box_hid, 4),
        )
    m.load_state_dict(sd)
    m.eval()

    in_sz, stem_c, spec, grid_sz, box_hid = MicroFaceNet.CONFIGS[arch]
    buf = bytearray()
    buf.extend(struct.pack("<IIiiiiii", 0x50434E4E, 1, in_sz, stem_c, len(spec), grid_sz, box_hid, 0))

    # Block descriptor table
    c = stem_c
    for cout, st in spec:
        buf.extend(struct.pack("<iii", c, cout, st))
        c = cout

    # Stem Conv3x3 (1 -> stem_c, stride 2)
    w_s, b_s = fold_conv_bn(m.stem[0], m.stem[1])
    pack_q8_layer(buf, w_s.reshape(stem_c, 9), b_s, transpose_w=False)

    # DSBlocks
    for blk in m.blocks:
        w_dw, b_dw = fold_conv_bn(blk.dw, blk.bn1)  # (cin, 1, 3, 3)
        pack_q8_layer(buf, w_dw.reshape(w_dw.shape[0], 9), b_dw, transpose_w=True)
        w_pw, b_pw = fold_conv_bn(blk.pw, blk.bn2)  # (cout, cin, 1, 1)
        pack_q8_layer(buf, w_pw.reshape(w_pw.shape[0], w_pw.shape[1]), b_pw, transpose_w=False)

    # fc_cls: (1, out_c)
    w_c, b_c = fold_lin_bn(m.fc_cls)
    pack_q8_layer(buf, w_c, b_c, transpose_w=False)

    # fc_box0: PyTorch expects CHW flatten (out_c, grid, grid); transpose input axis to HWC (grid, grid, out_c)!
    bn_box = m.fc_box[1] if isinstance(m.fc_box[1], nn.BatchNorm1d) else None
    w_b0, b_b0 = fold_lin_bn(m.fc_box[0], bn_box)
    w_b0_hwc = w_b0.reshape(box_hid, m.out_c, grid_sz, grid_sz).transpose(0, 2, 3, 1).reshape(box_hid, -1)
    pack_q8_layer(buf, w_b0_hwc, b_b0, transpose_w=False)

    # fc_box1: (4, box_hid)
    w_b1, b_b1 = fold_lin_bn(m.fc_box[-1])
    pack_q8_layer(buf, w_b1, b_b1, transpose_w=False)

    with open(out_path, "wb") as f:
        f.write(buf)
    print(f"Exported {arch:10s} ({ckpt_path}) -> {out_path} ({len(buf):,} bytes = {len(buf)/1024:.1f} KB)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    export_ckpt(args.ckpt, args.out)


if __name__ == "__main__":
    main()

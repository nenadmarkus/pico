#!/usr/bin/env python3
"""Shared Teacher CNN architecture (ResNet-48 + 16-D bottleneck) and fast PackReader."""
import io
import os
import struct
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from PIL import Image
import torch
import torch.nn as nn
import torch.nn.functional as F


class PackReader:
    """Loads manifest_gray640.pack into RAM as uint8 grayscale numpy arrays."""

    def __init__(self, pack_path, workers=8):
        with open(pack_path, "rb") as f:
            hdr = f.read(16)
            magic, ver, nimgs, nobjs = struct.unpack("<IIii", hdr)
            assert magic == 0x5049434B and ver == 1, f"Bad pack header: {hex(magic)} v{ver}"
            meta_bytes = f.read(nimgs * 32)
            obj_bytes = f.read(nobjs * 16)
            data_base = 16 + nimgs * 32 + nobjs * 16
            raw_jpegs = f.read()

        self.nimgs = nimgs
        self.nobjs = nobjs
        metas = struct.iter_unpack("<QIiiiii", meta_bytes)
        self.meta = list(metas)  # (jpeg_off, jpeg_len, h, w, obj_start, obj_end, is_coco_bg)
        objs_arr = np.frombuffer(obj_bytes, dtype=np.int32).reshape(nobjs, 4).copy()
        self.objs = objs_arr  # (r, c, s, iind)

        # Decode all grayscale JPEGs in parallel into uint8 arrays
        def _dec(idx):
            joff, jlen, h, w, _, _, _ = self.meta[idx]
            rel = joff - data_base
            im = Image.open(io.BytesIO(raw_jpegs[rel : rel + jlen]))
            arr = np.asarray(im, dtype=np.uint8)
            if arr.ndim == 3:
                arr = arr[:, :, 0]
            return arr

        with ThreadPoolExecutor(max_workers=workers) as ex:
            self.imgs = list(ex.map(_dec, range(nimgs)))

        self.is_coco = np.array([m[6] for m in self.meta], dtype=np.bool_)
        self.obj_ranges = np.array([(m[4], m[5]) for m in self.meta], dtype=np.int32)
        self.hw = np.array([(m[2], m[3]) for m in self.meta], dtype=np.int32)


def crop_gray_patch(img_u8, r, c, s, out_sz=48, span=1.25, flip=False):
    """Extract bilinear-resized square patch centered at (r, c) with side span*s.
    Uses edge-clamped coordinates matching pico's border semantics."""
    h, w = img_u8.shape
    side = max(4.0, float(s) * span)
    half = 0.5 * side
    # Sample centers on [r - half, r + half] x [c - half, c + half]
    ys = np.linspace(r - half, r + half, out_sz, dtype=np.float32)
    xs = np.linspace(c - half, c + half, out_sz, dtype=np.float32)
    if flip:
        xs = xs[::-1].copy()
    ys = np.clip(ys, 0.0, h - 1.001)
    xs = np.clip(xs, 0.0, w - 1.001)
    y0 = ys.astype(np.int32)
    x0 = xs.astype(np.int32)
    wy = (ys - y0)[:, None]
    wx = (xs - x0)[None, :]
    y1 = np.minimum(y0 + 1, h - 1)
    x1 = np.minimum(x0 + 1, w - 1)
    p00 = img_u8[y0[:, None], x0[None, :]].astype(np.float32)
    p01 = img_u8[y0[:, None], x1[None, :]].astype(np.float32)
    p10 = img_u8[y1[:, None], x0[None, :]].astype(np.float32)
    p11 = img_u8[y1[:, None], x1[None, :]].astype(np.float32)
    out = (1.0 - wy) * ((1.0 - wx) * p00 + wx * p01) + wy * ((1.0 - wx) * p10 + wx * p11)
    return out


class SEBlock(nn.Module):
    def __init__(self, ch, r=4):
        super().__init__()
        mid = max(8, ch // r)
        self.fc1 = nn.Linear(ch, mid)
        self.fc2 = nn.Linear(mid, ch)

    def forward(self, x):
        s = x.mean(dim=(2, 3))
        s = torch.sigmoid(self.fc2(F.silu(self.fc1(s)))).unsqueeze(-1).unsqueeze(-1)
        return x * s


class ResBlock(nn.Module):
    def __init__(self, c_in, c_out, stride=1):
        super().__init__()
        self.conv1 = nn.Conv2d(c_in, c_out, 3, stride=stride, padding=1, bias=False)
        self.bn1 = nn.BatchNorm2d(c_out)
        self.conv2 = nn.Conv2d(c_out, c_out, 3, stride=1, padding=1, bias=False)
        self.bn2 = nn.BatchNorm2d(c_out)
        self.se = SEBlock(c_out)
        if stride != 1 or c_in != c_out:
            self.short = nn.Sequential(
                nn.Conv2d(c_in, c_out, 1, stride=stride, bias=False),
                nn.BatchNorm2d(c_out),
            )
        else:
            self.short = nn.Identity()

    def forward(self, x):
        out = F.silu(self.bn1(self.conv1(x)))
        out = self.se(self.bn2(self.conv2(out)))
        return F.silu(out + self.short(x))


class FaceTeacherCNN(nn.Module):
    """Grayscale 48x48 ResNet with 16-D bottleneck h(x) + face logit + aux bbox head."""

    def __init__(self, emb_dim=16):
        super().__init__()
        self.emb_dim = emb_dim
        self.stem = nn.Sequential(
            nn.Conv2d(1, 32, 3, stride=1, padding=1, bias=False),
            nn.BatchNorm2d(32),
            nn.SiLU(inplace=True),
        )
        self.s1 = nn.Sequential(ResBlock(32, 64, stride=2), ResBlock(64, 64, stride=1))    # 24x24
        self.s2 = nn.Sequential(ResBlock(64, 128, stride=2), ResBlock(128, 128, stride=1)) # 12x12
        self.s3 = nn.Sequential(ResBlock(128, 256, stride=2), ResBlock(256, 256, stride=1))# 6x6
        self.s4 = nn.Sequential(ResBlock(256, 256, stride=2), ResBlock(256, 256, stride=1))# 3x3
        self.neck = nn.Sequential(
            nn.Linear(256, emb_dim),
            nn.LayerNorm(emb_dim),
            nn.SiLU(inplace=True),
        )
        self.cls_head = nn.Linear(emb_dim, 1)
        self.box_head = nn.Linear(emb_dim, 3)  # aux (dr/s, dc/s, log(s_gt/s))

    def forward(self, x, return_emb=False):
        x = self.stem(x)
        x = self.s1(x)
        x = self.s2(x)
        x = self.s3(x)
        x = self.s4(x)
        x = x.mean(dim=(2, 3))
        h = self.neck(x)
        logit = self.cls_head(h).squeeze(-1)
        box = self.box_head(h)
        if return_emb:
            return logit, box, h
        return logit, box

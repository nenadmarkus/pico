#!/usr/bin/env python3
"""Convert legacy v3 (float32, tau=0) or experimental v5 (float32 + tau) pico cascades
into the unified production v6 (int16 leaf LUT + int8 tau) binary format.

v6 binary layout (little-endian, all fields 4-byte aligned, tdepth = 6):
  Header (24 bytes):
    int32_t version   = 6
    int8_t  bbox[4]   (canonical object box)
    int32_t tdepth    = 6
    int32_t ntrees
    int32_t scale     (fixed-point leaf multiplier, default 4096 = Q12)
    int32_t lut_bits  = 16
  Per tree (448 bytes; 209,688 bytes for 468 trees):
    [  0..251]  63 x int8_t[4] tcodes
    [252..315]  64 x int8_t    tau (indexed 1..63; 0 for legacy v3)
    [316..443]  64 x int16_t   quantized leaf values: round(v * scale)
    [444..447]  1  x int32_t   quantized threshold (sentinel <= -14.5f -> -(1<<30))
"""
import argparse
import struct
import sys

V6_SENTINEL = -1073741824  # -(1 << 30)


def convert_to_v6(in_path, out_path, scale=None):
    data = open(in_path, "rb").read()
    if len(data) < 16:
        raise ValueError(f"Input '{in_path}' is too small ({len(data)} bytes)")
    ver, b0, b1, b2, b3, td, nt = struct.unpack("<ibbbbii", data[:16])
    if ver not in (3, 5) or td != 6 or nt <= 0:
        raise ValueError(f"Expected v3 or v5 tdepth=6 cascade, got version={ver}, tdepth={td}, ntrees={nt}")

    has_tau = (ver == 5)
    hdr_sz = 20 if has_tau else 16
    in_stride = 576 if has_tau else 512
    lut_off = 316 if has_tau else 252
    thr_off = 572 if has_tau else 508
    if len(data) != hdr_sz + nt * in_stride:
        raise ValueError(f"Size mismatch: {len(data)} != {hdr_sz + nt * in_stride}")

    max_abs_leaf = 0.0
    for i in range(nt):
        off = hdr_sz + i * in_stride
        luts = struct.unpack("<64f", data[off + lut_off : off + thr_off])
        m = max(abs(x) for x in luts)
        if m > max_abs_leaf:
            max_abs_leaf = m

    if scale is None:
        scale = 4096 if max_abs_leaf <= 7.99 else max(1, int(32767 / max_abs_leaf))

    out = bytearray(struct.pack("<ibbbbiiii", 6, b0, b1, b2, b3, td, nt, scale, 16))
    zero_tau = bytes(64)
    max_err = 0.0
    n_clamped = 0

    for i in range(nt):
        off = hdr_sz + i * in_stride
        tcodes = data[off : off + 252]
        tau = data[off + 252 : off + 316] if has_tau else zero_tau
        luts = struct.unpack("<64f", data[off + lut_off : off + thr_off])
        thr = struct.unpack("<f", data[off + thr_off : off + in_stride])[0]

        q_luts = []
        for v in luts:
            qv = int(round(v * scale))
            if qv > 32767:
                qv = 32767
                n_clamped += 1
            elif qv < -32767:
                qv = -32767
                n_clamped += 1
            err = abs(qv / float(scale) - v)
            if err > max_err:
                max_err = err
            q_luts.append(qv)

        q_thr = V6_SENTINEL if thr <= -14.5 else int(round(thr * scale))
        out += tcodes + tau + struct.pack("<64h", *q_luts) + struct.pack("<i", q_thr)

    with open(out_path, "wb") as f:
        f.write(out)

    print(
        f"Converted v{ver}->v6 {in_path} ({len(data)} B) -> {out_path} ({len(out)} B) "
        f"| ntrees={nt} scale={scale} max|leaf|={max_abs_leaf:.4f} max_err={max_err:.5f} clamped={n_clamped}"
    )


def main():
    ap = argparse.ArgumentParser(description="Convert legacy v3/v5 pico cascade to v6 int16 format.")
    ap.add_argument("input", help="Input v3 or v5 cascade binary")
    ap.add_argument("output", help="Output v6 int16 cascade binary")
    ap.add_argument("--scale", type=int, default=None, help="Fixed-point leaf scale (default: 4096)")
    args = ap.parse_args()
    convert_to_v6(args.input, args.output, scale=args.scale)


if __name__ == "__main__":
    main()

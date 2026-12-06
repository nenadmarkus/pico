#!/usr/bin/env python3
"""Pure-Python stdlib MATLAB v5 MAT-file parser for official WIDER FACE val Easy/Medium/Hard GT."""
import os
import struct
import sys
import zlib

# MATLAB v5 data types
MI_INT8, MI_UINT8, MI_INT16, MI_UINT16 = 1, 2, 3, 4
MI_INT32, MI_UINT32, MI_SINGLE, MI_DOUBLE = 5, 6, 7, 9
MI_INT64, MI_UINT64, MI_MATRIX, MI_COMPRESSED = 12, 13, 14, 15
MI_UTF8, MI_UTF16 = 16, 17

MX_CELL, MX_CHAR, MX_DOUBLE, MX_SINGLE = 1, 4, 6, 7
MX_INT8, MX_UINT8, MX_INT16, MX_UINT16, MX_INT32, MX_UINT32 = 8, 9, 10, 11, 12, 13

FMT = {
    MI_INT8: ("b", 1), MI_UINT8: ("B", 1),
    MI_INT16: ("h", 2), MI_UINT16: ("H", 2),
    MI_INT32: ("i", 4), MI_UINT32: ("I", 4),
    MI_SINGLE: ("f", 4), MI_DOUBLE: ("d", 8),
    MI_UTF8: ("B", 1), MI_UTF16: ("H", 2),
}


def read_elem(buf, off):
    tag = struct.unpack_from("<I", buf, off)[0]
    if (tag >> 16) != 0:
        # Small data element format (4-byte header + up to 4 bytes inline)
        dtype = tag & 0xFFFF
        nbytes = tag >> 16
        return dtype, buf[off + 4 : off + 4 + nbytes], off + 8
    dtype = tag
    nbytes = struct.unpack_from("<I", buf, off + 4)[0]
    data = buf[off + 8 : off + 8 + nbytes]
    pad = 0 if dtype == MI_COMPRESSED else (8 - (nbytes % 8)) % 8
    return dtype, data, off + 8 + nbytes + pad


def parse_matrix(data):
    off = 0
    _, flags_b, off = read_elem(data, off)
    arr_class = flags_b[0] & 0xFF
    _, dims_b, off = read_elem(data, off)
    dims = struct.unpack(f"<{len(dims_b)//4}i", dims_b)
    _, name_b, off = read_elem(data, off)
    name = name_b.decode("latin1")
    nelem = 1
    for d in dims:
        nelem *= d

    if arr_class == MX_CELL:
        items = []
        for _ in range(nelem):
            dtype, edata, off = read_elem(data, off)
            assert dtype == MI_MATRIX
            _, val = parse_matrix(edata)
            items.append(val)
        return name, items
    elif arr_class == MX_CHAR:
        dtype, edata, off = read_elem(data, off)
        fch, sz = FMT[dtype]
        vals = struct.unpack(f"<{len(edata)//sz}{fch}", edata)
        return name, "".join(chr(v) for v in vals)
    else:
        dtype, edata, off = read_elem(data, off)
        fch, sz = FMT[dtype]
        vals = list(struct.unpack(f"<{len(edata)//sz}{fch}", edata))
        if len(dims) == 2 and dims[0] > 0 and dims[1] > 1:
            # Column-major -> row-major list of rows
            rows, cols = dims[0], dims[1]
            out = [[vals[r + c * rows] for c in range(cols)] for r in range(rows)]
            return name, out
        return name, vals


def load_mat(path):
    raw = open(path, "rb").read()
    off = 128
    out = {}
    while off < len(raw):
        dtype, data, off = read_elem(raw, off)
        if dtype == MI_COMPRESSED:
            unc = zlib.decompress(data)
            dtype, data, _ = read_elem(unc, 0)
        if dtype == MI_MATRIX:
            name, val = parse_matrix(data)
            out[name] = val
    return out


def main():
    gt_dir = sys.argv[1] if len(sys.argv) > 1 else "datasets/wider_face/wider_face_split/eval_gt"
    base = load_mat(os.path.join(gt_dir, "wider_face_val.mat"))
    easy = load_mat(os.path.join(gt_dir, "wider_easy_val.mat"))
    med  = load_mat(os.path.join(gt_dir, "wider_medium_val.mat"))
    hard = load_mat(os.path.join(gt_dir, "wider_hard_val.mat"))

    events = base["event_list"]
    files = base["file_list"]
    boxes = base["face_bbx_list"]
    e_gt = easy["gt_list"]
    m_gt = med["gt_list"]
    h_gt = hard["gt_list"]

    out_path = sys.argv[2] if len(sys.argv) > 2 else "datasets/wider_face/wider_face_split/wider_val_official_gt.txt"
    n_imgs = 0
    n_tot = n_e = n_m = n_h = 0
    with open(out_path, "w") as fo:
        for ei, ev in enumerate(events):
            for fi, fn in enumerate(files[ei]):
                rel = f"{ev}/{fn}.jpg"
                bxs = boxes[ei][fi]
                # If single box (1x4), parse_matrix returns [[x,y,w,h]]
                if bxs and not isinstance(bxs[0], list):
                    bxs = [bxs]
                es = set(int(x) for x in e_gt[ei][fi])
                ms = set(int(x) for x in m_gt[ei][fi])
                hs = set(int(x) for x in h_gt[ei][fi])
                n_imgs += 1
                fo.write(f"{rel} {len(bxs)}\n")
                for bi, b in enumerate(bxs, start=1):
                    fe = 1 if bi in es else 0
                    fm = 1 if bi in ms else 0
                    fh = 1 if bi in hs else 0
                    n_tot += 1; n_e += fe; n_m += fm; n_h += fh
                    fo.write(f"{b[0]:.1f} {b[1]:.1f} {b[2]:.1f} {b[3]:.1f} {fe} {fm} {fh}\n")
    print(f"Wrote {out_path}: {n_imgs} images, {n_tot} boxes | Easy={n_e}, Medium={n_m}, Hard={n_h}")


if __name__ == "__main__":
    main()

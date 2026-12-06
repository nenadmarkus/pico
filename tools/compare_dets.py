#!/usr/bin/env python3
"""Compare two detection dump files produced by bench_pico --dump-dets."""

import sys


def load_dets(path):
    dets = []
    with open(path, "r") as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) == 5:
                dets.append((parts[0], float(parts[1]), float(parts[2]), float(parts[3]), float(parts[4])))
    dets.sort()
    return dets


def main():
    if len(sys.argv) != 3:
        print(f"Usage: {sys.argv[0]} <baseline.dets> <candidate.dets>")
        sys.exit(1)

    a = load_dets(sys.argv[1])
    b = load_dets(sys.argv[2])

    print(f"Baseline detections:  {len(a)}")
    print(f"Candidate detections: {len(b)}")

    if len(a) != len(b):
        print("MISMATCH: detection counts differ!")
        sys.exit(2)

    max_rc_diff = 0.0
    max_s_diff = 0.0
    max_q_diff = 0.0
    img_mismatches = 0

    for da, db in zip(a, b):
        if da[0] != db[0]:
            img_mismatches += 1
        max_rc_diff = max(max_rc_diff, abs(da[1] - db[1]), abs(da[2] - db[2]))
        max_s_diff = max(max_s_diff, abs(da[3] - db[3]))
        max_q_diff = max(max_q_diff, abs(da[4] - db[4]))

    print(f"Image mismatches: {img_mismatches}")
    print(f"Max r/c diff:     {max_rc_diff:.6f}")
    print(f"Max s diff:       {max_s_diff:.6f}")
    print(f"Max q diff:       {max_q_diff:.6f}")

    if img_mismatches == 0 and max_rc_diff == 0.0 and max_s_diff == 0.0 and max_q_diff == 0.0:
        print("EXACT MATCH")
    elif img_mismatches == 0 and max_rc_diff < 1e-3 and max_s_diff < 1e-3 and max_q_diff < 1e-4:
        print("NUMERICALLY EQUIVALENT")
    else:
        print("DIFFERS")
        sys.exit(2)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Generate deterministic train/val/test splits for Caltech WebFaces."""

import os
import random

DATASET_DIR = "/work/datasets/caltechfaces"
GT_FILE = os.path.join(DATASET_DIR, "WebFaces_GroundThruth.txt")
OUT_DIR = "/work/bench/splits"
SEED = 20130519  # arXiv:1305.4537 submission date


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    imgs = set()
    with open(GT_FILE, "r") as f:
        for line in f:
            parts = line.strip().split()
            if parts:
                imgs.add(parts[0])

    all_imgs = sorted(imgs)
    assert len(all_imgs) == 7092, f"Expected 7092 images, got {len(all_imgs)}"

    shuffled = list(all_imgs)
    rng = random.Random(SEED)
    rng.shuffle(shuffled)

    val_imgs = sorted(shuffled[:500])
    test_imgs = sorted(shuffled[500:1500])
    train_imgs = sorted(shuffled[1500:])

    splits = {
        "caltech_all_7092.txt": all_imgs,
        "caltech_val_500.txt": val_imgs,
        "caltech_test_1000.txt": test_imgs,
        "caltech_train_5592.txt": train_imgs,
        "caltech_speed_100.txt": val_imgs[:100],
    }

    for name, items in splits.items():
        path = os.path.join(OUT_DIR, name)
        with open(path, "w") as f:
            for item in items:
                f.write(item + "\n")
        print(f"Wrote {path} ({len(items)} images)")


if __name__ == "__main__":
    main()

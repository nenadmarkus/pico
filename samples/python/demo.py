#!/usr/bin/env python3
"""Minimal webcam face detection demo for pico (pure C core by default, optional --cnn)."""

import argparse
import ctypes
import os
import subprocess
import sys
import tempfile
import time

import cv2
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))


def build_shared(name, sources, includes=()):
    """Compile C sources into a cached shared library in the system temp dir."""
    ext = ".dylib" if sys.platform == "darwin" else ".so"
    out = os.path.join(tempfile.gettempdir(), f"{name}{ext}")
    newest = max(os.path.getmtime(s) for s in sources)
    if not os.path.exists(out) or os.path.getmtime(out) < newest:
        cmd = [os.environ.get("CC", "cc"), "-std=c11", "-O3", "-fPIC", "-shared"]
        cmd += [f"-I{inc}" for inc in includes]
        cmd += [*sources, "-lm", "-o", out]
        subprocess.run(cmd, check=True)
    return ctypes.CDLL(out)


class PicoCore:
    """Pure C11 pico cascade detector (core/picornt.c + core/facefinder)."""

    def __init__(self, minsize=64.0, scalefactor=1.15, threshold=5.0):
        self.lib = build_shared("pico_core_py", [os.path.join(ROOT, "core", "picornt.c")])
        self.cascade = np.fromfile(os.path.join(ROOT, "core", "facefinder"), dtype=np.uint8)
        self.minsize = float(minsize)
        self.scalefactor = float(scalefactor)
        self.threshold = float(threshold)

        # Temporal memory buffer (5-frame sliding window, identical to 2013 demo)
        self.nmemslots, self.maxslotsize, self.maxndets = 5, 1024, 2048
        self.slot = np.zeros(1, dtype=np.int32)
        self.counts = np.zeros(self.nmemslots, dtype=np.int32)
        self.memory = np.zeros(4 * self.nmemslots * self.maxslotsize, dtype=np.float32)
        self.dets = np.zeros(4 * self.maxndets, dtype=np.float32)

    def detect(self, gray):
        h, w = gray.shape
        n = self.lib.find_objects(
            ctypes.c_void_p(self.dets.ctypes.data), ctypes.c_int(self.maxndets),
            ctypes.c_void_p(self.cascade.ctypes.data), ctypes.c_float(0.0),
            ctypes.c_void_p(gray.ctypes.data), ctypes.c_int(h), ctypes.c_int(w), ctypes.c_int(w),
            ctypes.c_float(self.scalefactor), ctypes.c_float(0.1),
            ctypes.c_float(self.minsize), ctypes.c_float(min(h, w)),
        )
        n = self.lib.update_memory(
            ctypes.c_void_p(self.slot.ctypes.data),
            ctypes.c_void_p(self.memory.ctypes.data), ctypes.c_void_p(self.counts.ctypes.data),
            ctypes.c_int(self.nmemslots), ctypes.c_int(self.maxslotsize),
            ctypes.c_void_p(self.dets.ctypes.data), ctypes.c_int(n), ctypes.c_int(self.maxndets),
        )
        n = self.lib.cluster_detections(ctypes.c_void_p(self.dets.ctypes.data), ctypes.c_int(n))

        boxes = []
        for r, c, s, q in self.dets.reshape(-1, 4)[:n]:
            if q >= self.threshold:
                boxes.append((c - 0.5 * s, r - 0.5 * s, s, s, q))
        return boxes


class PicoCNN:
    """Hybrid pico + INT8 Micro-CNN detector (fast | balanced | accurate)."""

    MODES = {"fast": 0, "balanced": 1, "accurate": 2}

    def __init__(self, mode="balanced", minsize=64.0, scalefactor=1.15, threshold=0.0):
        self.lib = build_shared(
            "pico_cnn_py",
            [os.path.join(HERE, "pico_cnn_py.c"), os.path.join(ROOT, "core", "picornt.c")],
            includes=[os.path.join(ROOT, "core"), os.path.join(ROOT, "tools", "cnn")],
        )
        self.lib.pico_cnn_create.restype = ctypes.c_void_p
        self.lib.pico_cnn_free.argtypes = [ctypes.c_void_p]

        cas = os.path.join(ROOT, "core", "facefinder").encode()
        m32 = os.path.join(ROOT, "tools", "cnn", "micro32_s.pcnn").encode()
        mv2 = os.path.join(ROOT, "tools", "cnn", "microv2_s.pcnn").encode()
        self.ctx = self.lib.pico_cnn_create(
            ctypes.c_int(self.MODES[mode]), ctypes.c_char_p(cas),
            ctypes.c_char_p(m32), ctypes.c_char_p(mv2),
            ctypes.c_int(480), ctypes.c_int(640),
        )
        if not self.ctx:
            raise RuntimeError(f"Failed to initialize pico+cnn ({mode})")
        self.minsize = float(minsize)
        self.scalefactor = float(scalefactor)
        self.threshold = float(threshold)
        self.out = np.zeros((256, 5), dtype=np.float32)

    def detect(self, gray):
        h, w = gray.shape
        n = self.lib.pico_cnn_detect(
            ctypes.c_void_p(self.ctx), ctypes.c_void_p(gray.ctypes.data),
            ctypes.c_int(h), ctypes.c_int(w), ctypes.c_int(w),
            ctypes.c_float(self.minsize), ctypes.c_float(self.scalefactor),
            ctypes.c_float(self.threshold), ctypes.c_void_p(self.out.ctypes.data),
            ctypes.c_int(len(self.out)),
        )
        return [tuple(row) for row in self.out[:n]]

    def close(self):
        if self.ctx:
            self.lib.pico_cnn_free(ctypes.c_void_p(self.ctx))
            self.ctx = None


def main():
    p = argparse.ArgumentParser(description="pico webcam face detection demo")
    p.add_argument(
        "--cnn", nargs="?", const="balanced", choices=["fast", "balanced", "accurate"],
        help="enable Stage-2 INT8 Micro-CNN (default preset: balanced)",
    )
    p.add_argument("--camera", type=int, default=0, help="OpenCV camera index (default: 0)")
    p.add_argument("--minsize", type=float, default=64.0, help="min face size in px (default: 64)")
    p.add_argument("--threshold", type=float, default=None, help="score threshold (default: 5.0 core, 0.5 cnn)")
    args = p.parse_args()

    if args.cnn:
        thr = 0.5 if args.threshold is None else args.threshold
        det = PicoCNN(mode=args.cnn, minsize=args.minsize, threshold=thr)
        label, color = f"pico + cnn ({args.cnn})", (80, 210, 120)
    else:
        thr = 5.0 if args.threshold is None else args.threshold
        det = PicoCore(minsize=args.minsize, threshold=thr)
        label, color = "pico core", (245, 140, 60)

    cap = cv2.VideoCapture(args.camera)
    if not cap.isOpened():
        sys.exit(f"Could not open camera {args.camera}")

    try:
        while True:
            ok, frame = cap.read()
            if not ok:
                break
            if max(frame.shape[:2]) > 640:
                scale = 640.0 / max(frame.shape[:2])
                frame = cv2.resize(frame, None, fx=scale, fy=scale)
            gray = np.ascontiguousarray(cv2.cvtColor(frame, cv2.COLOR_BGR2GRAY))

            t0 = time.perf_counter()
            boxes = det.detect(gray)
            ms = (time.perf_counter() - t0) * 1000.0

            for x, y, w, h, score in boxes:
                x0, y0, x1, y1 = int(x), int(y), int(x + w), int(y + h)
                cv2.rectangle(frame, (x0, y0), (x1, y1), color, 2)
                cv2.putText(frame, f"{score:.1f}", (x0, max(16, y0 - 6)),
                            cv2.FONT_HERSHEY_SIMPLEX, 0.5, color, 1, cv2.LINE_AA)

            hud = f"{label} | {ms:.2f} ms ({1000.0 / max(ms, 0.01):.0f} FPS) | faces: {len(boxes)}"
            cv2.putText(frame, hud, (10, 24), cv2.FONT_HERSHEY_SIMPLEX, 0.6, (255, 255, 255), 2, cv2.LINE_AA)
            cv2.imshow("pico", frame)

            if (cv2.waitKey(1) & 0xFF) in (27, ord("q")):
                break
    finally:
        cap.release()
        cv2.destroyAllWindows()
        if hasattr(det, "close"):
            det.close()


if __name__ == "__main__":
    main()

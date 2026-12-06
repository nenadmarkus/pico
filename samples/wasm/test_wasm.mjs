#!/usr/bin/env node
/*
 * samples/wasm/test_wasm.mjs — Automated Node.js parity & wall-clock benchmark
 * for BOTH standalone WASMs (pico_core.wasm and pico_cnn.wasm) on real portrait RGBA data.
 */
import fs from "fs";
import path from "path";
import { fileURLToPath } from "url";
import { performance } from "perf_hooks";
import { execFileSync } from "child_process";

import { PicoCoreDetector } from "./pico_core.js";
import { PicoCnnDetector } from "./pico_cnn.js";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const root = path.resolve(__dirname, "../..");

function readBytes(rel) {
  return new Uint8Array(fs.readFileSync(path.join(root, rel)));
}

/* Decode a real Caltech portrait to raw RGBA using a tiny one-shot python/C helper or PPM */
function decodeSampleRGBA() {
  let sample = path.join(root, "datasets/caltechfaces/pic00001.jpg");
  if (!fs.existsSync(sample)) sample = path.join(root, "../datasets/caltechfaces/pic00001.jpg");
  if (!fs.existsSync(sample)) return null;
  // Quick tiny C snippet via cc or python? Use libjpeg via one-liner python? No PIL locally, so tiny C tool!
  const tmpBin = "/tmp/pico_jpg2rgba";
  const tmpRaw = "/tmp/pico_sample_rgba.bin";
  if (!fs.existsSync(tmpBin)) {
    const src = `
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <jpeglib.h>
int main(int argc, char **argv) {
  FILE *f = fopen(argv[1], "rb"); if (!f) return 1;
  struct jpeg_decompress_struct c; struct jpeg_error_mgr e;
  c.err = jpeg_std_error(&e); jpeg_create_decompress(&c); jpeg_stdio_src(&c, f);
  jpeg_read_header(&c, TRUE); c.out_color_space = JCS_RGB; jpeg_start_decompress(&c);
  int32_t w = (int32_t)c.output_width, h = (int32_t)c.output_height;
  uint8_t *row = malloc((size_t)w * 3), *rgba = malloc((size_t)w * 4);
  FILE *o = fopen(argv[2], "wb");
  fwrite(&w, 4, 1, o); fwrite(&h, 4, 1, o);
  while ((int)c.output_scanline < h) {
    JSAMPROW r = row; jpeg_read_scanlines(&c, &r, 1);
    for (int x = 0; x < w; ++x) {
      rgba[4*x+0] = row[3*x+0]; rgba[4*x+1] = row[3*x+1];
      rgba[4*x+2] = row[3*x+2]; rgba[4*x+3] = 255;
    }
    fwrite(rgba, 1, (size_t)w * 4, o);
  }
  fclose(o); free(row); free(rgba);
  jpeg_finish_decompress(&c); jpeg_destroy_decompress(&c); fclose(f); return 0;
}`;
    fs.writeFileSync("/tmp/pico_jpg2rgba.c", src);
    execFileSync("cc", ["-O2", "/tmp/pico_jpg2rgba.c", "-ljpeg", "-o", tmpBin]);
  }
  execFileSync(tmpBin, [sample, tmpRaw]);
  const buf = fs.readFileSync(tmpRaw);
  const w = buf.readInt32LE(0);
  const h = buf.readInt32LE(4);
  const rgba = new Uint8Array(buf.buffer, buf.byteOffset + 8, w * h * 4);
  return { w, h, rgba };
}

function assert(cond, msg) {
  if (!cond) {
    console.error("FAIL:", msg);
    process.exit(1);
  }
}

async function main() {
  const decoded = decodeSampleRGBA();
  if (!decoded) {
    console.log("Sample dataset image not found; running WASM instantiation smoke check only...");
    await PicoCoreDetector.load({ wasm: readBytes("samples/wasm/pico_core.wasm"), cascade: readBytes("core/facefinder"), reg: readBytes("tools/facefinder.reg") });
    await PicoCnnDetector.load({ wasm: readBytes("samples/wasm/pico_cnn.wasm"), cascade: readBytes("core/facefinder"), micro32: readBytes("tools/cnn/micro32_s.pcnn"), microv2: readBytes("tools/cnn/microv2_s.pcnn"), mode: "fast" });
    console.log("ALL WASM SMOKE TESTS PASSED!");
    return;
  }
  const { w, h, rgba } = decoded;
  console.log(`Loaded real portrait pic00001.jpg: ${w}x${h} RGBA`);

  // 1. Test ultrafast pico_core.wasm (ZERO CNN)
  const coreDet = await PicoCoreDetector.load({
    wasm: readBytes("samples/wasm/pico_core.wasm"),
    cascade: readBytes("core/facefinder"),
    reg: readBytes("tools/facefinder.reg"),
  });
  // Warmup
  let dCore = coreDet.detectRGBA(rgba, w, h, { minsize: 24, scalefactor: 1.1, thr: 3.0, useReg: true, useMemory: false });
  assert(dCore.length >= 1, `pico_core.wasm should detect >=1 face, got ${dCore.length}`);
  const b0 = dCore[0];
  assert(Math.abs(b0.x - 209.2) < 8 && Math.abs(b0.y - 168.5) < 8, `pico_core box mismatch: ${JSON.stringify(b0)}`);

  const N_CORE = 50;
  const t0 = performance.now();
  for (let i = 0; i < N_CORE; ++i) {
    coreDet.detectRGBA(rgba, w, h, { minsize: 24, scalefactor: 1.1, thr: 3.0, useReg: true, useMemory: false });
  }
  const coreMs = (performance.now() - t0) / N_CORE;
  const t0w = performance.now();
  for (let i = 0; i < N_CORE; ++i) {
    coreDet.detectRGBA(rgba, w, h, { minsize: 64, scalefactor: 1.2, thr: 3.0, useReg: true, useMemory: false });
  }
  const coreWebMs = (performance.now() - t0w) / N_CORE;
  console.log(
    `[pico_core.wasm] ${(coreDet.sizes.wasmBytes / 1024).toFixed(1)} KB wasm + ${(coreDet.sizes.cascadeBytes / 1024).toFixed(1)} KB cascade + ${(coreDet.sizes.regBytes / 1024).toFixed(1)} KB reg`
  );
  console.log(
    `  box=(${b0.x.toFixed(1)}, ${b0.y.toFixed(1)}, ${b0.w.toFixed(1)}x${b0.h.toFixed(1)}) q=${b0.score.toFixed(2)} | full(min=24,s=1.1)=${coreMs.toFixed(2)} ms (${(1000/coreMs).toFixed(0)} FPS) | webcam(min=64,s=1.2)=${coreWebMs.toFixed(2)} ms (${(1000/coreWebMs).toFixed(0)} FPS)`
  );

  // 2. Test fast & accurate pico_cnn.wasm (WASM SIMD128) across all 3 modes
  const cnnDet = await PicoCnnDetector.load({
    wasm: readBytes("samples/wasm/pico_cnn.wasm"),
    cascade: readBytes("core/facefinder"),
    micro32: readBytes("tools/cnn/micro32_s.pcnn"),
    microv2: readBytes("tools/cnn/microv2_s.pcnn"),
    mode: "fast",
    maxW: w,
    maxH: h,
  });

  console.log(`[pico_cnn.wasm]  ${(cnnDet.sizes.wasmBytes / 1024).toFixed(1)} KB wasm (WASM SIMD128)`);
  for (const mode of ["fast", "balanced", "accurate"]) {
    await cnnDet.setMode(mode, w, h);
    const dets = cnnDet.detectRGBA(rgba, w, h, { minsize: 24, scalefactor: 1.1, minScore: 0.0 });
    assert(dets.length >= 1, `pico_cnn.wasm [${mode}] should detect >=1 face`);
    const b = dets[0];
    assert(Math.abs(b.x - 205) < 10 && Math.abs(b.y - 169) < 10 && b.score > 2.0, `pico_cnn [${mode}] box/score unexpected: ${JSON.stringify(b)}`);

    const N = mode === "accurate" ? 8 : 20;
    const ts = performance.now();
    for (let i = 0; i < N; ++i) cnnDet.detectRGBA(rgba, w, h, { minsize: 24, scalefactor: 1.1, minScore: 0.0 });
    const msFull = (performance.now() - ts) / N;

    const tw = performance.now();
    for (let i = 0; i < N; ++i) cnnDet.detectRGBA(rgba, w, h, { minsize: 64, scalefactor: 1.2, minScore: 0.0 });
    const msWeb = (performance.now() - tw) / N;

    console.log(
      `  [${mode.padEnd(8)}] +${(cnnDet.sizes.cnnBytes / 1024).toFixed(1)} KB .pcnn | box=(${b.x.toFixed(1)}, ${b.y.toFixed(1)}, ${b.w.toFixed(1)}x${b.h.toFixed(1)}) score=${b.score.toFixed(2)} | full=${msFull.toFixed(2)} ms | webcam=${msWeb.toFixed(2)} ms (${(1000/msWeb).toFixed(0)} FPS)`
    );
  }

  console.log("ALL WASM TESTS PASSED!");
}

main().catch((err) => { console.error(err); process.exit(1); });

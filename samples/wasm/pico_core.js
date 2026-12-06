/*
 * samples/wasm/pico_core.js — Zero-dependency ES module for ultrafast pure-tree
 * pico face detection (pico_core.wasm + core/facefinder + optional tools/facefinder.reg).
 */

async function loadBytes(src) {
  if (src instanceof Uint8Array) return src;
  if (src instanceof ArrayBuffer) return new Uint8Array(src);
  const res = await fetch(src);
  if (!res.ok) throw new Error(`Failed to fetch ${src}: ${res.status}`);
  return new Uint8Array(await res.arrayBuffer());
}

export class PicoCoreDetector {
  constructor(instance, sizes) {
    this.ex = instance.exports;
    if (typeof this.ex._initialize === "function") this.ex._initialize();
    this.sizes = sizes;
    this.maxW = this.ex.pico_max_w();
    this.maxH = this.ex.pico_max_h();
  }

  static async load({
    wasm = "./pico_core.wasm",
    cascade = "../../core/facefinder",
    reg = "../../tools/facefinder.reg",
  } = {}) {
    const [wasmBytes, casBytes, regBytes] = await Promise.all([
      loadBytes(wasm),
      loadBytes(cascade),
      reg ? loadBytes(reg).catch(() => null) : Promise.resolve(null),
    ]);

    const { instance } = await WebAssembly.instantiate(wasmBytes, {});
    const det = new PicoCoreDetector(instance, {
      wasmBytes: wasmBytes.byteLength,
      cascadeBytes: casBytes.byteLength,
      regBytes: regBytes ? regBytes.byteLength : 0,
    });

    const ex = det.ex;
    if (casBytes.byteLength > ex.pico_cascade_cap()) {
      throw new Error("Cascade exceeds pico_core.wasm buffer capacity");
    }
    new Uint8Array(ex.memory.buffer, ex.pico_cascade_ptr(), casBytes.byteLength).set(casBytes);

    if (regBytes && regBytes.byteLength <= ex.pico_reg_cap()) {
      new Uint8Array(ex.memory.buffer, ex.pico_reg_ptr(), regBytes.byteLength).set(regBytes);
      ex.pico_set_reg_ready(1);
    } else {
      ex.pico_set_reg_ready(0);
    }
    return det;
  }

  resetMemory() {
    this.ex.pico_reset_memory();
  }

  detectRGBA(rgba, w, h, {
    minsize = 40,
    scalefactor = 1.1,
    stridefactor = 0.1,
    thr = 3.0,
    useReg = true,
    useMemory = true,
  } = {}) {
    if (w <= 0 || h <= 0 || w > this.maxW || h > this.maxH) return [];
    const ex = this.ex;
    const nbytes = w * h * 4;
    new Uint8Array(ex.memory.buffer, ex.pico_rgba_ptr(), nbytes).set(
      rgba.byteLength === nbytes ? rgba : rgba.subarray(0, nbytes)
    );
    const n = ex.pico_detect_rgba(
      w, h, minsize, scalefactor, stridefactor, thr,
      useReg ? 1 : 0, useMemory ? 1 : 0
    );
    const out = new Float32Array(ex.memory.buffer, ex.pico_out_ptr(), n * 5);
    const dets = new Array(n);
    for (let i = 0; i < n; ++i) {
      const o = i * 5;
      dets[i] = { x: out[o], y: out[o + 1], w: out[o + 2], h: out[o + 3], score: out[o + 4] };
    }
    return dets;
  }
}

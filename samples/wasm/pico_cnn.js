/*
 * samples/wasm/pico_cnn.js — Zero-dependency ES module for fast & accurate
 * hybrid pico + INT8 Micro-CNN detection (pico_cnn.wasm + .pcnn models).
 *
 * Modes:
 *   "fast"     (0): core/facefinder + tools/cnn/micro32_s.pcnn  (48 KB INT8)
 *   "balanced" (1): core/facefinder + tools/cnn/microv2_s.pcnn + Pass-2 (344 KB INT8)
 *   "accurate" (2): 2-tier micro32_s -> microv2_s + Pass-2 (392 KB INT8, beats MTCNN)
 */

async function loadBytes(src) {
  if (src instanceof Uint8Array) return src;
  if (src instanceof ArrayBuffer) return new Uint8Array(src);
  const res = await fetch(src);
  if (!res.ok) throw new Error(`Failed to fetch ${src}: ${res.status}`);
  return new Uint8Array(await res.arrayBuffer());
}

const MODE_ID = { fast: 0, balanced: 1, accurate: 2 };

export class PicoCnnDetector {
  constructor(instance, wasmBytes, casBytes, modelUrls) {
    this.ex = instance.exports;
    if (typeof this.ex._initialize === "function") this.ex._initialize();
    this.maxW = this.ex.cnn_max_w();
    this.maxH = this.ex.cnn_max_h();
    this.wasmBytes = wasmBytes.byteLength;
    this.casBytes = casBytes.byteLength;
    this.modelUrls = modelUrls;
    this.cache = new Map();
    this.mode = null;
    this.sizes = { wasmBytes: this.wasmBytes, cascadeBytes: this.casBytes, cnnBytes: 0 };

    if (casBytes.byteLength > this.ex.cnn_cascade_cap()) {
      throw new Error("Cascade exceeds pico_cnn.wasm buffer capacity");
    }
    new Uint8Array(this.ex.memory.buffer, this.ex.cnn_cascade_ptr(), casBytes.byteLength).set(casBytes);
  }

  static async load({
    wasm = "./pico_cnn.wasm",
    cascade = "../../core/facefinder",
    micro32 = "../../tools/cnn/micro32_s.pcnn",
    microv2 = "../../tools/cnn/microv2_s.pcnn",
    mode = "fast",
    maxW = 640,
    maxH = 480,
  } = {}) {
    const [wasmBytes, casBytes] = await Promise.all([loadBytes(wasm), loadBytes(cascade)]);
    const { instance } = await WebAssembly.instantiate(wasmBytes, {});
    const det = new PicoCnnDetector(instance, wasmBytes, casBytes, { micro32, microv2 });
    await det.setMode(mode, maxW, maxH);
    return det;
  }

  async _getModel(key) {
    if (!this.cache.has(key)) {
      this.cache.set(key, await loadBytes(this.modelUrls[key]));
    }
    return this.cache.get(key);
  }

  async setMode(mode, maxW = 640, maxH = 480) {
    if (!(mode in MODE_ID)) throw new Error(`Unknown mode: ${mode}`);
    const ex = this.ex;
    let m1, m2 = null;
    if (mode === "fast") {
      m1 = await this._getModel("micro32");
    } else if (mode === "balanced") {
      m1 = await this._getModel("microv2");
    } else {
      [m1, m2] = await Promise.all([this._getModel("micro32"), this._getModel("microv2")]);
    }

    if (m1.byteLength > ex.cnn_model1_cap()) throw new Error("CNN1 exceeds buffer capacity");
    new Uint8Array(ex.memory.buffer, ex.cnn_model1_ptr(), m1.byteLength).set(m1);
    let m2Len = 0;
    if (m2) {
      if (m2.byteLength > ex.cnn_model2_cap()) throw new Error("CNN2 exceeds buffer capacity");
      new Uint8Array(ex.memory.buffer, ex.cnn_model2_ptr(), m2.byteLength).set(m2);
      m2Len = m2.byteLength;
    }

    const ok = ex.cnn_init(this.casBytes, m1.byteLength, m2Len, MODE_ID[mode], maxW, maxH);
    if (!ok) throw new Error(`cnn_init failed for mode '${mode}'`);
    this.mode = mode;
    this.sizes = {
      wasmBytes: this.wasmBytes,
      cascadeBytes: this.casBytes,
      cnnBytes: m1.byteLength + m2Len,
    };
  }

  detectRGBA(rgba, w, h, {
    minsize = 40,
    scalefactor = 1.1,
    minScore = 0.0,
  } = {}) {
    if (w <= 0 || h <= 0 || w > this.maxW || h > this.maxH) return [];
    const ex = this.ex;
    const nbytes = w * h * 4;
    new Uint8Array(ex.memory.buffer, ex.cnn_rgba_ptr(), nbytes).set(
      rgba.byteLength === nbytes ? rgba : rgba.subarray(0, nbytes)
    );
    const n = ex.cnn_detect_rgba(w, h, minsize, scalefactor, minScore);
    const out = new Float32Array(ex.memory.buffer, ex.cnn_out_ptr(), n * 5);
    const dets = new Array(n);
    for (let i = 0; i < n; ++i) {
      const o = i * 5;
      dets[i] = { x: out[o], y: out[o + 1], w: out[o + 2], h: out[o + 3], score: out[o + 4] };
    }
    return dets;
  }
}

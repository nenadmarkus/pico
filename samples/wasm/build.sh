#!/usr/bin/env bash
# Build standalone zero-import pico_core.wasm and pico_cnn.wasm (WASM SIMD128)
# using wasi-sdk clang (set WASI_SDK=/path/to/wasi-sdk, default /tmp/wasi-sdk).
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
WASI_SDK="${WASI_SDK:-/tmp/wasi-sdk}"
WCC="${WCC:-$WASI_SDK/bin/clang}"

if [ ! -x "$WCC" ]; then
  echo "Error: WASI clang not found at $WCC" >&2
  echo "Set WASI_SDK=/path/to/wasi-sdk (https://github.com/WebAssembly/wasi-sdk/releases)" >&2
  exit 1
fi

COMMON_FLAGS=(
  -std=c11 -O3 -Wall -Wextra -Wpedantic -Werror
  "-I$ROOT/core" "-I$ROOT/tools" "-I$ROOT/tools/cnn"
  -mexec-model=reactor -Wl,--strip-all -Wl,--gc-sections -Wl,-z,stack-size=524288
)

"$WCC" "${COMMON_FLAGS[@]}" \
  "$ROOT/samples/wasm/pico_core_wasm.c" "$ROOT/core/picornt.c" -lm \
  -o "$ROOT/samples/wasm/pico_core.wasm"

"$WCC" "${COMMON_FLAGS[@]}" -msimd128 \
  "$ROOT/samples/wasm/pico_cnn_wasm.c" "$ROOT/core/picornt.c" -lm \
  -o "$ROOT/samples/wasm/pico_cnn.wasm"

ls -lh "$ROOT/samples/wasm/pico_core.wasm" "$ROOT/samples/wasm/pico_cnn.wasm"

#!/bin/sh
# Builds the WebAssembly module and leaves it beside the JavaScript that
# loads it, as js/mini_mol.wasm.
#
# Needs the target once: rustup target add wasm32-unknown-unknown
set -eu

here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)

cargo build --manifest-path "$root/Cargo.toml" \
    --package mm-wasm --lib --release --target wasm32-unknown-unknown
cp "$root/target/wasm32-unknown-unknown/release/mm_wasm.wasm" "$here/js/mini_mol.wasm"

echo "built $here/js/mini_mol.wasm"
echo "to see the demo: python3 -m http.server --directory $here 8000"
echo "                 and open http://localhost:8000/demo/"

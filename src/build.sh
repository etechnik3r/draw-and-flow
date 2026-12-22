#!/bin/sh
# Baut src/sim.c in zwei Varianten (ein Thread / geteilter Speicher) und bettet sie als Base64 in index.html ein.
# Braucht clang und wasm-ld (Debian/Ubuntu: apt install clang lld).
set -e
cd "$(dirname "$0")"
OUT=$(mktemp -d); trap 'rm -rf "$OUT"' EXIT
C="clang --target=wasm32 -O3 -ffast-math -msimd128 -mbulk-memory -mnontrapping-fptoint -nostdlib -Wall -Wno-misleading-indentation"
L="-Wl,--no-entry,--import-memory,--export=__heap_base,--strip-all,-z,stack-size=16384"
$C $L -o "$OUT/st.wasm" sim.c
$C -DMT -matomics $L,--shared-memory,--max-memory=1073741824,--export=__stack_pointer -o "$OUT/mt.wasm" sim.c
python3 - "$OUT" <<'PY'
import sys, re, base64
p = '../index.html'; s = open(p, encoding='utf-8').read()
for k in ('st', 'mt'):
    b = base64.b64encode(open(f'{sys.argv[1]}/{k}.wasm', 'rb').read()).decode()
    s, n = re.subn(rf"(/\*wasm-{k}\*/)'[^']*'", rf"\1'{b}'", s); assert n == 1, k
    print(k, len(b), 'Zeichen')
open(p, 'w', encoding='utf-8').write(s)
PY

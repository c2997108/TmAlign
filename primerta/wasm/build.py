"""ウェブ版の計算エンジン (web/primerta.data.js) を作り直す。

  python build.py

../primerta/data/ の値か、src/ のプログラムを変えたら実行する。計算方法は Python 版から手で書き写したものなので、../primerta/*.py の計算を変えたときは、
先に src/ と web/primerta.js を同じように直す。どちらのときも、終わったら ../tests/test_wasm.py で確かめる。

必要なもの: Python 3.9 以上と numpy、Rust 1.82 以上 (https://rustup.rs) と `rustup target add wasm32-unknown-unknown`。
ウェブ版を使うだけなら、どれも要らない (できあがったファイルをリポジトリに入れてある)。

1. tables.py が、エネルギーの項の値、PCR の規則、推定誤差を src/tables.bin に書き出す
2. cargo が、それを含む WebAssembly を作る
3. WebAssembly と、画面で使う値 (試薬の一覧と規則) を、1つの .js にまとめる。ファイルを直接開いたときも読み込めるように、base64 で入れる
"""
from __future__ import annotations

import base64
import glob
import hashlib
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.abspath(os.path.join(HERE, "..", "..", "web", "primerta.data.js"))
sys.path.insert(0, HERE)
import tables   # noqa: E402
from primerta.pcr import RULES, presets   # noqa: E402

KEYS = ("name", "mono_mM", "mg_mM", "dntp_mM", "primer_uM", "assumed", "proofreading", "ta_offset_C", "ta_limit_C", "ta_fixed_C", "ta_count_rule", "vendor_rule")


def source():
    """元にしたファイルの SHA-256。作り直すのを忘れていないかを、テストで確かめるためのもの"""
    h = hashlib.sha256()
    for name in ("../primerta/data/*", "src/*.rs", "tables.py", "Cargo.toml", ".cargo/config.toml"):
        for path in sorted(glob.glob(os.path.join(HERE, name))):
            with open(path, "rb") as f:
                h.update(f.read().replace(b"\r\n", b"\n"))
    return h.hexdigest()


def settings():
    """画面で使う値"""
    return {"presets": {k: {x: p[x] for x in KEYS if x in p} for k, p in presets().items()},
            "rules": {"loss_cap": RULES["loss_cap"], "cycles": RULES["cycles"], "high": RULES["levels"]["high"], "low": RULES["levels"]["low"]}, "source": source()}


def main():
    print(f"表: {tables.build():,} バイト")
    target = os.path.abspath(os.environ.get("CARGO_TARGET_DIR") or os.path.join(HERE, "target"))
    subprocess.run(["cargo", "build", "--release", "--target-dir", target], cwd=HERE, check=True)
    with open(os.path.join(target, "wasm32-unknown-unknown", "release", "primerta_wasm.wasm"), "rb") as f:
        wasm = f.read()
    data = {**settings(), "wasm": base64.b64encode(wasm).decode()}
    with open(OUT, "w", encoding="utf-8", newline="\n") as f:
        f.write("// primerta/wasm/build.py が作ったファイル。直接書き換えないこと\n"
                "// 計算に使う値の一部は、非営利に限る条件の付いた測定値も使って推定したもの。primerta/data/README.md の「利用上の注意」を参照\n"
                f"globalThis.PRIMERTA_DATA = {json.dumps(data, ensure_ascii=False, separators=(',', ':'))};\n")
    print(f"{OUT}: {os.path.getsize(OUT):,} バイト (WebAssembly は {len(wasm):,} バイト)")


if __name__ == "__main__":
    main()

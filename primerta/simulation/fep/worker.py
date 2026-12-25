#!/usr/bin/env python
"""FEP の脚 (leg) を複数プロセスで順に処理するワーカー。

QUEUE/*.json を1つずつ予約 (mkdir は NFS でも原子的) し、ローカルディスクで
構造作成 -> HREX -> MBAR を行い、結果を RESULTS へ写す。途中で止めても再開できる。

  python worker.py QUEUE RESULTS LOCAL --procs 3
SGE からは run_worker.sh で投入する。
"""
import argparse
import json
import os
import shutil
import socket
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))


def claim(queue):
    """優先度 (ファイル名順) の高い未処理の脚を1つ予約する。"""
    for f in sorted(os.listdir(queue)):
        if not f.endswith(".json"):
            continue
        name = f[:-5]
        lock = os.path.join(queue, name + ".claimed")
        try:
            os.mkdir(lock)
        except FileExistsError:
            continue
        open(os.path.join(lock, socket.gethostname()), "w").write(time.ctime())
        return name
    return None


def process(name, a):
    spec = json.load(open(os.path.join(a.queue, name + ".json")))
    d = os.path.join(a.local, name)
    os.makedirs(d, exist_ok=True)
    py = sys.executable
    log = open(os.path.join(d, "worker.log"), "a")
    checked = os.path.join(d, "CHECK_OK")      # 検証に通った印。meta.json は検証の前にできるので、印には使えない
    try:
        if not os.path.exists(checked):
            sp = os.path.join(d, "spec.json")
            json.dump(spec, open(sp, "w"))
            subprocess.run([py, f"{HERE}/build_dna.py", sp, d, "--template", f"{HERE}/1BNA.pdb",
                            "--buffer", str(spec.get("buffer", 9.0))], check=True, stdout=log, stderr=log)
            subprocess.run([py, f"{HERE}/fep_core.py", "check", d], check=True, stdout=log, stderr=log)
            open(checked, "w").write(time.ctime())
        subprocess.run([py, f"{HERE}/fep_core.py", "run", d, "--ns", str(spec["ns"]),
                        "--seed", str(spec.get("seed", 0))], check=True, stdout=log, stderr=log)
        ok = True
    except subprocess.CalledProcessError as e:
        print(name, "failed", e, file=log, flush=True)
        ok = False
    r = os.path.join(a.results, name)
    os.makedirs(r, exist_ok=True)
    for f in os.listdir(d):
        if f.startswith(("result", "hrex", "meta", "run", "worker", "frames", "A0.", "B.")) and not f.endswith(".tmp.npz"):
            shutil.copy(os.path.join(d, f), r)
    for m in ("DONE", "FAILED"):               # やり直した脚に前回の印を残さない
        if os.path.exists(os.path.join(r, m)):
            os.remove(os.path.join(r, m))
    open(os.path.join(r, "DONE" if ok else "FAILED"), "w").write(time.ctime())


def loop(i, a):
    time.sleep(i * 5)
    while True:
        name = claim(a.queue)
        if name is None:
            return
        print(time.strftime("%m-%d %H:%M:%S"), socket.gethostname(), i, "start", name, flush=True)
        t0 = time.time()
        process(name, a)
        print(time.strftime("%m-%d %H:%M:%S"), socket.gethostname(), i, "end", name, f"{(time.time() - t0) / 60:.0f} min",
              flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("queue")
    ap.add_argument("results")
    ap.add_argument("local")
    ap.add_argument("--procs", type=int, default=3)
    a = ap.parse_args()
    for p in (a.results, a.local):
        os.makedirs(p, exist_ok=True)
    with ThreadPoolExecutor(a.procs) as ex:
        list(ex.map(lambda i: loop(i, a), range(a.procs)))

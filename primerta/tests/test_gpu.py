"""GPU 版の探索 (primerta/gpu.py) が CPU と同じ結果になること。GPU がなければ飛ばす"""
import ctypes
import os
import random
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from primerta import gpu   # noqa: E402
from primerta.conditions import Conditions   # noqa: E402
from primerta.energy import default_model   # noqa: E402
from primerta.motifs import IUPAC   # noqa: E402
from primerta.scan import Scanner, revcomp   # noqa: E402

rng = random.Random(0)
rnd = lambda n, a="ACGT": "".join(rng.choices(a, k=n))
SAR = "CGCCTGTTTATCAAAAACAT"
PRIMERS = [SAR, "TANACYTCNGGRTGNCCRAARAAYCA", "ACGTAC", "NNNNNN", "A" * 20, rnd(80)]


@pytest.fixture(scope="module")
def device():
    try:
        return gpu.Gpu()
    except gpu.GpuError as e:
        if "一致しなかった" in str(e):                      # GPU はあるのに、結果が違う
            raise
        pytest.skip(str(e))


@pytest.fixture(scope="module")
def scanners():
    return [Scanner(p, default_model(), Conditions()) for p in PRIMERS]


@pytest.fixture(scope="module")
def templates():
    site = lambda p: "".join(rng.choice(IUPAC[c]) for c in p)
    planted = [rnd(300) + site(p) + rnd(200) + revcomp(site(p)[:-3] + rnd(5)) + rnd(100) for p in PRIMERS]
    odd = ["", "A", "ACG", "ACGT", SAR, SAR[5:], SAR * 40, "A" * 2000, "AT" * 500, "N" * 300 + SAR + "N" * 40, rnd(500).lower() + "ß" + SAR.lower(), rnd(900, "ACGTRYSWKMBDHVN-U")]
    return planted + odd + [rnd(rng.randrange(1, 400)) for _ in range(30)] + [rnd(5000)]


def check(device, scanners, templates, top, margin):
    got = device.many(scanners, templates, top, margin)
    assert [len(x) for x in got] == [len(templates)] * len(scanners)
    for s, x in zip(scanners, got):
        for t, pair in zip(templates, x):
            for strand, (dG, k, i) in zip((t.upper(), revcomp(t)), pair):
                assert list(zip(dG.tolist(), k.tolist(), i.tolist())) == s.candidates(strand, top, margin), (s.primer, t[:50])


@pytest.mark.parametrize("top, margin", [(60, 10.0), (3, 4.0), (1, 1 / 3), (500, 30.0)])
def test_same_as_cpu(device, scanners, templates, top, margin):
    check(device, scanners, templates, top, margin)


def test_small_batches(device, scanners, templates, monkeypatch):
    """何回にも分けて送っても、長すぎる鋳型を CPU に回しても、結果は変わらない"""
    monkeypatch.setattr(gpu, "BATCH", 3000)
    monkeypatch.setattr(gpu, "STEP", 1 << 16)
    monkeypatch.setattr(device, "_longest", 4000)
    check(device, scanners, templates, 60, 10.0)
    assert device.many(scanners, []) == [[] for _ in scanners]


def test_errors(device, monkeypatch):
    with pytest.raises(gpu.GpuError, match="99 番の GPU はありません"):
        gpu.Gpu(99)
    monkeypatch.setattr(gpu, "_SOURCE", gpu._SOURCE.replace("p - i + n + 3", "p - i + n + 2"))
    with pytest.raises(gpu.GpuError, match="CPU と一致しなかった"):
        gpu.Gpu()


def test_failed_calculation_is_noticed(device):
    """GPU の計算が途中で失敗したら、結果を受け取るときにエラーになる (書かれなかった値を、結果として使わない)"""
    cl, C, rc = device._cl, ctypes, ctypes.c_int()
    cl.clCreateUserEvent.restype, cl.clCreateUserEvent.argtypes = C.c_void_p, [C.c_void_p, C.c_void_p]
    cl.clSetUserEventStatus.argtypes = [C.c_void_p, C.c_int]
    buf = C.c_void_p(gpu._call(cl, "clCreateBuffer", device._context, 1, 64, None))
    for status in (0, -5):                                  # 0 = 終わった、負 = 失敗した
        device._events.append(cl.clCreateUserEvent(device._context, C.byref(rc)))
        cl.clSetUserEventStatus(device._events[0], status)
        if status:
            with pytest.raises(gpu.GpuError):
                device._copy("Read", buf, np.zeros(16, np.int32))
        else:
            device._copy("Read", buf, np.zeros(16, np.int32))
        cl.clReleaseEvent(device._events.pop())
    cl.clReleaseMemObject(buf)


def test_no_driver(monkeypatch):
    def missing(name):
        raise OSError(name)

    monkeypatch.setattr(ctypes, "WinDLL" if os.name == "nt" else "CDLL", missing)
    with pytest.raises(gpu.GpuError, match="OpenCL"):
        gpu.Gpu()

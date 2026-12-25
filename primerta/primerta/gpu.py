"""鋳型から結合部位を探す計算 (scan.Scanner.many) を GPU で行う。

ドライバーに入っている OpenCL を ctypes で直接呼ぶので、追加のソフトは要らない。使うのは float32 の足し算と比較だけなので、結果は CPU と1ビットも違わない。
"""
from __future__ import annotations

import ctypes as C
import math
import os
import weakref

import numpy as np

from .conditions import Conditions
from .energy import default_model
from .scan import MASK, Scanner, encode

# 関数ごとの「返り値:引数」の型。付けないと 64 ビットのポインターが切れる
_TYPE = dict(p=C.c_void_p, i=C.c_int, u=C.c_uint, q=C.c_uint64, z=C.c_size_t, s=C.c_char_p)
_API = dict(clGetPlatformIDs="i:upp", clGetDeviceIDs="i:pqupp", clGetDeviceInfo="i:puzpp", clCreateContext="p:pupppp", clCreateCommandQueue="p:ppqp",
            clCreateProgramWithSource="p:puppp", clBuildProgram="i:pupspp", clGetProgramBuildInfo="i:ppuzpp", clCreateKernel="p:psp", clCreateBuffer="p:pqzpp",
            clSetKernelArg="i:puzp", clEnqueueNDRangeKernel="i:ppupppupp", clEnqueueWriteBuffer="i:ppuzzpupp", clEnqueueReadBuffer="i:ppuzzpupp", clFlush="i:p",
            clReleaseEvent="i:p", clReleaseMemObject="i:p", clReleaseKernel="i:p", clReleaseProgram="i:p", clReleaseCommandQueue="i:p", clReleaseContext="i:p")
_ERROR = {-4: "GPU のメモリーが足りません", -5: "GPU のメモリーか計算時間が足りません", -6: "PC か GPU のメモリーが足りません", -11: "GPU 用のプログラムを作れません"}
_NAME, _MEMORY, _LARGEST, _SHARED, _UNITS, _CLOCK, _VENDOR = 0x102B, 0x101F, 0x1010, 0x1035, 0x1002, 0x100C, 0x1001     # clGetDeviceInfo で聞くことの番号
_LANES = {0x10DE: 128, 0x1002: 64}      # 演算器1つの幅。数え方がメーカーで違う (NVIDIA、AMD、ほか) ので、速さを比べるときにそろえる

GROUP, WIDE, TILE = 256, 4, 32          # 1つの作業グループの人数、1人が受け持つ鋳型の塩基数 (カーネルの float4 の 4)、最小値をまとめる幅
BATCH = 1 << 24                         # 1回に送る鋳型の長さ (塩基)。GPU のメモリーを 100〜200 MB 使う
STEP = 1 << 28                          # 1回の実行で計算するます目の数。長く続く計算は Windows に止められるので、遅い GPU でも 0.1 秒ほどで終わる量に区切る

_SOURCE = """
#define ROW (GROUP * WIDE + 4)
#define BIG 1000.0f

// Scanner.profile と同じ計算。1つの作業グループが鋳型の一区間を受け持ち、プライマーの塩基 (行) ごとに計算する。使うのは直前の4行だけなので、5行ぶんの局所メモリーを使い回す。
// ある位置の値は、1行さかのぼるごとに4塩基 (MAX_B + 1) 左まで頼るので、区間の左に lead 塩基の助走をつける
__kernel __attribute__((reqd_work_group_size(GROUP, 1, 1)))
void fill(__global const uchar *text, __global float *best, __global uchar *arg, __constant float2 *primer, const float16 loop,
          const int n, const int size, const int reverse, __local float *rows)
{
    const int lead = 4 * (n - 1), x = get_local_id(0) * WIDE, at = (int)(get_global_id(0) / GROUP) * (GROUP * WIDE - lead) - lead + x;
    uchar base[WIDE];
    for (int j = 0; j < WIDE; j++) {
        const int k = at + j;
        base[j] = k < 0 || k >= size ? 0 : reverse ? CODE[128 + text[size - 1 - k]] : CODE[text[k]];
    }
    const int4 code = convert_int4(vload4(0, base));
    for (int a = 0; a < 5; a++) {
        vstore4((float4)(BIG), 0, rows + a * ROW + 4 + x);
        if (!x) vstore4((float4)(BIG), 0, rows + a * ROW);
    }
    float g[16];
    vstore16(loop, 0, g);
    float4 low = BIG;
    int4 end = 0;
    for (int i = 0; i < n; i++) {
        float4 f = 0;
        g[0] = primer[i].x;
        barrier(CLK_LOCAL_MEM_FENCE);
        for (int a = 0; a < 4; a++) {
            const __local float *r = rows + (i + 4 - a) % 5 * ROW + 3 + x;
            for (int b = 0; b < 4; b++) f = min(f, vload4(0, r - b) + g[4 * a + b]);
        }
        f = select((float4)(BIG), f, (code & (int)primer[i].y) != 0);
        vstore4(f, 0, rows + i % 5 * ROW + 4 + x);
        const int4 m = f < low;
        low = select(low, f, m);
        end = select(end, (int4)(i), m);
    }
    if (x >= lead && at < size) {
        vstore4(low, 0, best + at);
        vstore4(convert_uchar4(end), 0, arg + at);
    }
}

// v の a から b の手前までで、最小の値がある場所 (同じ値なら左)
int least(__global const float *v, int a, const int b)
{
    int k = a;
    float m = v[a];
    for (a++; a < b; a++) if (v[a] < m) { m = v[a]; k = a; }
    return k;
}

// 候補を選ぶとき、毎回全部を見直さずに済むように、最小値を2段にまとめておく。位置 TILE 個 -> tile、鎖の中の tile 何個か -> node
// 鎖ごとの表 strand = (tile の始め, 終わり, node の始め, 終わり, 1つの node に入る tile の数, 鎖の先頭の位置, 選んだものを置く場所, その数の上限)
int inside(__global const float *tile, const int8 s, const int q)
{
    const int a = s.s0 + (q - s.s2) * s.s4;
    return least(tile, a, min(a + s.s4, s.s1));
}

__kernel void tiles(__global const float *best, __global float *tile)
{
    const int t = get_global_id(0);
    tile[t] = best[least(best, t * TILE, (t + 1) * TILE)];
}

__kernel void nodes(__global const float *tile, __global const int8 *strand, __global const int *owner, __global float *node)
{
    const int q = get_global_id(0);
    const int8 s = strand[owner[q]];
    node[q] = q < s.s3 ? tile[inside(tile, s, q)] : BIG;
}

// Scanner.candidates と同じ順に選ぶ。1人が1本の鎖を受け持つ
__kernel void pick(__global float *best, __global const uchar *arg, __global float *tile, __global float *node, __global const int8 *strand,
                   __global const float *limit, __global int *work, __global int *out, __global int2 *found, __global int *used, const int n)
{
    const int8 s = strand[get_global_id(0)];
    __global int *w = work + 3 * s.s6;
    int c = 0;
    for (; c < s.s7; c++) {
        int q = least(node, s.s2, s.s3);
        if (node[q] > limit[get_global_id(0)]) break;
        int t = inside(tile, s, q), p = least(best, t * TILE, (t + 1) * TILE);
        const int i = arg[p], a = max(p - i - 2, s.s0 * TILE), b = min(p - i + n + 3, s.s1 * TILE);
        w[3 * c] = as_int(best[p]);
        w[3 * c + 1] = p - s.s5;
        w[3 * c + 2] = i;
        for (p = a; p < b; p++) best[p] = BIG;
        for (t = a / TILE; t * TILE < b; t++) tile[t] = best[least(best, t * TILE, (t + 1) * TILE)];
        for (q = s.s2 + (a / TILE - s.s0) / s.s4; s.s0 + (q - s.s2) * s.s4 < t; q++) node[q] = tile[inside(tile, s, q)];
    }
    const int o = atomic_add(used, c);                  // 数は鎖ごとに違うので、詰めて書き出す
    found[get_global_id(0)] = (int2)(o, c);
    for (int j = 0; j < 3 * c; j++) out[3 * o + j] = w[j];
}
"""


class GpuError(ValueError):
    pass


def _library():
    for name in ("OpenCL.dll",) if os.name == "nt" else ("libOpenCL.so.1", "libOpenCL.so"):
        try:
            cl = (C.WinDLL if os.name == "nt" else C.CDLL)(name)
        except OSError:
            continue
        for f, t in _API.items():
            getattr(cl, f).restype, getattr(cl, f).argtypes = _TYPE[t[0]], [_TYPE[c] for c in t[2:]]
        return cl
    raise GpuError(f"GPU を使えません。この PC に GPU がないか、GPU のドライバーが入っていません ({name} が見つかりません)")


def _call(cl, name, *args):
    """OpenCL の関数を呼び、失敗なら GpuError にする。何かを作る関数は、エラー番号を最後の引数で返す"""
    f, e = getattr(cl, name), C.c_int()
    make = f.restype is C.c_void_p
    out = f(*args, C.byref(e)) if make else f(*args)
    rc = e.value if make else out
    if rc:
        raise GpuError(f"{_ERROR.get(rc, 'GPU の計算に失敗しました')} ({name}、エラー {rc})")
    return out


class Gpu:
    """1台の GPU。用意に 0.2〜1 秒かかるので、1つを使い回す。使えるのは、作ったプロセスの中だけ (fork した子では使えない)"""

    def __init__(self, index=None):
        """index は GPU の番号 (0 から)。省くと、いちばん速そうなもの (単体の GPU を優先)"""
        cl, n = _library(), C.c_uint()
        self._cl, gpus = cl, []
        if cl.clGetPlatformIDs(0, None, C.byref(n)) == 0 and n.value:                   # ドライバーがなければエラーが返る
            ids = (C.c_void_p * n.value)()
            _call(cl, "clGetPlatformIDs", n.value, ids, None)
            for p in ids:
                if cl.clGetDeviceIDs(p, 4, 0, None, C.byref(n)) == 0:                   # 4 = GPU。1台もなければエラーが返る
                    ds = (C.c_void_p * n.value)()
                    _call(cl, "clGetDeviceIDs", p, 4, n.value, ds, None)
                    gpus += [(p, C.c_void_p(d)) for d in ds]
        if not gpus:
            raise GpuError("GPU が見つかりません。GPU のドライバーが入っているか確かめてください")
        info = lambda d, what: int.from_bytes(self._info(d, what)[:8], "little")
        names = [self._info(d, _NAME).split(b"\0")[0].decode("utf8", "replace").strip() for _, d in gpus]
        if index is None:
            speed = [(not info(d, _SHARED), info(d, _UNITS) * info(d, _CLOCK) * _LANES.get(info(d, _VENDOR), 8)) for _, d in gpus]  # CPU とメモリーを共有する統合 GPU は後
            index = speed.index(max(speed))
        if not 0 <= index < len(gpus):
            raise GpuError(f"{index} 番の GPU はありません (" + "、".join(f"{k}: {x}" for k, x in enumerate(names)) + ")")
        (p, d), own, self._events = gpus[index], [], []
        self.name = f"{names[index]} ({math.ceil(info(d, _MEMORY) / 2**30)} GB)"
        self._longest = min(info(d, _LARGEST) // 4, 1 << 30) - TILE**2                  # 1回に確保できる量の上限。これより長い鋳型は CPU で計算する
        weakref.finalize(self, lambda: [f(x) for f, x in reversed(own)])

        def make(kind, name, *args):
            own.append((getattr(cl, "clRelease" + kind), C.c_void_p(_call(cl, name, *args))))
            return own[-1][1]

        self._context = make("Context", "clCreateContext", (C.c_ssize_t * 3)(0x1084, p, 0), 1, C.byref(d), None, None)     # 0x1084 = どのドライバーを使うか
        self._queue = make("CommandQueue", "clCreateCommandQueue", self._context, d, 0)
        code = encode("".join(map(chr, range(128)))).tolist()                           # 文字 -> 塩基の印 (4 bit)。相補の塩基は、印の並びを逆にしたもの
        code += [int(f"{x:04b}"[::-1], 2) for x in code]
        src = f"#define GROUP {GROUP}\n#define WIDE {WIDE}\n#define TILE {TILE}\n__constant uchar CODE[256] = {{{','.join(map(str, code))}}};\n" + _SOURCE
        prog = make("Program", "clCreateProgramWithSource", self._context, 1, C.byref(C.c_char_p(src.encode("ascii", "ignore"))), None)
        try:
            _call(cl, "clBuildProgram", prog, 1, C.byref(d), b"", None, None)
        except GpuError as e:
            log = C.create_string_buffer(1 << 16)
            cl.clGetProgramBuildInfo(prog, d, 0x1183, len(log), log, None)
            raise GpuError(f"{e}\n{log.value.decode('utf8', 'replace')}") from None
        self._kernel = {k: make("Kernel", "clCreateKernel", prog, k.encode()) for k in ("fill", "tiles", "nodes", "pick")}
        # 試していない機種やドライバーで間違った値を出さないように、CPU と同じ値になることを確かめておく
        s, t = Scanner("GGWACWGGWTGAACWGTWTA", default_model(), Conditions()), ["".join(np.random.default_rng(0).choice(list("ACGTACGTN"), 3000))]
        if not all(np.array_equal(x, y) for p, q in zip(self.many([s], t)[0][0], s.many(t)[0]) for x, y in zip(p, q)):
            raise GpuError(f"{self.name} では、試しに計算した結果が CPU と一致しなかったので、使いません")

    def _info(self, d, what):
        b = C.create_string_buffer(1024)
        try:
            _call(self._cl, "clGetDeviceInfo", d, what, len(b), b, None)
        except GpuError:
            if what != _SHARED:                                                         # OpenCL の新しい版ではなくなる項目なので、答えがなくてもよい
                raise
        return b.raw

    def many(self, scanners, texts, top=60, margin=10.0):
        """-> [scanner ごとの [鋳型ごとの (+ 鎖, - 鎖)]]。[s.many(texts, top, margin) for s in scanners] と同じもの"""
        texts = [t if t.isascii() else t.upper() for t in texts]                        # upper() で長さの変わる文字だけは先に直す。ふつうの小文字は、大文字と同じに読む
        length = np.fromiter(map(len, texts), np.int64, len(texts))
        size = (length + 3 + TILE) // TILE * TILE                                       # 隣の鋳型と影響し合わないように、合わない文字を4つ以上はさむ
        end, out, a = np.cumsum(size), [[] for _ in scanners], 0
        room = np.empty(max(BATCH, size.max(initial=0)) + TILE**2, np.uint8)            # 送る前に並べる場所。使い回すほうが速い
        while a < len(texts):
            b = max(a + 1, int(np.searchsorted(end, end[a] - size[a] + BATCH, "right")))
            if size[a] > self._longest:
                part = [s.many(texts[a:b], top, margin) for s in scanners]
            else:
                part = self._batch(scanners, texts[a:b], length[a:b], size[a:b], top, margin, room)
            for x, y in zip(out, part):
                x += y
            a = b
        return out

    def _batch(self, scanners, texts, length, size, top, margin, room):
        start, M = np.cumsum(size) - size, len(texts)
        N = -(-int(size.sum()) // TILE**2) * TILE**2
        text = room[:N]
        text[:] = 32                                                                    # 空白は、どの塩基とも合わない
        view = memoryview(text)
        for t, a, b in zip(texts, start.tolist(), (start + length).tolist()):
            view[a:b] = t.encode("ascii", "replace")
        cap = np.where(length < 4, 0, np.minimum(top, (length + 2) // 3))               # 選ばれるものどうしは、3塩基以上離れている
        wide = np.maximum(TILE, np.sqrt(size // TILE).astype(np.int64))                 # 長い鎖では、2段の数をそろえると、見直す量が最も少ない
        put, nodes = np.cumsum(cap) - cap, -(-size // TILE // wide)
        first = np.cumsum(nodes) - nodes
        pad = lambda v: np.concatenate([v, np.zeros((-len(v) % TILE, *v.shape[1:]), v.dtype)]).astype(np.int32)     # 個数を作業グループの人数の倍数にする
        table = lambda a, x: pad(np.stack([a // TILE, (a + size) // TILE, first, first + nodes, wide, x, put, cap], 1))
        sides = table(start, start), table(N - start - size, N - start - length)        # - 鎖では、鋳型の並びも位置も逆になる
        owner, bufs, out = pad(np.repeat(np.arange(M), nodes)), [], []

        def buffer(x):
            """配列なら送る。数なら、その大きさ (バイト) の場所だけを作る"""
            array = isinstance(x, np.ndarray)
            bufs.append(C.c_void_p(_call(self._cl, "clCreateBuffer", self._context, 1, x.nbytes if array else x, None)))
            if array:
                self._copy("Write", bufs[-1], x)
            return bufs[-1]

        try:
            S, Q, R = len(sides[0]), len(owner), 12 * max(1, int(cap.sum()))
            text, best, arg, tile, node, owner = map(buffer, (text, 4 * N, N, 4 * N // TILE, 4 * Q, owner))
            limit, work, rows, found, used = map(buffer, (4 * S, R, R, 8 * S, 4))
            sides = [buffer(x) for x in sides]
            for s in scanners:
                n, both = len(s.primer), []
                primer = buffer(np.array([*zip([0.0, *s.stack], [MASK[c] for c in s.primer])], np.float32))
                loop = (C.c_float * 16)(*(s.loop.get((a, b), 0.0) for a in range(4) for b in range(4)))
                groups, step = -(-N // (GROUP * WIDE - 4 * (n - 1))), max(1, STEP // (GROUP * WIDE * n))
                for reverse, strand in enumerate(sides):
                    self._run("fill", groups * GROUP, GROUP, step * GROUP,
                              text, best, arg, primer, loop, C.c_int(n), C.c_int(N), C.c_int(reverse), 20 * (GROUP * WIDE + 4))
                    self._run("tiles", N // TILE, TILE, N, best, tile)
                    self._run("nodes", Q, TILE, Q, tile, strand, owner, node)
                    low = np.minimum.reduceat(self._copy("Read", node, np.empty(Q, np.float32)), first)
                    self._copy("Write", limit, np.minimum(-1.0, low.astype(float) + margin).astype(np.float32))
                    self._copy("Write", used, np.zeros(1, np.int32))
                    self._run("pick", S, TILE, 1 << 14, best, arg, tile, node, strand, limit, work, rows, found, used, C.c_int(n))
                    at, count = self._copy("Read", found, np.empty((M, 2), np.int32)).T
                    r = self._copy("Read", rows, np.empty((int(count.sum()), 3), np.int32))
                    g, k, i = r[:, 0].copy().view(np.float32), r[:, 1].astype(np.int64), r[:, 2].astype(np.int64)
                    both.append([(g[a:b], k[a:b], i[a:b]) for a, b in zip(at.tolist(), (at + count).tolist())])
                out.append(list(zip(*both)))
            return out
        finally:
            for b in bufs:
                self._cl.clReleaseMemObject(b)
            while self._events:
                self._cl.clReleaseEvent(self._events.pop())

    def _copy(self, way, buf, a):
        """配列 a を送る (Write) か、a に受け取る (Read)。受け取るときは、それまでの計算が終わるのを待つ。途中で失敗した計算があれば、エラーになる"""
        if a.nbytes:
            wait = self._events if way == "Read" else []
            _call(self._cl, f"clEnqueue{way}Buffer", self._queue, buf, 1, 0, a.nbytes, a.ctypes.data, len(wait), (C.c_void_p * len(wait))(*wait) if wait else None, None)
        return a

    def _run(self, name, size, local, step, *args):
        """size 人で実行する (step 人ずつに区切る)。args は、バッファー、値、局所メモリーの大きさ (整数)"""
        k = self._kernel[name]
        for i, x in enumerate(args):
            _call(self._cl, "clSetKernelArg", k, i, *((x, None) if isinstance(x, int) else (C.sizeof(x), C.byref(x))))
        for a in range(0, size, step):
            event = C.c_void_p()
            _call(self._cl, "clEnqueueNDRangeKernel", self._queue, k, 1, *(C.byref(C.c_size_t(v)) for v in (a, min(step, size - a), local)), 0, None, C.byref(event))
            self._events.append(event.value)
            _call(self._cl, "clFlush", self._queue)

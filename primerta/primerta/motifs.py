"""二重鎖を最近接モチーフに分解する。

表記: 上の鎖を 5'->3'、下の鎖を 3'->5' で書く。"GA/CC" は
      5'-GA-3'
      3'-CC-5'   (G-C 対の隣に A・C ミスマッチ)
180度回した書き方は同じモチーフなので、辞書順で小さい方を正規形 (canonical) とする。
"""
from __future__ import annotations

COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
BASES = "ACGT"
# 混合塩基の記号 -> 含まれる塩基
IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "U": "T", "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
         "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}


def is_wc(a: str, b: str) -> bool:
    return COMP.get(a) == b


def rotate(key: str) -> str:
    """モチーフを180度回す: 5'-xy-3'/3'-zw-5' -> 5'-wz-3'/3'-yx-5'。"""
    top, bottom = key.split("/")
    return bottom[::-1] + "/" + top[::-1]


def canonical(key: str) -> str:
    return min(key, rotate(key))


def loop_key(top5: str, l1: str, top3: str, bot5: str, l2: str, bot3: str):
    """2つの塩基対に挟まれたループを分類する。

    top5, bot5: 左側の対 (上の塩基, 下の塩基)。top3, bot3: 右側の対。
    l1: 上の鎖の不対塩基 (5'->3')、l2: 下の鎖の不対塩基 (3'->5')。
    返り値: (種類, 詳細)
    """
    n1, n2 = len(l1), len(l2)
    if n1 == 0 and n2 == 0:
        return "stack", canonical(f"{top5}{top3}/{bot5}{bot3}")
    if n1 == n2:
        return f"sym{n1}", canonical(f"{top5}{l1}{top3}/{bot5}{l2}{bot3}")
    if n1 == 0 or n2 == 0:
        # バルジは必ず上の鎖に置く
        if n1 == 0:
            top5, l1, top3, bot5, bot3 = bot3, l2[::-1], bot5, top3, top5
        return f"bulge{len(l1)}", f"{top5}{l1}{top3}/{bot5}{'-' * len(l1)}{bot3}"
    a, b = f"{top5}{l1}{top3}", f"{bot5}{l2}{bot3}"
    k = min((a, b), (b[::-1], a[::-1]))
    return f"asym{min(n1, n2)}x{max(n1, n2)}", "/".join(k)


def nn_steps(key: str):
    """対称ループ (n x n) を最近接スタック (WC|mm, mm|mm, mm|WC) に分ける。"""
    top, bot = key.split("/")
    return [canonical(f"{top[i:i + 2]}/{bot[i:i + 2]}") for i in range(len(top) - 1)]


def decompose(top: str, bot3to5: str, pairs):
    """塩基対のリスト [(i,k),...] (両方とも左から右へ増える) をモチーフの列にする。

    返り値: [(種類, 詳細, i, k, i', k')...]
    """
    out = []
    for (i, k), (i2, k2) in zip(pairs, pairs[1:]):
        kind, key = loop_key(top[i], top[i + 1:i2], top[i2], bot3to5[k], bot3to5[k + 1:k2], bot3to5[k2])
        out.append((kind, key, i, k, i2, k2))
    return out


def pairs_from_dotbracket(struct: str):
    """ヘアピンの括弧表記 -> 外側から順の塩基対 [(i,j)...]。"""
    st, out = [], []
    for i, c in enumerate(struct):
        if c == "(":
            st.append(i)
        elif c == ")":
            out.append((st.pop(), i))
    return sorted(out)

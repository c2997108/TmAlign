import os

# 行列の計算は、放っておくとプロセスごとに CPU の数だけスレッドを立て、互いに待ち合って数倍遅くなる。numpy を読み込む前に決めておく
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(k, "1")

try:
    from .cli import main
except ModuleNotFoundError as e:
    if e.name != "numpy":
        raise
    raise SystemExit("エラー: numpy がありません。次の行で入れてください\npython -m pip install numpy")

if __name__ == "__main__":
    main()

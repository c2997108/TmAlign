# パラメータの推定と検証

`primerta/data/params.json` を作り、精度を確かめるプログラムです。**予測に使うだけなら、このフォルダーは不要です。** 新しいデータを足して推定し直すときに使います。

**このリポジトリには、推定と検証に使った表の一部を、再配布の条件のために入れていません**(一覧は [data/README.md](../data/README.md#測定値の表とライセンス))。下のコマンドは、その表がないと動きません。

必要なもの: `numpy scipy pandas`。`primer3-py` があれば、検証のときに primer3 の値も並べます。

## フォルダーの中身

| 場所 | 中身 |
|---|---|
| `train/` | 学習と検証に使った測定値の表(再配布してよいと分かっているものだけ)。出典とライセンスは [data/README.md](../data/README.md) |
| `results/summary.txt` | 交差検証のまとめ。1測定ごとの予測(`cv_by_sequence.csv` と `cv_by_paper.csv` の `pred` 列、°C)は、測定値を含むので入れていない |
| `results/nupack.txt` | NUPACK 形式の公開パラメータ(dna04、2025年の dna24)との比較 |
| `results/independent.txt` | 推定に使っていない測定(Mg²⁺ 入りの溶液、TEEM、ギャップのすぐ隣のミスマッチ、マイクロアレイ)での確認 |
| `results/pcr.txt` | 増幅の遅れを計算する定数の較正と、PCR の実測での確認 |
| `posterior_cov.npz` | 推定値の共分散。`experiments/` が実験の設計と、追加データでの更新に使う |

`train/lit_duplex.csv` の `role` 列は、`train` が最初から学習に使うと決めた論文、`hold` が最初は検証用に取り置いた論文、`mg` が Mg²⁺ 入り(検証だけ)です。公開版のパラメータは `train` と `hold` の両方で推定しています。

検証の結果を見たあとで、Li 1991、Leonard 1990、Wilson 1988 の3論文(17行)を `hold` から `train` に移しました。おもに、ほかにデータのない「G·A が並ぶミスマッチ」を補うためです。`hold` での成績を引用するときは、この点に注意してください。

## 推定し直す

```powershell
python fit/fit.py fit/train fit/train/params_literature.json fit/out --use U,H,O,A
```

```powershell
python fit/export.py fit/out/fit.pkl fit/train/params_literature.json primerta/data
```

1行目は1分ほどかかります。2行目は `primerta/data/params.json`、`posterior.npz`、`fit/posterior_cov.npz` を上書きします。

- 自分の測定値を足すだけなら、推定し直す必要はありません。[experiments/README.md](../experiments/README.md) の `analyze.py melt` が、今のパラメータを出発点に更新します。
- `--use` の文字は、U = 文献(train)、H = 文献(hold)、O = Oliveira 2020、A = Array Melt です。Oliveira 2020 を除くなら `U,H,A` にします。ただし、非営利の条件が付いた論文は文献(U、H)の中にもあり、ヘアピンループの補正にも Oliveira 2020 の影響が残ります([data/README.md](../data/README.md) の「利用上の注意」)。

`train/pdesign.csv` と、`train/lit_duplex.csv` の `pairs`・`cls`・`p_design`・`self_pen`・`end_g` 列は、測定値ではなく、推定したパラメータから計算した値です。データや計算式を変えたときは、次の2つでこの列を計算し直してから `fit.py` を実行し、値が動かなくなるまでくり返します。

```powershell
python fit/screen.py fit/train fit/out/fit.pkl fit/train/params_literature.json fit/train/pdesign.csv
```

```powershell
python fit/build_literature.py fit/train/lit_source.csv.gz fit/out/fit.pkl fit/train/params_literature.json fit/train/lit_duplex.csv
```

今のデータでは、もう一度くり返しても塩基対のリストは変わらず、どの ΔG も 0.05 kcal/mol 以内、Tm も 0.1 °C ほどしか動きません。自分で集めた文献の測定値を足すときは、`lit_source.csv.gz` に同じ列で行を足し、論文の名前を `build_literature.py` の `TRAIN` に加えてください。`build_data.py` に渡す公開データの元ファイル(Oliveira 2020 と Array Melt)は、大きいのでこのフォルダーに入っていません。

`screen.py`、`build_literature.py`、`validate.py`、`pcr_features.py` は12並列で動きます。環境変数 `JOBS` で変えられます(PowerShell なら `$env:JOBS = 4`)。

## 精度を確かめる

**交差検証**(配列ごと、または論文ごとに外して予測。5並列で、それぞれ約2分と約10分)

```powershell
python fit/crossval.py fit/train fit/train/params_literature.json fit/cv_seq --by seq
```

```powershell
python fit/crossval.py fit/train fit/train/params_literature.json fit/cv_paper --by paper
```

できた `cv.csv` を `results/cv_by_sequence.csv` と `results/cv_by_paper.csv` に上書きしてから、まとめます(`results/summary.txt` ができます)。

```powershell
python fit/summarize_cv.py fit/results/cv_by_sequence.csv fit/results/cv_by_paper.csv
```

どちらの方法でも、同じ二重鎖を測った別の測定(別の塩濃度、別の論文)は学習から外します。`--by paper` は、8測定以上ある論文だけを調べます。

**NUPACK 形式の公開パラメータとの比較**(`results/nupack.txt` ができます。約30秒)。`dna04.json` と `dna24.json` はこのプロジェクトに入っていません。[Zenodo](https://doi.org/10.5281/zenodo.15299579) の `SuppMaterials.zip`(約108 MB)を展開し、中の `SuppFiles/NNModelParameterFiles` フォルダーをこのプロジェクトのフォルダーに写してから実行してください。

```powershell
python fit/compare_nupack.py NNModelParameterFiles
```

**推定に使っていない測定での確認**(`results/independent.txt` ができます。約15秒)

```powershell
python fit/validate.py
```

**PCR の定数**(`results/pcr.txt` ができます。`primerta/data/pcr_rules.json` に書き込むのは、2つ目に `--write` を付けたときだけです)

```powershell
python fit/pcr_features.py fit/train/pcr_validation.csv.gz fit/pcr_feat.csv
```

```powershell
python fit/calibrate_pcr.py fit/pcr_feat.csv
```

推奨アニーリング温度と Tm の差(−9.4 °C)の求め方は、`python fit/rychlik.py` で表示されます。

## 推定のしかた

1. 塩基対とその隣接、ループをまとめて約1,800の未知数とし、文献値と一般則を事前分布に置く(階層ベイズ)。
2. 融解温度の実測に合わせて、全データを同時に当てはめる。測定法ごとの系統的なずれ(蛍光標識、ヘアピンの種類、論文ごとの差、論文ごとのギャップの差)は、別の未知数として分ける。
3. 使うのは、設計どおりの構造が 60% 以上を占めると計算される分子だけ(Oliveira 2020 は 20% 以上)。33,637本のうち 16,555本で、内訳は [data/README.md](../data/README.md) にある。
4. 検証では、プログラム本体と同じ「すべての構造を数える計算」で予測し、実測と比べる。

設計どおりの構造(`pairs` 列)は、2本の長さが同じならずれのない対の全部、ギャップのある二重鎖なら論文どおりの1か所のギャップをはさむ対の全部です。端のほつれは、当てはめの計算の中で数えます。

## ギャップの値について

- **1塩基と2塩基**は、Array Melt(1,268本と 3,947本)と文献の二重鎖(118本と 4本)から決まっています。
- **3塩基以上**は、文献の二重鎖5本(3塩基が3本、4塩基と5塩基が1本ずつ)だけが根拠です。2塩基の値と長さの理論式からのずれを、+0.52 ± 0.26 kcal/mol の1つの値で表しています。交差検証での二乗平均平方根誤差は 3.6 °C(8本)です。推定に使っていない測定とは、向きも一致しません。TEEM の3塩基ギャップ3点では、実測の損は予測より約1 kcal/mol 小さく、Smith 2009 の1本では逆に、Tm の低下が予測より 3 °C 大きい値でした。
- **7塩基以上**のギャップをはさむ結合は計算に入れていません。
- **ギャップのすぐ隣のミスマッチ**は、全体を1つの内部ループとして扱い、長さの一般則で計算します。推定に使っていない Smith 2009 の3種類(14塩基の二本鎖の、完全対との Tm の差)で比べると、紫外融解での誤差は −2.5、+3.2、−2.2 °C、熱量測定(2種類)では −0.6、+1.2 °C でした。primer3 の誤差も同じ程度です。
- 同じようなギャップでも、損の大きさは論文によって違います。完全対の対照と比べた損は、予測に対して、LeBlanc 1991 では約1 kcal/mol 大きく、Aboul-ela 1985 では約0.7 kcal/mol 小さい値でした(どちらも8〜10塩基対の短い二本鎖)。このため、ギャップの検証結果は論文ごとに分けて示しています。
- Piao 2008(24本、どれも1つの配列をもとにしたもの)の Tm は、予測より平均で約6 °C 高い値です。ただし、同じ配列の完全対の対照2本も 4.9 °C と 6.3 °C 高く、対照との差で見れば、ギャップの損は予測とほぼ合っています(二乗平均平方根誤差 1.2 °C)。この配列が、完全対も含めて予測より安定な理由は分かりません。

## 検証結果を読むときの注意

- 「完全対からの Tm の差」は2通りあります。1つは、片方の鎖が同じ完全対が同じ論文・同じ塩濃度で測られているものだけを、その完全対と比べた値で、出力の `dTm` の精度にあたります。もう1つは、その論文の完全対すべての平均と比べた値です。
- `--by paper` で「ミスマッチ2個以上」の二乗平均平方根誤差が大きい(5.6 °C)のは、G·A が並ぶミスマッチを測った論文(Li 1991)を外すと、その種類を予測できないためです。Li 1991 の9測定を除くと 2.7 °C です。
- Mg²⁺ 入りの完全対の測定は、大部分(1,052のうち 1,044)が、このプログラムが使う Mg²⁺ の補正式を作った著者自身のものです。誤差は小さいのですが、式の独立な確認にはなりません。
- Mg²⁺ 入りの溶液でギャップを測ったデータは、Strom 2015 の10二重鎖だけです。1価の塩を加えていない溶液なので、PCR の反応液のように1価の塩と Mg²⁺ の両方が入った条件では確かめられていません。Mg²⁺ 3〜10 mM では予測の偏りが 2 °C 以内ですが、1 mM では Tm を約6 °C 高く予測します。この溶液には EDTA も 0.5 mM 入っていて、1 mM では Mg²⁺ の半分ほどが働いていません。その分を差し引いて計算しても、約4 °C 高い値です。

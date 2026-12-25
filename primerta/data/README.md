# 使ったデータと出典

プログラムが読むのは `primerta/data/` の4つのファイルだけです。中身は、下のデータから推定した定数と、文献や説明書から写した値です。

| ファイル | 中身 | もとにしたデータ |
|---|---|---|
| [`primerta/data/params.json`](../primerta/data/params.json) | 塩基対・ミスマッチ・ギャップのエネルギー(1,457項目、55 °C の ΔG と ΔH、標準誤差)。ほかに、突出端32通りと末端ミスマッチ48通りの文献の値 | 下の「1」。文献の値は、突出端が [Bommarito 2000](https://doi.org/10.1093/nar/28.9.1929) の表2、末端ミスマッチが特許 [WO2001094611A2](https://patents.google.com/patent/WO2001094611A2) の表2〜3(GG/CG の ΔH だけは、−0.7 を −6.9 に直した。−0.7 だと同じ表の ΔG と合わないので、印刷の誤りとみた) |
| [`primerta/data/posterior.npz`](../primerta/data/posterior.npz) | 推定の不確かさを表す100組の標本 | 同上 |
| [`primerta/data/pcr_rules.json`](../primerta/data/pcr_rules.json) | 結合の強さと3'側の欠陥を、増幅の遅れに直す定数 | 下の「2」 |
| [`primerta/data/buffers.json`](../primerta/data/buffers.json) | PCR試薬20製品の塩濃度と、メーカーの温度の決め方 | 各製品の説明書(ファイル内の `source`)。1価イオンの濃度は、公開されている3製品(TaKaRa Taq、NEB Taq、OneTaq)のほかは **50 mM と仮定**。実際は10〜220 mM 程度のどこかです。150 mM なら、Tm は計算より2〜3 °C(KOD FX Neo と MightyAmp Ver.2 は約 3.5 °C、PrimeSTAR GXL と Tks Gflex は約5 °C)高く、10 mM なら約1 °C 低くなります |

## 測定値の表とライセンス

パラメータの推定と検証には、測定値を整理した表(`fit/train/`)を使いました。**このリポジトリには、そのうち、再配布してよいと分かっているもの(MIT か CC BY)と、計算で求めた値だけを入れています。** 非営利に限る条件が付いたものと、条件が元の論文ごとに違うものは、入れていません。それらの測定値を含む交差検証の結果(`fit/results/cv_by_sequence.csv` と `cv_by_paper.csv`)も、入れていません。予測には、どれも不要です。比べるために引用した少数の測定値は、`fit/results/independent.txt`(Smith 2009)、`simulation/README.md`(Oliveira 2020)、`tests/test_primerta.py`(Ke 2025、Owczarzy 2004)にあります。

| `fit/train/` のファイル | ここにあるか | 中身 | ライセンス |
|---|---|---|---|
| `duplex.csv.gz` | ない | Oliveira 2020 の二重鎖 4,096本の配列と Tm | **CC BY-NC**(非営利に限る) |
| `hairpin.csv.gz` | ある | Array Melt のヘアピン 27,725本(Ke 2025)。`tm_raw_C` 列は、著者が補正したあとの値(アレイで測った Tm + 8.64 °C) | CC BY 4.0(Zenodo のデータ。GitHub にある同じデータは MIT) |
| `lit_duplex.csv`、`lit_source.csv.gz` | ない | 文献の融解実験。`lit_source.csv.gz` が論文から写した表、`lit_duplex.csv` がそれを推定用に直した 2,921測定(56の論文と特許)。配列と数値だけを集めたもの | 論文ごと(出典は [literature.tsv](literature.tsv))。**非営利に限るものが、少なくとも10論文ある** |
| `teem_bulge.csv` | ある | Bae 2021 の1塩基ギャップ 72点 | CC BY 4.0 |
| `array_16S.csv.gz` | ある | 16S rRNA 遺伝子アレイの欠陥入りプローブの損。Yilmaz 2012 の公開データ(GSE33021)から計算した値 | 論文は CC BY 4.0。GEO の登録データには利用条件の記載がない(NCBI は再配布を制限していない) |
| `teem_mismatch.csv` | ない | Bae 2020 のミスマッチとギャップ 25点(論文の図から読み取った値) | **CC BY-NC 4.0**(非営利に限る) |
| `pcr_validation.csv.gz` | ない | PCR の実測 7,358行(16の論文)。配列と数値だけを集めたもの | 論文ごと(出典は下の「2」。Weng 2026 は CC BY 4.0) |
| `smith2009.csv` | ない | Smith 2009 の Tm 18点(表1の紫外融解10点、図9の説明にある2点、表3の熱量測定6点)。14塩基の二本鎖12種類で、完全対、ミスマッチ、ギャップ、その隣り合わせ。配列は論文の図から読み取った | 論文の数値 |
| `rychlik1990.csv` | ない | Rychlik 1990 の表の11組 | 論文の表の数値 |
| `params_literature.json` | ない | 文献にあるエネルギーの表(SantaLucia 1998、SantaLucia & Hicks 2004、Allawi 1997〜1998、Peyret 1999、Watkins 2005、Bommarito 2000、Tanaka 2004、特許 WO2001094611A2 など) | 論文ごと |
| `pdesign.csv` | ある | 上のデータから、このプログラムで計算した値 | プログラムと同じ |

次の3つの表は、公開されているデータを変えたものです。プログラムのライセンスではなく、CC BY 4.0([条文](https://creativecommons.org/licenses/by/4.0/legalcode.ja))が適用されます。

- `hairpin.csv.gz`: Ke Y, Sharma E, Wayment-Steele HK ほか(2025)、[Zenodo 15299578](https://doi.org/10.5281/zenodo.15299578)。ヘアピンの配列を2本の腕とループに分け、欠陥の種類と、設計どおりの塩基対の列を加えた。
- `teem_bulge.csv`: Bae JH, Zhang DY(2021)[10.1093/nar/gkab616](https://doi.org/10.1093/nar/gkab616) の付属データ。51 の温度のうち5つの ΔΔG を残し、直線を当てはめて求めた ΔΔH と ΔΔS を加えた。
- `array_16S.csv.gz`: Yilmaz LS ほか(2012)[10.1371/journal.pone.0043862](https://doi.org/10.1371/journal.pone.0043862)、[GSE33021](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE33021)。プローブごとの蛍光の変化に曲線を当てはめ、半分がはずれるホルムアミドの濃度と ΔΔG を求めた。GEO の登録データには利用条件の記載がないので、論文と同じ CC BY 4.0 として扱っている。

## 1. 二本鎖の安定性

| データ | 使った数 / ある数 | 使い方 | 出典 | ライセンス |
|---|---|---|---|---|
| 19塩基対の中央3塩基の全組み合わせ(ミスマッチ0〜3個、67 mM Na⁺) | 3,702 / 4,096 | 学習 | Oliveira 2020 [10.1039/d0sc01700k](https://doi.org/10.1039/d0sc01700k) | CC BY-NC |
| Array Melt のヘアピン(ミスマッチ、1〜2塩基のギャップ、75 mM Na⁺) | 11,182 / 27,725 | 学習 | Ke 2025 [10.1038/s41467-025-60455-4](https://doi.org/10.1038/s41467-025-60455-4)。データは Zenodo [15299680](https://doi.org/10.5281/zenodo.15299680) と [15299578](https://doi.org/10.5281/zenodo.15299578) | データは MIT / CC BY 4.0(論文の本文は CC BY-NC-ND 4.0) |
| 文献の融解実験の寄せ集め(無標識、Na⁺) | 1,671 / 1,816 測定(違う二重鎖の数では 917 / 1,025) | 学習。検証では交差検証で外して予測 | 下の一覧 | 論文ごと(数値のみ使用)。非営利に限るものを含む |
| 同じく Mg²⁺ 入り | 1,105 測定(134 二重鎖) | 検証だけ | Owczarzy 2008 の特許 [US8055451B2](https://patents.google.com/patent/US8055451B2) (1,044)、You 2006 (32)、Strom 2015 (29) | 同上 |
| ヘアピンの紫外融解(無標識。25 mM NaCl + 50 mM Na-HEPES で約75 mM Na⁺ と、1 M NaCl) | 約70配列 | ヘアピンループの補正 | Ke 2025(上と同じ)。値は、Oliveira 2020 のうち自分で折りたたむ 19-mer にも合わせて決めた | MIT / CC BY 4.0 と CC BY-NC |
| 1塩基ギャップの損とその温度依存(TEEM) | 72 | 検証だけ | Bae 2021 [10.1093/nar/gkab616](https://doi.org/10.1093/nar/gkab616) | CC BY 4.0 |
| ミスマッチ(6点)とギャップ(19点)の損とその温度依存(TEEM) | 25 | 検証だけ | Bae 2020 [10.1093/nar/gkaa521](https://doi.org/10.1093/nar/gkaa521) | CC BY-NC 4.0 |
| ギャップのすぐ隣にミスマッチのある二本鎖と、その対照(14塩基、約 0.12 M Na⁺) | 18(12種類) | 検証だけ | Smith 2009 [10.1021/jp808260b](https://doi.org/10.1021/jp808260b) | 論文の数値 |
| 16S rRNA 遺伝子アレイの欠陥入りプローブ | 約9,500 | 検証だけ | Yilmaz 2012 [10.1371/journal.pone.0043862](https://doi.org/10.1371/journal.pone.0043862)(GSE33021) | CC BY 4.0(論文) |

検証の結果は [fit/results/summary.txt](../fit/results/summary.txt)(交差検証)と [fit/results/independent.txt](../fit/results/independent.txt)(「検証だけ」のデータ)にあります。

欠陥の種類ごとの内訳(使った数 / ある数):

| | 文献(Na⁺) | Oliveira 2020 | Array Melt |
|---|---|---|---|
| 完全に合う | 1,189 / 1,205(違う二重鎖は 442 / 449) | 64 / 64 | 1,095 / 7,890 |
| ミスマッチ1個 | 243 / 252 | 576 / 576 | 3,968 / 7,680 |
| ミスマッチ2個以上 | 112 / 114 | 3,062 / 3,456 | 904 / 3,058 |
| 1塩基ギャップ | 118 / 118 | − | 1,268 / 1,865 |
| 2塩基ギャップ | 4 / 4 | − | 3,947 / 7,232 |
| 3〜5塩基ギャップ | 5 / 8 | − | − |
| 突出端・末端ミスマッチ | 0 / 115 | − | − |

- 使わなかったもの: Array Melt では、Tm が 15〜57 °C にないもの、誤差の大きいもの、欠陥が端に近いもの、数の少ないヘアピンループ。突出端と末端ミスマッチの二重鎖は、端の値に文献の表をそのまま使うため。ほかは、設計と違う構造が多く混ざる分子です。
- ギャップとミスマッチを両方もつ二重鎖の測定は、上の表のどのデータにもありません。見つかったのは Smith 2009 の、すぐ隣り合う数種類だけです(検証だけに使いました)。
- Mg²⁺ 入りの測定で欠陥のあるものは、52測定(34 二重鎖。You 2006 のミスマッチ 24、Strom 2015 のギャップ 10)だけです。

文献の融解実験(Na⁺)の主なもの。かっこ内は点数。全部の出典は [literature.tsv](literature.tsv) にあります(`role` 列の意味は [fit/README.md](../fit/README.md))。

- 完全対と塩濃度: Owczarzy 2004 [10.1021/bi034621r](https://doi.org/10.1021/bi034621r) (738)、SantaLucia 1996 [10.1021/bi951907q](https://doi.org/10.1021/bi951907q) と 1998年の集計 (102)、Dickman 2012 [10.4236/jbpc.2012.31001](https://doi.org/10.4236/jbpc.2012.31001) (75、うち突出端 44)、Rangadurai 2022 [10.1073/pnas.2112496119](https://doi.org/10.1073/pnas.2112496119) (52、うちミスマッチ1個 10)、Sugimoto 1996 [10.1093/nar/24.22.4501](https://doi.org/10.1093/nar/24.22.4501) (50)
- ミスマッチ1個: Allawi 1997〜1998 と Peyret 1999 [10.1021/bi9825091](https://doi.org/10.1021/bi9825091) (156、うち2個以上が 56)、You 2006 [10.1093/nar/gkl175](https://doi.org/10.1093/nar/gkl175) (36、うち2個以上が 12)
- ミスマッチ2個以上と内部ループ: Fish 2007 [10.1093/nar/gkm865](https://doi.org/10.1093/nar/gkm865) (30、うち2個以上が 18)、Li 1991 [10.1021/bi00244a028](https://doi.org/10.1021/bi00244a028) (10)、Leonard 1990 [10.1093/nar/18.19.5617](https://doi.org/10.1093/nar/18.19.5617) (5)
- ギャップ: Tanaka 2005 [10.1093/nar/gki235](https://doi.org/10.1093/nar/gki235) (126、うちギャップ 83)、Piao 2008 [10.18388/abp.2008_3032](https://doi.org/10.18388/abp.2008_3032) (47、うちギャップ 24、ミスマッチ1個 18)、Strom 2015 [10.1261/rna.046631.114](https://doi.org/10.1261/rna.046631.114) (12、うちギャップ 10)、LeBlanc 1991 [10.1021/bi00230a031](https://doi.org/10.1021/bi00230a031) (7、うちギャップ 6)、Todisco 2024 [10.1093/nar/gkae091](https://doi.org/10.1093/nar/gkae091) (23、うちギャップ 5)、Aboul-ela 1985 [10.1093/nar/13.13.4811](https://doi.org/10.1093/nar/13.13.4811) (18、うちギャップ 2)
- 突出端と末端ミスマッチ: Bommarito 2000 [10.1093/nar/28.9.1929](https://doi.org/10.1093/nar/28.9.1929) (37)、特許 [WO2001094611A2](https://patents.google.com/patent/WO2001094611A2) の表

計算式: 塩補正は Owczarzy 2004 と 2008 [10.1021/bi702363u](https://doi.org/10.1021/bi702363u)。末端の項、ヘアピンループの長さの項は SantaLucia & Hicks 2004 [10.1146/annurev.biophys.32.110601.141800](https://doi.org/10.1146/annurev.biophys.32.110601.141800)。

NUPACK と UNAFold(OligoArrayAux)のパラメータは、利用条件の制限があるため、推定にも予測にも使っていません(精度を比べる `fit/compare_nupack.py` だけは、Zenodo で公開されている NUPACK 形式の表を読みます)。

## 2. PCR

| 定数 | もとにしたデータ |
|---|---|
| 結合の強さと最初の写し取りの確率(`priming`) | Weng 2026 の qPCR、5'付加配列つきの完全対 約1,200点 [10.1126/sciadv.aec9175](https://doi.org/10.1126/sciadv.aec9175)([Zenodo 17900014](https://zenodo.org/records/17900014))。試薬の塩の組成は公開されていないので、1価 50 mM、Mg²⁺ 3 mM と仮定 |
| 校正機能のある酵素の `G50` | Shaffer 2025 [10.1111/1755-0998.14119](https://doi.org/10.1111/1755-0998.14119)(Phusion、SuperFi)と上の比較 |
| 3'末端のミスマッチ12種類(`terminal`) | DECIPHER(Wright 2014 [10.1111/1462-2920.12259](https://doi.org/10.1111/1462-2920.12259))と Stadhouders 2010 [10.2353/jmoldx.2010.090035](https://doi.org/10.2353/jmoldx.2010.090035) の平均 |
| 3'末端から2〜7塩基目のミスマッチ(`internal`) | 6研究をまとめた当てはめ: Stadhouders 2010、Bru 2008 [10.1128/AEM.02403-07](https://doi.org/10.1128/AEM.02403-07)、Boyle 2009 [10.1186/1472-6750-9-75](https://doi.org/10.1186/1472-6750-9-75)、Green 2015 [10.1371/journal.pone.0128122](https://doi.org/10.1371/journal.pone.0128122)、Gohl 2021 [10.1093/nar/gkab471](https://doi.org/10.1093/nar/gkab471)、Weng 2026 のミスマッチ41点 |
| 3'側のギャップ(`template_extra`、`primer_extra`) | DECIPHER の規則。**5〜7塩基目はデータがなく、C·C ミスマッチと同じと仮定** |
| 推奨アニーリング温度と Tm の差 −9.4 °C(`taq_offset_C`) | Rychlik 1990 [10.1093/nar/18.21.6409](https://doi.org/10.1093/nar/18.21.6409)(Taq、1 kb 以下の9産物)を今の計算式で求め直した値。計算は `python fit/rychlik.py`。反応液は 50 mM KCl、1.5 mM Mg²⁺、プライマー 1 µM(論文の条件)と、Tris 10 mM、dNTP 合計 0.8 mM(仮定) |
| 増幅するかどうかの区切り(`levels`) | Döring 2019 [10.1038/s41598-019-47173-w](https://doi.org/10.1038/s41598-019-47173-w)(20プライマー×47鋳型、940組、25サイクル。鋳型はクローンした DNA で、量は書かれていない) |

検証だけに使ったもの: Shaffer 2025(Taq系の酵素)、Kayama 2021 [10.1038/s41598-021-86357-1](https://doi.org/10.1038/s41598-021-86357-1)、Lefever 2019 [10.1038/s41598-019-38581-z](https://doi.org/10.1038/s41598-019-38581-z)、Kahsen 2024 [10.7717/peerj.17787](https://doi.org/10.7717/peerj.17787)、Huang K 2024 [10.3390/genes15020215](https://doi.org/10.3390/genes15020215)、Ishii 2001 [10.1128/aem.67.8.3753-3755.2001](https://doi.org/10.1128/aem.67.8.3753-3755.2001)、Christopherson 1997 [10.1093/nar/25.3.654](https://doi.org/10.1093/nar/25.3.654)、Kwok 1990 [10.1093/nar/18.4.999](https://doi.org/10.1093/nar/18.4.999)、Sommer 1989 [10.1093/nar/17.16.6749](https://doi.org/10.1093/nar/17.16.6749)。結果は [fit/results/pcr.txt](../fit/results/pcr.txt) にあります。

## 利用上の注意

- リポジトリの LICENSE は MIT ですが、`params.json`、`posterior.npz`、`fit/posterior_cov.npz` は、**非営利に限る条件の付いた論文の測定値も使って**推定しています。Oliveira 2020(使ったのは 3,702)のほか、文献の融解実験(Na⁺)でも、1,816測定(使ったのは 1,671)のうち、少なくとも10論文の307測定(使ったのは 278)がそうです(Tanaka 2005、You 2006、Fish 2007、Bahr 2008、Owczarzy 2011、Wienken 2011、Moreira 2015、Strom 2015、Schmidt 2018、Rangadurai 2022)。`pcr_rules.json` の3'側のミスマッチの値(`terminal`、`internal`)にも、同じような条件の付いた Stadhouders 2010 の測定値を使っています。
  - 営利を目的としない研究で使うぶんには問題ありませんが、製品に組み込む、有償で配るといった場合は、権利者に確認するか、これらを外して推定し直してください(推定し直すには、このリポジトリに入れていない表が要ります)。
  - ヘアピンループの補正(`primerta/hybrid.py` の `hairpin_fix` の5つの定数)も Oliveira 2020 に合わせてあり、推定し直しても変わりません。外す場合は、この定数も決め直してください。
  - ウェブ版の `web/primerta.data.js`(リポジトリの一番上の `web/` フォルダー)にも、これらの値から作った表が入っています。ヘアピンループの補正の定数は `wasm/src/duplex.rs` にもあります。外す場合は、`python wasm/build.py` で作り直してください。
- 論文に使うときは、少なくとも Ke 2025、Oliveira 2020、Owczarzy 2004・2008、SantaLucia & Hicks 2004 を引用してください。
- 推定し直す手順は [fit/README.md](../fit/README.md) にあります。

# TmAlign

TmAlign — Local Duplex Stability Search

WEB版は[こちら](https://c2997108.github.io/TmAlign/)

概要
- クエリ配列内の各 k-mer ウィンドウを使って FASTA の各エントリを走査し、近傍の二本鎖安定性（Tm）を評価します。
- 左右フランクで 1 塩基のバルジ（ギャップ）を許容し、固定ペナルティ（10°C）を適用します。
- FASTA のエントリ単位で並列化し、各エントリの計算が終わり次第すぐに結果を出力します。

必要要件
- Python 3.8+
- リポジトリ内の `Santalucia_NN_Tm.py`（サンタルチア最近接モデル）[ThermoAlign](https://github.com/drmaize/ThermoAlign)より

基本的な使い方
- 最小実行例:
  - `python3 TmAlign.py --query CGCCTGTTTATCAAAAACAT --fasta test.fa --k 4`
- しきい値を調整（低い Tm も出力、同一率 60%以上）:
  - `python3 TmAlign.py --query CGCCTGTTTATCAAAAACAT --fasta test.fa --k 4 --min-tm 0 --min-identity 60 --cpus 4`

オプション
- `--fasta`: 入力 FASTA ファイルパス
- `--query`: クエリ配列
- `--k`: k-mer 長（デフォルト: 4）
- `--min-tm`: 出力する最小 Tm（°C、デフォルト: 30.0）
- `--min-identity`: 出力する最小一致率（% 、デフォルト: 65.0, 注：65%よりも低い値にすると、Tm値の計算で分母が極端に小さくなるケースが有り、異常に高いTm値が出力されることがある）
- `--cpus`: 並列プロセス数。`0`=CPU数、`1`=並列なし、`2+`=明示した数（デフォルト: 0）

出力形式（タブ区切り）
- 列: `Tm  contig  start  end  strand  identity(%)  query_align  db_align`
- `Tm`: 小数点以下 2 桁
- `start`/`end`: 1-based inclusive 座標（DB 側）
- `strand`: `+` はクエリ、`-` は `revcomp(query)` でのヒット
- `identity(%)`: 整列長を分母に、同一文字の位置数を分子として算出（ギャップ位置も分母に含む）
- `query_align` / `db_align`: バルジは相手側に `-` として表示されます

```
63.29	gi|15079186|ref|NC_002333.2|tax|7955|Danio	296	316	+	95.2	GTCGGTAAAACTCGTGCCAGC	GCCGGTAAAACTCGTGCCAGC
53.49	gi|15079186|ref|NC_002333.2|tax|7955|Danio	297	316	+	90.5	GTCGGTAAAACTCGTGCCAGC	-CCGGTAAAACTCGTGCCAGC
36.21	gi|15079186|ref|NC_002333.2|tax|7955|Danio	3437	3456	-	66.7	GCTGGCACGAGTTTTACCGAC	GCTGGCA-GAAACAAACCGAG
63.29	gi|11545708|ref|NC_002616.1|tax|41697|Sardinops	298	318	+	95.2	GTCGGTAAAACTCGTGCCAGC	GCCGGTAAAACTCGTGCCAGC
53.49	gi|11545708|ref|NC_002616.1|tax|41697|Sardinops	299	318	+	90.5	GTCGGTAAAACTCGTGCCAGC	-CCGGTAAAACTCGTGCCAGC
32.15	gi|11545708|ref|NC_002616.1|tax|41697|Sardinops	9732	9753	-	59.1	GCTGGCAC-GAGTTTTACCGAC	GCTCCCACAGATGAACCCCGAC
31.01	gi|11545708|ref|NC_002616.1|tax|41697|Sardinops	3890	3910	+	71.4	GTCGGTAAAACTCGTGCCAGC	GGGGGTTAAACTCCCCCCAGC
63.29	gi|12248136|ref|NC_002646.1|tax|59291|Coregonus	293	313	+	95.2	GTCGGTAAAACTCGTGCCAGC	GCCGGTAAAACTCGTGCCAGC
53.49	gi|12248136|ref|NC_002646.1|tax|59291|Coregonus	294	313	+	90.5	GTCGGTAAAACTCGTGCCAGC	-CCGGTAAAACTCGTGCCAGC
34.88	gi|12248136|ref|NC_002646.1|tax|59291|Coregonus	13601	13621	+	66.7	GTCGGTAAAACTCGTGCCAGC	CTCGGTCAGGCCATTGCCAGC
63.29	gi|12248150|ref|NC_002648.1|tax|81385|Polymixia	297	317	+	95.2	GTCGGTAAAACTCGTGCCAGC	GCCGGTAAAACTCGTGCCAGC
53.49	gi|12248150|ref|NC_002648.1|tax|81385|Polymixia	298	317	+	90.5	GTCGGTAAAACTCGTGCCAGC	-CCGGTAAAACTCGTGCCAGC
34.58	gi|12248150|ref|NC_002648.1|tax|81385|Polymixia	1319	1340	+	72.7	GTCGGTAAAACTCGTGC-CAGC	GCCAGTAAAACTCAAGCACAGT
30.40	gi|12248150|ref|NC_002648.1|tax|81385|Polymixia	10331	10351	-	57.1	GCTGGCACGAGTTTTACCGAC	GCACACACGGAACAGACCGAC
63.29	gi|12248164|ref|NC_002647.1|tax|91975|Diplophos	294	314	+	95.2	GTCGGTAAAACTCGTGCCAGC	GCCGGTAAAACTCGTGCCAGC
53.49	gi|12248164|ref|NC_002647.1|tax|91975|Diplophos	295	314	+	90.5	GTCGGTAAAACTCGTGCCAGC	-CCGGTAAAACTCGTGCCAGC
```

並列実行と並び順
- 並列単位は FASTA のエントリ（レコード）ごとです。
- 各エントリ内の結果は Tm の降順でソートして出力します。
- エントリ間では「完了順」に出力されます（入力順は保証しません）。

アルゴリズムの要点
- クエリの各 k-mer ウィンドウをキーに一致位置を探索（オーバーラップ含む）。
- 左右フランクについて、ベースライン（ギャップなし）・DB 側 1 塩基バルジ・クエリ側 1 塩基バルジを評価し、最も高い Tm を採用（バルジには 10°C のペナルティ）。
- 採用整列に対して `Santalucia_NN_Tm.py` のモデルで Tm を計算します。

ヒント・注意
- 出力はエントリの計算が完了した単位で順次流れます。出力を入力順に強制したい場合はご相談ください。
- 同一率の算出はギャップ位置も分母にカウントします（`a == b` で一致判定）。
- 既定の電解質条件・濃度はコード内で設定されています（`TmAlign.py` 内参照）。

例
- 高感度探索（Tm しきい値をゼロ、同一率 55%以上、8 並列）
 - `python3 TmAlign.py --fasta your.fa --query ACGT... --k 3 --min-tm 0 --min-identity 40`

## TmBLAST — 複数クエリ + 縮重塩基対応

概要
- 複数のクエリ配列を一括で検索します（`--query` の複数指定、またはファイル入力）。
- クエリ配列に含まれる IUPAC 縮重塩基（R,Y,S,W,K,M,B,D,H,V,N）を A/C/G/T の全組み合わせに展開して TmAlign ロジックで検索します。

使い方
- 単純な例（2 クエリを指定）
  - `python3 TmBLAST.py --fasta target.fa --query ATGCRN --query TTYGGA --k 4`
- クエリファイルから（FASTA もしくは1行1クエリ、任意で`id\tseq`）
  - `python3 TmBLAST.py --fasta target.fa --queries-file queries.fa --k 4`

主要オプション
- `--fasta`: 参照 FASTA
- `--query`: クエリ配列（複数回指定可、IUPAC 可）
- `--queries-file`: クエリファイル（FASTA か、`id\tseq` または `seq` の行）
- `--k`, `--min-tm`, `--min-identity`, `--cpus`: `TmAlign.py` と同じ意味
- `--max-expansions`: 1 クエリあたりの展開上限（既定: 100000）

出力形式（タブ区切り）
- 列: `query_id  expanded_query  Tm  contig  start  end  strand  identity(%)  query_align  db_align`
- `query_id`: クエリ名（FASTA ヘッダ、または `q1`, `q2`, ...）
- `expanded_query`: 縮重展開後の A/C/G/T のみの配列

注意
- 縮重の展開は指数的に増大することがあります。既定では `--max-expansions` を超えると打ち切ります（標準エラーに警告）。
- 出力は各展開クエリごとに DB ヒット（座標・向き・整列）で重複排除しています。

例
- 付属のサンプルで実行:
  - `python3 TmBLAST.py --fasta test-mito.fa --queries-file test-primer.fa --k 4 --min-tm 0 --min-identity 40`
 - 出力例（先頭数行）:
```
MiFish-F	GTCGGTAAAACTCGTGCCAGC	63.29	gi|NC_000860.1|ref|NC_000860.1|tax|8038|Salvelinus	293	313	+	95.2	GTCGGTAAAACTCGTGCCAGC	GCCGGTAAAACTCGTGCCAGC
MiFish-F	GTCGGTAAAACTCGTGCCAGC	53.49	gi|NC_000860.1|ref|NC_000860.1|tax|8038|Salvelinus	294	313	+	90.5	GTCGGTAAAACTCGTGCCAGC	-CCGGTAAAACTCGTGCCAGC
MiFish-R	CATAGTGGGGTATCTAATCCCAGTTTG	66.49	gi|NC_000860.1|ref|NC_000860.1|tax|8038|Salvelinus	484	510	-	100.0	CAAACTGGGATTAGATACCCCACTATG	CAAACTGGGATTAGATACCCCACTATG
```

## Web アプリ版

[公開ページ](https://c2997108.github.io/TmAlign/) か、ルートにある `index.html` をブラウザで開くと、インストールなしで使えます。計算はすべてブラウザの中で行い、配列はどこにも送りません。

1. クエリ（プライマー）と参照の FASTA を、ファイルで選ぶか、貼り付けます。クエリは、1 行に 1 本（配列だけか、`名前<TAB>配列`）でもかまいません。
2. 使う PCR 試薬を選び、「Run TmBLAST」をクリックします。

### プライマーの組

F と R の組は、名前の付け方で決まります。同じ組に F や R が何本あっても、すべての組み合わせで産物を調べます。

- **名前（FASTA では、見出しの最初の空白まで）の最後の文字だけが F と R で違う**: `>MiFish-F` と `>MiFish-R`
- **名前のあとに、空白、組の名前、空白、F か R を書く**: `>LCO COI F` と `>HCO COI R`。そのあとに続く言葉は読みません。組の名前の大文字と小文字は区別します。FASTA でない入力では、`LCO COI F<TAB>配列` と書きます。

両方に当てはまるときは、書かれた組の名前を使います。たとえば `>MiFish-U-F MiFish F` は、`>MiFish-R` と同じ組になります。1 本を 2 つの組で使うときは、組ごとに 1 回ずつ書きます。

同じ名前（FASTA では、見出しの最初の空白まで）のプライマーが 2 本以上あると、結果では、`12S MiFish F` や `Primer 3` のように、見出しの続きも付けて見分けます。それでも同じなら、番号を付けます。名前も配列も同じものは、1 本にまとめます。

### 計算エンジン

- **primerta（既定）**: [primerta](primerta/README.md) の計算を WebAssembly にしたものです。プライマーごとの Tm と推奨アニーリング温度、結合部位ごとの Tm、プライマー対ごとの産物と、その増えやすさを出します。
- **従来エンジン**: `TmBLAST.py` と同じ方法（k-mer で探し、近似 NN モデルで Tm を計算）です。以前の結果と比べたいときに選びます。

primerta エンジンを使うとき:

- 画面の RAW 出力では、プライマーと鋳型を上下に並べ、合わない塩基に色を付けます。保存する TSV の初めの 10 列は `TmBLAST.py` と同じで、その右に primerta の列が続きます（[列の説明](primerta/README.md#出力の主な列)）。
- プライマーダイマーの度合いを、同じ組のプライマーどうしと、同じプライマーの 2 本どうし（セルフダイマー）で調べて、ページの最後にあるプライマーの表の「注意」に書きます（[目安の決め方](primerta/README.md#プライマーダイマー)）。
- Tm は、選んだ試薬の塩濃度での値なので、従来エンジンの Tm とは違います。「Tm − 5 °C」のような目安を当てはめず、推奨アニーリング温度（Ta_rec）と、増幅が遅れ始める温度（Ta_max）を使ってください。
- 部位 1 か所ごとの計算は、Python 版（`python -m primerta`）と同じです。部位の決め方は少し違い、プライマーを真正面に置いた範囲で計算した値だけを出します（範囲がずれると、部位の端が切れて、Tm が実際より高く出ることがあるため）。そのため、弱い部位では、位置や Tm が Python 版の `scan` と違うことがあります。
- 手早い計算で場所を絞ってから探すので、弱い部位を、まれに見落とします。`min Tm` が 30 °C、`min identity` が 65 % のとき、試しに調べた約 12 万か所のうち 9 か所でした（30〜35 °C の部位）。`min identity` を 50 % 以下にすると 0.02 % ほどになり、縮重塩基の多いプライマーでは、時間が約 4 倍かかります。
- 結果に出すのは、プライマー 1 本あたり、結合の強い 2 万か所までです。
- 鋳型は直線とみなします。環状ゲノムの始点をまたぐ産物も探すときは、Python 版の `scan --circular` を使ってください。
- Chrome / Edge 96、Firefox 89、Safari 16.4 以降で動きます。
- 計算時間の例（8 コアのノート PC）: プライマー 12 本 × 4 kb で約 0.2 秒（従来エンジンは 3.5 秒）、12 本 × 1 Mb で約 4 秒、縮重塩基のない 1 組 × 50 Mb で 2〜3.5 秒。縮重塩基が多いプライマーほど、時間がかかります。
- 計算に使う値の一部は、非営利に限る条件の付いた測定値も使って推定したものです。製品に組み込む場合などは、[利用上の注意](primerta/data/README.md#利用上の注意) を確認してください。

### 開発者向け

GitHub Pages では、リポジトリのファイルをそのまま公開します（ビルドは不要）。

- `web/queries.js`: プライマーの入力を読み、F と R の組を作るプログラム（どちらのエンジンでも使う）
- `web/primerta.js`: 鋳型の FASTA を読み、Web Worker に計算を分けて、結果をまとめるプログラム
- `web/primerta.data.js`: WebAssembly と試薬の一覧。`primerta/wasm/build.py` が作るファイルなので、直接書き換えないでください。`primerta/primerta/data/` の値か `primerta/wasm/` のプログラムを変えたら、`python primerta/wasm/build.py` で作り直します（Rust が必要）。
- `web/app.bundle.js`、`web/tmblast*.js`、`web/nn_tm.js`: 従来エンジン

計算方法は、Python 版から手で書き写したものです。`primerta/primerta/*.py` の計算を変えたら、`primerta/wasm/src/` と `web/primerta.js` も同じように直して作り直し、`python -m pytest primerta/tests/test_wasm.py` で確かめてください（Node.js 18 以上が必要）。プライマーどうしのダイマーの計算だけは、ウェブ版にしかありません（同じプライマーの 2 本どうしの Tm は、`python -m primerta tm` にも出ます）。検算に使う Python の式は、`primerta/tests/test_wasm.py` の `dimer` にあります。

従来エンジンの Web Worker は、ファイルを直接開いたときには使えないので、時間がかかります。簡易サーバで提供すると使えます。
  - 例: `python3 -m http.server` で起動し、`http://localhost:8000/` にアクセス。

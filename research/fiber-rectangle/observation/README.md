# 観測と情報の消失　算術繊維長方形論 第I〜XVIII部

2026年12月28日　研究ノート ｜ [図解と読書案内（PDF 4ページ）](guide.pdf) ｜ [原稿の総目次](../README.md) ｜ [交換対称性の算術](../v18/README.md) ｜ [検算結果](examples.json)

**負閉路を全ての長さで数えたのに、配置のどこが分からなくなるのか。** [第XVIII部の例と証明](part18.md) では、5行4列の二つの符号表でこの問いを調べる。どちらも負4閉路が36個、負6閉路が104個、負8閉路が192個ある。さらに列を二本ずつ選び、負4閉路の数を列対別に記録しても全て一致する。

しかし、一本目と二本目が負4閉路を作る行対の集合を $A$、三本目と四本目のそれを $B$ とすると、次の違いがある。

| 元の符号表から読む量 | 配置1 | 配置2 |
|---|---:|---:|
| $A$ の大きさ | 6 | 6 |
| $B$ の大きさ | 6 | 6 |
| 両方で負となる行対の数 | **6** | **4** |
| 一方だけで負となる行対の数 $D$ | 0 | 4 |
| 四列の積を行方向に足した絶対値 $J$ | 5 | 3 |

第I部で導入した長方形の符号を、二つの列対で **同じ行対にそろえて** 読むと差が戻る。一般に行数を $r$ とすれば $J^2=r^2-4D$ である。この例ではどの列の分け方でも $D$ は同じで、行・列の符号反転にも依存しない。従って二配置は切替同型でない。さらに、指定した代表で両側に正辺を入れると、負6閉路数に $6\cdot 2\cdot 4=48$ の差が現れる。

- [四列を選ぶ理由と二値検査の最小回数](part18.md) の §§4–7 は、列型の本数が全て異なる交換族を扱う。§8 が上表の例と [負6閉路の別稿](../v18/six-cycles/README.md) を結ぶ。
- [負8閉路の係数3の由来](../v18/characters.pdf) は補論 §§2–3。行の三つの4閉路から一つずつ混合項が残る条件を調べる。上の差48では、四列の組分けを数えている。
- [切替と集計の違い](part04-07.md) は、符号付きグラフを初めて読む場合の入口。個々の閉路の符号があれば全域森を使って復元できる理由から始める。

## 各部の原稿と、手で追える例

部番号は原稿の案内に、右端は今回の読書記録に移る。各記録に原稿の該当節・定理、仮定、例、外部文献の役割を記した。第I部からの順序は研究の展開を示す。全ての定理が直前の部を仮定するわけではない。

| 原稿 | 観測するもの | 残る違い、追加で調べるもの | 記録 |
|---|---|---|---|
| [I](../README.md) | 行・列の位相を除いた四隅の積 | 全ての長方形と、平均した純度の違い。3ビットで純度 $3/8$ | [位相](part01-03.md) |
| [II](../v2/README.md) | 欠測のある表、測定分岐 | 四角形がない表の負の六角形。分岐の記録を残す効果 | [欠測](part01-03.md) |
| [III](../v3/README.md) | 雑音のある観測の要約 | $K_4$ の例で1ビット化による追加の二乗損失 $1/112$ | [圧縮](part01-03.md) |
| [IV](../v4/README.md) | 長さ別の負閉路数 | $K_8$ で負三角形7個に属する頂点の数が1と2に分かれる | [衝突](part04-07.md) |
| [V](../v5/README.md) | 列型の全モーメントと閉路数 | $K_{3,6}$ の負4閉路数は18で一致、負6閉路数は72と56 | [逆変換](part04-07.md) |
| [VI](../v6/README.md) | 二辺を動かした四つの応答 | 対角が同じ26でも、混合差分は2 | [二辺の効果](part04-07.md) |
| [VII](../v7/README.md) | 独立な公平符号の近傍での変更 | 局所での識別半径と全体の衝突率を分ける | [局所剛性](part04-07.md) |
| [VIII](../v8/README.md) | スピン状態数を変えた分配関数 | 二状態で一致する108例を三状態で分ける。行列式と交代和の違い | [端子の順序](part08-12.md) |
| [IX](../v9/README.md) | 最大次数3での応答 | 24頂点の例で三状態の差が $-3$ | [次数制限](part08-12.md) |
| [X](../v10/README.md) | 局所の偶奇と全体の値 | 辺で結合した後に局所の差が消える条件 | [結合](part08-12.md) |
| [XI](../v11/README.md) | グラフの選び方と消失判定 | 全角柱で零でも別の10頂点の検査で2 | [検査の範囲](part08-12.md) |
| [XII](../v12/README.md) | 境界を貼り合わせた後の応答 | 許す続きによって必要な線形記憶の次元が変わる | [貼り合わせ](part08-12.md) |
| [XIII](../v13/README.md) | 確率、射影後、状態全体 | $2+8$ 次元の例で古典記録を自由に使うと必要な量子次元は1、8、10 | [記憶](part13-16.md) |
| [XIV](../v14/README.md) | 成功を条件にした出力 | 入力に依存しない成功確率とラベル分布の復元 | [事後選択](part13-16.md) |
| [XV](../v15/README.md) | 測定の対称性と極値 | 成功確率と疎化した後の平均純度の違い | [評価量](part13-16.md) |
| [XVI](../v16/README.md) | 失敗側の行列 | 既知の成功方向の独立性、同じ射影の二ラベル | [逆問題](part13-16.md) |
| [XVII](../v17/README.md) | 整数行列による比較 | 法8で候補が $4\to2\to1$。比較不足と割り算の障害を分ける | [整数上の復元](part17.md) |
| [XVIII](../v18/README.md) | 交換を保つ負閉路ベクトル | 四列で初めて見える差。5行36列で1回、9行の指定族で4回の二値検査 | [交換と復元](part18.md) |

## 何を失ったと呼ぶか

配置の集合を $X$、最初から許す操作が定める同値関係を $\sim$ とする。観測 $O$ が同値な配置で同じ値を返すとき、商集合上に写像 $\bar O([x])=O(x)$ が定まる。実際の読み $y$ に残る候補は

$$
\mathcal F_y=\{[x]\in X/{\sim}\mid \bar O([x])=y\}.
$$

1. **同一視する自由度。** 第I部の行・列位相、第IV部の切替など。取り除くことを先に決めた差である。
2. **集計で失った区別。** $\mathcal F_y$ に二つ以上の類が残る。全配置に対する復元には、追加観測が各繊維の上で単射になればよい。既にある記録 $y$ の関数を足しても候補は減らない。
3. **雑音と推定。** 真の読みが確率的に変わる場合は分布と損失関数が必要になる。第III部で平均二乗誤差を扱う理由である。

[第XVII部](part17.md) は可換群の値を持つ比較を整数行列で扱う。[第XVIII部](part18.md) では、特定の交換族に制限すると、幾何的な変更はアフィン関数の加算になる。全ての交換を一様に選べば負閉路数を知った後にも $2^m-m-1$ ビットの切替同型類の情報が残り、同数の長方形の偶奇を読めば復元できる。整数行列を適用するのはこの追加観測である。一般の負閉路数を線形と仮定する必要はない。

## 基礎文献の入口

以下は各記録の末尾に詳しく記した出典のうち、どの問いをどこから引いたかをたどるための入口である。

| 主題 | 出発点と使用箇所 |
|---|---|
| 位相多項式と閉路の積 | [Amy–Azimzadeh–Mosca](https://arxiv.org/abs/1712.01859) の CNOT と位相、[Cavaleri–D’Angeli–Donno](https://doi.org/10.1007/s10801-020-00977-w) の閉路と平衡性。第I〜II部 |
| 負閉路数 | [Schaefer–Zaslavsky 掲載版](https://doi.org/10.26493/1855-3974.1605.43F) の予想1.1・5.1、§5.5。次元、衝突、比率の三問。第III〜VII・XVIII部 |
| 状態数と貼り合わせ | [Markström](https://arxiv.org/abs/1401.6335v2) 予想5.2、[Wang](https://doi.org/10.5281/zenodo.23235575) §6、[Carqueville](https://arxiv.org/abs/1607.05747) の曲面の理論。第VIII〜XII部 |
| 量子測定 | [Watrous](https://cs.uwaterloo.ca/~watrous/TQI/TQI.3.pdf) §3.3 の識別、[Kotowski–Oszmaniec](https://arxiv.org/abs/2501.09339) の射影測定による模擬。第XIII〜XVI部 |
| 整数と情報量 | [Hatcher](https://pi.math.cornell.edu/~hatcher/AT/ATch3.pdf) §3.1 定理3.2 の普遍係数定理、[Shannon](https://people.math.harvard.edu/~ctm/home/text/others/shannon/entropy/entropy.pdf) の条件付きエントロピー。第XVII〜XVIII部 |

## 再現と記録

[案内PDFの生成コード](make_guide.py) は Python、ReportLab、PyMuPDF、fontTools、Noto Sans CJK JP を使用する。PDF の下線から原稿と各記録の固定版に移動できる。下記の数学の検算にこれらの追加パッケージは不要。

リポジトリのルートから Python 3.10 以降の標準ライブラリで実行する。差分が空であれば [保存した出力](examples.json) と一致する。

```sh
python3 -B research/fiber-rectangle/observation/check_examples.py | diff -u research/fiber-rectangle/observation/examples.json -
```

[検算コード](check_examples.py) は第I〜III部の小例、$K_8$ の全長、108個のトレース、法8の例、5行36列の全16交換、9行の交換関数256通り、上表の二配置と正辺追加後の閉路数を調べる。9行の検算対象は交換関数と整数行列である。全18部の主定理を再検証したものではない。

[調査開始時の第I〜XVIII部](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/tree/73220a0ca5e25ff9d193ccc717a6f6e960e04b63/research/fiber-rectangle) からの記録順は [I〜III](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/commit/e9535736ceb6629e12aced121cfc1b06e45a9ed3) → [IV〜VII](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/commit/22fa57cec0ba74a0aac1c9b205e6c8f4955476c4) → [VIII〜XVI](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/commit/76d0e0c727e0c29688f9fc5a46ca6ba0e258e4a2) → [XVII〜XVIII](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/commit/7fee2e0f2be8af92debed59bb99cb3bcf8718d78) → [別稿の追加](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/commit/7bc638954f8cf42aa65fcfca3ab782cad4aac1a3) → [四列の最小性と重なりの式](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/commit/149b8db1675bbe446ecbd2f6fd9c98e20bcec6b9)。

シリーズは研究稿である。各記録で外部文献の結果、原稿の主張、今回の導出を区別した。Lean の範囲は各部の監査記録に従う。今回の追加証明は未査読・Lean未形式化である。

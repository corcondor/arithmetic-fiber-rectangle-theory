# OpenAI の数学原稿から使える証明を選ぶ

2027年1月2日 JST　柴原勇太（corcondor）と AI の共同研究、未査読。柴原の研究課題と着想に沿って AI が文献の選別、応用の導出、検算を担当した。

[記号をまとめた日本語稿](Sectors.pdf) ｜ [等重み・周期の日本語稿](../weightflow/RecoveryMap.pdf) ｜ [証明と検算の索引](README.md)

## 何をどこまで読んだか

[openai/math の固定版](https://github.com/openai/math/tree/a2bbc6fd79ca59f967fa6599169d1e688ca75185)の索引で386項目（枝分かれを含む821原稿）を分類し、次の関連原稿で仮定・結論と必要な証明箇所を調べた。以下の番号はこの版の項目で、査読状況や正しさの格付けではない。全原稿の全証明を検証したわけではない。外部の深い定理は入力として明示し、今回の証明案のどこまでが単独で成立するかを記した。

今回の使い分けは次の通り。

| 目的 | 参照先 | 実際に使ったもの |
|---|---|---|
| 同時観測が初めて効く次数を決める | 180 | 対状態の反転消去、循環、白面の木 |
| 最小検出器の個数と局所制約を扱う | 113、120、126 | 完全マッチングへの帰着、最大エントロピーと半正定値表現 |
| 全符号のフーリエ変換を高速化できるか判定する | 130、274、379 | 線形包の証明、質問計算量、回路の区別 |
| 多重ゼータ値の独立性と無理数度を分けて調べる | 017、382 | 正則閉路への移行、Hoffman 語、部分空間定理 |
| 消えた量を別の観測で回復する | 素粒子論、SU(N)、218、267 | 特殊化を分離した計算、色添字の縮約、順序の積分 |

## 1　グラフの側から観測の下限を求める

**[180　Barnette 予想の対状態法](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Paired-states-and-Hamiltonian-cycles-in-cubic-bipartite-planar-graphs-September-24-2026/paper.pdf)** が最も直接役立った。入力は頂点 3 連結の単純三正則二部平面グラフである。任意の符号グラフの結果として使うことはできない。[元原稿の数式](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Paired-states-and-Hamiltonian-cycles-in-cubic-bipartite-planar-graphs-September-24-2026/build/paper.tex)から、双対側での全単射二つの組、閉路ごとの向きの反転、相手の選び方の相殺を取り出した。

* [独立な接続変数](pairs.md)を導入して、符号重みの消滅次数を座標の同時指定に移す。最小被覆の成分数 $c$ が最初に差の出る周辺分布の次数。状態数は少なくとも $2^c$ で、等号時は交互符号の立方体になる。これは柴原が考えた低次分布の一致を、別の対象に移したもの。
* [二極と $k$ 区画の族](rings.md)は任意の $c=k-1$ で等号を達成する。閉路総数 $(k+2)2^{k-1}$ に対して、一様な切替類で符号和が消えない確率は $((1+\sqrt{33})/8)^k$ に漸近する。この数え上げ自体は 180 の存在定理を必要としない。
* [二本の木に分けた両側の差](splitting.md)を整数全体で生成すると、標数を変えるたびに一から計算する必要がなくなる。分離三角形に沿う直和では境界条件の実現可能性を 180 から借りる。有限の格子検査は 180 に依存しない。[plantri](https://users.cecs.anu.edu.au/~bdm/plantri/) の入力の完全性に依存し、頂点数の上限がある。

[181　全辺の閉路・単辺分解](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/A-linear-cycle-and-edge-decomposition-of-every-graph-September-24-2026/main.pdf) の $O(n)$ 個という評価は全辺を分解するためのもの。今回の $c$ は決められた面ごとに一本を取り、指定された頂点をちょうど二回覆う制約を持つ。[131　次数列を固定した辺交換](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Polynomial-Mixing-of-the-Switch-Chain-for-Every-Graphical-Degree-Sequence-September-25-2026/main.pdf) では頂点の次数を保ったままグラフを変える。頂点の符号を反転する切替とは標本空間が異なる。いずれの定理も切替同型類の比の問題を解く根拠には用いなかった。

## 2　局所測定、完全マッチング、情報量

[113　一般グラフの完全マッチング数の近似](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/A-Fully-Polynomial-Randomized-Approximation-Scheme-for-Perfect-Matchings-in-General-Graphs-September-23-2026/main.pdf)に、[各頂点の三角形と辺上のダイヤモンド](matching.md)を組み合わせた。最小 $T$ 結合数の近似誤差を、完全マッチング近似の誤差と、最小値より上にある項の総量に分ける。後者は辺の総数を $m$ として $2^{m-R}$ 以下。前者の乱択アルゴリズムは 113 に依存する。[120　次数を指定した部分グラフ](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Almost-Linear-Time-Maximum-Cardinality-Matching-in-Sparse-General-Graphs-September-24-2026/main.pdf)を使うと、各頂点の検査回数に上限を設けた極小 $T$ 結合の構成にも応用できる。「極小」は辺を一本以上取り除いて同じ境界を保てないという意味で、総費用が最小であることを要求しない。

[113 のエントロピー評価](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Entropy-and-Face-Dimension-of-the-Perfect-Matching-Polytope-September-23-2026/main.pdf)は、[符号付き交換の強度を微分したとき](geometry.md)に直接使える。平均した先頭係数の規格化を $Z$ とすれば $\nabla\log Z$ は完全マッチングの辺周辺確率、ヘッセ行列は共分散。最大エントロピーは $\log Z-\theta\cdot\nabla\log Z$ で、辺周辺確率しか知らなくても上下界を出せる。これに対し [126　完全マッチングの半正定値表現](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Exponential-PSD-rank-of-positively-shifted-matching-matrices-October-5-2026/shifted-matching-psd.pdf)のうち[選定された命題](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/ComparatorChallenges/MatchingAffineLift.lean)の超多項式下界を使うと、三正則グラフでも可能な周辺確率の閉包を小さな半正定値行列で厳密に表せない族が生じる。この下界は近似や線形最適化を排除しない。

## 3　フーリエ変換の何が速くなったか

三つの異なる計算を分ける。

1. **一列の全行積だけを求める。** [古典・量子の質問数](geometry.md)は最小 $T$ 結合の辺数を $t$ として $t$ と $\lceil t/2\rceil$。これは[量子多項式法](https://arxiv.org/abs/quant-ph/9802049)と直交性で示せる。[274　QAC のパリティ下界](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Product-projection-localization-and-the-QAC0-parity-lower-bound-September-24-2026/paper.pdf)を前提に、次数が一様有界な対象頂点が多数あるとき、全入力を渡す定数深さの所定の量子回路でも平均の相関が消えることを別に示した。質問数と回路深さを取り違えない。
2. **全ての相関を同時に求める。** $r=|V|-\text{連結成分数}, M=2^r$。温度だけを変えても、一般の固定強度で入力が全空間を張ることを[四つの交換模型](fourier.md)で証明した。従って温度を補助入力に持たない固定二入力線形回路に、[379　有限フーリエ変換の対数指数](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf)の $\Omega(M\sqrt r)$ と $O_\epsilon(M(1+r)^{1/2+\epsilon})$ が適用される。[Josh Alman の独立した上界（第 1 版）](https://hexagonmath.org/2612.12732v1)も採用すると $\Theta(M\sqrt r)$。仮定する回路モデルを変えてはいけない。
3. **手順や添字の計算まで含める。** [130　厳密 DFT](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/An-explicit-power-saving-for-the-exact-discrete-Fourier-transform-September-25-2026/main.pdf) は指定した一の原始根を受け取る演算機で $O(n(\log n)^{1-10^{-13}})$ を掲げる。[同項の有限テンソル版](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Finite-tensor-savings-and-exact-Fourier-circuits-September-25-2026/main.pdf)と役割が違う。これを浮動小数点 FFT の実測値や、法 $2^k$ の環でのビット計算量として使う根拠はない。今回の小例は整数または有理数の通常のバタフライ演算で[独立検算](fourier.txt)した。

## 4　一閉路と二つの外部定理

[017　円周率の無理数度](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-irrationality-exponent-of-pi-is-2-September-24-2026/paper.pdf) は一つの実数に対する評価である。今回の線形結合や比へ移すときに必要なのは [382　周期と超越性の定式化](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/docs/382.md)の次の別々の命題である。

| 入力 | 読んだ定理文 | 今回の使い道 |
|---|---|---|
| H | [数値 Hoffman 語の全重みを通じた一次独立性](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/OAI/NumberTheory/Transcendence/MixedTate/HoffmanBasis.lean)と[対応する原稿](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Algebraic-independence-of-odd-zeta-values-December-11-2026/build/main.tex#L141-L162) | モチーフ版での独立性を実数値に移す |
| S | [整数の部分空間定理の仕様](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/ComparatorChallenges/CurvePeriodSubspace.lean)と[証明側の integer_subspace](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/OAI/NumberTheory/Transcendence/CurvePeriods/ApproximationAndSubspace.lean) | 曲線周期体の実無理数の有理近似、有限素点を含む積、桁の分布 |
| O | [周期軌道についての第 7.3 定理とその仮定](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/build/main.tex#L3366-L3401) | 楕円周期の極限と、有限階で使った周期の分離。H、S と別の入力 |

[Sutherland の検証記録](https://math.mit.edu/~drew/leopoldt/)は 2026 年 12 月 14 日時点の別の版（0a7d702ba75d）で HoffmanBasis、CurvePeriodApproximation、CurvePeriodSubspace の検査通過を報告する。形式化した命題が非形式的な主張をどこまで表すかは別の確認が必要である。今回その Lean 環境のビルドも、本研究の形式化も行っていない。O は上記の論文を外部入力とした。

**まず経路の問題を解く。** $0,1$ を端点とする書き方のままでは、削除点を通らない曲線上の正則形式という S の仮定に合わない。[二つの閉路](periods.md)の輸送から基点 $1/2$ における規格化解を復元し、さらに $z\mapsto1-z$ の文字交換で[一つの正方形](../weightflow/onepath.md)に減らした。重み $w$ には長さ $w+1$ まででよい。$\log2$ も $\pi$ も別入力に要らない。これは H、S、O のどれにも依存しない。[二重和との区間照合](loops.txt)および[一閉路による検算](../weightflow/onepath.txt)を残した。

**次に独立性を調べる。** 柴原の順序積に対し、[Brown のモチーフ基底](https://arxiv.org/abs/1102.1312)と[深さ付きリー環](https://arxiv.org/abs/1301.3053)を使い、重み 3 の切断を異なる位置に置く。[三角行列の証明](../weightflow/dual.md)は深さ $m\ge3$、相異なる全ての奇数対を同時に扱う。各組で一個だけ、順序積の対数の係数か、反復文字の中に一度だけ別の文字を置くゼータ値を選べる。モチーフ版の主張を実数に移す段階で H を採用する。さらに S を採用すれば、これらの非定数有理関数に無理数度 2 が得られる。基礎体と実数条件は証明末尾の通り。二つの順序を両方取れない深さ 2 は除く。

**別の応用もある。** 一つの $n\alpha$ で複数の桁区間を同時に読むと、同じ周波数の打ち消し合いが起きる。[桁の同時分布](digits.md)はその項を捨てず、トーラスから移した測度を使う。指定個数を固定し拡大率を $H^C$ 以内に制限すると、長さ $H$ の区間で主項からの個数の誤差は S の下で $O_\epsilon(H^\epsilon)$。[有限試験](windows.txt)では周波数の完全な共鳴も実際に数えた。固定数一つの展開が正規数であるとは主張していない。

**楕円曲線側。** [係数の極限](../weightflow/edge.md)で到達する点は CM を持たない。対して有限階の係数は正方格子の二つの周期の有理線形結合である。[軌道の検査](../weightflow/orbit.md)と O を合わせると極限が全ての通常の多重ゼータ値と有限階の係数が生成する体を超えるという帰結を得る。これにも $L_m$ の非消滅を仮定しない。

## 5　二進単純根と整数の一致をどう扱うか

[382 の p 進 Schanuel 稿](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-p-adic-Schanuel-conjecture-December-11-2026/paper.pdf)をそのまま当てることはできない。[二進円板の原稿](../hamming/syndromes/disks.md)の根に対して、必要な指数関係も対数の独立性も与えられていない。S の有限素点で使える係数は代数的である。未知の二進根そのものを係数に選んでから非代数性を結論すると循環してしまう。

[On the p-adic Skolem Problem](https://arxiv.org/abs/2504.14413)と比較すると、合同式が整合的に無限に持ち上がることと、ある段から正整数の代表が変わらないことの差が見える。末尾の重みを動かす側は固定深さなら定係数漸化式を持つ。深さ $m$ を動かす元の評価で同じ形を仮定する根拠はない。[abc](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-abc-conjecture-December-11-2026/paper.pdf)、[Vojta](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/paper.pdf)、[スペクトル高さの不等式](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/paper.pdf)についても、比較に使う固定の代数的対象や高さの変換を構成しない限り、直接の零点排除にはならない。

そこで既存の漸化式に直接戻った。[末尾の線形条件](../weightflow/terminal.md)、[外側の重みの閾値](../weightflow/localized.md)、[奇素数で一桁広がる評価](../weightflow/odd.md)はこの三つの外部予想に依存しない。元の $(3,5)$ には[モーメントの許容範囲を使った判定](../weightflow/corridor.md)を得た。各深さで判定可能なことと全深さで一様に排除できることは別である。

## 6　量子多体系、粒子、色の代数

* [グルーオンの単一負ヘリシティ](https://arxiv.org/abs/2602.12176) と [重力子への拡張](https://arxiv.org/abs/2603.04330) では、複素化した運動量などで現れる特別な運動学領域を区別する。後者の再帰では木の和が現れる。この二報から採った方針は、消滅を議論する前に、一般のパラメータと特別な配置の順序を分けて計算することである。トンネル係数が散乱振幅だと同定する根拠はない。
* [SU(N) の恒等式](https://arxiv.org/abs/1912.13302)と[色分解](https://arxiv.org/abs/hep-ph/9910563)にある反対称テンソル $f$ と対称テンソル $d$ を使った。[三正則の順序積分](cubic.md)で、フーリエ固有値の対から $2\zeta(\ell)/\pi^\ell$ が出る。多重ゼータの原始成分を与える演算とは別である。[三葉の星](star.md)では全辺符号積が等強度の SU(2) で全次数消え、異強度では十三次、SU(3) では九次に現れる。順序を固定すると SU(2) の等強度でも九次で現れる。
* [218　弱い摂動と平面 Ising 相関](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Conformal-universality-of-bulk-Ising-correlations-under-weak-interactions-September-23-2026/paper.pdf)、[221　疎なスピングラス](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-Mezard-Parisi-formula-for-diluted-spin-glasses-September-23-2026/paper.pdf)、[234　直交不変な結合の極限圧力](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/All-temperature-pressure-for-orthogonally-invariant-Ising-spin-glasses-September-25-2026/paper.pdf)、[236　無限木の自由境界](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-sharp-factor-of-IID-threshold-for-the-free-Ising-model-on-regular-trees-September-26-2026/article.pdf)は、結合の幾何、分布、極限の取り方を変えると定理の入力が変わる例である。今回の特定の有限符号表の等重み係数にこれらの極限を代入しなかった。
* [267　希薄な硬球ボース気体](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Bose-Einstein-condensation-at-positive-temperature-in-the-dilute-hard-sphere-gas-October-5-2026/positive-temperature-hard-spheres.pdf)と[斥力下での量子枯渇](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Quantum-Depletion-for-Fixed-Bounded-Repulsive-Potentials-October-5-2026/fixed-repulsion-quantum-depletion.pdf)では相互作用と観測量が違う。先行する一次元引力系の束縛状態から得た有限順位の分母を置き換える理由にはならない。[282　四次元場の対称性](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Scale-and-conformal-symmetry-in-four-dimensional-operational-quantum-field-theory-September-26-2026/main.pdf)にも局所ネットと再構成の仮定がある。
* [二つの独立な時刻](clocks.md)は有限次元の色テンソルの計算から順序核だけを取り出した追加観測である。各頂点で同じ辺対を両方に使ってから平均する。$K_{3,3}$ は単一の SU(2) 係数が零でもこの観測からハミルトン閉路数 $6\bmod 7$ が読める。消えたスカラーの二乗を後から取る方法では回復できない。

[今回の検算一覧](README.md) ｜ [先行する等重み研究](../rectangleperiods/README.md) ｜ [着想と分担](../../../ORIGINS.md)

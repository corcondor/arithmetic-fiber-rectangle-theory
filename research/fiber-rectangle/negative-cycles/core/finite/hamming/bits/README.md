# ハミング距離と反復 Lie 括弧の相殺を決めるビット

2027年1月2日　柴原勇太（corcondor）主導の研究稿。未査読、未形式化。

[主論文 全15頁](Hamming_bits.pdf) ｜ [XeLaTeX](Hamming_bits.tex) ｜ [Hurwitz 係数と双対行の補遺 全8頁](rows.pdf) ｜ [補遺の原稿](rows.tex) ｜ [検算](verify.py) ｜ [全行のデータ](rows.csv)

**研究の起点と分担**　柴原勇太が、電荷をハミング距離として読み、辺を共有する負三角形の観測まで多体相関を広げる方針を提案した。整数の加算で「どのビットが相殺を決めるのか」という問いを立て、比較のための Padé 極、相殺比、付値、立方根位相の図と予測値を提示した。ChatGPT はその問いに基づいて双対行の分類、ビットの交換と付値分布の証明案を作成し、検算、図の再作成、執筆と組版を担当した。既稿の結果を用いた箇所は本文と下記の出典に示した。[プロジェクトでの発想の経緯](../../../../ORIGINS.md)

## 一つの桁を移すと何が変わるか

対象は $G_m=\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5$ の整数評価 $L_m$。和を $h_m=mL_m/8^{m-1}$ に規格化する。$\nu_2$ は有理数にも使い、$\nu_2(0)=+\infty$ とする。

**定理4と系4.1（11–13頁）**　任意の正整数 $N$ に対し、先頭の二桁を $01$ から $10$ に移すだけで、ハミング重みも、最低付値 $-1$ を取る二項の添字も同じまま、和の付値が $0$ と $N$ になる二つの深さがある。両方で非消滅が従う。各対の中で比較すると、最低二項の位置が一致しても整数加算の結果は大きく異なり得る。

| $m_1$ | $m_2$ | 共通の最低項の添字 | $\nu_2(h_{m_1})$ | $\nu_2(h_{m_2})$ |
|---:|---:|---|---:|---:|
|196|324|4, 68|0|1|
|3,251,712|5,348,864|105,984, 1,154,560|0|10|

二行目の計算は大きな深さまでの列挙を要しない。$b\ge9,\ D=2^b,\ 1\le r<4D$ を満たす奇数 $r$ に対し

$$
m_1=12D^2+rD,\qquad m_2=20D^2+rD .
$$

$a=r\bmod 4$ に応じた基準値 $r_a^*$ を、[元の作用素の留数](../dyadic.md)から一桁ずつ作る。$r\ne r_a^*$ のとき

$$
\nu_2(h_{m_2})=\nu_2(r-r_a^*)
=\min\{j\ge0:\operatorname{bit}_j(r)\ne\operatorname{bit}_j(r_a^*)\}.
$$

下位から最初の不一致が答えになる。$b=9$ で $r=207$ と $r_3^*=1231$ は第10桁だけが違う。$\nu_2(h_{m_2})=10$ なので、最低付値 $-1$ から数えて消えるのは11桁である。

各 $2\le N\le b+1$ が起きる $r$ はちょうど $2^{b+2-N}$ 個である。全桁が一致する二例には一般に $\nu_2(h_{m_2})\ge b+2$ を得る。さらに $b=9,10$ の一致例の付値は [first_bit.txt](first_bit.txt) に記録した。従ってこの二つの $b$ では全組の値が決まる。

## 一般の深さに対する結果と限界

- **定理1（3–6頁）**　すべての正整数で、理論上の最低桁に寄与する添字と、整数加算後の下界に等号が成立する必要十分条件を与える。ハミング距離を、許されたビット位置だけが自由な部分空間への最短距離として使う。下界に達する項がないとき、実際の最小付値を取る項数は二個を超えることもある。
- **定理2（7頁）**　偶数で $b=\nu_2(m)$ とすると $m<2^{2b+4}$ で非零。これにより $(2^c-1)2^b$ は $b\ge1,\ 1\le c\le b+4$ で非零となる。$b=0$ なら全 $c\ge1$ で非零。
- **定理3（8–10頁）**　各許容剰余で任意に長い下位ビット列を共有する二数を取り、上位の1を一つ移すだけで定理1の等号の成否を変えられる。等号となる語の個数の上下界も示す。
- **補遺（8頁）**　深さ1の元で生成される部分と深さ次数付き Lie 代数全体を区別した。第6頁は乗法恒等式により二項係数が零の場合にも対応し、第7頁では区間末尾から除いた剰余を $-2$ に訂正した。

**全正整数での $L_m\ne0$ は未解決。** 定理1の等号が成立しない場合にも、さらに上の桁で検出されることがある。定理4で残る二例はこの族の中での保留例であり、予想全体の候補が二つになったという主張はしていない。

## 符号反転と実数での相殺

14–15頁では $A_m=2^mc_m/(2m)!$、$c_m=L_m/(4^{m-1}(m-1)!)$ を用いた。符号は有理数と整数の二経路で照合した。図の採番に合わせて $m\ge6$ で始めると、第7の反転は $121\mid122$。線形補間は $121.36276179$、直前4点からの立方根回帰は $121.60051538$ である。解析的補間の零点とは区別する。

100行のうち最低項が複数ある49行を分解した。実際にその桁が消えるのは43行。残る6行では三項が並び、加算後もその桁が残る。[データ](rows.csv)の min_val は各項の最低付値、vh は和の付値、gain はその差、sharp は定理1の等号、k_indices は実際の最低項の添字を表す。A_m と log10_rho のみ表示用に丸めてあり、L_m は厳密な整数。

Padé 近似の全40極は有理係数の復元と Rouché の定理で分離した。元の無限級数の特異点については既稿を引用した。WKB の支配分枝、周波数の確定、ストークス係数、複素バイオンとの物理的同定は未証明である。

## 再現手順

Python 3.10 以降の標準ライブラリを使用する。最適化オプションを付けず、このディレクトリで実行する。

~~~sh
python3 verify.py
python3 first_bit.py 9 10 3
~~~

第2コマンドの引数は $b,N,a$。$b\ge9,\ 2\le N\le b+1,\ a=1,3$ を指定する。基準値を求めて第 $N$ 桁だけを反転し、二つの深さと最低項の添字を返す。

| 検算用ファイル | 対象 |
|---|---|
| [laurent.py](laurent.py) | [既稿の実装](../residue.py)に基づき、留数に加え Laurent 多項式と微分演算を返す共通部 |
| [low_borrows.py](low_borrows.py)・[check.py](check.py) | 奇数の有限剰余検査と補遺の初期値 |
| [even.py](even.py)・[boundary.py](boundary.py) | 偶数の有限環恒等式、496組と112組の借りの下界 |
| [branches.py](branches.py) | 初期語、傾き、6桁ごとの分岐数 |
| [swap.py](swap.py)・[first_bit.py](first_bit.py) | 二項の位置、借りの直接計数と基準値の桁別構成 |
| [rows_and_signs.py](rows_and_signs.py)・[figure.py](figure.py) | 双対行と順方向の照合、線形補間、回帰と図4 |
| [pade20.py](pade20.py) | 近似分数の互いに素性と全極の分離 |

[verify.py](verify.py) は一時ディレクトリで各プログラムを実行し、保存した出力と一致することを確認する。本文の論証と有限個の合同式の検査を併用する。検算コードは証明支援系による形式化ではない。

組版には XeLaTeX、TikZ、Noto Serif CJK JP、Noto Sans CJK JP、DejaVu Sans Mono を使用する。図4の入力は同梱の [signplot.tex](signplot.tex)。

~~~sh
xelatex -no-shell-escape -halt-on-error Hamming_bits.tex
xelatex -no-shell-escape -halt-on-error Hamming_bits.tex
xelatex -no-shell-escape -halt-on-error rows.tex
xelatex -no-shell-escape -halt-on-error rows.tex
~~~

## 出典と先行稿

1. R. W. Hamming, [Error Detecting and Error Correcting Codes](https://zoo.cs.yale.edu/classes/cs323/doc/Hamming.pdf), Bell System Technical Journal 29 (1950), 147–160. 二進語の距離の出発点。
2. A. Granville, [Arithmetic Properties of Binomial Coefficients I. Binomial coefficients modulo prime powers](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/granville.pdf). Lucas、Kummer の定理と桁ごとの計算。
3. F. Brown, [Depth-graded motivic multiple zeta values](https://arxiv.org/pdf/1301.3053#page=24), Example 8.4. 補遺第8頁の例外元。
4. 柴原勇太・AI 共同研究、[負三角形の同時分布](../Odd_forests_and_brackets.pdf)、[高次検査と繰り上がり](../syndromes/README.md)、[和の指定桁](../syndromes/window.md)。距離と相関の起源、整数加算後の桁の評価。
5. 同、[第5稿](../../fifth/fifth.tex)、[静的係数評価](../../sixth/unit.md)、[二進の二項係数近似](../dyadic.md)。格子評価、静的級数、動く留数と尾部の評価。
6. 同、[第9稿](../../ninth/borel.md)、[第12稿](../../twelfth/arch.md)、[符号区間の定理2](../../oscillation/Bracket_sign_intervals.pdf)、[作用積分の条件付き周波数定理](../../oscillation/branch.md)。実数側の比較に用いた。
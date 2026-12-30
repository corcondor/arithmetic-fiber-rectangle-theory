# 四粒子相関と三重ゼータ値　有限粒子数の三次補正

[英文証明・全12頁](third.pdf) ｜ [TeX](third.tex) ｜ [任意次数での端点評価と積分の詳細](depth.md) ｜ [第III部](../../soliton.pdf) ｜ [一次補正](../README.md) ｜ [二次補正](../second/README.md)

2026年12月30日。柴原勇太の第III部を基に AI と共同で検討した研究記録。未査読、Lean 未形式化。出発点は第III部の閉路差と反転経路和。物理実験の測定値は含まない。

続編の [全次数と最小行数](../fourth/README.md) では、16行の深さ4を出発点に二つの全次数定理を示した。[英文証明](../fourth/fourth.pdf)

## 14行で何が起きるか

三次補正では四粒子の連結相関が初めて効く。共通の並進を積分すると、四粒子の間に三つの間隔が残る。順序付きの三つの整数が現れ、三重ゼータ値の候補になる。[5頁の図](third.pdf#page=5) を参照。三重和が書けるだけでは、その成分が低い深さの値や積に還元される可能性が残る。

そこで、重み11で、積と深さ2以下を消す演算を施した。**14行で初めて、三次補正に深さ3の成分が残る**。降順規約 $\zeta(p,q,r)=\sum_{n>m>l\ge1}n^{-p}m^{-q}l^{-r}$ を使う。[計算の詳細](third.pdf#page=10) ｜ [45個の添字の全寄与](independent.txt)

$$
\operatorname{pr}_{11}\!\left([N^{-3}]\widehat R_N^{\mathfrak m}\right)
\equiv -\frac{12096}{25}\,\zeta^{\mathfrak m}(5,3,3)
\quad (\mathrm{mod}\ \text{products and depth }\le 2).
$$

これは8頁で指定した**モチーフ版の表示**についての等式。実数としての展開と剰余評価は、収束する多重ゼータ値によって与えた。実数への周期写像の単射性は仮定しない。実数 $\zeta(5,3,3)$ が低い深さの値と独立だという証明は含まない。

| 14行で比較する量 | 値 | 計算方法 |
| --- | ---: | --- |
| 一つのべき和の三次係数 $\phi_7$ | $0.2361132146867188816\ldots$ | [順序領域積分](chambers.txt) |
| $\phi_7$ の有限順位からの外挿 | $0.2361132146867188818\ldots$ | [8点での検算](ranks.txt) |
| 定数列の対を追加する族の $[N^{-3}]\widehat R_N$ 全体 | $-24.47132157249194575\ldots$ | [式 (5) の評価](constant.txt) |
| 上のうち重み11・深さ3の基底に掛かる数 | $-12096/25$ | [有理数による計算](projection.txt) |

## グラフ側の量と極限の順序

偶数 $h=2a\ge2$ を固定し、奇数 $N>2h$ とする。二つの $h\times N$ 符号表は、どの1行を消しても列の多重集合が一致し、全行では異なる。すべての行和を $-1$ とする。行の間の辺は負、列の間の辺は正、行と列の辺は表の符号を持つ。負の無向単純閉路の本数を $b_j$ とし、差を $\Delta$、二表の平均を上線で表す。

まず各グラフの横磁場イジング模型で $g\downarrow0$ とし、最低二準位の間隔 $(E_1-E_0)/J$ の $g^N$ 係数 $\gamma_N$ を取る。その後に $N$ を大きくする。今回の三次は **$1/N$ の三次**。平均エネルギーを横磁場の三次まで展開する第IV部とは、量も変数も異なる。

$$
 A_N=\frac{N}{2^{N-1}(N-1)!},\qquad
 R_N=\frac{N^h\Delta\gamma_N}{A_N\Delta b_{3a}},\qquad
 \widehat R_N=\frac{N^h\Delta\gamma_N}{\bar\gamma_N\Delta b_{3a}}.
$$

## 一般の符号表を三次まで戻す

釣り合った行スピン $s$ を一様に取り、$q_j=s\cdot T_{\cdot j}$、$P_i=\sum_j q_j^i$、$v=P_2/N$ とする。$\mu=\mathbb E_s\bar v$、$V=\mathrm{Var}_s(\bar v)$、$d=\Delta v$ とおく。$d$ は $s$ に依存せず、$h>2$ ではゼロ。$\varepsilon=1/N$、$Z_2=\zeta(2)$ とし、

$$
 c_h=\frac{(-1)^a2h}{(a-1)!},\quad \rho=\frac{h(h+1)(h+2)}6,\quad
 u_a=\frac{\zeta(2a)}a,\quad K_h=4\{\zeta(h)+a\zeta(h+1)-(a+1)\zeta(h+2)\}.
$$

[式 (1)〜(4)](third.pdf#page=7) から、表について一様な剰余を伴う次の式を得る。

$$
\begin{aligned}
\widehat R_N/c_h&=u_a+\beta_a\varepsilon+H\varepsilon^2+J_3\varepsilon^3+O_h(\varepsilon^4),\\
H&=\theta_a+\rho u_{a+1}+K_h\mu-u_a Z_2^2d^2/12,\\
J_3&=\phi_a+\rho\beta_{a+1}+\ell_h\mu+Z_2 K_hV-\beta_a Z_2^2d^2/4.
\end{aligned}
$$

$R_N$ はこれに7頁の $\bar\gamma_N/A_N$ を掛けて得る。$V$ はスピンの平均の取り方に由来する。$d^2$ は局所的に差を平均で割る恒等式 $2\tanh((\Delta\log F_s)/2)$ の三次項に由来する。

$\beta_a,\theta_a,\phi_a,\ell_h$ は、有限個の積分と係数抽出で厳密に指定できる。$L_{k,l}$ は粒子の位置の同時モーメント母関数の対数で、$k$ 粒子に $z$、$l$ 粒子に $w$ を付ける。3頁の式 (1) で計算し、次の係数を取る。

$$
\begin{aligned}
 (u_a,\beta_a,\theta_a,\phi_a)
 &=\left([\varepsilon^jz^h]\sum_{k=1}^4\frac{(-1)^{k-1}}{k}
 \binom4k L_{k,0}\right)_{j=0}^3,\\
 \ell_h&=[\varepsilon^2z^hw^2]\{3L_{1,1}-(L_{2,1}+L_{1,2})/2\}.
\end{aligned}
$$

**表の統計量の $N$ 依存に注意する。** 例えば列の符号積が $+1$ の全列と $-1$ の全列をそれぞれ一回ずつ使い、両表に全負列一つと、全正・全負の対を追加する。このとき $\mu=h2^{h-1}/N$、$V=0$、$d=O_h(1/N)$。二次の項から三次に移る部分を含めると

$$
 [N^{-3}]\widehat R_N=c_h(\phi_a+\rho\beta_{a+1}+h2^{h-1}K_h).
$$

4行では $\Delta b_6=48$、三次係数は $251.86107046931554\ldots$。14行では $\Delta b_{21}$ を使い、最小の列数は $8193$ となる。

### 第VI部の4行と独立に照合する

[第VI部の表](../../correction.txt) は $A_N$ で割った $R_N$ を使う。$\widehat R_N$ の各係数を $a_j$ とすると、この族の4行では $\bar\gamma_N/A_N=1+32\zeta(2)\varepsilon^2+32(\zeta(2)-1)\varepsilon^3+O(\varepsilon^4)$ だから

$
 [\varepsilon^3]R_N=a_3+32\zeta(2)a_1+32(\zeta(2)-1)a_0
 =678.073126550533249596\ldots
$

小数第15位まで丸めると $678.073126550533250$。[照合コード](normalization.py) によって [0〜3次の全係数](normalization.txt) が第VI部の表示桁で一致した。

## 三重和が残ることをどう検出するか

[Brown の余作用](https://arxiv.org/abs/1102.1310) による切断を使う。$D_{i,j,k}$ は左から順に切る。重み11で

$$
 \Lambda=D_{3,3,5}-2D_{3,5,3}+D_{5,3,3}
$$

は反復交換子なので、正の重みの積を消す。各切断が深さを一つ以上下げるため、深さ2以下も消す。両端の寄与を足すと、$x=\varepsilon z$ について

$$
 F(x)=1728x^2-20736x^3+O(x^4),\qquad
 F(-x)-F(x)=41472x^3+O(x^5).
$$

四粒子の補間係数などを掛けて $\Lambda(\phi_7)=-3\cdot41472/2=-62208$。一方 $\Lambda(\zeta^{\mathfrak m}(5,3,3))=-5$。[深さ3の生成に関する結果](https://arxiv.org/abs/1301.3053) の式 (7.10) により、この重みでの該当成分は高々一次元だから、

$$
 c_{14}\frac{-62208}{-5}=-\frac{7}{180}\frac{62208}{5}=-\frac{12096}{25}.
$$

重み11未満で深さ3の新しい成分はなく、重み $w\ge13$ では $h\ge w+1$ が必要になる。重み13の二つの検査でも $x$ の係数はゼロ。[式 (6) と (7)](third.pdf#page=9) ｜ [二進語での照合](words.txt)

## 一般の次数と深さ

**上界**　任意の固定次数 $R$ で打ち切ると剰余は $O_{h,R}(N^{-R-1})$。$N^{-r}$ の連結寄与は最大 $r+1$ 粒子。表の有界な有理統計量をパラメータとして保つと、各係数は

$$
 \mathcal D_r=\operatorname{span}_{\mathbb Q[\pi^2]}
 \{1,\ \zeta(s_1,\ldots,s_j)\mid 1\le j\le r,\ s_1\ge2,\ s_i\ge1\}
$$

に属する。$\pi^2$ の因子を外に出して和の深さを数える。表の統計量を任意の実数へ収束させる操作は主張に含めない。

1. 一つの縮約には $1/N$ を一つ使い、最大二つの連結成分をつなぐ。共通分母を対数展開した部分も、次数 $p$ でまとめられる縮約は最大 $p+1$ 個。したがって次数 $r$ で連結にできるのは最大 $r+1$ 粒子。
2. $k$ 粒子の位置を並べ、共通の並進を積分すると最大 $k-1$ 個の間隔が残る。端点や粒子の一致を含む項では、粒子の数は増えない。
3. その間隔を幾何級数で展開して順序付きの和を得る。発散項には共通の切断を入れ、有限部分を取る。[解析的な詳細](depth.md) ｜ [補正の正則化に用いた定理](https://doi.org/10.1112/S0010437X0500182X)

**上界に届く例**　各 $r\ge2$ を固定し、十分大きい奇数 $b$ に対し $w=3(r-1)+b,\ h=w+r$ とする。定数列の対を追加する族で、上のモチーフ版の重み $w$ に深さ $r$ の成分が残る。これは行数を選べば各次数で上界を達成できるという存在定理。一次では4行に $\zeta(3)$ が出る。

証明は [11頁](third.pdf#page=11)。長さ $r$ の区間を最後まで残す寄与は $g_1=1$ と

$$
 g_n=-2n\sum_{i+j=n,\ i,j\ge1}\binom{n-2}{i-1}g_i g_j
 \{ij+2(i-j)^2\}
$$

で決まり、$(-1)^{n-1}g_n>0$。ほかの区間は長さが最大 $r-1$ なので、$b$ を大きくすると、長さ $r$ の寄与を打ち消せない。この議論には深さ4以上での生成元の完全な分類は必要ない。

**さらに小さな行数での有限検査**　$b=5$ に固定して $h=4r+2$ を選ぶと、$r=2,\ldots,10$ はすべて非零だった。[整数の全出力](higher.txt)

| $r$ | 行数 $h$ | 重み $w$ | べき和一つの係数に対する切断値 |
| ---: | ---: | ---: | ---: |
| 2 | 10 | 8 | 384 |
| 3 | 14 | 11 | −62208 |
| 4 | 18 | 14 | −22118400 |
| 5 | 22 | 17 | −28400025600 |
| 6 | 26 | 20 | −20195762503680 |

この表の値は基底の係数と区別する。すべての $r$ で $b=5$ が使えるか、深さ4以上で最初に現れる行数はいくつかは、ここでは未解決。

追記　[続編](../fourth/README.md) で、別のリー元も使うと $h=4r+2$ が全次数で使え、$r\ge4$ なら $h=4r$ でも足りると分かった。この表と同じ切断だけを使う場合は [256次まで非零](../fourth/intervals.txt)。

## 再現手順と検証の範囲

このディレクトリで Python 3.12.16 と mpmath 1.3.0 を使用した。上の階層の [cumulants.py](../cumulants.py) と [finite_dp.py](../finite_dp.py) と、第VI部の [correction.txt](../../correction.txt) も同じ版で使う。検査用の assert を有効にする。

```sh
python -m pip install mpmath==1.3.0
for name in projection independent higher words chambers constant normalization graph ranks
do
    python -B "$name.py" > "$name.check" || exit 1
    diff -u "$name.txt" "$name.check" || exit 1
done
xelatex -no-shell-escape -halt-on-error third.tex
xelatex -no-shell-escape -halt-on-error third.tex
```

| ファイル | 何を検証したか |
| --- | --- |
| [projection.py](projection.py)・[independent.py](independent.py) | 二進語の切断と、微分を積分の重みに移す別計算。整数と有理数のみで $-62208$ を照合 |
| [higher.py](higher.py)・[words.py](words.py) | 任意次数の漸化式。深さ2〜5では二進語の全列挙と9ケースで照合 |
| [chambers.py](chambers.py)・[mixed.py](mixed.py) | 順序領域の積分、接触項と整数シフトを含む漸化式。多重和は境界140、Euler–Maclaurin 補正34次で数値評価。混合係数は正整数の方向で補間 |
| [constant.py](constant.py) | 定数列の対を加える族の係数を2行から14行まで評価 |
| [ranks.py](ranks.py) | 有限順位を直接足し、$N=65,\ldots,8193$ の8点で三次の残差を外挿。下位3項は積分側の値を引く。7種類の行数での最大差 $1.80\times10^{-19}$ 未満 |
| [graph.py](graph.py)・[全出力](graph.txt) | 2・4・6行の計7族で反転経路を別に総和。混合項、2行の例外、$V\ne0$ も検査。両比の下位項をその $N$ で除き、$c_h/N^3$ で割った量の6点外挿の最大差は $1.30\times10^{-6}$ 未満 |

数値の差は外挿の診断値で、剰余の数学的な上界ではない。14行では普遍係数を有限順位で検算し、グラフの係数は式 (5) から算出した。14行の全反転経路の直接総和や実機測定は行っていない。

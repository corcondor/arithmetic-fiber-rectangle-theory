# 三粒子相関と二重ゼータ値　有限粒子数の二次補正

[英文証明・全12頁](second.pdf) ｜ [TeX](second.tex) ｜ [一次補正](../README.md) ｜ [第III部](../../soliton.pdf) ｜ [記号計算の全出力](periods.txt) ｜ [粒子数を変えた検算](checks.txt) ｜ [反転経路和](paths.txt)

2026年12月30日。柴原勇太の第III部を基に AI と共同で検討した研究記録。未査読、Lean 未形式化。第III部の閉路差と反転経路和を出発点に、固定した偶数行数について二次補正を導く。数値は模型の計算で、実機の測定結果は含まない。

続編の [三次補正と三重ゼータ値](../third/README.md) では14行の重み11・深さ3の成分を計算した。[一般の次数と深さ](../third/third.pdf#page=2) ｜ [検算](../third/words.txt)

## 何が残ったか

10行の符号表では、平均で割った分裂係数の差と負15閉路数の差を比較すると、$1/N^2$ 項に **$-64\zeta(5,3)$** が残る。ここでは降順の規約を使う。

$$
\zeta(5,3)=\sum_{n>m\ge 1}\frac{1}{n^5m^3}
=0.03770767298484754401130478\ldots
$$

単一ゼータ値の積で書ける部分を除くと、2、4、6、8行では寄与が消え、10行で初めて重さ8、深さ2の成分が残る。具体的には次の三つを区別する。

- **実数の等式**　有限和の極限から二重ゼータ値を含む表示を導出した。[式 (5)〜(7)](second.pdf#page=6) と [10行の全係数](second.pdf#page=11) による。
- **モチーフ版の既約性**　この表示をモチーフ版に持ち上げると、重さ8の成分は単一ゼータ値が生成する部分代数に入らない。Brown の昇順表記での $\zeta^{\mathfrak m}(3,5)$ の像は $-5f_5 f_3$。一方、$\zeta^{\mathfrak m}(3)\zeta^{\mathfrak m}(5)$ の像は $f_3 f_5+f_5 f_3$ で、非対称部分を持たない。[Brown, 式 (6.2)](https://arxiv.org/pdf/1102.1310#page=17)
- **実数の独立性**　数値としての $\zeta(5,3)$ を単一ゼータ値の多項式で書くことが絶対にできない、という主張はしていない。モチーフから実数への周期写像の単射性は仮定していない。[同文献の予想1](https://arxiv.org/pdf/1102.1310#page=7)

### 10行の具体例

符号積が正の10成分の列512種類を各1回使う表と、積が負の列512種類を各1回使う表を用意する。両方に全負の1列を追加し、あとは共通の全正・全負の列対を足す。$N=513,515,\ldots$ は列数。どの9行でも分布が一致する。

$$
\Delta b_{15}=2^9\,9!\,4!=4\,459\,069\,440.
$$

二つのトンネル分裂係数の平均を $\bar\gamma_N$ として

$$
\widehat R_N=\frac{N^{10}\Delta\gamma_N}{\bar\gamma_N\Delta b_{15}}
=-\frac{\zeta(10)}{6}+\frac{K_{10}}{N}
+\frac{-64\zeta(5,3)+P_{\rm spin}}{N^2}+O(N^{-3}).
$$

$P_{\rm spin}=-(5/6)(P+220\,\zeta(12)/6)$ で、$P$ は[証明11頁](second.pdf#page=11)の単一ゼータ値の多項式。**二次係数の全体**は $-32.1985213856789887\ldots$。$-64$ はその中の $\zeta(5,3)$ に掛かる有理数である。

## 一般の偶数行に対する定理

$h=2a$ を固定し、奇数 $N>2h$ を取る。負の完全グラフの $h$ 頂点と、正の完全グラフの $N$ 頂点の間を符号表 $T$ で結ぶ。$T,T'$ は各行和が $-1$ で、どの1行を除いても残りの列の多重集合が一致し、全行では異なるとする。$\Delta$ は $T$ の値から $T'$ の値を引く。負の単純閉路数 $b_j$ では向きと始点を区別しない。

$$
\frac{H}{J}=-\sum_{i<j}\sigma_{ij}Z_iZ_j-g\sum_i X_i,\qquad
\frac{E_1-E_0}{J}=\gamma_N g^N+O_N(g^{N+1}).
$$

各グラフでまず $g\downarrow0$ の係数を取る。以下の展開変数は $1/N$ である。横磁場を固定して $N$ を大きくしたスペクトルの極限とは区別する。

$$
A_N=\frac{N}{2^{N-1}(N-1)!},\qquad
R_N=\frac{N^h\Delta\gamma_N}{A_N\Delta b_{3a}},\qquad
\widehat R_N=\frac{N^h\Delta\gamma_N}{\bar\gamma_N\Delta b_{3a}}.
$$

$\sum_i s_i=0$ を満たす行スピンを一様に選び、$q_j=s\cdot T_{\cdot j}$、$P_r=\sum_j q_j^r$、$v=P_2/N$ と置く。上線は同じ $s$ における二つの表の平均を表す。

$$
\nu_N=\mathbb E_s\overline v,\quad
\eta_N=\mathbb E_s\overline{v^2},\quad d_N=\Delta v,\quad
c_h=(-1)^a\frac{2h}{(a-1)!},\quad u_a=\frac{\zeta(2a)}a.
$$

$d_N$ は $h\ge4$ では常にゼロ。$h=2$ では $s$ に依存しない。$\beta_a$ は[一次補正の母関数](../README.md)の $2a$ 次係数で $K_h=c_h\beta_a$ である。

$$
k_{h,2}=4\{\zeta(h)+a\zeta(h+1)-(a+1)\zeta(h+2)\},
$$

$$
H_{h,N}=\theta_a+\frac{h(h+1)(h+2)}6u_{a+1}
+k_{h,2}\nu_N-\frac{u_a\zeta(2)^2}{12}d_N^2.
$$

このとき表について一様に

$$
\boxed{\frac{\widehat R_N}{c_h}=u_a+\frac{\beta_a}{N}+
\frac{H_{h,N}}{N^2}+O_h(N^{-3})}
$$

$$
\begin{aligned}
\frac{R_N}{c_h}
&=u_a+\frac{\beta_a+u_a\zeta(2)\nu_N}{N}\\
&+\frac{H_{h,N}+\beta_a\zeta(2)\nu_N+
u_a(\beta_1\nu_N+\zeta(2)^2\eta_N/2)}{N^2}+O_h(N^{-3}).
\end{aligned}
$$

列を追加する方法で $\nu_N,\eta_N$ は動き得る。特に元の $R_N$ で $\nu_N=O(1/N)$ の場合、一次補正の中にある $\nu_N$ も二次係数に寄与する。[一般定理](second.pdf#page=2) ｜ [表への復元](second.pdf#page=8)

## 三粒子から二重和が生まれる理由

粒子の位置を独立な極限分布に置き換えてしまうと有限粒子数補正を失う。そこで、同じ順位を二つの独立な順序統計量から抽出する式に変形し、ディリクレ分布の条件付き平均を使って展開した。分布の両端で発散する微分項も、同じ順位を共有する二つの関数の積として評価する。[厳密な順位表示と誤差評価](second.pdf#page=3)

次の式はその展開を行った後のもの。$m(z)=\pi z/\sin(\pi z)$ として、密度 $p_z(y)=e^{(1+z)y}/((1+e^y)^2m(z))$ から独立に点を取る。2点の間隔を $u$、3点を大きい順に並べた隣接間隔を $u,v$ とする。$\langle\cdot\rangle_j$ は $j$ 点での平均である。

$$
b(u)=1+u+e^{-u},\qquad D(u)=1-e^{-u},
$$

$$
\begin{aligned}
V(u,v)&=2(u-v)+(3-e^{-u-v})(e^{-u}-e^{-v}),\\
F(u,v)&=b(u)b(v)+b(u+v)(b(u)+b(v)).
\end{aligned}
$$

求める表に依存しない部分は $\theta_a=[z^{2a}]\Theta(z)$ である。

$$
\boxed{\Theta(z)=
\frac14\langle z^2D^2-z^4b^2\rangle_2
+\frac{z^3}3\langle V+zF\rangle_3
-\frac{3z^4}4\langle b\rangle_2^2.}
$$

反転経路の二つの因子が1粒子を共有すると、真ん中の項が必要になる。三粒子の積分には $(1-e^{-u})^{-1}(1-e^{-u-v})^{-1}$ が現れる。これを展開すると

$$
\frac1{(1-e^{-u})(1-e^{-u-v})}
=\sum_{n\ge m\ge0}e^{-nu-mv}.
$$

この添字の順序が二重ゼータ値の $n>m$ を生む。対角部分、添字の有限シフトによる帯、二粒子だけの積分は単一ゼータ値とその積に還元される。重さ8でそれらを除くと、$z^{10}$ への四つの寄与は $\zeta(6,2)$ を単位に $30,-180,30,-72$ であり、和は $-192$。シャッフルと調和積から $\zeta(6,2)\equiv-2\zeta(5,3)/5$ なので

$$
-192\left(-\frac25\right)=\frac{384}5,\qquad
c_{10}\frac{384}5=-64.
$$

[積分の計算](second.pdf#page=9) ｜ [有限部分と添字シフト](second.pdf#page=10) ｜ [有理数による射影](verify_primitive.py)


## 計算機による照合

### 順位の漸化式

各 $N$ で有限個の粒子の順位を重複なしで選び、反転経路に対応する間隔の積を直接展開する。これにより、べき和 $P_h$ の係数を求める。$N=17$ では14次まで有理数と65桁の十進計算を比較した。$N=2^j+1$、$j=6,\ldots,13$ の8点で $N^2([z^h]C_N-u_a-\beta_a/N)$ を計算し、$1/N$ の多項式でゼロに外挿した。$C_N$ は指数モーメントの展開のうち、単独のべき和の係数だけを集めた母関数である。

| 行数 $h$ | $N=8193$ での値 | 閉形式の評価 $\theta_a$ | 外挿値との差の絶対値 |
| ---: | ---: | ---: | ---: |
| 2 | 0.144931413943 | 0.144934066848226436 | 2.49e−25 |
| 4 | 0.606171463919 | 0.606146727566828313 | 3.64e−24 |
| 6 | 1.119717951226 | 1.119645629096424561 | 5.86e−24 |
| 8 | 1.577513244423 | 1.577409402903202387 | 2.14e−22 |
| 10 | 1.962636731316 | 1.962535822526824647 | 3.08e−21 |
| 12 | 2.298012450419 | 2.297942284589688789 | 3.08e−20 |
| 14 | 2.609975891435 | 2.609947314451521671 | 2.04e−19 |

10行の外挿値から $P$ を引いて $5/384$ を掛けると $0.0377076729848475440$ になる。直接の二重和はオイラー・マクローリン公式で末尾を評価した。これらの一致は検算であり、外挿の誤差保証や実数の独立性の証明ではない。

### 実際の符号表からの反転経路和

4行で全正列と全負列の対を追加すると

$$
\widehat R_N=4\zeta(4)+\frac{48\zeta(4)-16\zeta(2)-16\zeta(3)}{N}
+\frac{B_4}{N^2}+O(N^{-3}),
$$

$$
B_4=8\left(1-13\zeta(2)-10\zeta(3)+\frac{61}2\zeta(4)+\frac{20}3\zeta(6)\right).
$$

ここで1行だけ負の列とその反対列を加えると、$\Delta b_6=48$ は変わらず、二次係数の極限は $128(\zeta(4)+2\zeta(5)-3\zeta(6))$ だけ増える。

| 行数 | 追加する列対 | 最大 $N$ | その点での $N^2(\widehat R_N-L_h-K_h/N)$ | 6点外挿 | 予測極限 |
| ---: | --- | ---: | ---: | ---: | ---: |
| 2 | 全正・全負 | 32769 | −9.2410427426 | −9.23832213708 | −9.23832213708 |
| 4 | 全正・全負 | 32769 | 59.1151572067 | 59.10747045971 | 59.10747045971 |
| 6 | 全正・全負 | 4097 | −91.1686677192 | −91.06037169519 | −91.06037169521 |
| 4 | 1行だけ負・反対列 | 1025 | 72.5677456918 | 72.43861386504 | 72.43861388941 |

$L_h=c_h u_a$。有限経路和は整数の切り下げと切り上げで上下から挟んだ。区間保証は有限和まで。反転経路の計算は2・4・6行で行い、8〜14行は上記の順位による普遍係数の検算である。2行には $d_N$ の補正が残る例も入れた。[全出力](paths.txt)

## 再現する

このフォルダで実行する。Python 3.12.16、SymPy 1.14.0、mpmath 1.3.0、XeLaTeX で検証した。上のフォルダにある [有限経路和](../finite_dp.py) と [順位の漸化式](../cumulants.py) も使う。

~~~sh
python -m pip install sympy==1.14.0 mpmath==1.3.0
python -B periods.py 14 > periods.out
python -B verify_primitive.py > primitive.out
python -B check.py 14 > checks.out
python -B paths.py > paths.out
diff -u periods.txt periods.out
diff -u primitive.txt primitive.out
diff -u checks.txt checks.out
diff -u paths.txt paths.out
xelatex -no-shell-escape second.tex
xelatex -no-shell-escape second.tex
~~~

- [periods.py](periods.py) は単項式ごとに三角領域の和を取り、シャッフルと調和積の線形方程式を有理数上で解く。出力の Z3 は $\zeta(3)$、D_5_3 は降順の $\zeta(5,3)$。高い重さで自由変数が残る場合の表示は一意とは限らない。
- [verify_primitive.py](verify_primitive.py) は単一ゼータ値の積を除いた空間で独立に計算する。重さ8の検算は数値の整数関係探索を用いない。
- [check.py](check.py) は有限系の粒子の順位を使った漸化式と記号式を照合する。既定値は14行まで。行数を増やすときは精度と外挿点も点検する。
- [paths.py](paths.py) は標準ライブラリだけで指定の符号表の反転経路和を計算する。

## 出典

- [第III部](../../soliton.tex) 第5、9、16〜21節の閉路差、スピン模型とボース気体の内部座標。
- [B. R. Draganov, Strong converse inequalities for the weighted multivariate Bernstein–Durrmeyer operator on the simplex via multipliers, §2](https://fmi.uni-sofia.bg/sites/default/files/users/u847/strong_converse_inequalities_for_the_weighted_multivariate_bernstein-durrmeyer_operator_on_the_simplex_via_multipliers.pdf#page=5)。単体上の作用素の背景。本文では条件付き平均から必要な差分公式を導いた。
- [F. Brown, On the decomposition of motivic multiple zeta values](https://arxiv.org/abs/1102.1310)。モチーフ版の基底と実数に関する主張の区別。

前回の補遺第3節の途中式2か所では $\Delta P_h$ を代入した際の $h!$ が脱落していた。今回の更新で [TeX](../correction.tex) と [PDF](../correction.pdf#page=3) を訂正した。一次補正の定理と数表の値には変更がない。

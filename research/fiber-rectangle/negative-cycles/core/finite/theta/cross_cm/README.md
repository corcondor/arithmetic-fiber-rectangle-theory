# 負三角形の対が定めるテータ級数と環類体

2026年12月31日。柴原勇太（corcondor）・AI共同研究の補遺。未査読。既稿の [13スピン系と一般の偶数行](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/c135cc50bd30e02ea2ea50900a29c4c464f92fc2/research/fiber-rectangle/negative-cycles/core/splitting/README.md) を出発点にする。新たに選んだ測定量は負三角形の**頂点指示ベクトル**が張る二次元格子のテータ級数である。既稿の [三次の行列の固有値](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/c135cc50bd30e02ea2ea50900a29c4c464f92fc2/research/fiber-rectangle/negative-cycles/core/spectrum/fields.md) で問題となった判別式 −1924 とは別に、頂点の重なり自体から判別式 −32 と −20 が生じる。

## 1　同じ素数をフーリエ係数とフロベニウスに使う

$n\ge6$ の符号付き完全グラフ $G$ の対角を零とした符号行列を $S$ とする。積が負の単純閉路の個数を、回転・反転を同一視して $b_r$ と書く。負の三角形の集合を $B$ とし、異なる二つの非順序対 $\{C,D\}\subset B$ について $k=|C\cap D|$ を共有する頂点数、$n_k$ をそのような対の数とする。各三角形の頂点指示ベクトルを $\mathbf1_C$ とする。

$$
Q_k(x,y)=\|x\mathbf1_C+y\mathbf1_D\|^2=3x^2+2kxy+3y^2,\qquad
\tau_k=\frac{-k+i\sqrt{9-k^2}}3 .
$$

$\tau_k$ は $Q_k(\tau,1)=0$ の上半平面の根。$q=e^{2\pi i\tau}$、$\theta_Q(q)=\sum_{x,y\in\mathbb Z}q^{Q(x,y)}$ として

$$
\Theta_G(q)=\sum_{k=0}^2 n_k\theta_{Q_k}(q),\qquad
\mathcal J_G=\sum_{k=0}^2 n_k j(\tau_k).
$$

$\Theta_G$ は各格子のテータ級数の和で、異なる対の同じベクトルも重複して数える。両者ともグラフの切替と頂点の付け替えで不変である。次の二式が任意の素数 $\ell\equiv11,19\bmod40$ で成り立つ。

$$
\boxed{
 [q^\ell]\Theta_G=4n_1=
 \frac{\operatorname{Frob}_\ell(\mathcal J_G)-\mathcal J_G}
 {9\,236\,500\sqrt2}
}
\tag{1}
$$

$$
\boxed{
 b_6=[q^\ell]\Theta_G+\frac{(n-1)^6+n-1-\operatorname{tr}(S^6)}{24}
 -(4n-6)b_4-6\binom{n-3}{2}b_3 .
}
\tag{2}
$$

ここでフロベニウスは $L=\mathbb Q(\zeta_8,\sqrt5)$ の有理数体上の自己同型である。特に $\ell=11$ 一つで足りる。$j(\tau)$ の係数と $\Theta_G$ の係数を取り違えないこと。

### テータ級数からの証明

$Q_0$ は3の倍数、$Q_2\equiv3(x-y)^2\bmod5$ である。指定素数は法5で $\pm1$ なので、両者からは寄与しない。一方
$$
 Q_1=(x-y)^2+2(x+y)^2 .
$$
$u=x-y,v=x+y$ の像は $u\equiv v\bmod2$ を満たす全ての整数対である。$\ell\equiv3\bmod8$ のとき $(-2/\ell)=1$。環 $\mathbb Z[\sqrt{-2}]$ はノルムに関して Euclid 整域である。実際二座標を最寄り整数に丸めれば剰余の相対ノルムは $1/4+2/4<1$。$\ell$ はこの環で相異なる共役な二素元の積となり、単元は $\pm1$ だから $u^2+2v^2=\ell$ は符号込みで4通り。法8で $u,v$ は必ず共に奇数なので、4通りがそのまま $Q_1$ での表示になる。

Jacobi の規約を $\vartheta_3(z)=\sum_{m\in\mathbb Z}e^{\pi iz m^2}$、$\vartheta_2(z)=\sum_{m\in\mathbb Z}e^{\pi iz(m+1/2)^2}$ とすると
$$
 \theta_{Q_0}=\vartheta_3(6\tau)^2,\qquad
 \theta_{Q_1}=\vartheta_3(8\tau)\vartheta_3(16\tau)
          +\vartheta_2(8\tau)\vartheta_2(16\tau).
$$
後者は $u,v$ が共に偶数または共に奇数と分けた式である。

### 類体論からの証明

| 共有頂点数 | 原始形式の判別式 | $j(\tau_k)$ |
|---:|---:|---:|
|0|−4|$1728$|
|1|−32|$26125000-18473000\sqrt2$|
|2|−20|$632000-282880\sqrt5$|

$Q_0$ では内容3を除く。残る二つの Hilbert 類多項式は順に
$$
 X^2-52250000X+12167000000,\qquad X^2-1264000X-681472000
$$
である。[Bilu–Luca–Pizarro-Madariaga, Table 2](https://arxiv.org/pdf/1410.1806#page=4) 参照。$Q_1,Q_2$ は最小正値がそれぞれ3と2なので1を表さず、主形式と同値でない。主形式は $\tau=2i\sqrt2,i\sqrt5$ に対応し、$j(\tau)>e^{2\pi\operatorname{Im}\tau}$ だけでいずれも大きい根と判定できる。従って表には小さい根を置く。

[虚数乗法の主定理](https://math.mit.edu/classes/18.783/2023/LectureNotes21.pdf) より、判別式 −32 の環類体は $\mathbb Q(\sqrt{-2},\sqrt2)=\mathbb Q(\zeta_8)$、−20 の環類体は $\mathbb Q(\sqrt{-5},\sqrt5)=\mathbb Q(i,\sqrt5)$。指定素数のフロベニウスは $\zeta_8\mapsto\zeta_8^3$ により $\sqrt2$ の符号を反転し、$(5/\ell)=1$ により $\sqrt5$ を固定する。従って $\mathcal J_G$ の変化は $36946000\sqrt2\,n_1$。これで (1) が従う。

## 2　閉歩道から単純閉路への補正

長さ6の閉歩道で奇数回通った辺の集合を取る。全頂点の次数が偶数で辺数も偶数なので、空集合、4閉路、単純6閉路、一点を共有する二三角形のいずれか。6辺の場合は全辺を一度ずつ通るので非連結にはならない。

- 6閉路なら始点と向きで12通り。
- 一点共有の二三角形なら各三角形の向きを独立に選び、始点をずらして24通り。
- 一つの4閉路の場合、余分な2歩は同じ辺の2回通過である。閉路の一つの辺を3回使うとき、辺の選び方は4通りで、各12通りの歩道。外部頂点へ往復する辺は $4(n-4)$ 本で、各12通り。対角線は2本で、各36通り。最後は対角線の両端間で周上の二つの長さ2の道と2本の同一対角線を順に通る。特定の長さ2の道から始めると向きが2通り、残る長さ2の道を置く場所が3通り、回転が6通りである。合計は $12(4n-6)$。

全正グラフのトレースは $(n-1)^6+n-1$ で、負の閉歩道ごとに2を引く。一点共有の対のうち片方だけ負である個数は $3\binom{n-3}{2}b_3-2n_1$。以上を代入して (2) を得る。この証明では等スペクトル性を仮定しない。

## 3　元の13スピンの計算

4頂点の内部は全負、9頂点の内部は全正。交差符号表は列積を指定した全8種類に全負列を加える。差は正積の側から負積の側を引く。

| 量 | 正積の側 | 負積の側 |
|---|---:|---:|
| $b_3$ |114|114|
| $b_4$ |944|944|
| $\operatorname{tr}S^6$ |305292|305292|
| $(n_0,n_1,n_2)$ |$(2468,3207,766)$|$(2480,3195,766)$|
| $[q^{11}]\Theta_G$ |12828|12780|
| $b_6$ |50320|50272|

従って $\Delta\Theta=12(\theta_{Q_1}-\theta_{Q_0})$ である。両テータ級数が異なる最初の項は $24q^4$。$[q^{11}]\Delta\Theta=48$ は差をそのまま読み出せる一つの項である。しかも $n_2$ が等しいため $\ell>3$ かつ $\ell\equiv3\bmod8$ の素数なら全て $[q^\ell]\Delta\Theta=48$ が成立する。

より一般に、$n,b_3,b_4,\operatorname{tr}S^6$ の等しい二つの符号付き完全グラフでは
$$
 \Delta\Theta=\frac{\Delta b_6}4(\theta_{Q_1}-\theta_{Q_0}),\qquad
 \Delta\mathcal J=\frac{\Delta b_6}4(j(\tau_1)-1728).
\tag{3}
$$
実際、辺を共有する二三角形の符号積は外周の4閉路の符号で、各4閉路には2本の対角線がある。従って $3(n-3)b_3-2n_2=2 b_4$。これで $\Delta n_2=0$、さらに $\sum_k n_k=\binom{b_3}2$ と (2) を使えばよい。


## 4　同じ係数で弱磁場と強磁場を調べる

[第III部の経路和](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/c135cc50bd30e02ea2ea50900a29c4c464f92fc2/research/fiber-rectangle/negative-cycles/core/soliton.tex) の規約で $\Omega=(E_1-E_0)/J=\gamma_N g^N+O(g^{N+1})$、$A_N=N/(2^{N-1}(N-1)!)$ とする。13スピンのときは $N=9$ で
$$
 \boxed{
 \frac{9^4\,\Delta\gamma_9}{A_9[q^{11}]\Delta\Theta}
 = \frac{3333935119161}{246646400000}.
 }
$$
$\Delta\gamma_9=1111311706387/12888438571008000000$ は反転の部分集合の漸化式で検算した。4個の行スピンが釣り合った各状態 $s$ に対し $q_j=\sum_i T_{ij}s_i$ とし、反転済み集合 $I$ に $F(\varnothing)=1$ から
$$
 F(I)=\frac{\sum_{j\in I} F(I\setminus\{j\})}
 {2(|I|(9-|I|)+\sum_{j\in I}q_j)}
$$
を適用する。全反転の場合だけ分母を1とする。全反転の値を六状態で平均したものが $\gamma_9$。この例で六状態の値は等しい。分裂に伴う2倍と、共通の層にある状態の重みの $1/2$ が相殺する規約を使う。

4行の一般の符号交換族では、任意の真部分行集合上で列の多重集合が一致する。行和は全て $-1$、内部符号は元と同じで、ブロック側のスピン数は奇数 $N>8$。このとき長さ5までの個数が一致し、両者のスペクトルも同じである。後者は $T\mathbf1$ と $TT^\mathsf T$ が共通であり、ブロック側の全1ベクトルを固定する直交変換で行を同時に写せることからも分かる。従って (3) が使える。[有限サイズの不等式](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/c135cc50bd30e02ea2ea50900a29c4c464f92fc2/research/fiber-rectangle/negative-cycles/core/ordering/README.md) と第III部の極限により、交換差が正で等結合のとき
$$
 \frac{N^4\Delta\gamma_N}{A_N[q^{11}]\Delta\Theta}>1,\qquad
 \lim_{N\to\infty}\frac{N^4\Delta\gamma_N}{A_N[q^{11}]\Delta\Theta}
 =4\zeta(4).
$$
ここでは先に各有限サイズで弱磁場の係数を取り出す。

**一般の $h=2a\ge4$ 行の場合。** 負三角形 $C$ と、符号を問わない別の三角形 $D$ の順序対に対して、共有頂点 $v$ を一つ標識する。さらに $v$ を通る負三角形を重複可で順に $d-1$ 個選び、標識に重み $w_v$ を置く。$t(v)$ を頂点 $v$ の負三角形数と書くと、この和は
$$
 \Theta_{d,w}(G)=
 \sum_{C\in B}\sum_{D\ne C}\theta_{Q_{|C\cap D|}}
 \sum_{v\in C\cap D}w_v t(v)^{d-1}\qquad(d\ge1)
$$
である。$d=1$ のとき $t(v)^{d-1}=1$ とする。$n=h+N$、$B_n=4\binom{n-3}2$ とおく。$[q^\ell]$ は一点共有の対だけを4倍して選ぶので、$C,v$ を決めた後に残りの2頂点を $C$ の外から選んで
$$
 [q^\ell]\Theta_{d,w}(G)=B_n\sum_v w_v t(v)^d \qquad(\ell\equiv 11,19\bmod40\text{ は素数}).
$$
これは単独のグラフの恒等式であり、重みを付ける前の (1) とは和を取る範囲が違う。$w_v$ が実数なら、フロベニウスを重みの方には作用させず各 $j(\tau_k)$ にだけ作用させると (1) と同じ抽出ができる。

行数 $h$ に応じて $N>2h$、奇数、行和 $-1$、真部分行集合での一致を課す。既稿の [負三角形のモーメントと強磁場の定理](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/c135cc50bd30e02ea2ea50900a29c4c464f92fc2/research/fiber-rectangle/negative-cycles/core/splitting/splitting.tex) を使うと、共通の最大固有値 $\rho$ と各グラフの単位固有ベクトル $u$ に対し
$$
 \boxed{\begin{aligned}
 \Delta b_{3a}&=\frac{4^{a-1}(a-1)!}{aB_n}\,[q^\ell]\Delta\Theta_{a,1},\\[2pt]
 \lim_{g\to\infty}g^{h-2}\Delta\Omega
 &=-\frac{(3/2)^{a-1}}{(\rho+1)^{a-2}B_n}\,[q^\ell]\Delta\Theta_{a-1,u^2}.
 \end{aligned}}
$$
第III部の弱磁場の極限式と合わせると、交換差が非零で固定行数のとき
$$
 \lim_{N\to\infty}
 \frac{B_n N^{2a}\Delta\gamma_N}
 {A_N[q^\ell]\Delta\Theta_{a,1}}
 =(-1)^a\frac{4^a}{a}\zeta(2a).
$$
13スピンなら強磁場側は $\lim g^2\Delta\Omega=-[q^{11}]\Delta\Theta_{1,u^2}/120$。同じ次数の係数でも、頂点ごとの重みと標識を変えると分裂の異なる側面が現れる。

## 5　負三角形対ごとのモンスター分母公式と29進付値

三角形の長さ3は $Q_k$ の先頭係数であり、$3\tau_k=-k+i\sqrt{9-k^2}$。従って $k=1,2$ については、共通頂点に由来する非主形式から主形式への次数3の同種写像が得られる。格子 $\langle 1,3\tau_k\rangle$ は $\langle 1,\tau_k\rangle$ の指数3の部分格子である。いずれの虚二次体でも3は分解し、3の上の素イデアルは非主類である。実際に $Q_k(1,0)=3$ で、主形式 $x^2+(9-k^2)y^2$ は3を表さない。よって $j(3\tau_k)=\operatorname{Frob}_3(j(\tau_k))$ である。3は $L$ で不分岐で、$\sqrt2,\sqrt5$ を両方反転する。

$z_k=e^{2\pi i\tau_k}$、$c(a)=[q^a](j-744)$ とする。$q^{-1}$ から次数を始めると、$c(a)$ はモンスター加群の次数 $a$ の次元である。[Borcherds, Lemma 7.1](https://math.berkeley.edu/~reb/papers/monster/monster.pdf#page=23) の二変数分母公式に $(z^3,z)$ を入れる。$j$ の引数が $q$ 変数であることを明示するため $\widehat j(e^{2\pi i\tau})=j(\tau)$ と書く。
$$
 P(z)=z^{-3}(1-z^2)\prod_{m,n\ge1}(1-z^{3m+n})^{c(mn)}
 =\widehat j(z^3)-\widehat j(z).
$$
$z=z_1,z_2$ でこの積は絶対収束する。実際、係数の正値性と $j(i/\sqrt r)=j(i\sqrt r)$ から $c(r)\ll e^{4\pi\sqrt r}$ であり、$3m+n\ge2\sqrt{3mn}$ と $\operatorname{Im}\tau_k\ge\sqrt5/3>1/\sqrt3$ を合わせれば指数的減衰が残る。$j$ の複素級数の各項にフロベニウスを作用させる必要はない。

ここで、交わる異なる負三角形の非順序対を全て取り、対応する積の二乗を掛ける。
$$
 \mathcal M_G=\prod_{\substack{\{C,D\}\subset B\\C\cap D\ne\varnothing}}
 P(z_{|C\cap D|})^2 .
$$
$P(z_1)=36946000\sqrt2,\ P(z_2)=565760\sqrt5$ なので、$\mathcal M_G$ は正整数である。実際、各平方はそれぞれの Hilbert 類多項式の判別式であり、
$$
 36946000=2^4\,5^3\,7^2\,13\,29,\qquad
 565760=2^9\,5\,13\,17 .
$$
従って
$$
 \boxed{2\nu_{29}(\mathcal M_G)=[q^{11}]\Theta_G=4n_1,\qquad
 2\nu_{17}(\mathcal M_G)=4n_2.}
\tag{4}
$$
この29と17は二つの類多項式の判別式を素因数分解した結果である。13スピンの二系での付値は順に $(6414,1532)$、$(6390,1532)$ となる。(2) の補正項が相殺されるので
$$
 \boxed{\Delta b_6=2\nu_{29}(\mathcal M_+/\mathcal M_-)=48.}
$$
同じ整数の17進付値は変化しない。以上はグラフから定めた補助量に対するムーンシャインの積公式の特殊化であり、モンスター群が元のスピン空間に作用することを示すものではない。

## 検算

Python 3.10以上で python3 -B check.py を実行する。標準ライブラリのみ使用。出力は check.txt。13頂点の閉路・三角形対・トレース・有限反転経路を独立に数え、$K_6$ の指定頂点で切替正規化した1,024通りと7〜9頂点の追加60例で (2) を検査する。1万までの格子点と素数の係数、既知の類多項式への代入も検査する。強磁場の既稿の漸近定理自体を再証明するものではない。


追加の検算は python3 -B product.py。積の $z^3$ 倍と $z^3(\widehat j(z^3)-\widehat j(z))$ を第60次まで整数で比較し、二つの類多項式の判別式から17進と29進の付値を調べた。出力は product.txt。

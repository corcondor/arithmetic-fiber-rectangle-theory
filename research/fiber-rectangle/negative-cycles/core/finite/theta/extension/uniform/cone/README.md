# 二つの重みを使った最初の非零差の上界

柴原勇太（corcondor）原案、AI 共同研究。未査読。2026年12月31日。

入力は[第13稿の曲率計算](../../../../thirteenth/curvature.md)の式 (3),(5) と、[尖点の稿](../../../../cusp/cusp.tex)の局所定理。$p\ge5$ を素数、$1\le r\le p-2$ とし、第13稿の通常の差 $\delta_j=[x^{jp}]U-[x^j]U\bmod p$ の最初の非零番号を $k$ とする。全て零なら $k=\infty$ とする。

**定理。**
$$
 \boxed{\displaystyle k=\infty\quad\text{または}\quad
 k\le \left\lfloor\frac{p^2+p-8+6/p}{6}\right\rfloor.}
$$

特に $1\le r\le120$、$p>10000$ では尖点の稿で許される $0,-1,-1/6$ のいずれにもならないので、右の有限な上界が常に成立する。第13稿の上界の主項 $5p^2/12$ から $p^2/6$ に下がる。これは $k\ge7$ の一様な排除には届かない。

## 1　補助変数による表示

体を $\overline{\mathbb F}_p$ とする。$s,a,b$ は第13稿の変数で、指定された枝では $s=1/u,\ \rho=sa,\ v=sb$ である。$s$ を固定した次の多項式微分を導入する。
$$
 \mathcal D l=s,\qquad \mathcal D A=B,\qquad
 \mathcal D B=2A-2lA^2,\qquad \mathcal D s=0.
$$
角括弧 $[R]_0$ は $l=1,A=a,B=b$ での評価を表す。多項式
$$
 H_1=[\mathcal D^p A]_0,\qquad H_2=[\mathcal D^p B]_0
$$
を取る。両者は指定された枝で零。実際、$\partial=d/du$ を $u$ の有理式と $\rho,v$ に作用させ、係数体に独立な定数 $s_0$ を追加する。$l=s_0u,A=\rho/s_0,B=v/s_0$ と置けば上の微分が $s_0$ を $s$ として得られる。微分を全て済ませてから $s_0=s=1/u$ と置けばよい。$\partial^p=0$ は形式 Laurent 級数上で成り立つ。$s=0,a=1,b=0$ で $H_1,H_2$ の $a,b$ に関する Jacobian は
$$
 \begin{pmatrix}0&1\\ -2&0\end{pmatrix}^{p}
$$
で可逆。実際、$s=0,l=1$ における常微分方程式の平衡点での線形化である。従ってこの点の完備局所環で二式を課すと、パラメータ $s$ の一変数冪級数環になる。

$e=d/d\epsilon$ とし、$\epsilon^p=0$ 上で
$$
 \widetilde A=\sum_{i=0}^{p-1}[\mathcal D^i A]_0\frac{\epsilon^i}{i!},
 \qquad \widetilde l=1+s\epsilon.
$$
三つ目の多項式の素材を、次の $3p$ 次行列式として作る。関数は乗算を表す。
$$
 C(z)=\det\begin{pmatrix}
   \widetilde A e&-1&0\\
   0&e&-\widetilde A\\
   4zs\widetilde A&2\widetilde l&e
   \end{pmatrix}.
$$
指定された枝では $\widetilde A=\rho(u+\epsilon)/s$、$\widetilde l=s(u+\epsilon)$ である。列の順を巡回的に $Y,Z,F$ と変え、最初の二行から $Y=\widetilde A eF,\ Z=eY/\widetilde A$ を消去する。ピボット行列式は $a^p$。第13稿式 (5) の三階作用素が残るため、同稿の Taylor 同型によりこの枝では
$$
 C(z)=a^p(4\rho)^p\det(z-P).
$$
ここで $P=D+2(D+1)(W^3/x^2)D^2,\ D=x\partial_x$。$\det(-1-P)=0$ は $\det(z-P)=\det(z-D-(W^3/x^2)2D^2(D+1))$ から従う。

第1ブロック列の定数入力は $z$ に比例するので $C(0)=0$ は枝の外でも恒等的に成立する。$z^j$ の係数は $s^j$ で割り切れるから
$$
 H_3=\frac{C(r)+r C(-1)}{s^2}
$$
は多項式である。枝上で $k$ が有限なら、第13稿式 (3) より
$$
 \operatorname{ord}_s H_3=(2k+1)p-2 .
$$
これは $H_1=H_2=H_3=0$ の指定点での局所交点重複度にも等しい。

## 2　二重の重み

$s,l,A,B$ に順に重み $(1,0,2,3)$ と $(1,1,-1,-1)$ を付ける。$\mathcal D$ は第一の重みを高々1増し、第二の重みを増やさない。$l=1$ の代入はどちらも増やさない。

第一の重みでは $C$ のブロック行に $(3,4,3)$、ブロック列に $(0,3,2)$ を与える。$\epsilon^j$ から $\epsilon^i$ に移る成分は「行の数値から列の数値を引き $i-j$ を足した値」以下の重みをもつ。行列式では $i-j$ が全て相殺して上界は $5p$ となる。

第二の重みでは $\widetilde A$ の各係数は高々 $-1$、$\widetilde l$ の各係数は高々 $1$。第3ブロック行で第1列群の成分を $h$ 個、第2列群の成分を $j$ 個使う置換を考えると、第1行群で $\widetilde A e$ は $p-h$ 個、第2行群で $-\widetilde A$ は $h+j$ 個使う。合計の重みは高々 $-(p-h)-(h+j)+j=-p$。従って $H_i$ の Newton 多面体は
$$
 T(d_i,h_i)=\{(x,y,z)\ge0:x+2y+3z\le d_i,\quad x-y-z\le-h_i\}
$$
に入り、
$$
 (d_1,d_2,d_3)=(p+2,p+3,5p-2),\qquad
 (h_1,h_2,h_3)=(1,1,p+2).
$$
変数変換 $s=S+1,a=C_0,b=B_0+C_0$ は両方の重みを増やさず、指定点をトーラス内の $(-1,1,-1)$ に移す。

## 3　混合体積と非零差

[Martínez–Sombra, Theorem 2.9](https://www.maia.ub.edu/~sombra/publications/Arithmetic_BKK/arith_BKK.pdf#page=9) の Bernštein–Kušnirenko 上界を基礎体 $\overline{\mathbb F}_p$ で使う。孤立解の重複度は Newton 多面体の混合体積以下である。混合体積の単調性により上の三多面体で評価できる。

$d\ge3h>0$ で $T(d,h)$ の頂点は
$$
 (0,h,0),\ (0,0,h),\ (0,d/2,0),\ (0,0,d/3),\
 ((d-2h)/3,(d+h)/3,0),\ ((d-3h)/4,0,(d+h)/4).
$$
いずれも $d,h$ に線形なので、非負係数での Minkowski 和では引数の $d,h$ も同じ係数で和を取ればよい。実際、一方の包含は不等式から従い、逆包含は各頂点の表示から従う。

体積は
$$
 \operatorname{vol} T(d,h)=\frac{d^3}{36}-\frac{(d+h)^3}{72}+\frac{h^3}{6}.
$$
最初の項から $X=x-y-z+h>0$ を満たす部分を除く。この部分は $X+3y+4z\le d+h$ の正の八分空間内の単体から $X+y+z<h$ の小単体を引いたものになる。

従って $\operatorname{vol}(\sum_i t_i T(d_i,h_i))$ の $t_1t_2t_3$ 係数を取ると
$$
 (2k+1)p-2\le
 \frac{d_1d_2d_3}{6}-\frac{(d_1+h_1)(d_2+h_2)(d_3+h_3)}{12}+h_1h_2h_3
 =\frac{p(p^2+p-5)}{3}.
$$
これが求める上界を与える。$p=5,7$ の既知の恒等消滅例は左辺の有限性を満たさないので矛盾しない。

| $p$ | 旧上界 | 新上界 |
|---:|---:|---:|
| 13 | 99 | 29 |
| 19 | 192 | 62 |
| 509 | 109012 | 43263 |
| 32003 | 426813345 | 170704000 |

この上界は全素数で使えるが、素数とともに増大する。とりわけ第五、六差に限定した非消滅をこの評価だけから導くことはできない。

[補遺　共役極における折り返しと分岐指数](ramification.md)

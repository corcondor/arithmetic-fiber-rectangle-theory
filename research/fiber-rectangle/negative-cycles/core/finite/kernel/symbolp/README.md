# 双対な二つの解から曲率の第2差を求める

柴原勇太（corcondor）原案、AI 共同研究。2026年12月31日。未査読。

[初期値と双対性](../dual/README.md)で得た二つの固有関数を、有限標数の行列から同時に取り除く。特に元の $r=1$ の曲率の問題は、既知の二因子を除いた次数 $p-5$ の特性多項式の問題になる。さらに、先頭差が消えるときの第2差は、互いに双対な長さ $p-1$ のベクトル二つの積から得られる。以下の結果は全次数非消滅を証明するものではない。

## 1　次数を一つずらして得られる行列

$p\ge5$ は素数、$1\le r\le p-2$、$X=x^p$、$D=x\partial_x$ とする。

$$
W=x+W^2W'-2xW(WW')',\qquad
K=W^3/x^2,\quad J=x/K=1+3x-24x^2+\cdots,
$$

$$
f_\alpha(z)=2z(z+1)(z+\alpha),\qquad
P_\alpha=D+2(D+1)KD(D+\alpha).
$$

$1\le i,j\le p-1$ の行列を次で定める。$J_l=[x^l]J$ は $l<0$ なら零とする。

$$
d_j=2(r+j)(r+j+1)/j,\qquad
C_r(\alpha,X)_{ij}
=\sum_{n\ge0} J_{1+i-j+np}X^n+\delta_{ij}d_j(r+j+\alpha).
$$

ここで $\delta_{ij}$ はクロネッカーのデルタ。$R$ を添字の順を逆転する行列とする。

**定理1。** $\alpha$ を不定元としたまま次が成り立つ。

$$
\boxed{\det(r-P_\alpha)=K^p f_\alpha(r)\det C_r(\alpha,X)},\qquad
C_{-1-r}(1-\alpha,X)=R C_r(\alpha,X)^t R. \tag{1}
$$

**証明。** 行列式内では $P_\alpha$ を $D+Kf_\alpha(D)$ に替えられる。実際、まず不定元 $z$ で $z-D$ をくくり、$\det(1-AB)=\det(1-BA)$ で $D+1$ を右に移し、最後に $z=r$ とする。乗算 $K$ の行列式は $K^p$。$X$ を逆にして基底を $x^r,\ldots,x^{r+p-1}$ とし、

$$
K^{-1}(r-D)-f_\alpha(D)
$$

の第0列を展開する。第0行の $-f_\alpha(r)$ だけが残る。残りの各列から $-j$ をくくり出すと、積は $-1$ である。$K^{-1}=x^{-1}J$ は最低次数が $-1$ なので、第0行・列を除いた後の成分には $X$ の負冪がなく、ちょうど $C_r$ が得られる。反射式は $j\mapsto p-j$ で対角項が保存されることから従う。□

**曲率との対応。** [第13稿](../../thirteenth/curvature.md)の座標 $x=\rho^2,\ W=-v,\ \partial=\partial_u,\ v=\partial\rho$ を使うと

$$
4\rho(r-P_\alpha)=\partial^3+c_2\partial^2+c_1\partial+4r\rho,
$$

$$
c_2=(1+2\alpha)v/\rho,\qquad
c_1=2-(v/\rho)^2+2\alpha\{2(\partial v)/\rho-(v/\rho)^2\}.
$$

実際 $\alpha$ による追加項は $(2\alpha/v)\partial\circ(v^2/\rho)\circ\partial$ である。このスカラー方程式の通常の伴随行列を用いる。すなわち水平ベクトルを $(F,\partial F,\partial^2 F)^t$ とする階数3の接続を $\nabla$ とすると $\Psi_{r,\alpha}=\nabla^p$ は

$$
\det\Psi_{r,\alpha}=(4\rho)^p K^p f_\alpha(r)\det C_r(\alpha,X)
$$

を満たす。実際 $s=1/u$ として、$\mathbb F_p((s^p))$ へのスカラー制限で $\nabla$ の上二行の $-1,-1$ を消去するとスカラー方程式の行列式になる。これは $\det\Psi_{r,\alpha}$ と等しい。両辺を $p$ 乗すると体のノルムが $p$ 乗であることから一致するためである。

$\alpha\in\mathbb F_p$、$f_\alpha(r)\ne0$ のとき、[差の定義](../dual/curvature.md)で $\delta_j=U_{jp}-U_j$ とすれば

$$
\det C_r(\alpha,X)=E(X)\sum_{j\ge1}\delta_j X^{j-1},\qquad E(0)=1. \tag{2}
$$

これは第13稿第1節の行列式の証明で $f=f_\alpha$ と置き、(1) と $K^p=X+O(X^2)$ を使えばよい。その証明で用いる $f$ の性質は $\phi(z)=(f(r-z)-f(r))/z$ が多項式で $f(r)^p=f(r)$ となることである。$f_\alpha(r)=0$ の場合に (1) をそのまま約分して (2) を使うことはできない。

## 2　二つの既知の固有関数を取り除く

$p\ge7$, $p\ne11$ とする。$L=\{p-r-1,p-r\}$ は $d_j=0$ の添字全体、$I$ はその補集合。$H=C_r(0,X)$、$N=H_{L,L}$ と置くと

$$
N(0)=\begin{pmatrix}3&1\\-24&3\end{pmatrix},\qquad \det N(0)=33.
$$

従って $N$ は $\mathbb F_p[[X]]$ 上可逆。$D_I=\operatorname{diag}_{j\in I}d_j$ として

$$
M_r=-D_I^{-1}(H_{I,I}-H_{I,L}N^{-1}H_{L,I})
$$

と置く。

**定理2。** 次の式は $X$ の全次数で成立する。

$$
\boxed{\det C_r(\alpha,X)=\tfrac14\det N\cdot\det(\alpha\,\mathrm{Id}-M_r)}. \tag{3}
$$

特に $\det C_r(\alpha,0)$ は次数 $p-3$、最高次係数 $33/4$。$r=1$ では右端のモニック多項式が

$$
(\alpha+1/2)(\alpha-3/2)\,Q(\alpha,X)
$$

と分解し、$Q$ は次数 $p-5$ のモニック多項式になる。$r=-2$ には (1) による反射が成り立つ。$M_r(0)$ の各固有空間は代数閉包上でも1次元である。

**証明。** $L$ のブロックの Schur 補行列を取り、各行の $d_j$ をくくる。$\prod_{j\in I}(r+j)=1/r$、$\prod_{j\in I}(r+j+1)=-1/(r+1)$、$\prod_{j\in I}j=-1/(r(r+1))$ なので $\det D_I=2^{p-3}=1/4$。また $C_r(\alpha,0)$ の上第1対角はすべて1、それより上は零なので、核の次元は高々1である。$N(0)$ が可逆なので Schur 補行列の核にも同じことがいえる。

$V=WW'$、$B=(W\partial_x)^3W$ とする。$a=-1/2,3/2$ に対し、それぞれ

$$
h_{-1/2}=W^2/(2x),\qquad h_{3/2}=(W^2V'-V^2/2)/x
$$

とすれば、$(D+1)h_a$ は順に $V,B$ となる。二つの例外の固有方程式と $P_a(D+1)=(D+1)(D+Kf_a(D))$ より

$$
(D+Kf_a(D)-1)h_a=0.
$$

ここではまず標数零で $D+1$ を消し、その後に還元する。$r=1$ として上式に $K^{-1}$ を掛け、第0行を除くと、

$$
z_{a,j}(X)=j\sum_{n\ge0}[x^{1+j+np}]h_a\,X^n\qquad (1\le j<p)
$$

は $C_1(a,X)$ の核に入る。第1成分の定数項は順に $-1,-5$。$p\ge7$ なら $I$ への射影は原始的な固有ベクトルで、二つの固有値は異なるため法 $X$ で独立である。従って、これらを基底の一部に取って不変な二次元部分を除ける。□

## 3　元の二行に共通する単一の積

再び $p\ge5$ とし、$\alpha\in\mathbb F_p,\ f_\alpha(r)\ne0$ を仮定する。次の規格化で $v_1=1$ から $v_p$ まで計算する。

$$
v_{i+1}=-d_i(r+i+\alpha)v_i-\sum_{j=1}^{i}J_{1+i-j}v_j,
\qquad 1\le i\le p-1.
$$

$(r,\alpha)$ を $(-1-r,1-\alpha)$ に替えた同じ漸化式の解を $w$ とする。最後の係数を除いて

$$
V_0(x)=\sum_{i=1}^{p-1}v_i x^i,\qquad W_0(x)=\sum_{i=1}^{p-1}w_i x^i
$$

と置く。

**定理3。**

$$
\boxed{\delta_1=v_p=w_p,\qquad
\delta_1=0\Longrightarrow
\delta_2=-[x^{2p+1}]J(x)V_0(x)W_0(x).} \tag{4}
$$

$r=1$, $p\ge7$ では、定理2の $\bar z_a=z_a(0)/z_{a,1}(0)$ を用いて

$$
\boxed{\delta_1=-(\alpha-a)\sum_{i=1}^{p-1}w_{p-i}d_i\bar z_{a,i}}
\qquad(a=-1/2,3/2). \tag{5}
$$

(5) は $p=11$ でも成立する。

**証明。** $C=C_r(\alpha,0)$ とし、$v,w$ を末尾の $v_p,w_p$ を除いた列ベクトルとしても用いる。定義から $Cv=-v_p e_{p-1}$、$(Rw)^t C=-w_p e_1^t$。$C$ の第1列を $Cv$ に取り替えても行列式は変わらない。第 $p-1$ 行、第1列の余因子は $-1$ なので $\det C=v_p$。双対性から $w_p$ も等しい。$r=1$ なら $C_1(a,0)\bar z_a=0$ を使って $(Rw)^t C\bar z_a$ を二通りに評価すると (5) を得る。

$\delta_1=0$ なら同じ余因子と左右の核から $\operatorname{adj}C=-v(Rw)^t$ である。従って (2) から

$$
\delta_2=[X]\det C_r(\alpha,X)
=-\sum_{i,j=1}^{p-1}w_{p-i}J_{1+i-j+p}v_j .
$$

これは (4) の積の係数に等しい。□

## 4　同じ初期値 $B$ を両方の行に使う式

$\alpha=0$、$p\ge13$ とし、$T=D+Kf_0(D)$ とする。$r=1,2$ に対し、

$$
h_1=h_{3/2},\quad h_2=(T-1)h_1=-3KDB,\quad h_3=(T-2)h_2
$$

と置く。ここで左辺の整数添字はこの節の通し番号であり、$h_{3/2}$ は第2節の級数である。次数 $r$ 以上の級数 $F$ について

$$
[F]_{r,j}=\sum_{n\ge0} [x^{r+j+np}]F\,X^n,\quad 1\le j\le p-1.
$$

$C=C_r(0,X)$、$\ell^t=-e_1^t\operatorname{adj}C$ と置くと

$$
\boxed{\det C=-\frac{\displaystyle\sum_{j=1}^{p-1}\ell_j
[K^{-1}h_{r+1}]_{r,j}}{[h_r]_{r,1}}.} \tag{6}
$$

実際 $(K^{-1}(r-D)-f_0(D))h_r=-K^{-1}h_{r+1}$ の第0行を除くと
$C(j[h_r]_{r,j})_j=([K^{-1}h_{r+1}]_{r,j})_j$。左から $\ell^t$ を掛ければよい。
$[h_r]_{r,1}$ の定数項は順に $-5,99$ なので単元である。後者は $B=x-15x^2+O(x^3)$ と $K=x-3x^2+O(x^3)$ から分かる。$\ell$ の定数項は第3節の $Rw$ である。これは $\ell^t C=-(\det C)e_1^t$ と $\ell_{p-1}(0)=1$ から従う。
従って両行ともに、同じ $B$ から作った右辺に対して双対側の列を法 $X^2$ まで取れば、最初の二つの差がともに消えるか判定できる。

**主予想への適用範囲。** 元の $\alpha=0$ で $r=1,2$ とすると、双対列はそれぞれ $(-2,1),(-3,1)$ である。第14稿の十分条件のために必要な曲率の不等式は、各対象素数・各行について

$$
\operatorname{ord}_s\det\Psi_{r,0}<7p
\quad\Longleftrightarrow\quad
v_p\ne0\quad\text{または}\quad [x^{2p+1}]JV_0 W_0\ne0
$$

と書ける。実際 $\rho=s+O(s^3)$、$X=\rho^{2p}$ なので (1) の曲率式と (2) から従う。特に $p\ge13$ の第1行では、この不等式は $Q(0,X)\not\equiv0\pmod{X^2}$ と同値である。

(5) に現れる二つの和の消滅は独立な二条件ではない。$\alpha=0$ では片方が消えればもう一方も消える。また一次元の核でも (4) の積が消える場合がある。例えば $p=13,r=5,\alpha=0$ がそうである。この例は指定された二行の反例ではない。対象の全素数で (4) の同時消滅を排除する定理はなお必要で、標数零の超越的な共鳴解の不存在はここからは従わない。

[検算コード](check.py)は $U$ の独立な漸化式と比較する。$f_\alpha(r)=0$ の場合には $U_p-1$ の代わりに $U_p$ を比較する。これは第13稿第1節で $\alpha$ を不定元として $T^p-T$ の第1係数を $f_\alpha(r)U_p-f_\alpha(r)^p$ と書き、$f_\alpha(r)$ を約分した後に特殊化することによる。[実行結果](check.txt)。

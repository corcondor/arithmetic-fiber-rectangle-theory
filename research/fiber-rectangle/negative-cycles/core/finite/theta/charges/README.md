# 短い閉路の同時出現、電荷のテータ積、類体論による復元

2026年12月31日。柴原勇太（corcondor）の原案に基づく AI 共同研究の補遺。未査読。以下で $[x^d]$ は係数抽出を表す。既稿から使う二つの主要な入力は [第III部](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/c135cc50bd30e02ea2ea50900a29c4c464f92fc2/research/fiber-rectangle/negative-cycles/core/soliton.tex) の §5 の閉路公式と §9 の反転経路和である。

## 1　最初に違う長さより短い閉路だけで、その差を出す

$h=2a\ge4$ とする。$h$ 頂点内の全辺が負、$N$ 頂点内の全辺が正で、間を $h\times N$ の符号表 $T$ で結ぶ。列積が正の全列を各 $k$ 本ずつ持つ表、列積が負の全列を各 $k$ 本ずつ持つ表に、任意の同じ列多重集合を補う。順に $T_+,T_-$、差を $\Delta$ とする。$k\ge1$。任意の真部分行集合に制限すれば列多重集合が一致する。逆にその一致を満たす二表の列多重度の差は、各座標を反転すると符号を変えるから、順序を選べばこの形になる。

$b_j$ は向きも始点もない負の単純 $j$ 閉路数。既稿によると $\Delta b_j=0$ が $j<3a$ で成立し、$\Delta b_{3a}=2^{h-1}(h-1)!(a-1)!\,k$。

**同一頂点集合上の閉路の定理。** $(h+1)$ 頂点集合 $W$ 上の負のハミルトン閉路の本数を $B_W$ とし、異なる閉路の順序のない組を数える。辺の共有を許す。

$$
M_d=\sum_{|W|=h+1}\binom{B_W}{d},\qquad
\Delta M_d=0\ (0\le d<a),\qquad
\boxed{\Delta M_a=\frac{h!((h-2)!)^a}{a!}\,k.}
$$

したがって

$$
\boxed{\Delta b_{3a}=\frac{2^{h-1}((a-1)!)^2}{2((h-2)!)^a}\Delta M_a.}
$$

**証明。** 行を一つでも欠く集合の寄与は、その行集合に制限した列の全単射によって相殺する。残るのは全行と1列だけからなる集合。列内の正号の個数を $t$ とする。列頂点を外すと行のハミルトン道になり、内部の $h-1$ 辺が負だから、両端の列符号が等しいときだけ元の閉路が負となる。従って

$$
B(t)=(h-2)!\left(\binom t2+\binom{h-t}2\right).
$$

列積は $(-1)^t$。ゆえに

$$
\Delta M_d=k\sum_{t=0}^h(-1)^t\binom ht\binom{B(t)}d.
$$

これは $k$ 倍の $h$ 階前進差分であり、次数 $2d< h$ なら消え、$2d=h$ なら最高次係数 $((h-2)!)^a/a!$ に $h!$ を乗じた値になる。□

13スピンでは $B(t)=12,6,4,6,12$。二個ずつ選んで $66-4\cdot15+6\cdot6-4\cdot15+66=48$。一般の4行で $\Delta M_2=\Delta b_6=48k$。6行では $\Delta M_3=1658880k$ と $\Delta b_9=7680k$、従って $\Delta M_3=216\Delta b_9$ となる。ここまでは行和や物理モデルに条件を課していない。

## 2　電荷をテータ関数に入れる

$q=e^{2\pi i\tau},Q=e^{\pi i\tau}$。本稿では $\theta(z)=\vartheta_3(\pi z\mid\tau)=\sum_{n\in\mathbb Z} Q^{n^2}e^{2\pi inz}$ と書き、引数の実周期を1とする。行スピン $s\in\{\pm1\}^h$ に対し

$$
c_j=\tfrac12 s\cdot T_{\cdot j},\quad
P_{T,s}(w,z)=\prod_{j=1}^N\frac{\theta(w+c_jz)}{\theta(0)},\quad
W=e^{2\pi iw},\quad V=e^{2\pi iz}.
$$

一次の項を取れば $[QW]P=\sum_jV^{c_j}$。ここで $W$ はこの節の形式変数である。$\sum_i s_i=0$ の場合、列と行スピンの一致数は $a+c_j$ であり、列積は $(-1)^{c_j}$。従って共通列と $s$ への依存性が消え、

$$
R(w,z)=\frac{P_{+,s}}{P_{-,s}}
=\prod_{c=-a}^a\left(\frac{\theta(w+cz)}{\theta(0)}\right)^{k(-1)^c\binom{2a}{a+c}} .
$$

$w=0,z=1/2$ では偶数 $c$ に対して比1、奇数 $c$ に対して比 $r=\vartheta_4(0\mid\tau)/\vartheta_3(0\mid\tau)$ である。$R_*=R(0,1/2)=r^{-2^{h-1}k}$。$r=1-4Q+O(Q^2)$、$\lambda=1-r^4$、$\lambda(i)=1/2$ より

$$
\boxed{\Delta b_{3a}=\frac{(h-1)!(a-1)!}4[Q]\log R_*
=4(h-1)!(a-1)!\log_2 R_*(i).}
$$

$R_*$ が $k$ のみを記録するのに対し、各 $P$ は共通列も含む。一般の有限サイズ分裂係数には後者の情報が要る。

## 3　同じ積の四次と六次が与える j

4行のとき $R(0,z)=(\theta(2z)^2\theta(0)^6/\theta(z)^8)^k$。$t=2\pi iz$、$A=[t^4]\log R(0,z), B=[t^6]\log R(0,z)$ とおく。テータ定数を $X=\vartheta_2^4,Y=\vartheta_4^4$ とすれば

$$
A=kXY/8,\qquad B=kXY(Y-X)/48,\qquad
D=\frac{9k B^2}{2A^3},\qquad
\boxed{j(\tau)=256\frac{(D+3)^3}{D+4}.}
$$

証明には周期 $1,\tau$ の Weierstrass 関数を使う。$b=(1+\tau)/2$ とし、$e_1=\wp(1/2),e_2=\wp(b),e_3=\wp(\tau/2)$。$(\log\theta)''=-\wp(z+b)+\mathrm{const}$ は極の相殺と周期性から従う。$e_1-e_2=\pi^2Y,e_2-e_3=\pi^2X$ と $e_1+e_2+e_3=0$ より $e_2=\pi^2(X-Y)/3$。$\wp$ の微分方程式から $\wp''(b)=2(e_2-e_1)(e_2-e_3),\wp^{(4)}(b)=12e_2\wp''(b)$。従って $\log\theta$ の原点の四階微分は $2\pi^4XY$、六階微分はその $12e_2$ 倍である。各階数 $n$ で $k(2\cdot2^n-8)/(n!(2\pi i)^n)$ を乗じれば上式を得る。最後は $D=(Y-X)^2/(XY)$ と $\lambda=X/(X+Y)$ を代入する。[DLMF §23.6](https://dlmf.nist.gov/23.6)、[§23.15](https://dlmf.nist.gov/23.15) 参照。

## 4　レイ類体に入る一つの値から電荷分布を復元する

**定理。** $N,h$ が既知とする。$\tau=i$ または $i\sqrt2$、$K=\mathbb Q(\tau)$、$\ell>2h$ は素数、$M=2\ell$ とする。一つの $s$ に対して

$$
U_s=P_{T,s}(a/\ell,1/\ell)^{12M}\in K_{(M)}
$$

が成り立ち、この値だけで $s$ における電荷の個数分布が一意に決まる。$K_{(M)}$ は法 $M\mathcal O_K$ のレイ類体である。$s$ は平衡でなくてもよい。

**類体論の段階。** $m_j=a+c_j\in[0,h]$、$r_m=\theta(m/\ell)/\theta(0)$。Jacobi 積から $r_m>0$ であり、Siegel 関数との関係は

$$
\frac{g_{(1/2,1/2+m/\ell)}(\tau)}{g_{(1/2,1/2)}(\tau)}
=e^{-\pi i m/(2\ell)}r_m.
$$

分子の二種類の積因子は $1+Q^{2n-1}e^{\pm2\pi i m/\ell}$ となる。$12M$ 乗で位相は消える。[Koo–Shin–Yoon 2012](https://doi.org/10.1017/S0013091510001094) の命題 2.2、2.4(iv)、4.3、4.6 により、比のこのべきは法 $M$ のレイ類体に入る。任意の $t\in(\mathbb Z/\ell)^\times$ を奇数に持ち上げ、同論文の行列群 $W_{K,M}$ のスカラー行列 $tI$ が与える自己同型を $\sigma_t$ とする。添字が $t$ 倍され、半整数成分は整数を法として変わらない。従って

$$
\sigma_t U_s=\prod_j r_{tm_j}^{12M}.
$$

これらの自己同型が全て異なるという仮定は不要である。

**逆変換の段階。** $d=(\ell-1)/2$ とし、$x_m$ は $m_j=m$ の本数。$h< m\le d$ には零を入れる。

$$
v_t=\sum_{m=1}^{d}x_m\big(\cos(2\pi tm/\ell)-1\big),\quad
y_t=\frac{\log(\sigma_t U_s)}{12M}\quad(t\ne0),\quad y_0=v_0=0 .
$$

実対数を取り、Jacobi 積を展開すると

$$
y_t=\sum_{k\ge1}d_k v_{kt},\qquad d_k=\frac{2(-1)^{k-1}Q^k}{k(1-Q^{2k})},
\qquad
d_1-\sum_{k\ge2}|d_k|\ge
\frac{2Q}{1-Q^2}-\frac{Q^2}{(1-Q)(1-Q^2)}=:c>0 .
$$

実際 $Q\le e^{-\pi}<0.044$。添字を法 $\ell$ で扱うと各写像 $v\mapsto(v_{kt})_t$ の最大値ノルムは1以下である。主項で割って Neumann 級数を使えば逆変換が存在し、逆作用素のノルムは $1/c$ 以下。余弦の直交性から

$$
x_m=\frac2\ell\sum_{t\bmod\ell}v_t\cos(2\pi tm/\ell)\quad(1\le m\le d),
\qquad x_0=N-\sum_{m=1}^d x_m .
$$

これで一意性を得る。$y_t$ の全てを個別に誤差 $c/4$ 未満で得れば、厳密な逆変換の結果を最近接整数に丸めて $x_m$ を復元できる。これは一つの低精度実数から共役を得る方法を与えるものではない。$U_s$ は指定された埋め込みでの厳密な代数的数として扱う。□

全 $s$ について値があれば $x_h$ がちょうど列 $s$ の本数なので、列の多重集合全体も復元できる。上の $Q$ の評価と相互法則が成立すれば同じ証明が使える。例えば任意の平方因子を含まない正整数 $D\equiv1,2\bmod4$、$\tau=i\sqrt D$ で成立する。ここでは $\mathcal O_K=\mathbb Z[\tau]$ が重要である。

## 5　4行での小さい等分点

$h=4,\tau=i$、$\sum_j c_j=0$ とし、$n_d=\#\{j:c_j=d\}$ とする。$R_x=\theta(x)/\theta(0)$、$r=R_{1/2}=2^{-1/4},S=R_{1/4},A=R_{1/8},B=R_{3/8}$ と置く。この節の $A,B$ は3節の微分係数とは異なる。

$$
P_{T,s}(1/8,1/8)=A^{n_{-2}+n_0} B^{n_2} S^{n_1}.
$$

**この一値と $N$ が全ての $n_d$ を決める。** 実際に三つの指数が分かれば残りの $n_{-1}$ は総数から、$n_{-2}$ は一次モーメントから求まる。以下で $A,B,S$ の乗法的独立性を示す。

[DLMF §20.7](https://dlmf.nist.gov/20.7) の倍角・加法公式から

$$
S^4=\tfrac12r(1+r^2),\quad (AB)^2=\tfrac12r S(1+r),\quad
(A/B)^2=\frac{1+r^2-r+(1-r)\sqrt{1+r^2}}r .
$$

具体的には $\theta(1/4)=\vartheta_4(0\mid4\tau)$ は級数の奇数項の相殺による。$\vartheta_3(0\mid4\tau)/\theta(0)=(1+r)/2$ も偶数項を取ればよい。$\vartheta_4(0\mid2\tau)^2=\vartheta_3\vartheta_4,\ \vartheta_3(0\mid2\tau)^2=(\vartheta_3^2+\vartheta_4^2)/2$ を反復すると第一式を得る。さらに $v=\pi/8$ で

$$
\vartheta_3(v)\vartheta_4(v)=\vartheta_4(0\mid2\tau)\vartheta_4(2v\mid2\tau),\qquad
\vartheta_3(v)^2+\vartheta_4(v)^2=2\vartheta_3(0\mid2\tau)\vartheta_3(2v\mid2\tau)
$$

を使う。第一式から積が求まり、第二式から $(A/B+B/A)^2=2(1+r^2)/r$ を得る。積表示により $A>B$ なので大きい根を取る。

$A^uB^vS^w=1$ と仮定する。16乗すると $(A/B)^{8(u-v)}\in\mathbb Q(r)$。一方 $1+r^2$ は $\mathbb Q(r)$ の平方でない。平方根を $\alpha+r\beta$、$\alpha,\beta\in\mathbb Q(\sqrt2)$ と書くと $\alpha\beta=0$ となるが、$1+r^2$ と $(1+r^2)/r^2$ のこの二次体でのノルムは $1/2,-1$ で、どちらも有理数の平方でない。そこで $\sqrt{1+r^2}$ の符号を変えると $(A/B)^2$ は逆数になるから $u=v$。次に $(AB)^{8u}S^{8w}=1$ で $r\mapsto-r$ を作用させて絶対値を取る。$S^4$ の絶対値は変わらず、$1+r$ は $1-r$ になるから $u=0$。$0< S<1$ より $w=0$。□

## 6　トンネルへの適用

$N>2h$ は奇数、行和 $-1$、$s$ は平衡行スピンの一様標本とする。列順列 $\pi$ は独立一様とする。$D_t=t(N-t)$、$S_t=2\sum_{j=1}^t c_{\pi(j)}$ なら等結合の横磁場イジング模型に対し既稿の規約で

$$
\gamma_N=A_N\,\mathbb E_{s,\pi}\prod_{t=1}^{N-1}\frac{D_t}{D_t+S_t},
\quad A_N=\frac{N}{2^{N-1}(N-1)!},\qquad
\frac{E_1-E_0}J=\gamma_Ng^N+O_N(g^{N+1}) .
$$

$\sum c_j=0$。各 $s$ の順列平均は個数分布で決まり、$s\mapsto-s$ は順列反転で吸収できる。よって4行では各表に三つの8等分点での値（同じ点で三つの平衡配置）で足りる。13スピンの例では全平衡配置で同じ個数分布であり、各表に一値で足りる。二つの値は $A^8B$ と $AS^4$。電荷 $2c_j$ は順に $(-4,0^7,4)$ と $((-2)^4,0,2^4)$、ここで上付数字は反復個数。復元後に有理数の漸化式を用いると

$$
\Delta\gamma_9=\frac{1111311706387}{12888438571008000000}.
$$

付属の verify.py は共役の式の右辺を高精度で評価して素数11の逆変換を検算し、復元した整数からは有理数を用いる。有限精度で相互法則や独立性を証明することはしていない。独立な部分集合計算は ../cross_cm/check.py、期待値と閉路の直接の関係は ../cross_tunnel/README.md にある。

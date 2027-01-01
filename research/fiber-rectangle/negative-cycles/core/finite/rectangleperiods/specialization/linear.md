# 外側の重みは深さの12倍で十分である

柴原勇太の一般化した単一反復括弧の問いに対する ChatGPT の証明案。未査読。[前稿](region.md) と同じ評価を使う。ここでは有限計算に依存せず、重みと深さを同時に動かす。

## 定理

深さ $m\ge2$ と異なる奇数 $a,b\ge3$ に対し

$$
 d=a-1,\quad e=b-1,\quad s=d+2,\quad T=e-d,\quad r=m-1
$$

とする。次の条件の一方で十分である。$\log$ は自然対数とする。

$$
 \boxed{d\ge12m\quad\text{または}\quad T\ge 2m\log(4m)}
 \quad\Longrightarrow\quad
 \operatorname{sgn} L_m^{(a,b)}=
 \begin{cases}
 +1&T<0\ \text{または}\ 0<T\le r,\\
 (-1)^r&T>r .
 \end{cases}
$$

特に外側の奇数重み $a$ が $12m+1$ 以上なら、末尾の奇数重み $b\ne a$ は自由に選べる。$(3,5)$ の全深さの結論は含まない。

## 1　末尾だけが大きい場合

[前稿](region.md) の式 (1) の記号を使う。$i+l=M$ の項の対称化では、$i\ne l$ なら二通りの順序があり、$i=l$ なら $i^{d+1}+l^{d+1}=2i^{d+1}$ である。従って同稿の (2) は

$$
 |g_M|\ge 2(s-2)\binom{M-2}{i-1}i^{d+1}|g_i g_l|
$$

と強められる。$T\ge 2m\log(4m)$ とする。各 $H_{n,M-n}$ を $|g_M|M^e$ で割ると、$i=M-l$ からの非対角係数の絶対値は

$$
 \frac{si+(T-2)l}{(s-2)i}(1-l/M)^T
 \le (2+Tl/(2M))\exp(-(T-1)l/M).
$$

実際、前稿 (1) の中括弧は非負で第1項以下。$s\ge4$ と $\binom{M-n-1}{l-1}\le\binom{M-2}{l-1}$ を使った。右辺は $l/M$ について減少するので $l/M$ を $l/m$ で置き換えられる。置換後は $T$ についても減少する。$z=\exp(1/m)/(4m)^2<1/(8m^2)$ とおくと、絶対値の行和は

$$
 \sum_{l\ge1}(2+l\log(4m))z^l
 \le \frac{(2+\log(4m))z}{(1-z)^2}<\frac1{2m}.
$$

最後は $\log(4m)\le3m/2$、$m\ge2$ から従う。初期値は $(-1)^{M-1}$、同じ $M$ を保つ乗数は1。従って $r$ 回後の $M=m$ の値と $(-1)^r$ の差は絶対値で $(1+1/(2m))^r-1<1$。この領域では $T>r$ なので主張を得る。

## 2　外側が大きい場合の一様な誤差

以下は $d\ge12m$ のみを仮定する。$\alpha=2/s$ とし、

$$
 \gamma_M=\frac{|g_M|}{(2s)^{M-1}((M-1)!)^{d+1}},
 \qquad b_M=\prod_{i=1}^{M-1}(1-\alpha/i)
$$

と置く。前稿 (1) を割ると

$$
 \gamma_M=\sum_{i+l=M}\frac{i-2l/s}{M-1}
 \binom{M-1}{l-1}^{-d}\gamma_i\gamma_l.
$$

$l=1$ の係数は $1-\alpha/(M-1)$、残りの係数の絶対値和は $m2^{-d}\le\alpha/(M-1)$ である。最後の不等式は $m^2(d+2)2^{-d}\le13m^3 2^{-12m}<2$ による。よって $0<\gamma_M\le1$、$|\gamma_M-b_M|\le m^2 2^{-d}$ が $M\le m$ で従う。

正の $T$ については、最近接係数の増大を打ち消すためにもう一つ積を取り除く。

$$
 B_M=\begin{cases}
 \prod_{i=1}^{M-1}(1+(T-2)/(si)) & T>0,\\
 1 & T<0,
 \end{cases}
 \qquad
 N=\begin{cases}
 m^T/B_m&T>0,\\
 1&T<0.
 \end{cases}
$$

$H_{n,M-n}$ を $(2s)^{M-1}(M-1)!(M!)^d B_M$ で割ると初期値は $(-1)^{M-1}M^T\gamma_M/B_M$ である。$T>0$ では $(1+1/i)^T\ge1+(T-2)/(si)$ より $M^T/B_M$ は増加する。いずれの符号でも初期値の最大ノルムは $N$ 以下。

前稿第3節の計算で $p=M-n-1$ とし、非対角係数は

$$
 (-1)^{l-1}\gamma_l
 \frac{\binom{p}{l-1}}{\binom{M-2}{l-1}}
 \binom{M-1}{l-1}^{-d}
 \frac{B_i}{B_M}
 \frac{si+(T-2)l-(2i+(T-2)l)(l/M)^d}{s(M-1)} .
$$

近似作用では同じ $M$ の係数1と、$l=1$ の係数 $B_{M-1}(1+(T-2)/(s(M-1)))/B_M$ だけを残す。後者は $T>0$ なら1、$T<0$ なら $(0,1)$ 内である。$T>0$ では $B_i/B_M\le (1+(T-2)/(s(M-1)))^{-1}$ より末尾の二つの分数の積は絶対値で $2l$ 以下。$T<0$ では $|T-2|<s$ から4以下。$l=1$ で捨てた部分はどちらも $2\cdot 2^{-d}$ 以下。従って作用の差は最大行和で $2m^2 2^{-d}$ 以下である。

初期値の $\gamma_j$ を $b_j$ に置き換える誤差は $Nm^2 2^{-d}$ 以下。作用の最大ノルムは近似前後で3以下なので、積の差を一段ずつとると

$$
 \left|\frac{L_m^{(a,b)}}{(2s)^r r! (m!)^d B_m}-P\right|
 \le 3m^3 3^m 2^{-d} N. \tag{1}
$$

ここで $P$ は近似値である。$j$ から $m$ まで進む $m-j$ 段を $r$ 段から選ぶため

$$
 P=\sum_{j=1}^m(-1)^{j-1}\binom r{j-1} j^T G_j,\qquad
 G_j=\begin{cases}
 b_j/B_j & T>0,\\
 b_j\prod_{i=j}^{m-1}(1+(T-2)/(si))&T<0.
 \end{cases}\tag{2}
$$

## 3　正の差の小さい側

$0<T\le r$ とする。$\delta=T/s<1/2$ であり、$G_{j+1}/G_j=(j-\alpha)/(j-\alpha+\delta)$、$G_1=1$。ベータ積分に二項展開を使うと

$$
 G_j=\frac{1}{\mathrm B(1-\alpha,\delta)}
 \sum_{k\ge0}\frac{(1-\delta)_k}{k!}\frac{1}{j+k-\alpha}.
$$

$(x)_k$ は上昇階乗。$c=k-\alpha$ と置く。$T$ は偶数であり $r\ge T$。多項式除算と $r$ 階差分により

$$
 \sum_{j=1}^m(-1)^{j-1}\binom r{j-1}\frac{j^T}{j+c}
 =\frac{r!c^T}{\prod_{j=1}^m(j+c)}>0.
$$

ここで **$k=m$ の項を選ぶ**。ベータ積分を $1/2$ で分けて $\mathrm B(1-\alpha,\delta)\le4/\delta$、また $(1-\delta)_m/m!\ge(1-\delta)/m\ge1/(2m)$。従ってこの項の係数は $1/(4ms)$ 以上。$c\ge m/2$、$r!\ge(r/3)^r\ge(m/6)^r$ より

$$
 P\ge \frac1{4ms}\frac{(m/6)^r(m/2)^T}{(2m)^m}
 \ge\frac{N}{8m^2s\,24^r}.\tag{3}
$$

$k$ を深さとともに動かすことにより、$T$ が深さに近いときにも $m^T$ の損失を避けられる。

## 4　正の差の大きい側

$T>r$ とする。$\delta=T/s$ に上限を設けない。$K=\lceil\delta\rceil$、$D=K-1$、$\theta=\delta-D\in(0,1]$ とする。ガンマ関数の関係式とベータ積分から、正定数 $C$ を使って

$$
 G_j=C\frac{\mathrm B(j+D-\alpha,\theta)}
               {\prod_{i=0}^{D-1}(j+i-\alpha)} .
$$

従って $G_j$ は次の有理関数の $x=j$ における値の非負係数和になる。

$$
 \frac1{\prod_{i=1}^K(x+c_i)},\qquad
 (c_1,\ldots,c_K)=(-\alpha,1-\alpha,\ldots,D-1-\alpha,D+k-\alpha),
 \quad k\ge0.
$$

ここで列の最初の $D$ 個が $i-\alpha$（$0\le i<D$）で、$D=0$ なら最後の一個のみ。係数は $C(1-\theta)_k/k!$、$\theta=1$ なら $k=0$ のみである。各 $j$ で絶対収束するので有限和 (2) との交換が可能。

$r\le T-K$ かつ $T-K\ge T/2$ に注意する。実際 $K=1$ では $T>r$、$K\ge2$ では $T>s\ge12m$ かつ $K\le2T/s$ を使う。各 $k$ について $F(x)=x^T/\prod_i(x+c_i)$ と定める。$1\le x\le m$、$p_i=c_i/(x+c_i)$ とする。このとき $F^{(r)}(x)/r!$ は $x^{T-r}/\prod_i(x+c_i)$ に次の係数を掛けたものに等しい。

$$
 [z^r](1+z)^{T-K}\prod_{i=1}^K
 \left(1-p_i\frac z{1+z}\right)^{-1}.
$$

$p_i\ge0$ の因子だけなら幾何級数の各次数 $j\le r$ に $\binom{T-K-j}{r-j}\ge0$ が掛かる。負の $p_i$ は高々一つで、その絶対値は $\alpha/(1-\alpha)\le1/3$。他の因子から合計次数 $j$ を固定する。負の因子の次数を $h$ とすると、対応する二項係数 $\binom{T-K-j-h}{r-j-h}$ は $h$ とともに増えない。従って $h\ge1$ の絶対値和は $h=0$ の半分以下になる。特に $j=0$ を残して

$$
 F^{(r)}(x)\ge
 \tfrac12 r!\binom{T-K}r\frac{x^{T-r}}{\prod_i(m+c_i)}>0 .
$$

$F$ の $x=1$ における $r$ 階前進差分は、$x=1+\sum t_i$ におけるこの導関数を $[0,1]^r$ 上で積分した値である。各 $t_i$ を $[1-r/(2T),1]$ に限定する。そのとき $x\ge m(1-r/(2T))$ である。$\log(1-y)\ge-2y$（$0\le y\le1/2$）から $x^{T-r}\ge m^{T-r}3^{-r}$ が従い、$\binom{T-K}r\ge((T-K)/r)^r$ と $r!\ge(r/3)^r$ より

$$
 \Delta^r F(1)
 \ge \tfrac12 \left(\frac{r}{36m}\right)^r
       \frac{m^T}{\prod_i(m+c_i)}
 \ge \frac{m^T}{2\cdot72^r\prod_i(m+c_i)} .
$$

全 $k$ を足すと $(-1)^r P\ge m^T G_m/(2\cdot72^r)$ となる。$G_m=b_m/B_m$、$b_m\ge2^{-r}$ を使えば

$$
 (-1)^r P\ge \frac{N}{2\cdot144^r}. \tag{4}
$$

## 5　負の差

$q=-T\ge2$ とし $c=(q+2)/s\in(0,1)$ とする。前稿第5節と同じく、$G_j/(j-c)$ は正測度 $\mu$ の $(j-1)$ 次モーメントである。実際に隣接比は $(j-\alpha)/(j+1-c)$。従って密度は $t^{-\alpha}(1-t)^{-q/s}$ に比例し、質量は $\prod_{i=2}^{m-1}(1-c/i)\ge1/(m-1)$。

独立な一様 $[0,1]$ 変数 $U_i$ で $A_v(t)=\mathbb E(1-t\prod_{i=1}^vU_i)^r$ と書くと、二項展開で $P=\int (A_{q-1}-cA_q)\,d\mu$ となる。$0\le t\le1$ で $A_v$ は $v$ について非減少、$t$ について非増加であり、

$$
 A_1(1)=\frac1m,\qquad
 A_2(1)=\frac1m\int_0^1\frac{1-(1-u)^m}{u}\,du
       =\frac{\mathcal H_m}{m},
 \qquad \mathcal H_m=\sum_{i=1}^m\frac1i .
$$

$q=2$ なら $c=4/s\le1/(3m)$。$3\le q\le4\ell$、$\ell=\lceil\log_2(2m)\rceil$ なら $\ell\le2\mathcal H_m$ より $q+2\le10\mathcal H_m$。ここで $2+\log_2 m\le 2\mathcal H_m$ は $m=2,3$ で直接確かめ、それ以後は $\log_2(1+1/m)\le 2/(m+1)$ で従う。従ってどちらの場合も $A_{q-1}-cA_q\ge1/(6m)\ge1/s$。

$q>4\ell$ なら $c\le1/(2m)$ の場合は直ちに $A_{q-1}-cA_q\ge1/(2m)$。残りは $s<2m(q+2)$。$\ell\le m$ と $2^{4\ell}\ge(2m)^4>4m^2(4\ell+2)$ から $2^q>4m^2(q+2)$。ベルヌーイの不等式より $A_{q-1}\ge 1-r2^{1-q}>1-1/s$、また $1-c=e/s\ge2/s$。以上より

$$
 P\ge 1/(ms). \tag{5}
$$

## 6　誤差との比較

(3) と (5) の下界はともに $N/(8m^2s\,24^r)$ 以上である。これに対する (1) の誤差の比は

$$
 m^5 s\,72^m 2^{-d}\le
 13m^6(72/4096)^m<1.
$$

最後は $m=2$ で真、それ以降は隣接比が $(3/2)^6\cdot72/4096<1$ 以下である。(4) に対する誤差の比も

$$
 6m^3 3^m 144^r 2^{-d}
 \le \frac{m^3}{24}(432/4096)^m<1
$$

である。全ての場合で主項の符号が保たれる。これで定理を得た。

## 検算

[有理数による検算](test.py)では $d=12m$ の境界で127件の主項・誤差・下界・符号と、末尾を大きくした44件の符号を照合する。[出力](test.txt) を参照。以上の証明にはこの検算を用いない。

# 双対性と初期値が曲率の各差に与える制約

2026年12月31日。柴原勇太（corcondor）原案、AI 共同研究。未査読。

[一般作用素](README.md)の $a=3$ を使う。$P_\alpha$ の添字はこの稿では $\alpha=(b-5)/4$。
$$
 D=x\partial_x,\quad K=W^3/x^2,\quad P_\alpha=D+2(D+1)KD(D+\alpha),
 \qquad f(z)=2z(z+1)(z+\alpha).
$$
以下の $r$ はスペクトル変数。$A=f(r)$、$\phi(s)=(f(r-s)-A)/s=c+ds+es^2$、$\Theta=D+AU$ とし、
$$
 G=1+\phi(\Theta)U,\quad U=KG,\qquad
 E=\exp\left(A\sum_{i>0}U_i x^i/i\right),\qquad U_i=[x^i]U .
$$
ここで $E$ は指数級数である。$U,G$ は $\mathbb Z[\alpha,r]$ 係数で一意に決まる。奇素数 $p$ に対する差は
$$
 \delta_{j,s}(\alpha,r)=U_{jp^{s+1}}-U_{jp^s}\bmod p,\qquad s\ge0,\quad j\ge1.
$$
$s=0,\alpha=0$ が[第18稿の曲率](../../eighteenth/affine.md)の $\delta_j$。$\delta_1$ は $j=1,s=0$ を略記したもの。

## 1　全ての層での反射則と補正項

**定理1。** 任意の奇素数 $p$ と $\alpha,r\in\mathbb Z_p$ に対し、$A$ が単元、または $s\ge1$、または $j=1$ なら
$$
 \boxed{\delta_{j,s}(\alpha,r)=\delta_{j,s}(1-\alpha,-1-r).}
$$
従って先頭差は常に一致する。$A$ が非単元かつ $s=0$ では、一般に左辺と右辺の差は以下の $-j[x^j]I$ である。

**証明。** 反射後の量を $V=U^\vee$ と置く。$f^\vee(-1-z)=-f(z)$ から $A^\vee=-A,\ \phi^\vee(s)=\phi(-s)$。$\Theta_+=D+AU,\ \Theta_-=D-AV$ とし、
$$
 I=dUV+e\{V\Theta_+U-U\Theta_-V\}.
$$
両方の定義式を掛け合わせて $UV/K$ を消すと
$$
 U-V=V\phi(\Theta_+)U-U\phi(-\Theta_-)V
     =(D+A(U-V))I .
$$
最後の等式は積の微分である。従って
$$
 U-V=\frac{DI}{1-AI},\qquad E E^\vee=(1-AI)^{-1}. \tag{1}
$$
$A$ が単元なら第一式は $-A^{-1}D\log(1-AI)$。任意の $H\in1+x\mathbb Z_p[[x]]$ を次数順に $\prod_{n\ge1}(1-h_nx^n)$ と書ける。$D\log H$ の次数 $l$ の係数は $-\sum_{n\mid l}n h_n^{l/n}$ なので、法 $p$ で次数 $pl$ と $l$ の係数は等しい。$A$ が非単元なら $U-V\equiv DI$ で、次数 $pl$ の係数は零。従って $s=0$ での差は $-j[x^j]I$、$s\ge1$ では零。$I$ は次数2以上なので $j=1$ の補正は零になる。例として $\alpha=r=0$ では $[x^2]I=2$ だから $j=2,s=0$ の補正は $-4$ となり、省略できない。□

## 2　元の初期値に対する混合係数

作用素を動かしても初期値を $B=(W\partial_x)^3 W$ に固定する。$V=WW'$、
$$
 \beta=(W^2 V'-V^2/2)/x,\quad (D+1)\beta=B,\qquad
 T_m(\alpha)=[x^m]\beta GE\quad(r=m).
$$
この変形では $b$ に応じて初期値を取り替えない。特に $T_m(0)=L_{G_m}/(4^{m-1}(m-1)!(m+1))$。$Z=GE$ は
$$
 DZ=f(r-D)(KZ),\quad Z(0)=1
$$
を満たす。これは $DE=AUE$ を用いて展開すればよい。従って $[x^m]Z\,\cdot$ は $D+Kf(D)$ の左固有汎関数である。$P_\alpha(D+1)=(D+1)(D+Kf(D))$ だから元の正規化が得られる。

**定理2。** 全ての整数 $m\ge1$ で
$$
 (m-1)T_m(\alpha)=(2\alpha-3)[x^m]E U DB. \tag{2}
$$
また奇素数 $p$、$\alpha\in\mathbb Z_p$ に対して、右辺で $r=1$ とし $E$ は次数 $p-1$ まで使うと
$$
 \boxed{2(1+\alpha)\delta_1(\alpha,1)
       \equiv(2\alpha-3)[x^{p+1}]E U DB\pmod p .} \tag{3}
$$
特に $p\ge5$ で元の先頭差が零であることは $[x^{p+1}]E U DB=0\bmod p$ と同値である。

**証明。** $P_{3/2}B=B$ により
$$
 (D+Kf(D)-1)\beta=(2\alpha-3)K DB .
$$
これは $D+1$ を両辺に作用させると分かり、標数零でこの作用素は可逆である。左固有汎関数を適用すれば (2)。$m=p+1$ を代入すると右辺の $U DB$ は次数2以上なので $E$ の分母に $p$ は出ない。左辺では $\beta_1=1/2$、$G_0=1$ であり、残る項は $p[x^p]E/2$ のみ。指数展開で $p$ が分母に現れるのは $AU_p/p$ と $(AU_1)^p/p!$ であり、Wilson の定理から $p[x^p]E\equiv A(U_p-U_1)$。$m\equiv1\bmod p$ で $A\equiv4(1+\alpha)$ だから (3) を得る。□

## 3　全ての差と後続の括弧を結ぶ式

$\alpha=0$ とする。$1\le r\le p-2$ で [第18稿の変換](../../eighteenth/affine.md)を使う。
$$
 B_r=r-D-Kf(D),\quad R=D+AU-r,\quad
 H=1+\big((6r+2)U-2\Theta U\big)D+2UD^2 .
$$
$\widehat v=x^rH(x^{-r}v)$ と書くと $R\widehat v=-G B_r v$ である。$\beta_1^*=\beta$、$\beta_{n+1}^*=(D+K f(D)-n)\beta_n^*$ と置くと、$(D+1)\beta_n^*$ は $G_n$ の作用素表示そのもので、$\beta_n^*$ は次数 $n$ 以上。$C(v)=(1-R^{p-1})v$、
$$
 \Gamma=R^p-R=-A\sum_{j\ge1}\delta_{j,0}(0,r)x^{jp}
$$
とすれば
$$
 \boxed{ C(G\beta_{r+1}^*)=-\Gamma\,\widehat{\beta_r^*}. }\tag{4}
$$
実際 $R\widehat{\beta_r^*}=G\beta_{r+1}^*$ に $1-R^{p-1}$ を掛けるだけである。$p\nmid L_{G_r}$ なら $\widehat{\beta_r^*}$ の先頭は $T_r(0)x^r$。従って最初の非零差が $k$ 番なら左辺の位数は厳密に $kp+r$ となり、全差が零なら左辺も零である。

$r=1$ では $\beta_2^*=-3K DB$ なので $3C(U DB)=\Gamma\widehat\beta$。$r=2$ では同じ式 (4) に $\beta_3^*=-3(D+Kf(D)-2)KDB$ が入る。これで二つの行に同じ初期値を使える。$p\ge5$ に対して第14稿の十分条件の各行は $C(G\beta_{r+1}^*)$ の位数が $3p+r$ 未満であることと同値になる。

この条件を全ての指定素数で保証する一様な位数上界は得られていない。例えば $p=7,r=1$ では[第13稿](../../thirteenth/curvature.md)により全差が消える。従って (4) で検出される量の消滅を、$G_m$ 自体の算術評価の消滅と同一視できない。

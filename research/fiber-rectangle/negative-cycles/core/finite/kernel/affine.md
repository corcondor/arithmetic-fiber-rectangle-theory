# 作用素の一次依存性から、元の局所加法群をどこまで判定できるか

2026年12月31日。柴原勇太（corcondor）原案・研究課題、AI 共同研究。未査読、Lean 未形式化。
[研究索引](../../../README.md) ｜ [共鳴方程式](formal.md) ｜ [核の分類](README.md) ｜ [一括検算](run.py)

**元の全次数非消滅は未証明。** 今回の主な結果は、元の作用素を動かしたとき、どの次数の項まで消え得るかの上界である。加法群が現れる理由を、固有指数の変化と初期値 $B$ による対数項に分けて追跡した。

## 1　固定した方程式で必要なのはどの係数か

$G_m=\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5$ とする。$W=x+W^2W'-2xW(WW')',\ W=x+O(x^2)$ と $B=(W\partial_x)^3 W$ を固定する。$D=x\partial_x,\ Q=\partial_xW^3\partial_x$ として
$$
 P_\alpha=D+2Q(D+\alpha),\qquad
 S_m(\alpha)=\frac1{(m-1)!}[x^m]\prod_{j=1}^{m-1}(P_\alpha-j)B,\qquad
 s_m=\operatorname{ord}_{\alpha=0} S_m(\alpha).
$$
本稿中の $T_m=S_m/(m+1)$ は同じ零点と重複度を持つ。$S_m(0)=L_{G_m}/(4^{m-1}(m-1)!)$。$S_m(\alpha)$ は次数 $m-1$ の非零多項式であり、$m=1$ では恒等的に1である。

[前稿の局所計算](galois/README.md) により $\mathbb C((\sqrt x))$ 上で $(P_0-m)Y=B$ を定数列で斉次化した系の微分ガロア群は
$$
 \begin{cases}
 \mathbb G_m\times\mathbb G_a & s_m=0,\\
 \mathbb G_m & s_m\ge1.
 \end{cases}
$$
実際、$P_\alpha e_{n,\alpha}=ne_{n,\alpha},\ e_{n,\alpha}=x^n+O(x^{n+1})$ と規格化した基底で $B$ の第 $m$ 成分は $S_m(\alpha)$ である。従って $(P_\alpha-m)Y=B$ の形式解が $\alpha^N=0$ の係数環で存在することは $s_m\ge N$ と同値である。

## 2　全ての正整数に共通の構造

[局所群と大域群の計算](locadd/README.md) では $\alpha,z$ の全次数 $N$ 以上を捨て、$P_\alpha-m-z$ を考えた。$N\ge2$ なら全ての正整数 $m$ でこの系の局所加法群は現れる。生成元は
$$
 \mathcal N=\operatorname{diag}\left(z,-(z+\alpha)/2,-(z+\alpha)/2,0\right)
            + S_m(\alpha)E_{14},\qquad
 \mathcal N^N=z^{N-1}S_m(0)E_{14}.
$$
$N=1$ で残るのは $S_m(0)E_{14}$ だけである。従って元の予想は、任意の一つの $N\ge2$ で生成元の冪零指数が常に $N+1$ となることと同値である。例えば $N=2$ では $\mathcal N$ の出現だけでは足りず、$\mathcal N^2\ne0$ が必要となる。

$z=0$ に限ると、右上成分による作用の階数は $\max(0,N-s_m)$。[区間表示と調和関数](locadd/moments.md) から
$$
 s_m\le(2\log2-1)m+O(\sqrt{m\log(m+1)})
$$
を得た。[特殊化 $\alpha=-m$](locadd/path.md) では、例外の固有方程式 $P_{3/2}B=B$ により
$$
 S_m(-m)=\frac{2m+3}{5}[x^m]B\ne0 .
$$
$m=p^h d,\ p\nmid d,\ b=\lfloor\log_p d\rfloor<h$ なら $\nu_p(S_m(-m))\ge(h-b)s_m$。左辺が $h-b$ 未満なら元の局所加法群が現れる。

## 3　双対積でどこまで消滅を排除できるか

| 条件 | 証明したこと |
|---|---|
| $11\nmid m$ | $s_m\le2$。$s_m=2$ なら $h=\nu_{11}(m+1)\equiv6\bmod20$ かつ $(m+1)/11^h\equiv1\bmod11$ が必要。[証明](angles/README.md) |
| $11\le p\le97$ のどれかの素数で $p\nmid m(m+1)$ | $s_m\le1$。[退化する双対積を含む証明](tangent/README.md) |
| $m\equiv13,29\bmod49$ | $S'_m(0)\ne0$。近い根は添字に関する7進等距離写像で動く。[証明](moving/README.md) |
| 一般の $p$ で初期値が単元、第 $k$ 差が最初の非零差、$k\ge2,\ p>3k$、双対積の微分が単元 | $1\le r\le p-2,\ m=r+p(kq+b),\ 0\le b<k$ に対し $s_m\le b$。$b=0$ では元の局所加法群が現れる。[付値と全ての近い根](pairnew/README.md) |

具体的に $11\nmid m(m+1)$ で $s_m\ge1$ なら $m=17+22q$ に限られ、$q\equiv3\bmod11$ が必要。全ての $q\ge0$ に対して
$$
 11^q q!\,5^{-q} T_{17+22q}(11Z)\equiv7+5q+5Z\pmod{11}.
$$
従って $\alpha$ 方向の微分が残り、元の値が零となる整数 $q$ は高々一つである。$q$ が11進整数として一意に存在することから通常の整数でないことは従わない。

## 4　超越的な解の実例が意味すること

[元のパラメータ族での構成](parama/README.md) により、任意の $n\ge1$ について $0\ne\alpha\in7^n\mathbb Z_7$ で、ある正整数 $m$ に対し $S_m(\alpha)=0$ となり、形式解が全て $\mathbb C(x,W,WW')$ 上超越的になる代数的パラメータが無限に存在する。ここでは $P_\alpha$ の一次依存性、$W,B$、随伴双対性を保っている。$\alpha=0$ の場合と同じ7曲率を持つ。元の評価に反例があるとは言えないが、パラメータがどれほど近くても、これらの性質を共有する点では局所加法群が消える実例がある。

さらに [双対積の第4節](pairnew/README.md) と [代数解の排除補題](parama/README.md) を合わせると、$m=6+22\cdot11^{2d},\ d\ge0$ では元の値は非零である一方、$\nu_{11}(\alpha)>0$ で共鳴する点は $\mathbb Q_{11}$ 上次数 $2\cdot11^{2d}$ の一つの既約因子をなす。どの根も有理数ではないため $4\alpha\notin\mathbb Z$ であり、これらの点では全ての形式解が超越的である。このように同じ $m$ の内部でも、評価点を指定することが本質的である。

**残る課題。** $s_m\le1$ の範囲ですら、$\alpha=0$ が単純根である可能性を一様に除く必要がある。$7\mid m$ と $49\mid m+1$ の系列、二つの7進整数根についても全ての候補を排除したわけではない。近い点の根の多重度と、元の点での値の非消滅とは別に検証を要する。

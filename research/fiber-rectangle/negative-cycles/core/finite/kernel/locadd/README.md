# パラメータと固有値を同時に動かした全ての次数の局所群

2026年12月31日。柴原勇太（corcondor）原案・研究課題、AI 共同研究。未査読、Lean 未形式化。

[前稿の微分ガロア群](../galois/README.md)の記号を用いる。
$$
 D=x\partial_x,\quad Q=\partial_xW^3\partial_x,\quad
 P_a=D+2Q(D+a),\quad B=(W\partial_x)^3W,\quad V=WW'.
$$
右辺 $B$ と $W=x+W^2W'-2xW(WW')'$ は固定する。$P_a$ は元の一次依存性のままである。$m$ を正整数とし、
$$
 R_N=\mathbb C[a,z]/(a,z)^N,\qquad (P_a-m-z)Y=B c,\qquad \partial_x c=0 \tag{1}
$$
を考える。$z$ は固有値のずれである。$N\ge1$。微小量を冪級数で動かし全次数 $N$ 以上を捨てる操作をここではジェットと呼ぶ。(1) は各係数を取れば通常の $4\binom{N+1}2$ 次元線形系である。微分ガロア群はこの線形系に対するものとする。

$e_{n,a}=x^n+O(x^{n+1})$ を固有値 $n$ の固有関数とし、
$$
 B=\sum_{n\ge1}S_n(a)e_{n,a},\qquad
 S_m(0)=\frac{L_{G_m}}{4^{m-1}(m-1)!},\qquad s=\operatorname{ord}_{a=0}S_m(a).
$$
$S_m(a)$ は有理係数多項式である。[作用素の表示](../dual/README.md)から $S_m(a)=[x^m]\prod_{i=1}^{m-1}(P_a-i)B/(m-1)!$。$2aQ$ のみを選ぶと $Qx^i=i(i+2)x^{i+1}+O(x^{i+2})$ なので最高次項は $2^{m-1}(m+1)!a^{m-1}/2$ である。$m\ge2$ では $P_{3/2}B=B$ より $S_m(3/2)=0$ だから $s\le m-2$。

## 1　定理

**元の形式枝。** $x=t^2$、$E=\mathbb C((t))$ とする。$N\ge2$ では全ての $m$ で局所群は $\mathbb G_m\times\mathbb G_a$ である。適切な $R_N$ 基底で、乗法群は $\operatorname{diag}(1,\lambda,\lambda^{-1},1)$、加法群は $\exp(b\mathcal N)$、$b\in\mathbb C$ と作用し、
$$
 \mathcal N=
 \begin{pmatrix}
 z&0&0&S_m(a)\\
 0&-(z+a)/2&0&0\\
 0&0&-(z+a)/2&0\\
 0&0&0&0
 \end{pmatrix}.
$$
特に $1\le j\le N$ で
$$
 \operatorname{rank}_{\mathbb C}\mathcal N^j
 =3\binom{N-j+1}{2}+\max(0,N-j+1-s).
$$
ゆえに
$$
 \boxed{\mathcal N^N=z^{N-1}S_m(0)E_{14},\qquad
 \mathcal N^N\ne0\iff L_{G_m}\ne0.} \tag{2}
$$
ここで $E_{ij}$ は行列単位である。冪零指数は元の値が非零なら $N+1$、零なら $N$。$N=1$ では同じ行列で $\mathcal N\ne0$ のときだけ加法群が現れる。

**大域群。** $F=\mathbb C(t,W,V)$ とすると全ての $N$ と $m$ で
$$
 \boxed{\operatorname{Gal}_F(1)
  =R_N^3\rtimes\{g\in\mathrm{GL}_3(R_N)\mid
            \det g=\exp(b a)\text{ for some }b\in\mathbb C\}.} \tag{3}
$$
指数は有限和である。いずれの $N$ でも大域群の大きさだけでは (2) の成否を識別できない。

**元の一次パラメータだけを動かす場合。** $z=0$ とすれば、$N\ge2$ ではやはり加法群が必ずあり、その生成元の階数は
$$
 2(N-1)+\max(0,N-s).
$$
初期値 $B$ を含む右上成分の階数は $\max(0,N-s)$。特に $N\ge m,\ N\ge2$ ならここも必ず非零である。元の予想にはこの成分が最大階数 $N$ であることが必要である。$z=\mu a$、$\mu\ne0$ の任意の直線でも (2) は $z=\mu a$ として成立する。大域群はそれぞれ (3) の環を $\mathbb C[a]/a^N$ に替えたものになる。

## 2　元の枝の局所解を同時に構成する

$v=W,\ r=(V-1)/t,\ \partial=2tW\partial_x$ とすると
$$
 \partial r=1,\qquad\partial t=v,\qquad\partial v=2t+2rt^2.
$$
元の形式枝では $v=t^2+O(t^4),\ V=t^2+O(t^4)$。直接計算で
$$
 4t(P_a-m-z)=
 \partial^3+(1+2a)\frac vt\partial^2+
 \left(2-(1+2a)\frac{v^2}{t^2}+8aV\right)\partial-4(m+z)t .\tag{4}
$$
$L=\log x$ と書き $\partial L=2v/t$。$P_a$ の非対角部分は次数を上げるから、一般の $\eta$ に対し
$$
 h_{\eta,a}=x^\eta\left(1+\sum_{j\ge1}c_j(\eta,a)x^j\right)
$$
を $(P_a-\eta)h_{\eta,a}=0$ で一意に定められる。各段では $j$ で割るだけで $c_j$ は $\eta,a$ の多項式となる。$\eta=m+z$ では $x^\eta=x^m\exp(zL)$ とする。

(4) の他の二解は $\gamma^2=-2$ として
$$
 \exp(\pm\gamma r)t^{-m-1/2}\exp(-(a+z)L/2)(1+O(t))
$$
である。実際、$\exp(\gamma r)t^\rho$ を入れると定数項は $\gamma^3+2\gamma$、一次項は $(3\gamma^2+2)\rho+(1+2a)\gamma^2-4(m+z)$。従って $\rho=-m-z-1/2-a$ で、高次の係数の倍率は $-4j$、$j\ge1$ となる。根が異なるので三解は法 $(a,z)$ で独立であり $R_N$ 基底になる。

特解を次の形に取れる。
$$
 Y_*=S_m(a)\frac{h_{m+z,a}-h_{m,a}}{z}
       +\sum_{n\ne m}\frac{S_n(a)}{n-m-z}h_{n,a}. \tag{5}
$$
最初の差商は形式冪級数環で取ってから $R_N$ に落とす。実際に $(P_a-m-z)$ を作用させると第一項が $S_m(a)h_{m,a}$ を返す。

$U=\exp(\gamma r)t^{-m-1/2}$ とすると、負の符号の因子は $t^{-2m-1}/U$ である。[前稿第5節](../galois/README.md)の議論により $U,L$ は $E$ 上代数的に独立で、$E(U,L)$ の定数体は $\mathbb C$。$N\ge2$ では解の係数だけから $U$ が得られ、$h_{m+z,a}$ の $z$ 係数から $L$ も得られる。$z=0$ に制限した場合にも非正則な二解の $a$ 係数から $L$ を得られる。よって局所 Picard–Vessiot 体は $E(U,L)$ である。

$U\mapsto\lambda U,\ L\mapsto L+b$ の作用は、正則な同次解に $\exp(bz)$ を掛け、(5) に
$$
 S_m(a)\frac{\exp(bz)-1}{z}h_{m+z,a}
$$
を加える。これで表示した行列を得る。$\mathcal N^j$ の第二、第三成分はそれぞれ $(z+a)^j R_N$、第一成分は $z^jR_N+z^{j-1}S_m(a)R_N$ を像に持つ。$z^jR_N$ で割った後に残る単項式が $z^{j-1}a^i$、$s\le i\le N-j$ なので階数の式が従う。これで (2) も示された。

## 3　別の形式枝の変換

(3) の証明のために $r=u,\ t(0)=0,\ v(0)=1$ の枝を用いる。$\partial=d/du$ とし、[前稿第3節](../galois/README.md)により $F$ は $\mathbb C((u))$ に入る。$t=u+O(u^3),v=1+O(u^2)$ である。$\delta=u\partial$ とすると、(4) に $u^3$ を掛けたものは
$$
 \delta(\delta-2)(\delta+2a)+
 u^2\mathbb C[[u,a,z]]\delta^2+
 u^2\mathbb C[[u,a,z]]\delta+
 u^4\mathbb C[[u,a,z]]
$$
の形である。

$u^w(1+\sum_{j\ge1}d_j(w)u^j)$ を代入し、$u^{w+j}$、$j\ge1$ の係数を消す。$w,a,z$ を零の近くの形式変数とすると、倍率 $(w+j)(w+j-2)(w+j+2a)$ が単元でないのは $j=2$ だけ。このとき分子は $w$ で割れるので全ての $d_j$ が正則となる。$w=0,-2a$ の二解を $f_0,f_{-2a}$ と書く。指数2の解 $f_2$ も共鳴なしで定まる。基底を
$$
 f_0,\quad f_2,\quad (f_{-2a}-f_0)/(-2a)
$$
と取る。最後の差商は還元前に取り、法 $(a,z)$ では $f_0\log u$ に正則級数を加えた形なので基底である。

$\log u\mapsto\log u+b$ によって得られる同次部分の行列は
$$
 g_b=I+(e^{-2ab}-1)E_{33}+\frac{e^{-2ab}-1}{-2a} E_{13} .\tag{6}
$$
ここでも差商は還元前のものである。三つの解とその微分の係数で生成される体の定数体は $\mathbb C$ で、(6) はその体を保つ。従って $F$ 上の同次群にこの行列が入る。この枝の基底と第2節の基底は定数係数の可逆な $R_N$ 行列で異なってよい。

## 4　大域群の一次成分

$\mathfrak m=(a,z)$ とし、同次の大域群を $G$ とする。三列の基本行列を $R_N$ 係数で書くと、$\mathbb C$ 上の全ての基本列はさらにそれらを各基底単項式倍して得られる。自己同型はこの積と可換なので $G\subseteq\mathrm{GL}_3(R_N)$。Wronskian は (4) により定数単元倍を除き $t^{-1}\exp(-aL)$。これが (3) の行列式制約を与える。

[前稿定理1](../galois/README.md)と Picard–Vessiot 体の制限全射により法 $\mathfrak m$ で $G$ は $\mathrm{SL}_3(\mathbb C)$ 全体に写る。$N\ge2$ で $K_1=G\cap(1+\mathfrak m M_3(R_N))$ の一次成分を
$$
 \mathcal V\subseteq(\mathfrak m/\mathfrak m^2)\otimes M_3(\mathbb C)
$$
とする。代数群の準同型の像は閉であり、加法群の閉部分群は標数零で線形部分空間だから、$\mathcal V$ は共役で安定な線形空間である。

第2節での加法変換の同次部分から、$\mathcal V$ は
$$
 A=\operatorname{diag}(z,-(z+a)/2,-(z+a)/2)
$$
を含む。一方、(6) の基底で $D_0=\operatorname{diag}(2,1/2,1)$ の任意の持ち上げ $d\in G$ を選ぶと $d g_1 d^{-1}g_2^{-1}\in K_1$。この行列の一次成分はトレースが $2a$、第2対角成分が零である。実際、行列式は $\exp(2a)$ であり、$d=(I+H)D_0$ と一次まで書いたとき、$H$ による補正は $H-(I+2E_{13})H(I-2E_{13})$ なので第2対角成分に寄与しない。さらに $H$ の $z$ 成分から非対角項が出る可能性があるため、対角行列群による共役で対角成分だけを残し、第1・第3成分を入れ替えて平均する。すると $\operatorname{diag}(a,0,a)$ が得られる。

この非スカラー対角行列の共役差から $a\mathfrak{sl}_3$ 全体が得られる。実際、非零のトレース零成分の共役差が張る空間は $\mathfrak{sl}_3$ の非零イデアルである。同様に $A$ の共役差から $(3z+a)\mathfrak{sl}_3$ も得られ、結局
$$
 \mathcal V=aM_3(\mathbb C)+z\mathfrak{sl}_3(\mathbb C).
$$
二つの基底が異なる場合にも、これらの空間は共役不変なので結論は共通の基底で成り立つ。

## 5　高次成分と平行移動

$K_i=G\cap(1+\mathfrak m^i M_3(R_N))$ とする。$2\le i<N$ では行列式から次数 $i$ の成分がトレース零となる。逆に $K_1$ と $K_{i-1}$ の交換子の次数 $i$ 成分は先頭成分同士の Lie 括弧である。$[\mathfrak{sl}_3,\mathfrak{sl}_3]=\mathfrak{sl}_3$ より帰納的に全ての次数 $i$ の単項式倍の $\mathfrak{sl}_3$ が得られる。従って法 $\mathfrak m$ から順に次数を合わせれば、(3) の行列式制約を満たす全ての行列が得られる。

最後に非斉次を含む群は平行移動と $G$ の半直積の部分群で $G$ に全射する。平行移動だけからなる核を $A_0\subset R_N^3$ とする。これは $G$ で安定な線形空間である。法 $\mathfrak m$ の非斉次群は前稿定理1から全アフィン特殊線形群。従って非零の平行移動に還元される元がある。一方、$G$ の非自明な三乗根のスカラー行列は中心にある。その持ち上げとの交換子は $A_0$ に入り、法 $\mathfrak m$ で依然として非零の平行移動である。よって $A_0$ は単元の座標を持つベクトルを含む。$I+uE_{ij}$、$u\in R_N,\ i\ne j$ を作用させて元を引き去れば各座標の任意の倍数を生成できる。これで $A_0=R_N^3$、従って (3) が示された。直線への制限は $R_N\to\mathbb C[a]/a^N$ による像を取ればよい。定数項と各次数で上の生成元が全て残るため、その像も同じ行列式制約の群全体である。□

[記号検算](check.py) ｜ [結果](check.txt)

**未解決点。** ジェットを取ると加法群の存在自体は全次数で従う。ただしその理由には指数因子の変化が含まれる。元の一語への射影でこの作用が消えないことは (2) の最高冪の非消滅を要求する。上記ではその全てを証明できていない。

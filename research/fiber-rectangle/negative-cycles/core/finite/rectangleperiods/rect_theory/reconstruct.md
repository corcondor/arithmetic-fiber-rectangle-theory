# 三点の反復括弧から四点の複比と任意の深さを復元する

柴原勇太（corcondor）の研究主導と、異分野を長方形から結ぶ着眼に基づく。以下は ChatGPT が導出した未査読の証明案で、優先権を主張しない。

[三点の母関数](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/92c2eeb4840a36ac5f025b3c21ddd1214cea4b7c/research/fiber-rectangle/negative-cycles/core/finite/background/tower.md) の式 (3) は各三点に付随する楕円曲線を用いた。[第 IX 稿](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/92c2eeb4840a36ac5f025b3c21ddd1214cea4b7c/research/fiber-rectangle/negative-cycles/core/finite/ninth/README.md) には $L_1L_3/L_2^2=4/3$ と等間隔四点の複比の比較がある。ここでは任意の異なる点について、三点の局所的な括弧を観測すると、どの四点の複比が復元できるかを調べる。これは [第 I 部](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/92c2eeb4840a36ac5f025b3c21ddd1214cea4b7c/research/fiber-rectangle/README.md) の乗法的な長方形と [第 XVII 部](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/92c2eeb4840a36ac5f025b3c21ddd1214cea4b7c/research/fiber-rectangle/v17/README.md) の有限観測の復元を用いる例となる。

## 1　四つの三点値の交代和

$x_0<x_1<x_2<x_3$ とする。整数 $q\ge2$ について三点の局所値を

$$
 \phi_q(i,j,k)=\sum_{\mathrm{cyc}(i,j,k)}
 (x_k-x_j)^{2q+1}(x_j+x_k-2x_i)
$$

と置く。各項は $Q_{ij}=(x_j-x_i)^2$ に対する $(Q_{ki}-Q_{ij})Q_{jk}^q$ なので、これは巡回削除 $\Phi_2^{[q]}$ である。特に $u=x_j-x_i,\ v=x_k-x_j$ なら $\phi_2=uv(u+v)(u-v)(2u+v)(u+2v)$。

**命題 1。** 四点の交代和は

$$
 \delta\phi_q=\phi_q(1,2,3)-\phi_q(0,2,3)
 +\phi_q(0,1,3)-\phi_q(0,1,2)<0 .
$$

特に

$$
 \boxed{\delta\phi_2=-20\prod_{i<j}(x_j-x_i).}
$$

**証明。** $q=2$ では交代斉次六次式なので、四点の Vandermonde 積の定数倍となる。$(0,1,2,3)$ の値は $-240$、積は $12$ なので係数は $-20$。この恒等式は順序を変えた場合にも成り立つ。

一般の $q$ で三つの間隔を $a,b,c$ とし、
$x=(a+2b+c)/2,\ y=(a+c)/2,\ z=(a-c)/2$ とする。向かい合う辺どうしを組にすると

$$
 -\tfrac12\delta\phi_q=f(x,y)-f(x,z)+f(y,z),\quad
 f(s,t)=(s^2-t^2)\big((s+t)^{2q}+(s-t)^{2q}\big).
$$

実際に三つの組の長さは $(a+b+c,b),(a+b,b+c),(a,c)$ で、長さ $(d,e)$ の組が符号を除いて $de^{2q+1}+ed^{2q+1}$ を与える。$X=x^2,\ Y=y^2,\ Z=z^2$ とすれば $X>Y>Z\ge0$。二項展開で右辺は

$$
 2\sum_{1\le j<(q+1)/2}
 \left(\binom{2q}{2j}-\binom{2q}{2j-2}\right)
 \det\begin{pmatrix}
 X^{q+1-j}&X^j&1\\
 Y^{q+1-j}&Y^j&1\\
 Z^{q+1-j}&Z^j&1
 \end{pmatrix}.
$$

係数はすべて正で、行列式は $t\mapsto t^{(q+1-j)/j}$ の狭義凸性から正である。よって結論を得る。

## 2　乗法的長方形は四点の複比を復元する

六つの異なる添字 $i,j,k,l,e,f$ を取り、$\Delta_{ijef}=-\delta\phi_2(i,j,e,f)/20$ とする。添字の順序を保つ。共通点 $e,f$ に対する三点値から

$$
 \boxed{\lambda=\frac{\Delta_{ijef}\Delta_{lkef}}{\Delta_{ikef}\Delta_{ljef}}
 =\frac{(x_j-x_i)(x_l-x_k)}{(x_k-x_i)(x_l-x_j)}}
$$

が得られる。実際、$g_s=(x_e-x_s)(x_f-x_s)$ として
$\Delta_{ijef}=(x_f-x_e)g_i g_j(x_j-x_i)$ なので、行と列に係る全因子が長方形で打ち消し合う。これは行 $i,l$ と列 $j,k$ の $K_{2,2}$ の四辺の交差比である。

この四点を分岐点とする二重被覆の不変量は
$j=256(1-\lambda+\lambda^2)^3/(\lambda^2(1-\lambda)^2)$。等間隔四点なら $\lambda=1/4$ で、$1/(1-\lambda)=4/3$、$j=35152/9$。三点と無限遠を分岐点に取る曲線の $j=1728$ と四つの有限分岐点の曲線は区別する。

## 3　六点の観測だけで二乗距離を復元できる

任意の六点集合 $E$ で $D_{ij}$ を、$E\setminus\{i,j\}$ の四点を昇順に取った $\Delta$ とする。$R_i=\prod_{j\in E\setminus\{i\}}D_{ij}$、$R=\prod_{i<j}D_{ij}$ とすると

$$
 \boxed{Q_{ij}^3=\frac{D_{ij}^6R}{(R_iR_j)^2}.}
$$

実際、各距離は $R$ に六回現れ、$R_i$ には $i$ を避ける辺だけ三回現れる。$D_{ij}$ の寄与と合わせると辺 $ij$ の指数だけが六になる。実数では正の立方根が一意に定まる。

[元の座標](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/92c2eeb4840a36ac5f025b3c21ddd1214cea4b7c/research/fiber-rectangle/negative-cycles/core/finite/background/tower.md) $A_s(t)+tA_s(t)(r+1-A_s(t))=s$ にも同じ多項式恒等式を使える。定数項が異なるため全ての分母は $\mathbb Q[[t]]$ の単元で、$Q_{ij}$ の定数項 $(j-i)^2$ を指定すれば立方根は一意である。従って $r\ge5$ の任意の深さで、三点の $\phi_2$ を全て $t^r$ を法として与えれば、各辺を含む任意の六点から全二乗距離を同じ精度で復元し、元の巡回削除によって全ての $L_r(q)$ を計算できる。任意の二つの奇数重みでも各差の偶数冪は二乗距離の冪であり、同じデータから全ての挿入項を計算できる。これは係数抽出前の局所データの復元である。単一の整数 $L_2$ だけではこの議論は使えない。

また四面体の交代和の符号が一定でも、巡回削除の係数 $(Q_{i-1,i}-Q_{i,i+1})$ は交代符号列と異なる。復元は全深さで成立するが、指定係数の和の非消滅は依然として証明を要する。

[標準 Python での照合](reconstruct.py) ｜ [検算出力](reconstruct.txt)


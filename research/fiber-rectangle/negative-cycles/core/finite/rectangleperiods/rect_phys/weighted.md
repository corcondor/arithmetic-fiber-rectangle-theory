# 反復括弧の重みを動かした混合モーメントと16行の核の分離

研究主導・情報理論による着眼は柴原勇太（corcondor）。電荷をハミング距離で捉え、同じ行数で高次相関を読み分けるという方針を一般の奇数対に適用した。以下の証明案、検算コードと原稿は ChatGPT が作成した。未査読、未形式化。

## 1. 同じ行数で何を測るか

異なる奇数 $a,b\ge3$、深さ $m\ge2$ に対し

$$
 H=G_m^{(a,b)}=\operatorname{ad}_{\sigma_a}^{m-1}\sigma_b,\quad
 d=a-1,\quad e=b-1,\quad D_m=(m-1)d+e,\quad
 w=D_m+m,\quad h=w+m,\quad k=m+1 .
$$

$X_i$ は標準模型の中心化した内部位置。$\Pi_H$ は $\varepsilon=1/N$ の $m$ 次の項を取り、指定したモチーフ版の重み $w$、深さ $m$ の成分を $H$ で検査する。表示と正則化は [第3稿](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/92c2eeb4840a36ac5f025b3c21ddd1214cea4b7c/research/fiber-rectangle/negative-cycles/core/finite/third/third.pdf) と [訂正後の混合モーメント稿](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/92c2eeb4840a36ac5f025b3c21ddd1214cea4b7c/research/fiber-rectangle/negative-cycles/core/finite/momenttransfer/Positive_moments.tex) の規約に従う。

$$
 Q_H(\mathbf c)=\frac1{h!}\Pi_H\mathbb E
 \left(\sum_{i=1}^{k}c_iX_i\right)^h,\qquad
 Q_H(t)=Q_H(t,1,\ldots,1).
$$

等重みでは [第4稿](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/92c2eeb4840a36ac5f025b3c21ddd1214cea4b7c/research/fiber-rectangle/negative-cycles/core/finite/fourth/fourth.tex) の格子評価 $L_H$ を読む。不等重みでは同じ内部位置から別の統計量を作る。物理的な列の交換そのものや、分裂係数単独の測定でこれらを分離できるとは仮定しない。

**定理1。** $C_m=\prod_{j=0}^{m-2}(e-d+j(d+2))$ と置くと

$$
 \begin{aligned}
 Q_H(1)&=(-1)^{m+1}2(h-2)m!\,L_H,\\
 [t^{D_m}]Q_H(t)&=(-1)^{m+1}2^m(h-2)m!\,C_m,\\
 \Pi_H\mathbb E\left(X_1^{D_m}\prod_{i=2}^{m+1}X_i^2\right)
 &=(-1)^{m+1}2^{2m}(h-2)m!\,D_m!\,C_m\ne0 .
 \end{aligned}
$$

$Q_H(t)$ の次数はちょうど $D_m$。積の最初の因子は $e-d\ne0$、以降は $e+2$ 以上である。$(a,b)=(3,5)$ の場合は $C_m=(2m-2)!/(m-1)!$ で既稿の式 (11) に一致する。

**行分割。** $h$ 行を $D_m,2,\ldots,2$ の $k$ 組に分ける。平衡スピン $s$ と符号列 $u$ に対し、各組で電荷 $q_i=r_i-2d_H(s|_{I_i},u|_{I_i})$ を使う。$u$ の全成分の積で重みを付けて一行ずつ和を取れば

$$
 \frac{(-1)^{h/2}}{2^h}\sum_{u\in\{\pm1\}^h}
 \left(\prod_j u_j\right)\mathbb E e^{z\sum_i q_i X_i}
 =\mathbb E\left(\sinh^{D_m}(zX_1)\prod_{i=2}^{m+1}\sinh^2(zX_i)\right).
$$

右辺の $z^h$ 係数が定理の混合モーメントである。このハミング距離の読み分けは全ての反復括弧を個別に検出する。異なる括弧の任意の線形結合の非消滅まで主張しない。

## 2. 二つの端点と記号

$\partial H=[H,T]$、$\sigma_a=\partial^d U$、$\mathcal D_H T=0,\ \mathcal D_HU=[H,U]$ とし、$\{F,H\}=\mathcal D_FH-\mathcal D_HF+[H,F]$ とする。積 $\partial^{j_1}U\cdots\partial^{j_m}U$ を間隔単項式 $x_1^{j_1}\cdots x_m^{j_m}$ と読む。長さ $m$ の $H$ に対して

$$
 K_H=\frac{H(x_1,\ldots,x_m)-H(x_2,\ldots,x_{m+1})}{\sum x_i}
$$

は通常のリー元である。実際 $K_{\sigma_a}=\sum_{j=0}^{d/2-1}(-1)^j[\partial^{d-1-j}U,\partial^jU]$ で、$\partial K_H=[H,U]$ と Jacobi 恒等式から $K_{\{F,H\}}=\mathcal D_F K_H-\mathcal D_H K_F$ を得る。

混合モーメント稿の式 (5) の収縮和は重みや括弧に依存しない。順序ごとに $C=\sum c_i,\ x=\varepsilon z$、$Y_i+xY_i(C-Y_i)=\sum_{j\le i}c_j$、$\delta_i=Y_i-Y_{i-1}$ と置く。深さ $m$ に達する二つの端点の厳密な鎖は、間隔次数 $D_m$ が偶数で通常のリー語の反転符号が $(-1)^{m-1}$ だから、既稿と同じく $(-1)^m z^{D_m-1}K_H(\delta)$ にまとまる。共通の収縮因子の先頭は $z^k\prod_i c_i$ である。

既稿の式 (7) と同様に $y-y^2=t,\ y(0)=0,\ v=y'$ とし、$T$ は $y/\lambda$ 倍、$p^c$ は $t\mapsto t+\lambda c$、$U=\sum u_i v^{s_i}p^{c_i}$ とする。$\lambda=x/(1+Cx)^2$ なので $Y_i=y(\lambda\sum_{j\le i}c_j)/(\lambda(1+Cx))$。通常の交換子一個につき $2\lambda$ を除いた先頭の規則は

$$
 \partial(v^s p^j)\leadsto jv^{s+1}p^j,\qquad
 [v^s p^j,v^r p^u]\leadsto(jr-us)v^{s+r+2}p^{j+u}.
$$

全ラベルの積の係数を取り、$t=0$ でシフトを 1 に置く。この記号を $H,K_H$ に対し $\mathcal F_m,\mathcal K_m$ とする。指定がなければ $s_i=0$。$K_H$ は長さ $m+1$ だから順列和の $x^m$ 未満は消え、先頭は $2^m\mathcal K_m$。従って $z$ の次数は $D_m-1+k+m=h$ となり、

$$
 Q_H(\mathbf c)=(-1)^m2^m\prod_i c_i\,\mathcal K_m,\qquad
 C\mathcal K_m=-(h-2)\sum_i c_i\mathcal F_m(\mathbf c_{\widehat i}).
 \tag{1}
$$

第二式は $\partial K_H=[H,U]$ と $H$ の $v$ 指数 $D_m+2(m-1)=h-2$ による。等重みでは $m!$ 通りの順序が同じ格子を与え、$\mathcal F_m(\mathbf1)=m!L_H/2^{m-1}$。これで定理の第一式が従う。

## 3. 一つのラベルに関する最高次

[訂正記録](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/92c2eeb4840a36ac5f025b3c21ddd1214cea4b7c/research/fiber-rectangle/negative-cycles/core/finite/momenttransfer/README.md) に従い、間隔多項式が各変数で割れるとは仮定しない。上の記号に移した後で一つのラベル $(j,s)$ に関する総次数を $D_m$ 以下に抑える。$m=1$ は $j^e$。$A=\sigma_a$ として

$$
 H_{m+1}=\mathcal D_AH_m-\partial^d[H_m,U]+[H_m,A].
$$

固定ラベル $(u,r)$ と、残りの固定ラベルの周波数和 $p$、指数和 $q$ を取る。$R(j,s)$ は残りの固定ラベルと $(j,s)$ で評価した $\mathcal F_m$、$M=D_m+2(m-1)$ とする。総次数 $D_m+d+1$ に届き得る二項は

$$
 \begin{aligned}
 &j^d\{jr-u(s+d)\} R(j+u,s+r+d+2),\\
 &-(j+p+u)^d\{(j+p)r-u(s+q+M)\} R(j,s).
 \end{aligned}
$$

最高次斉次部は平行移動で変わらず、両者はこの次数で相殺する。残りは、固定入力の変更、$R$ に高々一次式を掛ける項、または可変ラベルが外側のみで次数 $d+1$ 以下の項だから上界を満たす。

次に固定ラベルの指数を全て零とする。周波数を $u_1,\ldots,u_{m-1}$ と書くと

$$
 [j^{D_m}]\mathcal F_m(j,s;\ldots)=(m-1)!\,C_m(s)\prod_\ell u_\ell .
$$

実際 $C_1(s)=1$ であり、上の二項で $r=q=0$ とし固定ラベルの選択 $m$ 通りを足すと

$$
 C_{m+1}(s)=(s+M)C_m(s)-(s+d)C_m(s+d+2).
$$

他の項の次数は高々 $\max(D_m+1,d+1)<D_m+d$。よって $C_m(s)$ は $s$ に依らず、各段で $M-d=e-d+(m-1)(d+2)$ 倍される。(1) の和で大きいラベルを除く項は一次、残る $m$ 項は上の最高次を持つ。分母 $C$ と $\prod_i c_i$ を戻すと

$$
 [j^{D_m}]Q_H(j,u_1,\ldots,u_m)
 =(-1)^{m+1}2^m(h-2)m!C_m\prod_i u_i^2.
$$

多項係数を戻して定理1を得る。

## 4. 16行では有理重み一つの追加で十分

$F=G_3^{(3,7)}$、$G=G_3^{(5,3)}$ はともに $w=13,h=16$。$L_F=60288,L_G=29568$ なので $K=77F-157G$ は等重みで消える。

| 検査 | $F$ | $G$ | $K$ |
|---|---:|---:|---:|
| $Q(1)$ | 10,128,384 | 4,967,424 | 0 |
| $Q(2)$ | 208,373,760 | 99,154,944 | 477,453,312 |
| $[t^{10}]Q(t)$ | 21,504 | −5,376 | 2,499,840 |
| $\Pi\,\mathbb E X_1^{10}X_2^2X_3^2X_4^2$ | 624,269,721,600 | −156,067,430,400 | 72,571,355,136,000 |

**定理2。** 任意の有理数 $t\notin\{0,1\}$ に対し、$\operatorname{span}_{\mathbb Q}(F,G)$ 上で $H\mapsto(Q_H(1),Q_H(t))$ は単射である。

(1) の二端点の格子を $t=1,\ldots,11$ で有理数演算すると

$$
 \begin{aligned}
 Q_K(t)&=5376t^2(t-1)^2 R(t),\\
 R(t)&=465t^6+3279t^5+7720t^4+2377t^3\\
 &\qquad-25519t^2-59227t-34491.
 \end{aligned}
$$

次数上界が10なので11点の一致で恒等式となる。$R(0),\ldots,R(10)$ の法11での剰余は順に $5,6,5,1,3,6,4,7,7,3,8$。最高次係数も11で割れず、既約分数の分母が11の倍数のときも分母を払うと零にならない。ゆえに $R$ に有理根はない。$Q_K(2)\ne0$ なので $K$ は零元でなく、等重みの核はこの二次元空間でちょうど $\mathbb Q K$ である。主張が従う。

さらに $Q_K''(1)=-1\,133\,217\,792$ で、等重みではちょうど二重根になる。この例は等重みで消える線形結合が物理的な内部位置の読み分けで識別できることを示す。元の単一反復括弧の等重みでの全次数非消滅は未解決である。

[検算コード](weighted.py) ｜ [保存出力](weighted.txt)。標準 Python 3.10 以上で `python3 -B weighted.py` を実行する。全順列の二端点評価と交換子の先頭記号を比較し、定理2の有限恒等式を検算する。

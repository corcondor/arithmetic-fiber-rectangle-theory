# 11 が m+1 を割る全ての層で、共鳴する整数の個数を抑える

2026年12月31日。柴原勇太（corcondor）原案・研究課題、AI 共同研究。未査読、Lean 未形式化。[検算](check.py) ｜ [結果](check.txt)

$L_m=L_{G_m}$、$G_m=\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5$ は元の一語。$p=11,\ h=\nu_p(m+1)\ge1$ とする。$m$ は正整数。$L_m=0$ は共鳴方程式 $(P-m)Y=B$ に正則な形式解があることと同値である。

**定理。** 各 $h$ で $L_m=0$ となる整数の個数の上界は次の通り。層ごとに $m$ は上限なく動く。

| $h\bmod20$ | その $h$ に対する上界 |
|---|---:|
| 2, 3, 4, 8, 11, 13, 18, 19 | 0 |
| 7, 10, 17, 0 | 1 |
| 9, 12, 14, 15 | 2 |
| 1, 6 | 3 |
| 5 | 5 |
| 16 | 10 |

従って任意の連続する20個の正の付値の合計で高々33個である。特に
$$
 \#\{1\le m\le X:11\mid m+1,\ L_m=0\}
 \le 33\left\lceil\frac{\lfloor\log_{11}(X+1)\rfloor}{20}\right\rceil .
$$
この側について [第11稿](../../eleventh/exception.md) の $O(\sqrt{X\log(2X)})$ を $O(\log X)$ に改める。$11\nmid m(m+1)$ 側の既稿の上界は1個である。**$11\mid m$ 側にはこの表を適用できない。**

## 1　固有関数の初期値と逆向きの作用素

$D=x\partial_x,\ V=WW',\ K=W^3/x^2,\ B=(W\partial_x)^3W,\ P=D+2(D+1)KD^2$ とする。$W=x+W^2W'-2xW(WW')'$、$W=x+O(x^2)$ である。[第11稿の第1節](../../eleventh/layers.md)の整係数級数を使う。
$$
 f(m)=2m^2(m+1),\quad
 \phi_m(z)=\frac{f(m-z)-f(m)}z,\quad
 U=KG,\quad G=1+\phi_m(D+f(m)U)U,
$$
$$
 N_i(m)=f(m)[x^i]U(m),\qquad
 T_m=\frac{L_m}{4^{m-1}(m-1)!(m+1)}
 =[x^{m+1}]\,x\beta G(m)\exp\left(\sum_{i\ge1}N_i(m)x^i/i\right).
\tag{1}
$$
ここで $\beta=(W^2 V'-V^2/2)/x$、$(D+1)\beta=B$。

**補題。** 任意の奇素数 $p$ と $p\mid n,\ n>0$ に対し
$$
 [x^n]x\beta G(-1)\equiv[x^n] (U(-1)-V/2)\pmod p .\tag{2}
$$

実際 $F=(V-1)^2/(2x)$ と置くと、[例外初期値の恒等式](../dual/resonance.md)は
$$
 B=(P+1)F=(D+1)(1+2KD^2)F .
$$
$x^{-1}$ 項を比較して $\beta=(1+2KD^2)F-1/(2x)$。一方 $G(-1)=1-2(D+1)^2 U(-1)$ である。$[x^{n-1}]$ で積を評価する双対性で $D$ は $-1-D$ に移る。従って $[x^n]x\beta G(-1)$ は $[x^n] (xF+U(-1))$ に等しい。最後に元の微分方程式を $x/W=1-V+2DV$ と書き $V$ を掛けると $DW=V+(D-1)V^2$。法 $p$ で $[x^n]V^2=[x^n]V$ となり (2) を得る。□

## 2　必要な全ての層を有限個の状態で証明する

以下 $p=11,\ H=p^h,\ M=pH$。添字 $j\ge1$ に対し
$$
 u_j=[x^{jH}]U(-1),\qquad w_j=[x^{jpH}]U(-1),\qquad v_j=[x^{jH}]V
$$
を法 $p$ で取る。$j\le32$ までの三列を全ての $h$ で使う。$u,w$ は [第11稿の多項式](../../eleventh/all11.md) $P_{-1}$ とその Cartier 作用で与えられる。$U(-1)$ と同稿の $H_{-1}$ の $p$ の倍数次は一致する。これは同稿第1節の合成の反転による。

$V$ については $Z(X)=\sum_{j\ge1}[x^{pj}]V\,X^j$ が次の $A(X,Z)=0$ を満たす。各行は順に $X^0,\ldots,X^4$、左から $Z^0,\ldots,Z^{12}$ の係数、A は10。
~~~text
0800000000003
7846665094308
875174A75940A
9946444221804
0000000000001
~~~
証明は [第7稿の証明書](../../seventh/eleven.cert)の $P_*,Q,R_i$ による。$X=x^{11},\ P_*(X,Y)=0,\ W=\sum_{i=0}^{10}x^iR_i(X,Y)/Q(X,Y)$ で $Y\in X\mathbb F_{11}[[X]]$。微分で $X,Y$ は定数なので
$$
 Z=N/Q^2,\qquad N=R_0 R_1+X\sum_{j=2}^{10}j R_j R_{12-j}.
$$
$Q^{24}A(X,N/Q^2)$ を $P_*$ で多項式除算すると余りは零である。$Q(0,0)\ne0,\ A_Z(0,0)=8$ なので枝が指定される。[検算](check.py)の velocity がこの割り算を行う。

いずれの多項式 $A$ でも $D_*=A(Xz,z)/z,\ A_*=z A_Z(Xz,z)$ とすると $A_*/D_*$ の対角級数は指定の根である。実際、$X$ を $X/z$ に替えて $z$ 定数項を取ると、$A(X,z)$ の根の因子 $z-Z(X)$ だけが寄与する。次の層では $A_*$ を $A_*D_*^{10}$ の両指数が11の倍数の項だけ残し指数を11で割ったものに替える。分母は同じである。$V$ では層2と12、$U$ では層2と22の分子多項式全体が一致する。従って $h\ge2$ では周期20で十分。$h=1$ は別に計算し、後の判定表が $h=21$ と一致することも検算する。

## 3　指数級数から一つの層を取り出す

$1\le d\le10$ とし $m+1=dH+(b+kq)M$、$0\le b<k$ と書く。以下 $k$ は $w_j-u_j\ne0$ となる最小の $j$ であり、[第11稿](../../eleventh/all11.md) から $h\equiv16\bmod20$ の時だけ2、他は1。$q$ は非負整数から $\mathbb Z_{11}$ の変数に広げる。$r=dH+bM-1$。以下の合同は $q$ の係数ごとのものである。

$\mathcal A(z)=\exp(\sum_{i\ge0} z^{p^i}/p^i)$ は整な Artin–Hasse 級数。[分母の証明](../modres/denominators.md)と同様に固定した積と変数を含む指数を分ける。$p\nmid i$ なら $N_{i/p}=0$ とし、
$$
 C_0=\prod_{M\nmid i}\mathcal A(x^i)^{(N_i(r)-N_{i/p}(r))/i},
 \qquad
 R=x\beta G(m) C_0\exp\left(\sum_{M\nmid i}\frac{N_i(m)-N_i(r)}{i}x^i\right).
$$
積の指数は $p$ 進整。$G,U$ は $m$ の整数多項式係数を持つので $N_i(m)-N_i(r)$ の $q^a$ 係数は $a\ge1$ で付値が少なくとも $(h+1)a$。従って $R$ の各 $x$ 係数は $q$ の整な多項式である。$j^\circ=j/p^{\nu_p(j)}$ として
$$
 \sigma_j=\frac{N_{Mj}(m)-N_{Hj^\circ}(r)}{H},\quad
 R_i=[x^{dH+iM}]R\quad(i\ge0).
$$
対数微分の望遠和により (1) は
$$
 T_m=[z^{b+kq}]\left(\sum_{i\ge0}R_i z^i\right)
     \exp\left(\sum_{j\ge1}\frac{\sigma_j}{pj}z^j\right).\tag{3}
$$
特に $p\nmid j$ なら $\sigma_j\equiv2d(w_j-u_j)\bmod p$。$\sigma_k/k$ は単元で、非定数項は法 $p$ で零。逆も整な制限冪級数となる。以後 $\mathbb Z_p\langle q\rangle$ は係数が零に収束する整な冪級数環を表す。

## 4　先頭の指数を取り出した後の零点数

$\tau=\sigma_k/k$ とし、(3) の積から $\exp(\tau z^k/p)$ を除いたものを $J(z)$ とする。
$$
 \mathcal F(q)=\sum_{l\ge0}p^l q_{\underline l}\tau^{-l}[z^{b+kl}]J,\qquad
 q_{\underline l}=q(q-1)\cdots(q-l+1).
$$
整数 $q\ge0$ では $\mathcal F(q)=p^q q!\tau^{-q}T_m$。$k=1$ のとき $J$ の残りの対数の各 $j\ge2$ について
$(1+\nu_p(j)+1/10)/j\le 0.55$。$k=2$ では $j\ge3$ で同様の上界 $11/30$ を使い、$j=1$ は $p\mid\sigma_1$ により $1/10$ で足りる。これらは $p^a\le j$（$a=\nu_p(j)$）と $\nu_p(n!)\le n/10$ による。従って和の第 $l$ 項の付値は $k=1$ では $0.45l$ 以上、$k=2$ では $l-(b+2l)11/30$ 以上である。後者も整数に切り上げて常に非負なので、$\mathcal F\in\mathbb Z_p\langle q\rangle$。

以後、係数の最小付値で割った後の法 $p$ での次数が $a$ なら $\mathbb Z_p$ の異なる根は高々 $a$ 個という事実を使う。実際に根 $\gamma$ ごとに $q-\gamma$ で割れば、商の第 $i$ 係数は元の第 $i+1+j$ 係数と $\gamma^j$ の積を $j\ge0$ にわたり足したものになる。商も制限冪級数で、還元次数は1下がる。

## 5　最初の三桁の有限計算

$k=1$ とし、$\tau=\sigma_1$。$q=0$ の $R_i$ を $t_i$ とする。$q$ の係数を取って
$$
 R_i=t_i+p q B_i+p^2 q^2 C_i\pmod {p^3},\qquad
 \tau=\tau(0)+p q s\pmod{p^2}.
$$
$B_i,C_i$ はここでの数で初期値の $B$ と異なる。実際、$M\nmid j$ の指数の中で $q$ の一次係数は $p$ で割れ、二次以上の $q^a$ 係数は付値が $(h+1)a-h\ge a+1$。これらを指数化した次数3以上は階乗を引いても付値3以上となる。$G$ の変動は一次で既に $p^2$ 以上である。

法 $p$ のデータを抽出する。$u(z)=\sum_{j\ge1} u_j z^j,\ v(z)=\sum_{j\ge1} v_j z^j$ として
$$
 T(z)=(u(z)-v(z)/2)\prod_{p\nmid j}\mathcal A(z^j)^{2d u_j/j},
 \qquad D_1(z)=\sum_{p\nmid j}(2u_j/j)z^j .\tag{4}
$$
積では $u_j$ の代表を $0,\ldots,10$ に固定する。最初は $2d u_j$ の代わりに正確な $N_{Hj}(r)/H$ を使う。実際 $C_0$ で $i=p^a j,\ p\nmid j,\ 0\le a\le h$ の指数は $p^{h-a}$ で割れる。法 $p$ の Frobenius で底を $x^{Hj}$ に揃えると、合計の指数は $N_{Hj}(r)/(Hj)$ になる。ここで $z=x^H$ とし、残った $x\beta G(-1)$ に (2) を使う。一次の変動では $f'(-1)=2$ から $D_1$ が出る。以上から正確な指数を使った場合、
$$
 (t_i,B_i,C_i)\equiv[z^{d+ip}]\left(T,D_1 T,D_1^2 T/2\right),\qquad s\equiv2w_1 .
 \tag{5}
$$
(4) の代表への取り替えが許される理由は以下で確認する。

$\mathcal F\equiv t_0\bmod p$ なので $t_0$ が単元なら零点はない。以下 $p\mid t_0$ とする。$a=\tau(0)^{-1}$ と置くと
$$
 \mathcal F\equiv t_0+p q (B_0+a t_1)\pmod{p^2}.
$$
$\lambda=B_0+a t_1$ が単元なら零点は高々一つ。$p\mid\lambda$ かつ $p^2\nmid t_0$ では零点はない。残る $p\mid\lambda,\ p^2\mid t_0$ では
$$
 \frac{\mathcal F(q)}{p^2}\equiv
 \frac{t_0}{p^2}+\frac{\lambda}{p}q+
 q^2(C_0^{\rm num}+a B_1-a^2s t_1)
 +q(q-1)(a^2t_2-a^3\sigma_2(0)t_1)\pmod p ,\tag{6}
$$
ここで $C_0^{\rm num}$ は $R_0$ の二次係数の正規化 $C_i|_{i=0}$ を表し、第3節の積とは別の数である。

(6) を確認する。$l\ge5$ では第4節の下界から法 $p^3$ で消える。$l=0,1,2$ では $R_0,\ p q R_1/\tau,\ p^2 q(q-1)R_2/\tau^2$ に加えて $p q(q-1)\sigma_2 R_0/(2\tau^2)$ が現れる。$l=3$ で残るのは $p^2 q(q-1)(q-2)\sigma_2 R_1/(2\tau^3)$、$l=4$ の候補は $p^2$ のほかに $R_0$ を含むので消える。$\lambda\equiv0$ によりこの二つの $\sigma_2$ による項は三次が消え、(6) の最後の項を与える。

(4) の指数の各々を $p$ の倍数だけ変えると $T$ は法 $p$ で $1+\epsilon z^p+\epsilon' z^{2p}+\cdots$ 倍になる。従って $t_0$ は不変であり、$t_0\equiv0$ なら $\lambda\bmod p$ も不変。さらに (6) の最高次係数
$$
 C_0^{\rm num}+a B_1+a^2(t_2-s t_1)-a^3\sigma_2(0)t_1
$$
の変動は $\epsilon a(B_0+a t_1)\equiv0$。よって検算では (4) の代表で全ての判定ができる。

## 6　第二差から始まる層と集計

$h\equiv16\bmod20$ では $k=2$、$w_1=u_1=7,\ w_2-u_2=8,\ w_3-u_3=4$。$t_0$ の法 $p$ の値は $b$ によらず (4) で与えられ、10通りの $d$ の全てで単元である。$b=0$ なら $\mathcal F\equiv t_0$。$b=1$ のときは第4節より $l\ge2$ は法 $p$ で消え、残りは
$$
 \mathcal F\equiv R_1+(\sigma_1/p)R_0+q\frac{\sigma_3}{3\tau}R_0\pmod p .
$$
ここで $R_i$ は法 $p$ で定数、$\sigma_1/p$ は傾き $4w_1$ の一次式である。従って傾きは
$$
 t_0\left(4w_1+\frac{2(w_3-u_3)}{3(w_2-u_2)}\right)=10t_0\ne0\bmod11.
$$
各 $d$ で高々1個となる。

[計算結果](check.txt)の十桁は $d=1,\ldots,10$ に対する $t_0\bmod11$、A は10。右の L は $\lambda$ の還元、Q は (6) の二次係数の還元である。$k=1$ で $t_0$ と $\lambda$ がともに零になる $(h\bmod20,d)$ は $(1,2),(5,8),(6,5),(15,3)$ で、二次係数は順に $9,4,9,10$。従ってこれらの行も高々2個である。以上で表が得られる。□

検算はこの有限体の恒等式のためで、仮想的な零点をある高さまで探したものではない。残った $p$ 進根が通常の非負整数かは一般には決まらない。

**最初の層での補足。** $h=1,\ d=2$ では $q=0$ が $m=21$ に当たり、元の作用素の整数漸化式を法 $11^4$ で使うと $t_0=T_{21}\equiv11\bmod121$。[検算](check.py)では $20!\cdot22$ に含まれる11の二因子を除いてから還元する。この行では $\lambda\equiv0$ なので、全ての $q$ で $\mathcal F\equiv11\bmod121$ となる。従って $h=1$ だけなら表の3個を1個に改善できる。

[11 が m を割る側の初期値と判定](multiple.md)も参照。

**平行移動しても同じ評価。** 正整数でできた長さ $X\ge1$ の任意の整数区間で、$11\mid m+1$ かつ $L_m=0$ となる個数は
$$
 1+33\left\lceil\frac{\lfloor\log_{11}X\rfloor}{20}\right\rceil
$$
以下である。実際、$h>\lfloor\log_{11}X\rfloor$ の全てを合わせても、$m+1$ が区間の長さより大きい共通の11の冪で割れるため高々一つである。低い層に表を適用すればよい。[全整数に対する既稿の区間定理](../../cusp/README.md)と組み合わせると、この部分集合については区間の始点によらず対数の一乗で足りる。

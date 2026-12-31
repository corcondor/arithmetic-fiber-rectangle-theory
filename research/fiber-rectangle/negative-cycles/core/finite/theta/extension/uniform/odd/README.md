# 単一反復括弧の非消滅　2のべきの奇数倍から1を引く場合

2026年12月31日　研究補遺・未査読・Lean 未形式化
前回報告した2進補遺を再録する。任意固定の $k$ に対する結論には第4節までで十分であり、第5節の512ビットの証明書を使わない。


柴原勇太・AI 共同研究の $L_m=L_{\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5}$ を扱う。$\nu=\nu_2$、$\nu(0)=+\infty$ とする。

## 結論

1. **任意に固定した正整数 $k$ に対し、十分大きい $a$ では $L_{k2^a-1}\ne0$。** 奇数倍の大きさに一律の上限は置かない。十分大きいという閾値は $k$ に依存する。
2. $1\le k\le10^{76}$ なら **すべての $a\ge1$** で $L_{k2^a-1}\ne0$。$a\ge508$ の部分はここで与える2進計算だけで示す。低い層には[第17稿の有限範囲の結果](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/c135cc50bd30e02ea2ea50900a29c4c464f92fc2/research/fiber-rectangle/negative-cycles/core/finite/seventeenth/capacity.md)を使う。
3. 任意の整数 $A_0\ge10$ について、$a\ge A_0$、奇数 $1\le k\le2^{A_0/2+2}$ の範囲全体で零点は高々1個。この結論には有限範囲の結果は不要である。

奇数倍と指数が両方とも動く一般の場合の非消滅は未証明である。

## 1　動く指数を取り出す

記号は[第11稿の第1節](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/c135cc50bd30e02ea2ea50900a29c4c464f92fc2/research/fiber-rectangle/negative-cycles/core/finite/eleventh/layers.md)に従い、そこでの形式恒等式を標数0で使う。$D=x\partial_x$ と置き、

$$
\begin{aligned}
 W&=x+W^2 W'-2xW(WW')', &V&=WW',\\
 K&=W^3/x^2,&2\beta&=(2W^2V'-V^2)/x,\\
 f&=2m^2(m+1),&U&=KG,\\
 G&=1-2\{(3m^2+2m)U-(3m+1)\mathcal DU+\mathcal D^2U\},
 &\mathcal D&=D+fU.
\end{aligned}
$$

$\mathcal D$ の第2項は乗算である。$S_m=L_m/(4^{m-1}(m-1)!)$ に対し、

$$
 \frac{2S_m}{m+1}=[x^m]2\beta G\exp\int_0^x fU\,dx/x .
$$

第11稿の後半にある奇素数での補間は使わない。ここでは $2\beta$ としたため分母の2が消えている。

$x=z(1-z)=zw$、$w=1-z$、$W=zA$ と置く。$\partial_x=(1-2w)^{-1}\partial_w$ である。$C=(1-2w)A^3G/w^2=\sum_i c_i w^i$ とおくと $U\,dx/x=C\,dw/w$。$n=m+1$ とし、

$$
 E(n)=-1+2(n-1)^2 c_0,\qquad
 D_*=-m+fc_0=1+nE(n),\qquad
 H=\sum_{i\ne0} f c_i (w^i-1)/i .
$$

$D_*$ は数であり、作用素 $D$ とは区別する。$\eta=E(0)$ とする。次節の評価により $E\in\mathbb Z_2[[n]]$ で奇数値をとる。実際、$m$ を形式変数とした $G$ の反復は各2進精度で $m$ の多項式として安定し、$m=n-1$ を代入できる。

## 2　両側の Laurent 係数の一様な減衰

以下 $n=2^a k$、$a\ge5$、$k$ は正の奇数とする。$\mathcal V_q(F)=\inf_i(\nu([w^i]F)-q|i|)$ と置く。積の評価は三角不等式から得られる。この重みを引いた後も係数の付値が両端で無限大に向かう級数の完備環を使う。

$q=1/16$ とする。[第6稿の第1節](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/c135cc50bd30e02ea2ea50900a29c4c464f92fc2/research/fiber-rectangle/negative-cycles/core/finite/sixth/unit.md)の通り、$W$ の定数桁は $z$、第 $r\ge1$ 桁は次数 $5r-1$ 以下の $z$ の多項式で、$z$ で割れる。よって $\mathcal V_q(A)\ge0$、$A\equiv1\pmod2$。$\partial_x$、$D=zw\partial_x$ の損失はそれぞれ高々 $q$。後者では $w\partial_w$ が重みを失わない。$K=zA^3/w^2$ の評価は $-2q$ 以上である。

$\mathcal V_q(G)\ge0$ の範囲で $\mathcal D$ の損失は高々 $q$。上記の $G$ の式の右辺はこの範囲を保ち、二つの入力の差の評価を少なくとも $1-4q$ 増加させる。実際、$U$ は差に対しても損失 $2q$ 以下、$\mathcal DU$、$\mathcal D^2U$ は同じく $3q,4q$ 以下である。積の差を展開し、$\nu(f)\ge a+1$ を使えばよい。したがって $G$ が存在し、$G\equiv1\pmod2$。形式変数については $m$ の係数の最小付値を使い、$\nu(f)\ge1$ だけで同じ議論が通る。$z=0$ での展開は三角漸化式との一意性で一致する。

$\mathcal V_q(C)\ge-2q$。$i\ne0$ で $|i|/32-\nu(i)\ge-4$ なので
$\mathcal V_{1/32}(H)\ge a+1-2q-4>1$。
従って $e^H$ は収束し、重み $1/32$ で評価0、法2で1となる。$w=1-z$ に展開すると、$c_0$ の積分から $(1-z)^{fc_0}$ が出る。これは二項展開であり、原始関数の定数は $z=0$ で0にした。

$$
 \sum_j b_j w^j=2\beta G\frac{1-2z}{w}e^H .
$$

$2\beta=(z/w)A^2(2V'-(W')^2)$ なので $\mathcal V_q(2\beta)\ge-5q$。ヤコビアンの損失は高々 $q$。したがって
$$
 \nu(b_j)\ge |j|/32-6/16,\qquad
 \sum b_jw^j\equiv z/w^2=w^{-2}-w^{-1}\pmod2.
$$
特に $b_{-2}$ は単元である。係数抽出で $dx/x=(1-2z)dz/(zw)$ を使うと、
$$
 \frac{2S_m}{m+1}=(-1)^m\sum_{j\in\mathbb Z}b_j\binom{D_*+j}{m}.
$$
各二項係数は2進整数なので、固定次数での無限和と抽出の交換は上の減衰から正当化できる。

## 3　付値を決める一項

$t=2^a$、$R=D_*-2=-1+nE(n)$ と置く。$R-m=n(E(n)-1)$ である。中央の二項係数の付値は

$$
 \lambda=\nu\binom{R}{m}
 =\sum_{i=1}^{n-1}(\nu(nE(n)-i)-\nu(i))
 =\nu\binom{kE(n)-1}{k-1}.
$$

実際、$t\nmid i$ の項は消え、$i=tj$ の項だけが残る。$k=1$ なら $\lambda=0$。

$\lambda<t/32$ と仮定すると、$0<l<t$ では
$$
 \nu\left(\frac{\binom{R+l}{m}}{\binom Rm}\right)
 =\nu\prod_{i=1}^l\frac{R+i}{R-m+i}=a-\nu(l)>0.
$$
$0<s<t$ では
$$
 \nu\left(\frac{\binom{R-s}{m}}{\binom Rm}\right)
 =\nu\prod_{i=0}^{s-1}\frac{R-m-i}{R-i}\ge a+1-\nu(s)>0.
$$
どちらも $0<i<t$ なら $\nu(i)<a$ を使う。一方 $|j+2|\ge t$ なら $\nu(b_j)\ge (t-2)/32-6/16$ で、整数性により $\nu(b_j)\ge t/32$。よって $j=-2$ が唯一の最小付値であり、次が従う。

$$
 \boxed{\lambda<2^{a-5}\quad\Longrightarrow\quad
 \nu(L_m)=2(m-1)+\nu((m-1)!)+a-1+\lambda.}
$$

## 4　奇数倍を任意に固定する

同梱の検算で $E(0)\equiv231$、$E(32)\equiv743\pmod{1024}$。従って $E'(0)\equiv16\pmod{32}$。$E$ の高次係数はすべて2進整数なので、$n,n'\in32\mathbb Z_2$、$n\ne n'$ なら

$$
 \nu(E(n)-E(n'))=4+\nu(n-n').
$$

$k$ を固定する。$1\le j<k$ の各 $\nu(kE(2^ak)-j)$ は、$k\eta\ne j$ なら十分大きな $a$ で一定、$k\eta=j$ なら $a+4$ である。後者は高々一つ。よって $\lambda=O_k(a+1)$ であり、第3節の条件がやがて成立する。偶数の $k$ は2の因子を $2^a$ に吸収する。

## 5　無限範囲を一つの合同式で調べる

零点があれば、ある $1\le j<k$ について
$$
 kE(2^a k)\equiv j\pmod{2^{2^{a-5}}}.
$$
実際、各桁 $h\ge1$ で $kE(n)\equiv j\bmod 2^h$ を満たす $1\le j<k$ の個数から $\lfloor(k-1)/2^h\rfloor$ を引いたものは0か1であり、その和が $\lambda$ である。全ての差の付値が $2^{a-5}$ 未満なら $\lambda<2^{a-5}$ になる。

$a\ge508$ なら $k\eta\equiv j\bmod 2^{512}$ が必要である。次の二数を取る。

~~~
q = 29117171772694887090689796124387953500608376534044998680864493947986052274955
r = 17638070669561763663945543654201480877894649668517343358527847807145204931309
~~~

検算で $q\eta\equiv r\pmod{2^{512}}$、$\gcd(q,r)=1$、$10^{76}<q$、$(q+r)10^{76}<2^{512}$。$k\le10^{76}$ のとき $qj-rk$ は $2^{512}$ の倍数で絶対値がそれ未満だから0となる。すると $q\mid k$ となって矛盾する。$1\le a<508$ は $2^{507}10^{76}<10^{1153}$ なので前掲の有限範囲に含まれる。

最後に $a'\ge a\ge A_0\ge10$、奇数 $k,k'\le2^{A_0/2+2}$ で異なる二つの零点があったとする。対応する $j/k,j'/k'$ は法 $2^{a+4}$ で一致する。交差積の差の絶対値は $kk'\le2^{a+4}$ より真に小さいため、二つの有理数は等しい。よって
$$
 2^{a-5}\le\nu(E(2^ak)-E(2^{a'}k'))=4+\nu(2^ak-2^{a'}k')
 \le 4+a+A_0/2+2.
$$
右端は $a\ge10$ で左端より小さい。これで第3の結論も従う。

## 再現

64ビット版の Python と python-flint 0.9.0 で、assert を有効にして次を実行する。

~~~sh
python3 verify_dyadic.py
~~~

各精度で $A$ は元の方程式を満たすまで、$G$ は第1節の方程式を満たすまで反復し、等式を係数ごとに確認する。$A$ の決定は $z=0$ での三角性、$G$ は第2節の一意性で保証される。$G$ の計算では $w$ の負べきを一時的に除き、低次の係数を捨てる前に必ず零を確認する。$E(0)$ の計算に $n=0$ を使うのは級数の評価であり、負の深さの整数を定義するものではない。

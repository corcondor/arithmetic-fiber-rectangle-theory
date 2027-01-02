# 負の単純閉路の組を分離するモンスターの指標

2026年12月31日。柴原勇太の負閉路・交換模型に関する研究補遺。未査読。例は [exchange_pairs.md](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/c135cc50bd30e02ea2ea50900a29c4c464f92fc2/research/fiber-rectangle/negative-cycles/hamilton/exchange_pairs.md) による。

## 1　行列式に頂点を記録して単純閉路を取り出す

有限単純無向グラフの符号付き隣接行列を $A_\sigma$、全辺を正にした行列を $A_+$ とする。$x_v$ は可換で $x_v^2=0$、$X=\operatorname{diag}(x_v)$ とする。変数の二乗を消すのは、同じ頂点を二度通った項を除くためである。$x_S=\prod_{v\in S}x_v$ とし、$\mathcal S$ を全ての $x_S$ の係数を加算する線形写像とする。これは積とは可換でないので、必ず最後に適用する。

モンスター群の元 $g$ に対し、[Borcherds 1992、§1 と式 (8.3)](https://math.berkeley.edu/~reb/papers/monster/monster.pdf) の添字で $c_g(a)=\operatorname{Tr}(g|V_a)$、

$$
T_g(q)=q^{-1}+\sum_{a\ge1}c_g(a)q^a,\quad
H_g(u,q)=u\{T_g(u)-T_g(q)\}=1-uT_g(q)+\sum_{a\ge1}c_g(a)u^{a+1}.
$$

恒等元では $T_1=j-744$ である。右端の式で行列を代入するので、逆行列 $(tXA_\sigma)^{-1}$ は必要ない。補助的な生成関数を

$$
\mathcal R_g(t,q)=\frac{\det H_g(tXA_\sigma,q)}{\det H_g(tXA_+,q)},\qquad
R_g(t,q)=\mathcal S\mathcal R_g(t,q)
$$

と定義する。分母の定数項は1。頂点切替は対角共役なのでこの比を保つ。

$F_{r,g}=F_{r,g}(T_g(q))=-r[u^r]\log H_g(u,q)$ を Faber 多項式の値と書く。ねじれた分母公式 (8.3) に対数を使えば

$$
\boxed{F_{r,g}=q^{-r}+\sum_{s\ge1}\sum_{d\mid\gcd(r,s)}
\frac rd\,c_{g^d}(rs/d^2)q^s.} \tag{1}
$$

特に負べきは一つだけで、$[q]F_{r,g}=r c_g(r)$。全ての係数を結ぶ (1) にムーンシャインを用いた。負べきの形と $q^1$ の係数だけなら、任意の $T=q^{-1}+O(q)$ に対する
$u(T(u)-T(q))=(1-u/q)(1-\sum_{a,b\ge1}c(a+b-1)u^a q^b)$
からも従う。

**命題。** $P$ が頂点を共有しない負の単純閉路の無順序な組を走るとき、空の組も含め

$$
\boxed{R_g(t,q)=\sum_P\prod_{C\in P}4t^{|C|}F_{|C|,g}.} \tag{2}
$$

実際、

$$
\log\mathcal R_g=
\sum_{r\ge1}\frac{t^r F_{r,g}}r
\{\operatorname{Tr}((XA_+)^r)-\operatorname{Tr}((XA_\sigma)^r)\}
=4\sum_{C\text{ 負}}t^{|C|}F_{|C|,g}x_{V(C)}.
$$

二乗零条件で単純閉路だけが残る。長さ2の往復は符号差が零で、負の長さ $r\ge3$ の単純閉路は始点 $r$ 通り、向き2通り、符号差2で $4r$ を寄与する。指数関数で戻すと、二閉路が頂点を共有すれば積が消え、並べ替えの数は分母の階乗と消し合う。最後に $\mathcal S$ を適用する。

長さ別の負閉路数 $b_r$ は $[t^r q^{-r}]\mathcal S\log\mathcal R_g=4b_r$ となる。さらに、任意の長さの列 $r_1,\ldots,r_k$ に対し $N$ を互いに頂点素な負閉路の順序付き $k$ 組の数とすると

$$
[\prod_i t_i^{r_i}q_i]\ \mathcal S\!\left(\prod_i\log\mathcal R_{g_i}(t_i,q_i)\right)
=N\prod_i4r_i c_{g_i}(r_i).
$$

同じ $x_v$ を共有してから $\mathcal S$ を一度だけ適用する。これで独立の変数を使えばあらゆる長さの組を読める。

## 2　負の八閉路が自動的に除かれる係数

二部グラフで $D$ を頂点を共有しない負の四閉路二つの無順序対数とする。全長8の組は二種類である。

$$
[t^8]R_g=4b_8 F_{8,g}+16D F_{4,g}^2.
$$

$F_{8,g}$ の負べきは $q^{-8}$ だけで、$[q^{-3}]F_{4,g}^2=2[q]F_{4,g}$。従って

$$
\boxed{[t^8 q^{-3}]R_g=128D\,c_g(4).} \tag{3}
$$

この係数は、群の元 $g$ を動かすと $V_4$ の $128D$ 個の直和の指標である。既存のグラフの自己同型群にモンスターが入ることは意味しない。この式で導入した表現はグラフの対の集合に付与したものである。

より一般に、負の単純閉路の最短長が $h$ なら

$$
[t^{2h}q^{1-h}]R_g=32h\,c_g(h)D_h,
$$

$D_h$ は負の最短閉路の頂点素な無順序対数である。全長 $2h$ で許される組は単独または最短の二つだけで、(3) と同じ証明である。

## 3　量子の交換模型の二次係数

冒頭の $K_{k,n}$ ($4\le k\le n$) の模型を使う。異なる列を割り当てる単射 $f$ を基底とし、$\psi_f=\prod_i S_{i,f(i)}/\sqrt{(n)_k}$、行交換を $U_{ij}$ とする。$Q=\tfrac12\sum_{i< j}(I-U_{ij})$、
$H(\epsilon)=I-\psi\psi^*+\epsilon Q$ の基底エネルギーを $L\epsilon+T\epsilon^2+\cdots$ と書く。$(n)_k$ は下降階乗。既稿の式は

$$
L=\frac{2b_4}{(n)_2},\quad
T=L^2-(2k-3)L+\frac{3b_6}{(n)_3}-\frac{8D}{(n)_4}.
$$

従って $b_4,b_6$ が等しい二配置で、差を後者から前者を引く順に取ると

$$
\boxed{[t^8 q^{-3}]\Delta R_g=-16(n)_4 c_g(4)\,\Delta T.} \tag{4}
$$

ここでは横磁場による全スピン反転のトンネル振幅と区別して、行を交換する模型の基底エネルギーを扱った。

元の $K_{4,8}$ の二配置 $S_0,S_1$ は共に $(b_4,b_6,b_8)=(88,672,2512)$。$D$ は340と356、$\Delta T=-8/105$。従って

$$
[t^8]\Delta R_g=256 F_{4,g}^2,\qquad [t^8q^{-3}]\Delta R_g=2048c_g(4).
$$

| 共役類 | $c_g(4)$ | $[t^8q^{-3}]\Delta R_g$ |
|---|---:|---:|
| 1A | 20,245,856,256 | 41,463,513,612,288 |
| 2B | −49,152 | −100,663,296 |

2B は [McKay–Thompson 級数](https://oeis.org/A007246) の $T_{2B}=(\eta(\tau)/\eta(2\tau))^{24}+24$ を使った。$q=e^{2\pi i\tau}$ とする。

## 4　同じ係数をテータ定数と類体から求める

恒等元で $J(\tau)=j(\tau)-744$、$c=c_1$ とする。

$$
F_{4,1}(x)=x^4-4c(1)x^2-4c(2)x+2c(1)^2-4c(3).
$$

式 (1) に $r=4$ を入れたものは、次の右辺のフーリエ展開に等しい。各 $b$ についての和で根の冪を足すだけで検証できる。

$$
F_{4,1}(J(\tau))=J(4\tau)+J(\tau)+J(\tau+1/2)+\sum_{b=0}^3J((\tau+b)/4).
$$

[テータ変換公式](https://dlmf.nist.gov/20.7) により $\lambda=\theta_2^4/\theta_3^4$、$\lambda(i)=1/2$、

$$
\lambda(2\tau)=\left(\frac{1-\sqrt{1-\lambda(\tau)}}{1+\sqrt{1-\lambda(\tau)}}\right)^2,
\quad
j(2\tau)=16\frac{(\lambda^2-16\lambda+16)^3}{\lambda^4(1-\lambda)}
$$

が正の虚軸上で成り立つ。最初の式は $\theta_3(\tau)^2\pm\theta_4(\tau)^2$ が順に $2\theta_3(2\tau)^2,2\theta_2(2\tau)^2$ であることから従い、第二式は Legendre の $j$ 公式への代入である。従って $\lambda(2i)=17-12\sqrt2$、

$$
j(2i)=287496,\qquad j(4i)=41113158120+29071392966\sqrt2.
$$

$\tau=i$ で上の7項を整理する。$i/4$ は $4i$ と、$(i+2)/4$ は $i+1/2$ と、$(i+1)/4,(i+3)/4$ は $2i$ とモジュラー同値である。例えば $(i+2)/4$ には $z\mapsto z/(1-2z)$ を適用する。判別式 $-64$ の簡約された原始正定値二次形式は $(1,0,16),(4,4,5)$ の二つである。これは $a\le\sqrt{64/3}$、$|b|\le a\le c$ から有限に調べられる。対応する点は $4i,i-1/2$ である。[虚数乗法の主定理](https://math.mit.edu/classes/18.783/2017/LectureNotes22.pdf) で二つの特異モジュライは共役となり、環類体は $\mathbb Q(i,\sqrt2)$。このことは上の多項式から残りの値を解くことでも確認できる。

$$
\boxed{F_{4,1}(984)=2\operatorname{Tr}_{\mathbb Q(\sqrt2)/\mathbb Q}(J(4i))+2J(2i)+J(i)=164453203992.}
$$

したがって $K_{4,8}$ の同じ二例に対し

$$
[t^8]\Delta R_1(t,e^{-2\pi})
=256\cdot164453203992^2=6923483213627997372432384 .
$$

これは生成関数の値である。物理エネルギーの絶対値はこの巨大整数と一致しない。

## 5　独立の検算

Python 3.10 以上、標準ライブラリのみ。assert を有効にし、同フォルダで python3 -B check.py を実行する。results.txt が出力である。

1. 1A の $j$ はテータ定数から計算し、2B はエータ積から計算する。対数微分から得た Faber 多項式と式 (1) の $1\le r,s\le8$ を2共役類で照合する。
2. グラフでは単純閉路を直接列挙する。これと独立に、誘導部分グラフの通常の行列トレースを計算し、包含排除で8頂点を含む項だけを取り出す。得られた $F_8,F_4^2$ の係数を照合する。
3. 全1,680個の単射で直接に $Q\psi$ を計算し、$L=\langle\psi,Q\psi\rangle,\ T=L^2-\Vert Q\psi\Vert^2$ を既稿の閉路式と比較する。最後に (4) を両共役類で確認する。


# 一次の連結項が消えるときの反復括弧と整数零点

柴原勇太（corcondor）原案、AI 共同研究の補遺。2026年12月31日、未査読。

対象は単一反復括弧の整数評価 $L_m$。$N_p^*=\#\{m\ge1:L_m=0,\ p\nmid m(m+1)\}$ とする。[尖点の稿](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/tree/research/ncv-orthogonality-hamilton/research/fiber-rectangle/negative-cycles/core/finite/cusp) は固定した素数の非例外剰余で零点が有限個であることを証明し、11から103の各素数では例外が $0,-1$ だけとした。本稿ではこの範囲で具体的な個数の上界を得る。証明はその稿の大域的評価に依存しない。

|素数 $p$|11|13|17|19|23|29|31|37|41|43|47|53|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|$N_p^*$ の上界|1|2|1|2|0|2|5|4|2|1|1|1|

|素数 $p$|59|61|67|71|73|79|83|89|97|101|103|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|$N_p^*$ の上界|0|3|2|5|1|1|3|3|1|2|1|

従って $P=\prod_{11\le p\le103}p=114213445375834419870031055422344087601$（積は素数のみ）として
$$
 \boxed{\#\{m\ge1:L_m=0,\ P\nmid m(m+1)\}\le44.}
$$
さらにこの積のうち少なくとも $d$ 個の素数が $m(m+1)$ を割らない零点の数は $\lfloor44/d\rfloor$ 以下である。これは全ての零点と素数の対を数えるだけで従う。1個も零点がない可能性を含む。$p=11$ の結果は[第11稿](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/c135cc50bd30e02ea2ea50900a29c4c464f92fc2/research/fiber-rectangle/negative-cycles/core/finite/eleventh/exception.md)で既出である。

## 1　一般の次数と剰余

$p\ge5$ は素数、$1\le r\le p-2$ とする。[第11稿の式 (1),(2)](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/c135cc50bd30e02ea2ea50900a29c4c464f92fc2/research/fiber-rectangle/negative-cycles/core/finite/eleventh/layers.md) の次の恒等式を使う。$D=x\partial_x$、
$$
\begin{aligned}
 W&=x+W^2W'-2xW(WW')',\quad V=WW',\quad K=W^3/x^2,\quad \beta=(W^2V'-V^2/2)/x,\\
 f(m)&=2m^2(m+1),\quad \phi_m(t)=(f(m-t)-f(m))/t,\\
 G&=1+\phi_m(D+f(m)U)U,\qquad U=KG,\quad N_i(m)=f(m)[x^i]U,\\
 T_m&=\frac{L_m}{4^{m-1}(m-1)!(m+1)}
 =[x^m]\beta G(m)\exp\left(\sum_{i\ge1}N_i(m)x^i/i\right).
\end{aligned}
$$
ここで $N_i(m)\in\mathbb Z[m]$ であり、$\beta G(m)$ は $x$ の定数項が零で各係数は $m$ の $p$ 進整係数多項式である。

$j$ は $N_{jp}(r)-N_j(r)\not\equiv0\pmod p$ となる最小の正整数とし、$p\ge3j+1$ を仮定する。整数 $s$ は $s\equiv (N_{jp}(r)-N_j(r))/j\pmod p$ とする。$0\le b<j$ を固定し
$$
 m=r+p(jq+b),\qquad F_b(q)=p^q q! s^{-q}T_m \quad(q=0,1,2,\ldots)
$$
と置く。

**定理。** $F_b$ は $\mathbb Z_p$ 上で収束する整係数の制限冪級数に補間できる。その係数ごとの法 $p$ 還元は次数 $b$ 以下の多項式 $P_b$ であり、前進差分 $\Delta_q$ に対して
$$
 \boxed{\Delta_q^b P_b=T_r\,\gamma^b\bmod p,\qquad
 \gamma=j N'_p(r)+\frac{N_{(j+1)p}(r)-N_{j+1}(r)}{(j+1)s}\bmod p .}
$$
プライムは $m$ に関する形式微分。$j\ge2$ で $\gamma=0$ なら次数はさらに $\lfloor b/2\rfloor$ 以下になる。また $b=0,\ p\mid L_r$ のとき $F_0/p$ も整係数制限冪級数で、その還元は次数 $j$ 以下である。

したがって $P_b$ は $q=0,\ldots,b$ の $b+1$ 標本で完全に決まる。$b=0,\ p\mid L_r$ のときは $F_0/p$ の最初の $j+1$ 標本を使う。この還元の根が全て単純なら、各根の剰余類に $p$ 進零点は一つしかない。実際に同じ根に還元される相異なる二つの点の差商は微分係数に合同で単元となる。整数零点数は従って還元の根の個数以下となる。

## 2　同じ台に置く成分の数と連結相関

閉路の多体相関では同じ台で $q$ 個の候補から $d$ 個を選ぶと $\binom qd$ が生じ、前進差分で各相関を分離できる。ここでは反復括弧の指数の次数 $jp$ を基準に $q$ 個の因子を置く。各因子の次数を増やす操作と、$m$ を動かす操作が寄与する。以下でこの二つを一つの積の係数として導き、対数に移ると一次の寄与が相殺する場合も調べる。グラフの頂点を実際にこの指数の因子と同一視する仮定は置かない。

$Y=x^p,\ i^\circ=i/p^{\nu_p(i)}$ と書く。[第14稿の分離式 (8)](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/c135cc50bd30e02ea2ea50900a29c4c464f92fc2/research/fiber-rectangle/negative-cycles/core/finite/fourteenth/sampling.md) の積を固定した $r$ で取る。
$$
 \begin{aligned}
 E(x)&=\exp\bigg(\sum_{d\ge0}x^{p^d}/p^d\bigg),\\
 B(x,q)&=\beta G(m)\prod_{p\nmid n}E(x^n)^{N_n(r)/n}
 \exp\bigg(\sum_{p\nmid n}\frac{N_n(m)-N_n(r)}{n}x^n\bigg),\\
 A(Y,q)&=\sum_{d\ge0}[x^{r+pd}]B(x,q)\,Y^d,\qquad
 a_i(q)=\frac{N_{ip}(m)-N_{i^\circ}(r)}{i}.
 \end{aligned}
$$
Artin–Hasse の積 $E(x)=\prod_{p\nmid d}(1-x^d)^{-\mu(d)/d}$ は対数の係数比較で従い、$p$ 進整係数である。$B$ の最後の指数の各係数は $p$ の倍数で、階乗の分母を払っても正次の積は $p$ の倍数。$A$ は $Y$ の各次数で $q$ の整係数多項式、法 $p$ では $q$ と独立、$A(0,q)\equiv T_r$ となる。従って
$$
 T_m=[Y^{jq+b}] A(Y,q)\exp\bigg(\sum_{i\ge1}a_i(q)Y^i/p\bigg).
$$
この式は非負整数 $q$ ごとに成立する。

## 3　個数の違う項を分離する

$$
 V_<(Y,q)=\exp\bigg(\sum_{i<j}\frac{a_i(q)}pY^i\bigg),\qquad
 R(Y,q)=1+\sum_{d\ge1}\frac{a_{j+d}(q)}{a_j(q)}Y^d .
$$
$i<j$ の項は $a_i/p$ が整係数、$a_j\equiv s\bmod p$ は単元。指数のうち $i\ge j$ の因子を $q-h$ 個選び、残りの次数を合わせると、非負整数 $q$ で
$$
 F_b(q)=\left(\frac{a_j(q)}s\right)^q
 \sum_{h\ge0}p^h q_{\underline h}\,a_j(q)^{-h}
 [Y^{b+jh}] A(Y,q)V_<(Y,q)R(Y,q)^{q-h} .
 \tag{1}
$$
$q_{\underline h}=q(q-1)\cdots(q-h+1)$。$h>q$ では因子が零であり、$R$ のべきは一般二項展開で定義する。

各係数の $p$ 進付値の下限で制限冪級数の収束を調べる。$a_j^{\pm1}$ は整係数制限冪級数。外の因子 $(a_j/s)^q$ は $\sum_{\ell\ge0}\binom q\ell(a_j/s-1)^\ell$ で、各項の付値は $\ell-\nu_p(\ell!)$ 以上。従って収束し、法 $p$ で1になる。

$c=1/(p-1)$、$\theta=(1+c)/(p-j)$ と置く。$p\ge3j+1$ から $2j\theta<1$ が成り立つ。$R$ の次数 $d\ge1$ での係数の付値損失は $\nu_p(j+d)$ 以下で、$e=\nu_p(j+d)\ge1$ なら $d\ge p^e-j\ge e(p-j)$。$R^{q-h}$ の二項展開の分母については、$R-1$ の各因子に $c$ の損失を割り当てれば足りる。$e>0$ なら $e+c\le\theta d$、$e=0$ でも $c\le\theta d$。$V_<$ の各因子も階乗に対し同じ $c$ の損失だけで足りる。従って (1) の $h$ 項の係数付値は
$$
 h-(b+jh)\theta
$$
以上である。これは無限大に向かい、$h\ge1$ なら正で、$h=0$ なら $-1$ より大きい。よって補間は整係数制限冪級数で、法 $p$ では $h=0$ しか残らない。

## 4　一次相関の相殺

以下、$Y^{b+1}$ までで切り捨てる。$i<j$ に対して
$$
 a_i(q)/p\equiv a_i(0)/p+jq N'_{ip}(r)/i\pmod p.
$$
$R$ では使う添字が $j+b<p$ なので法 $p$ で $q$ に依存しない。よって
$$
 \begin{aligned}
 W_b(Y)&= A(Y,0)V_<(Y,0),\\
 C(Y)&= R(Y,0)\exp\left(j\sum_{i<j}\frac{N'_{ip}(r)}{i}Y^i\right),\\
 \boxed{P_b(q)=[Y^b]W_b(Y)C(Y)^q
 =\sum_{d=0}^b\binom qd [Y^b]W_b(Y)(C(Y)-1)^d .}
 \end{aligned} \tag{2}
$$
すべて $\mathbb F_p[Y]/(Y^{b+1})$ 上で計算できる。$b>0$ なら $j\ge2$ で、連結成分の生成関数 $\log C$ の一次係数は $[Y]C=\gamma$。従って $d=b$ の係数は $T_r\gamma^b$。$\gamma=0$ のとき $C-1$ の次数は2以上になり、$2d>b$ の項が全て消える。$b=0$ では $P_0=T_r$。

さらに $b=0,\ p\mid L_r$ とする。(1) で外の因子を除いた和を $p$ で割って法 $p$ で見る。$h\ge2$ の項は割る前に付値が $h(1-j\theta)>h/2\ge1$ なので消える。

- $h=0$ は $A(0,q)/p$。$r<p$ の範囲では $A(0,q)=[x^r]\beta G(m)\exp(\sum_{n=1}^r N_n(m)x^n/n)$。$m=r+pjq$ を代入するので、$q^d$ の係数は $p^d$ の倍数となり、割った後の還元は高々一次。
- $h=1$ は $q/s$ に $[Y^j]A V_< R^{q-1}$ を乗じたもの。ここで $2j<p$ なので同じ一次展開が使える。$A$ の定数項が法 $p$ で零であるため、残りの次数は $j-1$ 以下、$q$ の次数も $j-1$ 以下。従って全体で $j$ 以下。

外の因子は法 $p$ で1である。これで定理を得た。

## 5　実際の剰余と根

$p=13$ のとき、$r=5$ では $\delta_1=\delta_2=0,\ \delta_3=5$、$j=3,s=6$ となる。この場合 $\gamma=0$ なので二次相関の次数が下がる。$r=9$ では $j=2,s=3$。還元は次の通り。

| $r$ | $b$ | $m$ | $P_b(q)$ | $q$ の必要条件 |
|---|---|---|---|---|
|5|0|$5+39q$|$1$|なし（零点なし）|
|5|1|$18+39q$|$11$|なし（零点なし）|
|5|2|$31+39q$|$12+q$|$1\bmod13$|
|9|0|$9+26q$|$1$|なし（零点なし）|
|9|1|$22+26q$|$8+11q$|$4\bmod13$|

残る $r\ne0,-1$ は $j=1$ かつ $p\nmid L_r$ で全て非零。従って $13\nmid m(m+1)$ の整数零点があるなら
$$
 \boxed{m\equiv70\pmod{507}\quad\text{または}\quad m\equiv126\pmod{338}}
$$
の各進行列で高々1個である。

$p=43,r=3$ では $\delta_1=0$ だが $j=2,\ \gamma=0$ なので $P_0=35, P_1=33$ がともに定数単元となる。従って **$m\equiv3\bmod43$ の全てで非消滅**。$q=\lfloor(m-3)/86\rfloor$ とすると
$$
 \nu_{43}(L_m)=\nu_{43}((m-1)!)-q-\nu_{43}(q!).
$$
この法43の排除は第17稿でも得られている。ここでは一次係数が消える機構を一般式から取り出した。

$p=19,r=8$ は $p\mid L_r$ かつ $\delta_1=0$。$j=2,s=1$ で、$F_1$ は法19で14、$F_0/19$ は $15+12q+14\binom q2$。単純根は9と12である。さらに2差がともに零の大きな例 $p=509,r=56$ では $j=3,s=84,\gamma=252$ で
$$
 (P_0,P_1,P_2)=\left(47,\ 40+137q,\ 276+96q+421\binom q2\right).
$$
根はそれぞれ空集合、$\{22\}$、$\{293,358\}$ で全て単純。従ってこの剰余全体で整数零点は高々3個となる。

## 6　再現と限界

Python 3.10 以上、標準ライブラリのみ。assert を有効にして実行する。

~~~sh
python3 -B check.py | diff -u check.txt -
python3 -B exceptional.py | diff -u exceptional.txt -
~~~

check.py は連結の一次係数を $p^2$ での差分から計算し、標本の最高階前進差分との恒等式を確認する。exceptional.py は11〜103の全素数、全ての $1\le r\le p-2$ に適用し、単純根の個数を集計する。定数単元で $j=1$ の行は表示を省く。出力の Newton 列は $\binom qi$ の係数を $i=0$ から順に並べる。

標本には第11稿の $z_0=1,\ d z_d=f(m-d)\sum_{i<d}K_{d-i}z_i$ から $T_m=[x^m]\beta z$ を用いる。$z_d$ は $p^{\nu_p(d!)}$ 倍して保持し、割るのは $d$ の単元部分だけ。最後に余分な $p^{\nu_p((m-1)!)-q-\nu_p(q!)}$ を厳密に取り除く。その分だけガード桁を足す。コードは $W,V,K,\beta,N_i$ から作り直し、保存済みの素数表は入力しない。

小さい素数の例外数を有限の整数で抑えたが、各 $p$ 進根が普通の非負整数かどうかは決まらない。有限個の合同式だけでは $P\mid m(m+1)$ の全域も残る。この結果は全次数の非消滅証明ではない。

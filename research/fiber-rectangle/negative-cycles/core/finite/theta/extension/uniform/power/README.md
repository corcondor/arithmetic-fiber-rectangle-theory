# ずらしを増やして六差消滅を同時に強制する

2026年12月31日。柴原勇太（corcondor）の原案による AI 共同研究。未査読。

[前稿の同時条件](../../correlations/README.md) では代表を二つ固定した。ここでは反例の添字とともに代表を増やす。一つの代表で第五の差が残っても、別の多くの代表では六差全てが消える必要がある。この節の虚二次体は反例に依存してよい。固定した体を使う前稿とは量化が異なる。

## 1　例外素数の積に対する有限の不等式

$L_m=L_{\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5}$ とし、$L_m=0$ を仮定する。$k\ge1$、$A=\operatorname{lcm}(1,\ldots,k)$ とし、$R< m$ と $Y\ge\max(R+1,3k,A)$ を正整数とする。

$$
\mathcal U=\{u:1\le u\le R,\ u\equiv m\pmod A,\ L_u\ne0\}.
$$

$u\in\mathcal U$ の各行について

$$
H_u=\prod_{\substack{p>Y,\ p\mid m-u\\
\delta_1(p,u)=\cdots=\delta_k(p,u)=0}}
p^{\nu_p(m-u)} .
$$

積は素数にわたり、空積は1。$\delta_i(p,u)=[x^{ip}]U(u)-[x^i]U(u)\bmod p$ は既稿の通常の差。$\pi(X)$ は $X$ 以下の素数の個数。

**命題。** $\mathcal U$ から高々 $\pi(Y)$ 行を除けば、残り全てで

$$
\boxed{H_u\ge\frac{m-R}{R^{\pi(R+1)}|L_u|}.}
\tag{1}
$$

異なる行の $H_u$ は互いに素である。$p\mid H_u$ なら

$$
\boxed{p^{\,A-\lfloor A/(k+1)\rfloor}\mid L_{Ap+u}.}
\tag{2}
$$

**証明。** $p>Y,\ p\mid m-u$ とする。第 $j$ 差が最初の非零差で $j\le k$ なら、$j\mid A,\ p>A$ なので $q=(m-u)/(jp)$ は正整数である。[局所補間定理](../../moments/README.md) を $b=0$ に適用できる。規格化は

$$
T_n=\frac{L_n}{4^{n-1}(n-1)!(n+1)},\qquad
F_0(q)=p^q q!\,s^{-q}T_{u+jpq},\qquad
s\equiv 2u^2(u+1)\delta_j(p,u)/j\pmod p .
$$

$F_0$ は整係数制限冪級数で、法 $p$ では係数ごとに定数 $T_u$ に還元される。したがって $F_0(q)-F_0(0)\in pq\mathbb Z_p$。左辺は $-T_u$ であり、$u\le p-2$ から

$$
\boxed{\nu_p(m-u)\le\nu_p(L_u).}
\tag{3}
$$

この評価は $p\mid L_u$ の場合も含む。従って $m-u$ のうち $p>Y$ で $H_u$ に含まれない素数冪の積は $|L_u|$ を割る。

小素数に対しては、各 $p\le Y$ ごとに $\nu_p(m-u)$ が最大の行を一つ除く。同率なら任意の一つでよい。除く行の選択は全て初めの $\mathcal U$ に対して行う。残る行で $p^e\parallel m-u$、$e>0$ なら、選んだ行 $v$ との間で $p^e\mid v-u$。従って $p^e\le R-1$。残る小素数冪の積は $R^{\pi(R+1)}$ 以下で、(1) を得る。大きい素数が二行を割ることも同じ差の評価で不可能である。

(2) には[第14稿、式 (8) の積](../../../../fourteenth/sampling.md) を $n=Ap+u$ で使う。$p\nmid L_u$ を要する逆向きの議論は用いない。整係数因子以外は

$$
\exp\!\left(\sum_{i\ge1}R_i x^{ip}\right),
\qquad R_i=\frac{N_{ip}(n)-N_i(n)}{ip}\quad(1\le i\le A<p).
$$

$N_i(n)=2n^2(n+1)[x^i]U(n)$ は整係数多項式。$i\le k$ で $R_i$ は整、残りの $R_i$ の付値も $-1$ 以上である。使う項の重複度は全て $p$ 未満だから階乗からの損失はない。従って $T_n$ の係数抽出で失う桁は高々 $\lfloor A/(k+1)\rfloor$。$\nu_p((n-1)!)=A$ が (2) を与える。□

## 2　初項の大きさ

全ての $N\ge1$ で次が成り立つ。

$$
|L_N|\le (224 N)^{N-1}(N!)^2(5N/2)^3 .
\tag{4}
$$

特に非零のとき $\log|L_N|\le 3N\log N+O(N)$。対数は自然対数とする。

**証明。** $M_n=8^{n-1}(n!)^2$ とする。

$$
\sum_{i=1}^n M_i M_{n+1-i}/M_n
=\sum_{i=1}^n \frac{(n+1)^2}{\binom{n+1}{i}^2}\le5/2.
$$

$n\ge2$ では両端の和が2、内側の和が $4(n-2)/n^2$ 以下。$n=1$ でもよい。$W=\sum w_n x^n,\ V=WW'=\sum v_i x^i$ とすると

$$
w_1=1,\quad w_n=\sum_{1\le i<n}(1-2i)v_iw_{n-i},\qquad
v_i=\frac{i+1}2\sum_{a=1}^i w_aw_{i+1-a}.
$$

帰納的に $|w_i|\le M_i$ が $i< n$ で成り立つと $|v_i|\le 5(i+1)M_i/4$。よって

$$
\frac{|w_n|}{M_n}\le \frac5{32}\sum_{i<n,\ i\ge1}
\frac{(2i-1)(i+1)}{\binom ni^2}\le\frac{25}{32}.
$$

最後に $(2i-1)(i+1)\le2n^2$ と最初の畳み込み評価を使った。

定数項のない級数を $x^{N+1}$ で切り、ノルム $\|b\|=\max_{1\le i\le N}|[x^i]b|/M_i$ を使う。$D=x\partial_x,\ K=W^3/x^2$ とすると畳み込み評価を繰り返して

$$
\|W\partial_x b\|\le(5N/2)\|b\|,\qquad
\|K\|\le25/4 .
$$

$P=D+2(D+1)KD^2$ について $1\le j< N$ なら $\|(D-j)b\|\le N\|b\|$ である。非対角部の第 $n\ge2$ 係数を $M_n$ で割った絶対値は

$$
\le2(n+1)\frac{25}{32}\sum_{1\le i<n}\frac{i^2}{\binom ni^2}\|b\|
\le\frac{125}{32}(n+1)\|b\|\le6N\|b\|.
$$

従って $\|P-j\|\le7N$。これを

$$
L_N=4^{N-1}[x^N]\prod_{j=1}^{N-1}(P-j)(W\partial_x)^3 W
$$

に入れると (4) となる。□

## 3　ほとんど全ての代表で六差消滅を要求する

$0< c<1/3$ を固定する。零点 $m$ が無限にあると仮定し、その上で

$$
R=\left\lfloor c\frac{\log m}{\log\log m}\right\rfloor,\qquad
A=o(\log R)
$$

とする。固定された $k$ は全て許される。$Y=R+1$ とする。このとき $1\le u\le R,\ u\equiv m\bmod A$ を満たす $R/A+O(1)$ 個の代表のうち、**高々 $O(R/\log R)$ 個を除く全て**で

$$
\boxed{H_u\ge m^{\,1-3c-o(1)}.}
\tag{5}
$$

実際、[尖点の稿の区間定理](../../../../cusp/README.md) が与える $L_u=0$ の個数は $O((\log(2R))^9\log\log(3R))$。この個数と $\pi(R+1)=O(R/\log R)$ が例外を抑える。$R^{\pi(R+1)}=\exp(O(R))$ と (4) を (1) に代入すればよい。最小の零点を調べる有限式 (1) では、初項が零の行を除くために区間定理を使う必要はない。

特に $k=6$ のとき、異なる行ごとに重ならない素数で $p^{52}\mid L_{60p+u}$ が必要であり、素数の数は少なくとも $(c/60-o(1))\log m/\log\log m$。$k=5$ でも $A=60$ なので、第六の差の消滅まで同じ代表で検査できる。

**素数をさらに大きく取る場合。** $0< d< c$ を固定し $Y=\lfloor d(\log m)/A\rfloor$ を使えば $Y>R+1$ であり、素数定理から $\pi(Y)=(d+o(1))\log m/(A\log\log m)$。よって少なくとも

$$
(c-d-o(1))\frac{\log m}{A\log\log m}
$$

個の行で、全ての素因数が $d(\log m)/A$ より大きい $H_u$ が (5) を満たす。素数定理の同値形 $\log\operatorname{lcm}(1,\ldots,k)\sim k$ から、例えば固定した $0< \epsilon<1$ に対し $k=\lfloor(1-\epsilon)\log\log\log m\rfloor$ と増やしても $A=o(\log R)$ である。

## 4　同時の二次指標と限界

有限の各 $m$ で、残った全ての $H_u$ の全素因数を同時に惰性とし、全ての $p\le Y$ を分解させる虚二次体を構成できる。奇素数ごとに $D$ の非零剰余を選んで Legendre 記号 $(D/p)$ が順に $-1,+1$ になるようにする。さらに $D\equiv1\bmod8$ とし、中国剰余定理で負の $D$ を取る。平方因子を除いても指定した符号は変わらず、$\mathbb Q(\sqrt D)$ が求める体である。未使用の奇素数で独立に分解型を指定できるので、このような体は無限にある。これは素数を得た後に体を選ぶ構成である。各素数が $m-u$ を奇数乗で割ること、または $p\nmid L_u$ であることはここからは従わない。

全次数非消滅のための一つの十分条件を記す。$E_k(m;Y,R)$ を、$1\le u\le R$、$p>Y$、$\delta_1(p,u)=\cdots=\delta_k(p,u)=0$ を満たす組のうち、$p\le m$ までのものとする。反例では、これらの組から少なくとも上の行数に等しい個数を、行も素数も重複しないように選べる必要がある。その最大個数を $\mathcal U$ の大きさから $\pi(Y)$ を引いた数より小さく抑え、さらに (1) の右辺が全行で1より大きいと示せれば、その $m$ は排除できる。このような一様上界は未証明である。

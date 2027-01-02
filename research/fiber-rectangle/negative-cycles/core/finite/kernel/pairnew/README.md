# 元のパラメータに関する双対積と、共鳴の根の付値

2026年12月31日。柴原勇太（corcondor）原案、AI 共同研究。未査読、Lean 未形式化。

[双対積](../symbolp/README.md) ｜ [元の初期値](../dual/curvature.md) ｜ [一変数の補間](../../theta/extension/moments/README.md) ｜ [検算](check.py) ｜ [結果](check.txt)

## 1　結論

$W=x+W^2 W'-2xW(WW')',\ V=WW',\ D=x\partial_x,\ K=W^3/x^2$ とする。$B=(W\partial_x)^3 W$ を固定し

$$
P_\alpha=D+2(D+1)KD(D+\alpha),\qquad
T_m(\alpha)=\frac{[x^m]\prod_{j=1}^{m-1}(P_\alpha-j)B}{(m-1)!(m+1)}
$$

と置く。$T_m(0)=L_{G_m}/(4^{m-1}(m-1)!(m+1))$ であり、$T_m(\alpha)=0$ が $(P_\alpha-m)Y=B$ の正則な形式解の存在と同値である。$\alpha$ と同時に初期値を変更すると以下の問題とは異なる。

$p$ は素数、$1\le r\le p-2$、$p\nmid L_{G_r}$。元の曲率差 $\delta_j$ の最初の非零番号を $k$ とする。以下 $k\ge2,\ p>3k$ を仮定する。[双対積の第3節](../symbolp/README.md)で $(r,\alpha)=(r,0)$ とした二つの列を $v_i,w_i$、$f=2r^2(r+1)$ と書く。

$$
\lambda=-f\sum_{i=1}^{p-1}\frac{2(r+i)(r+i+1)}i v_i w_{p-i},\qquad
\mu=-f\sum_{i=1}^{p-1}\frac{2(r+i)(3(r+i)+2)}i v_i w_{p-i}. \tag{1}
$$

ここでは $\lambda\ne0\bmod p$ を仮定する。$\lambda$ は $\alpha$ に関する単純根の判定、$\mu$ は添字の一次変分である。$m=r+ap,\ a=kq+b,\ 0\le b< k,\ q\ge0$。

**定理1。** $T_m(\alpha)$ の根を $\overline{\mathbb Q}_p$ で重複込みに数える。$v=\nu_p,\ v(0)=+\infty$ とする。

| 領域 | 根の個数 |
|---|---:|
| $v(\alpha)>0$ | $a$ |
| $v(\alpha)\ge1$ | $b$ |
| $1-1/k\le v(\alpha)\le1-1/k+1/(p-k+1)$ | $kq$ |
| $v(\alpha)=1-1/k$ | $k\lfloor(a\bmod p)/k\rfloor$ |

さらに $0< v(\alpha)<1$ での根の付値を全て決められる。$0\le t\le q,\ e=a-kt$ として点

$$
\left(e,-e-t-v(e!)-v(t!)\right) \tag{2}
$$

の下側凸包を取る。辺ごとに傾きの符号を反転した値が、水平方向の長さに等しい回数だけ現れる。特に $b=0$ で元の評価は非零である。この場合の非消滅自体は[第14稿](../../fourteenth/sampling.md)でも得られる。

**定理2。** $s\equiv f\delta_k/k\bmod p$ なる固定整数を選ぶ。元の添字とパラメータの二変数

$$
F_b(q,z)=p^q q! s^{-q} T_{r+p(kq+b)}(pz)
$$

は $\mathbb Z_p^2$ に整係数制限冪級数として補間できる。法 $p$ で全次数 $b$ の多項式になり、その最高斉次部分は

$$
\boxed{\displaystyle \frac{T_r(0)}{b!}(\gamma q+\lambda z)^b,\qquad
\gamma=k\mu+\frac{f\delta_{k+1}}{(k+1)s}.} \tag{3}
$$

従って $b=1$ では全ての $q\in\mathbb Z_p$ でただ一つの $z=z(q)\in\mathbb Z_p$ が零点となる。$\gamma\ne0$ なら $z$ は等距離全単射で、元の評価が零となる $q\in\mathbb Z_{\ge0}$ は高々一つ。これは $z(q)=0$ が非負整数で起こるかどうかまで決定するものではない。

**系（作用素の変分で共鳴が消えない次数）。** 定理2の仮定の下で、$\alpha$ に関する通常の $b$ 階微分について

$$
p^{q+b}q!\,s^{-q}T_m^{(b)}(0)\equiv T_r(0)\lambda^b\not\equiv0\pmod p,
\qquad
v(T_m^{(b)}(0))=-q-v(q!)-b.
$$

これは (3) の $z^b$ の係数を読むだけである。従って $(P_\varepsilon-m)Y=B$ は $(\mathbb Q[\varepsilon]/(\varepsilon^{b+1}))[[x]]$ に解を持たない。
実際、係数環をこの環に拡大しても、$x^i$ 上の対角項 $i-m$ は $i\ne m$ で可逆である。次数 $m$ の左固有汎関数は $x^m$ に値1を取るように規格化すると、$B$ には $(m+1)T_m(\varepsilon)$ を返す。従ってこの量が零であることが必要十分だが、$\varepsilon^b$ 係数は消えない。特に $k=2$ では全添字 $m=r+ap$ でこの方程式は $\varepsilon^2=0$ の環上に解を持たない。仮に $T_m(0)=0$ なら、その解は作用素の一次変分に沿って持ち上がらず、パラメータの零点は単純である。

## 2　双対な二列から微分を読む

$f_\alpha(y)=2y(y+1)(y+\alpha)$。変数 $t,\alpha$ に対し

$$
A=f_\alpha(t),\quad \phi(y)=\frac{f_\alpha(t-y)-A}y,\quad
U=KG,\quad G=1+\phi(D+AU)U,\quad N_i(t,\alpha)=[x^i]AU.
$$

$N_i$ は整数係数多項式。$\delta_j=[x^{jp}]U(r,0)-[x^j]U(r,0)\bmod p$ とする。$J=x/K$、

$$
C(t,\alpha,X)_{ij}=\sum_{n\ge0}J_{1+i-j+np}X^n+
\mathbf{1}_{i=j}f_\alpha(t+j)/j\qquad(1\le i,j\le p-1)
$$

とする。ここで $J_i=[x^i]J$ は $i<0$ で零、$X=x^p$。標数 $p$ で $t,\alpha$ を不定元に保ったまま

$$
A\det C(t,\alpha,0)=N_p(t,\alpha)-A^p .\tag{4}
$$

実際に $-D-Kf_\alpha(t+D)$ を基底 $1,x,\ldots,x^{p-1}$ で取る。左から $K^{-1}$ を掛け第0列を展開すれば行列式は $K^p A\det C$。この形なら $x^t$ という基底変換は不要である。一方、積の $x^0$ 成分（$X$ の級数）を取る双対性による随伴は $D-f_\alpha(t-D)K$。[第13稿の第1節](../../thirteenth/curvature.md) の右除算でこの作用素と乗算 $G$ の合成は、単位行列に次数を上げる作用を加えた作用素と $D-AU$ の合成となる。$G$ も定数項1なので行列式の $X$ 一次項は $D-AU$ と同じである。これは $(D-AU)^p-(D-AU)=AU-D^{p-1}(AU)-(AU)^p$ の $X$ 一次項となり (4) を得る。

$(t,\alpha)=(r,0)$ で $\delta_1=0$ だから $\det C=0$。随伴行列は $-v(w_{p-i})_{i=1}^{p-1}^{\mathsf T}$（両方を列と見る）。(4) を微分して

$$
(\partial_\alpha N_p,\partial_t N_p)(r,0)=(\lambda,\mu)\quad\bmod p
$$

が分かる。先に $A^p=A$ と置くと微分の情報を失う。同じ二列が

$$
\delta_2=-[x^{2p+1}]J(x)\left(\sum v_ix^i\right)\left(\sum w_ix^i\right)
$$

も与える。従って $k=2$ か否かと、この二つの微分を同時に判定できる。

## 3　補間と内側の根

$\beta=(W^2 V'-V^2/2)/x$ とする。[初期値の稿](../dual/curvature.md) の逆向きの式から

$$
T_m(\alpha)=[x^m]\beta G(m,\alpha)\exp\sum_{i\ge1}\frac{N_i(m,\alpha)}i x^i .
$$

$\mathcal A(x)=\exp\sum_{d\ge0}x^{p^d}/p^d$ を整な Artin–Hasse 級数、$j^\circ=j/p^{v(j)}$ とする。固定した $(r,0)$ の指数を用い

$$
H=\beta G(m,\alpha)
\prod_{p\nmid i}\mathcal A(x^i)^{N_i(r,0)/i}
\exp\sum_{p\nmid i}\frac{N_i(m,\alpha)-N_i(r,0)}i x^i,\qquad
a_j=\frac{N_{jp}(m,\alpha)-N_{j^\circ}(r,0)}j .
$$

$H_*(Y)=\sum_{i\ge0}[x^{r+pi}]H\cdot Y^i$ とすれば

$$
T_m(\alpha)=[Y^a] H_*(Y)\exp\sum_{j\ge1}a_j Y^j/p.\tag{5}
$$

$\alpha=pz$ とすると $H_*$ は各次数で $q,z$ の整係数多項式、法 $p$ で $q,z$ に依存せず、$H_*(0)\equiv T_r(0)$。これは $H$ の最後の指数の全係数が $p$ の倍数であることと $r< p$ による。

$V_{<}=\exp\sum_{1\le i< k}a_iY^i/p,\ R=1+\sum_{d\ge1}(a_{k+d}/a_k)Y^d$ と置く。[一変数の稿](../../theta/extension/moments/README.md)の式 (1) と同じく

$$
F_b=(a_k/s)^q\sum_{h\ge0} p^h q_{\underline h}a_k^{-h}
[Y^{b+kh}]H_* V_{<} R^{q-h}.
$$

$\alpha$ の変動も $p$ の倍数なので $a_k/s\equiv1$、$i< k$ で $a_i/p$ は整係数である。二項展開で外の因子は収束し還元は1。$c=1/(p-1),\ \theta=(1+c)/(p-k)$ とすると係数ごとの付値は和の第 $h$ 項で $h-(b+kh)\theta$ 以上。実際 $R-1$ の次数 $d$ の損失は $v(k+d)$ 以下で、これが $l\ge1$ なら $d\ge p^l-k\ge l(p-k)$。階乗一因子あたりの損失 $c$ も含めて次数当たり $\theta$ 以内であり、$V_{<}$ も同じ評価となる。$2k\theta<1$ なので制限冪級数に収束し還元には $h=0$ のみが残る。

法 $p$、次数 $b$ までで $R$ は $q,z$ に依存せず、$i< k$ で

$$
a_i/p\equiv\frac{N_{ip}(r,0)-N_i(r,0)}{ip}
+\frac{(kq+b)\partial_tN_{ip}(r,0)+z\partial_\alpha N_{ip}(r,0)}i .
$$

$V_{<} R^q$ の対数は $q,z$ に関し高々一次、$Y$ 一次項の変数部分は $\gamma q+\lambda z$（$b>0$ で使う）。従って (3) を得る。$b=1$ では $z$ 係数が単元であり、他の変数を固定して根を法 $p$ から逐次一意に持ち上げられる。$\gamma$ も単元なら $q$ にも同じことができ、二つの零点間で各変数の差商が単元なので等距離である。

任意の固定非負整数 $q$ で $F_b(q,z)$ は $z$ の多項式であり、還元次数は $b$。従って整な $z$ の根は重複込みで $b$ 個。これは分解体上で一次因子ごとに係数の最大絶対値を1にして還元すれば分かる。

## 4　外側の全ての根を数える

最初に大きい円板での個数を決める。

$$
p^{a+v(a!)} T_m(\alpha)\equiv
\frac{T_r(\alpha)}{a!/p^{v(a!)}}\,
\big(f_\alpha(r)\det C(r,\alpha,0)\big)^a\pmod p .\tag{6}
$$

実際、$D+K f_\alpha(D)$ の初期値 $\beta$ を使って、$m$ に至る増加経路で $T_m$ を計算する。先頭 $i$ の係数は $[x^i]\beta$、$i$ から $l>i$ の辺に $K_{l-i}f_\alpha(i)/(m-i)$ を付ける。これは対角の違う下三角行列の左固有行の後退代入である。分母の $p$ 因子を全て使うには $r,r+p,\ldots,r+(a-1)p$ を全て通る必要がある。その分母の積は $p^a a!$。残りの係数を法 $p$ にすると、最初の $r$ までが $T_r$。各長さ $p$ の区間では始点因子 $f_\alpha(r)$ を取り除くと経路和は、$y_1=1$、

$$
y_j=K_j-\sum_{i=1}^{j-1}K_{j-i}\frac{f_\alpha(r+i)}{i}y_i
\quad(2\le j\le p)
$$

の $y_p$ である。左辺の級数に $J=x/K$ を掛ければ [双対積の式 (4)](../symbolp/README.md)の漸化式になる。よって $y_p=\det C(r,\alpha,0)$。これで (6) が多項式の合同として成立する。(4) と $\lambda\ne0$ により右辺の $\alpha=0$ での位数は $a$。従って正の付値の根はちょうど $a$ 個となる。

次に $1/(p-1)< w<1-1/(p-k)$ で $u=1-w$ とし、$\alpha$ の多項式を重み付き付値

$$
v_w\left(\sum c_i\alpha^i\right)=\min_i\{v(c_i)+iw\}
$$

で測る。$q,b$ は固定する。(5) において $H_*$ の全ての係数の付値は非負で、$Y^0$ 成分の最低項は $T_r(0)\bmod p$。実際 $H$ の最後の指数の中の係数は付値が $w$ 以上で、階乗の損失を引いても正となる。さらに $a_1$ の唯一の最低項は $\lambda\alpha$（係数は法 $p$ で表示）、$a_k$ の唯一の最低項は $s$。$1< j< k$ では $v_w(a_j)\ge w$、$j>k$ では $v_w(a_j)\ge-v(j)$。

指数の項を選んだ重複度を $n_j$ とし、$t=\sum_{j\ge k}n_j,\ e=a-kt$ とする。指数と階乗による付値の損失は高々

$$
u\sum_{j<k}n_j+t+\sum_{j>k}v(j)n_j+\sum_jv(n_j!)
\le ue+t+v(e!)+v(t!).
$$

実際 $e$ は $\sum_{j< k} j n_j+\sum_{j>k}(j-k)n_j$ と $H_*$ で選んだ次数との和。$j>k$ では $(j-k)u>v(j)$ である。$p\mid j$ なら $j-k\ge p^{v(j)}-k\ge(p-k)v(j)$ を用いた。階乗は二群に分けて多項係数の整性を使えばよい。

等号となる可能性は $H_*$ の定数項と $n_1=e,\ n_k=t$ の組合せだけで、実際その最低項は

$$
T_r(0)\frac{(\lambda\alpha)^e s^t}{p^{e+t}e!t!}
$$

である。異なる $t$ は $\alpha$ の次数が異なるため最低項同士は打ち消さない。従ってこの開区間全体で

$$
v_w(T_m)=\min_{0\le t\le q}\{(w-1)e-t-v(e!)-v(t!)\}.\tag{7}
$$

$u>1/k$ では $t=0$ が一意に最小である。$e!t!$ が $a!$ を割るからである。$u=1/k$ で $t=0$ と同点になるのは $v(a!)=v((a-kt)!)+v(t!)$ のときであり、これは $kt\le a\bmod p$ と同値である。実際 $t< p$ では $a-kt+1,\ldots,a$ に $p$ の倍数を含まない条件であり、$t\ge p$ では $v((kt)!)>v(t!)$ である。

反対端では $u<1/k-1/(p-k+1)$ なら $t=q$ が一意に最小となる。実際 $t=q-h,\ h\ge1$ では

$$
v((b+kh)!)\le kh/(p-k+1).
$$

$b+kh< p$ では明らか。$b=0$ では $kh/(p-1)$ を使う。その他では $(b+kh-1)/(p-1)\le kh/(p-b)$ による。このため $kuh+v((b+kh)!)< h$ が成り立つ。$p>3k$ より $1/(p-k)<1/k-1/(p-k+1)$ なので、両端とも (7) の範囲に含められる。

付値 $w$ での根の個数は $v_w(T_m)$ の左右の傾きの差に等しい。これは各一次因子 $\alpha-\alpha_0$ の寄与が $\min(w,v(\alpha_0))$ であることによる。従って上の区間内だけで $a-b=kq$ 個を数え、(6) と第3節から他に $0< v<1$ の根はない。定理1が従う。□

### 大きな既約因子が現れる無限系列

さらに $k\mid p-1,\ n=p^d,\ a=kn,\ d\ge0$ とする。このとき正の付値を持つ $kn$ 個の根の付値は全て

$$
\frac{k-1}{kn}\left(n+\frac{n-1}{p-1}\right)
$$

に等しい。実際、(2) の縦座標は $s_p$ を $p$ 進桁和として

$$
-\frac{p(e+t)}{p-1}+\frac{s_p(e)+s_p(t)}{p-1}.
$$

右辺の第1項は $e$ の一次式。桁和の和は $t=0,n$ で順に $k,1$ である。中間では $e>0$ かつ $s_p(e)\equiv e\equiv0\bmod k$ なので和は $k+1$ 以上。従って辺は一本である。

この付値の既約分母は $kn/\gcd(k,d+1)$ となる。実際、括弧内は $p$ と互いに素で法 $k$ で $1+d$ に等しい。特に $\gcd(k,d+1)=1$ なら、正の付値を持つ根は全て単純で、$\mathbb Q_p$ 上のただ一つの次数 $kn$ の既約因子をなす。共役根の付値は等しく、その積の付値は整数だからである。例えば $k=2$ なら全ての偶数 $d$ が使える。ここでは元の $\alpha=0$ は根でないが、同じ初期値を持つ方程式の可解な代数的パラメータの次数は無限に大きくなる。

## 5　元の評価への適用

[検算](check.py)は既稿の整数畳み込みを再利用し、$K$ から左右の解を別々に構成する。$J$ を級数の逆元として取り、双対積と (1) を計算する。次いで元の $P_\alpha$ から直接 $F_b$ の低次数標本を計算する。経路の到着点 $i$ で既に通り得た共鳴点 $r+jp< i$ の個数だけ $p$ を掛けて保存する。標本で $a< p$ なので各点の分母の $p$ 因子は一つ。$F_b$ の全次数上界から、これで法 $p$ の多項式全体を決定できる。

### 11 で割ったときの九つの剰余をまとめた結論

$$
\boxed{\quad 11\nmid m(m+1)\quad\Longrightarrow\quad
\operatorname{ord}_{\alpha=0}T_m(\alpha)\le1.\quad}
$$

[第11稿](../../eleventh/exception.md)の整数零点が高々一つという結論に加えて、その候補では初期値を変えずに作用素を一次だけ動かすと、共鳴方程式の形式解は持ち上がらないことが分かる。

実際、$p=11,\ r=1,\ldots,9$ の順に (6) を $a=0,1$ で使うと、法11で

$$
\begin{aligned}
(T_r(0))_r&=(6,8,8,9,6,8,2,3,5),\\
(\det C(r,0,0))_r&=(5,2,8,2,9,0,5,1,3).
\end{aligned}
$$

(6) 自体は $k,\lambda$ の仮定を使っていない。従って $r\ne6$ では全ての $a$ で定数項が非零である。$r=6$ では双対積から

$$
\delta_2=6,\quad k=2,\quad\lambda=2,\quad\mu=8,\quad s=5,\qquad
F_0\equiv8,\qquad F_1(q,z)\equiv7+5q+5z\pmod{11}.
$$

従って $m=6+22q$ なら $T_m(0)\ne0$ である。$m=17+22q$ では全ての非負整数 $q$ に対して

$$
11^{q+1}q!\,5^{-q} T_m'(0)\equiv5\pmod{11},
\qquad v_{11}(T_m'(0))=-q-1-v_{11}(q!).
$$

この系列で $\alpha=11z$ に入る根はただ一つで、$q\mapsto z$ は等距離全単射である。よって $T_m(0)$ に整数添字の零点があれば $q\equiv3\bmod11$ を満たし、$\alpha$ に関し単純である。九剰余での結論は定数項と一次項が同時に消えないことであり、例えば $T_1=1/2$ は一次項が零となる。

### 元の二行 $r=2,1$ の例

| $(p,r)$ | $k$ | $\lambda$ | $F_1(q,z)\bmod p$ |
|---|---:|---:|---|
| $(443,2)$ | 2 | 68 | $62+42q+239z$ |
| $(9043,1)$ | 2 | 3595 | $2375+1536q+6319z$ |

従ってこの二行の全ての $m=r+ap$ で、偶数 $a$ なら元の評価は非零。奇数 $a=2q+1$ では、各行につき整数零点は高々一つであり、その場合には順に

$$
m\equiv92589\pmod{392498},\qquad m\equiv156398686\pmod{163551698}
$$

が必要になる。より正確には $z=0$ に対応するただ一つの $q_0\in\mathbb Z_p$ に対し、全ての非負整数 $q$ で

$$
v(L_{G_m})=v((m-1)!)-q-v(q!)+v(q-q_0).
$$

これは $F_1(q,0)$ の差商が単元となることから従う。両素数とも $\chi(p)=(p/167)(p/193)=+1$ である。惰性素数に対する一般の二差条件をこの二例から推論することはできない。

二差がともに消える例 $(p,r)=(13,5)$ では $k=3,\lambda=5$。第3差 $5$ は[第13稿](../../thirteenth/curvature.md)を使用し、検算では独立に $F_0(1,0)=F_0(0,0)\bmod13$ を照合する。

$$
F_1(q,z)\equiv11+5z,\qquad
F_2(q,z)\equiv12+q+6z^2\pmod{13}.
$$

ここで $q$ 方向の一次の連結項 $\gamma$ は消えている。$F_2$ では全ての $z\in\mathbb Z_{13}$ に対し $q$ は一意に持ち上がり、逆に固定した $q$ で $\alpha=13z$ に入る根は代数閉包上で二つ。これで双対積の消失とパラメータ方向の単純性が共存し得ることが分かる。

**未解決部分。** 元の添字が $r+p(kq+b)$ で $b>0$ のとき、残る $b$ 個の近い根が厳密に $\alpha=0$ を避けるかが問題になる。特に $k=3$ なら、偶数 $a$ でも $b=1,2$ が起こる。$\lambda$ の単元性を全ての対象素数で証明したわけでもない。全正整数での局所加法群の出現は未証明である。

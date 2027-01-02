# テータ関数一つから、有限スピンのトンネル差と負閉路差を読む

2026年12月31日。柴原勇太（corcondor）の原案に基づく AI 共同研究の補遺。未査読。以下は既稿の反転経路和に対し、新たな補助変数を導入した恒等式である。実際に磁場のほかに物理的な温度や空間周期を変える操作は仮定しない。

## 1　どの経路を使うか

[第III部](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/c135cc50bd30e02ea2ea50900a29c4c464f92fc2/research/fiber-rectangle/negative-cycles/core/soliton.tex) の §§5,9,16,20–23 に合わせ、$h=2a\ge4$、$N>2h$ は奇数。$h$ 行 $N$ 列の符号表 $T,T'$ は各行和が $-1$ で、一行をどれでも消した後は列の多重集合が一致し、全体では異なるものとする。行群の辺は負、列群の辺は正、交差辺の符号は表の通りとする。$\Delta$ は $T$ 側から $T'$ 側を引く演算、$b_k$ は回転と反転を除いた負の単純 $k$ 閉路数である。

等結合の横磁場イジング模型

$$
H/J=-\sum_{i<j}\sigma_{ij}Z_iZ_j-g\sum_i X_i^{\rm spin},\quad
(E_1-E_0)/J=\gamma_N g^N+O_N(g^{N+1})
$$

の最短反転経路を考える。$s$ は和が零となる行スピンの一様標本、$\pi$ は列の一様順列、$U_t$ は平均1の指数変数とし、全て独立。電荷 $v_j$、累積電荷 $S_t$、内部座標の線形結合 $X$ を

$$
v_j=s\cdot T_{\cdot j},\quad
S_t=\sum_{j=1}^t v_{\pi(j)},\quad
D_t=t(N-t),\quad X=\sum_{t=1}^{N-1} S_t U_t/D_t
$$

と置く。$X$ は第III部の相対位置の規約によって $W/N$ またはその反数で、分布は対称である。以下 $F$ 自体を二表の差とする。

$$
F(z)=\Delta\mathbb E e^{-zX}
=\Delta\mathbb E_{s,\pi}\prod_{t<N}\frac{D_t}{D_t+zS_t}
=\sum_{k\ge1} c_{2k}z^{2k},\qquad
F(1)=\frac{\Delta\gamma_N}{A_N},\quad
A_N=\frac{N}{2^{N-1}(N-1)!}.
$$

$\sum_jv_j=0$ より $|S_t|/D_t\le h/\lceil N/2\rceil<1$。従って $F$ は偶有理関数で、原点の展開の収束半径は1より大きい。$z=1$ で弱磁場の分裂係数を与える。行スピンの射影が結合比で変わり得るため、$z$ の一般値での物理的な分裂をこの均等平均と同一視しない。

## 2　Jacobi の積からの完全な抽出公式

$\tau$ は上半平面、$q=e^{2\pi i\tau}$、$u$ は実数とする。Jacobi の奇テータ関数の nome は $e^{\pi i\tau}$ である。次の量を導入する。

$$
\mathcal K(u,\tau)=\Delta\mathbb E
\log\frac{\vartheta_1(uX/2\mid\tau)}
{\sin(uX/2)\vartheta_1'(0\mid\tau)}.
$$

プライムは第1変数での微分。正弦が零なら連続値を取る。対数は $q=0$ の値が零の枝を用いる。

[DLMF 20.5.1](https://dlmf.nist.gov/20.5#E1) により対数の中身は

$$
\prod_{m\ge1}
\frac{(1-q^m e^{iuX})(1-q^m e^{-iuX})}{(1-q^m)^2}.
$$

対数展開は $|q|\le r<1$、実数 $u,X$ で絶対一様収束する。$X$ は全次数の絶対モーメントを持ち、固定回数の $u$ 微分にも $k$ の多項式と $|X|$ の固定べきが掛かるだけなので期待値との交換も可能。従って

$$
\boxed{[q^n]\mathcal K(u,\tau)=-2\sum_{k\mid n}\frac{F(iku)}{k}.}
\tag{1}
$$

**有限グラフでのトンネル差。** $[q^n]$ を取った後、右辺の有理関数で $u=-i/n$ へ延長する。$|k/n|\le1$ なので途中に極はない。

$$
D(n)=-\frac n2\left.([q^n]\mathcal K(u,\tau))\right|_{u=-i/n}
=\sum_{d\mid n}d F(1/d).
$$

よって

$$
\boxed{D(1)=\frac{\Delta\gamma_N}{A_N},\qquad
F(1/n)=\frac1n\sum_{d\mid n}\mu(d)D(n/d).}
\tag{2}
$$

右辺の $\mu$ は Möbius 関数。非有界な $X$ を含むテータ対数の期待値全体を複素 $u$ に拡張したとは主張しない。係数ごとの延長だけで十分である。

**素数ごとに閉路と量子を分離する。** 任意の素数 $p$ で

$$
D(p)=D(1)+p F(1/p)
=D(1)+\sum_{k\ge1}\frac{c_{2k}}{p^{2k-1}}.
\tag{3}
$$

第3節の通り $c_j=0$ が $0< j< h$ で成り立つ。従って $D(p)$ の極限は有限 $N$ でのトンネル差を規格化した値であり、$p^{h-1}(D(p)-D(1))$ の極限は $c_h$ である。さらに $p$ を全素数に限ってもこの展開の係数は順次一意に復元できる。ここで $p$ はフーリエ添字。$p$ 曲率や素数分布の仮定は使わない。

## 3　負閉路数の差を抽出する

$v$ の対称多項式 $\mathbb E_{\pi,U}X^h/h!$ に現れるべき和 $P_h=\sum_j v_j^h$ の係数を $\beta_{h,N}$ とする。$s$ の平均を取る前の多項式として、一般の $v$ に対して定義し、後で $P_1=0$ とすればよい。$h< N$ なのでべき和の単項式による展開は一意。$j< h$ の $P_j$ は各単項式で一行以上が使われず二表で一致する。次数 $h$ に達したときも差が残るのは $P_h$ だけである。第III部 §5 の式と、全ての行を一度ずつ使う項から

$$
\delta=\Delta\sum_j\prod_i T_{ij},\quad
\Delta b_{3a}=\frac{(h-1)!(a-1)!}{2}\delta,\qquad
\Delta P_h=(-1)^a h!\delta.
$$

これは各平衡 $s$ で成立する。結果として

$$
\boxed{
\lim_{\substack{p\to\infty\\p\ \mathrm{prime}}}
p^{h-1}\!\left(D(p)-\frac{\Delta\gamma_N}{A_N}\right)
=c_h=\frac{(-1)^a\,2h\,\beta_{h,N}}{(a-1)!}\Delta b_{3a}.}
\tag{4}
$$

[有限補正稿](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/c135cc50bd30e02ea2ea50900a29c4c464f92fc2/research/fiber-rectangle/negative-cycles/core/finite/correction.tex) の式 (1) では $N^h\beta_{h,N}\to\zeta(2a)/a$。よって固定 $h$ ごとに十分大きな $N$ では $\beta_{h,N}\ne0$。以下、全ての許容 $N$ でこの非零性を使うのは4行のみとする。

### 4行なら普遍定数は二つの試験電荷で決まる

$\mathfrak F(v;z)=\mathbb E_{\pi,U}e^{-zX}$ とする。リスト $v^{(1)}=(1,-1,0,\ldots,0)$、$v^{(2)}=(1,-1,1,-1,0,\ldots,0)$ を使うと

$$
\beta_{4,N}=\tfrac14[z^4](4\mathfrak F(v^{(1)};z)-\mathfrak F(v^{(2)};z)).
$$

実際 $P_1=0$ では $P_4,P_2^2$ しか現れず、両リストにおける値は $(2,4),(4,16)$ である。さらに [ordering 第16頁以降の八列不等式](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/c135cc50bd30e02ea2ea50900a29c4c464f92fc2/research/fiber-rectangle/negative-cycles/core/ordering/ordering.tex) を、正積の8列と負積の8列に共通の零電荷を補った組に使うと $N^4 F(z)>48 z^4$ が $0< z\le1$ で成り立つ。$z\downarrow0$ で $N^4c_4\ge48$。この組は $\Delta b_6=48$ だから $\beta_{4,N}\ge1/(8N^4)>0$。この一様下界については既稿の計算機援用証明に依存する。13スピンの例は以下の独立な有理数計算で足りる。


## 4　同じテータの微分から二つの CM 点と j を得る

$A_\ell(\tau)=[u^\ell]\mathcal K(u,\tau)$ と書く。ここでの $[u^\ell]$ は実変数 $u=0$ の微分を $\ell!$ で割る演算。無限の Taylor 級数の収束は必要ない。$\ell=2k\ge4$ について、式 (1) から

$$
A_\ell(\tau)=-2(-1)^k c_\ell\sum_{n\ge1}\sigma_{\ell-1}(n)q^n
=\frac{|B_\ell|}{\ell}c_\ell(1-E_\ell(\tau)).
\tag{5}
$$

$B_\ell$ は Bernoulli 数、$\sigma_j(n)=\sum_{d\mid n}d^j$、$E_\ell=1-(2\ell/B_\ell)\sum_{n\ge1}\sigma_{\ell-1}(n)q^n$ は正規化した Eisenstein 級数。標準的な変換則と判別式は [Zagier の講義第18–20頁](https://people.mpim-bonn.mpg.de/zagier/files/tex/ECMHirzebruchLecture/ECMHirzebruchLectureCorrected.pdf#page=18) を参照。

$\rho=(-1+\sqrt{-3})/2$ とする。$\tau\mapsto-1/\tau$ の固定点 $i$ で $i^\ell\ne1$ なら $E_\ell(i)=0$、$\tau\mapsto-1/(\tau+1)$ の固定点 $\rho$ で $(\rho+1)^\ell\ne1$ なら $E_\ell(\rho)=0$。従って $12\nmid\ell$ なら少なくとも一方が使える。特に

$$
\boxed{A_4(\rho)=\frac{c_4}{120}=\frac{\beta_{4,N}}{15}\Delta b_6
\quad(h=4),\qquad A_6(i)=\frac{c_6}{252}.}
$$

4行のときの式 (3) は次の二つの CM 点を含む形になる。

$$
\boxed{D(p)=\frac{\Delta\gamma_N}{A_N}
+\frac{120A_4(\rho)}{p^3}
+\frac{252A_6(i)}{p^5}+O_N(p^{-7}).}
\tag{6}
$$

すなわち最初の補正から負六角形の差、次の補正から六次モーメントの差を読む。$N$ はこの極限の間固定してある。

$c_4c_6\ne0$ なら

$$
U=1-\frac{A_4(\tau)}{A_4(\rho)},\qquad
V=1-\frac{A_6(\tau)}{A_6(i)}
$$

として

$$
\boxed{j(\tau)=1728\frac{U^3}{U^3-V^2}.}
\tag{7}
$$

これは $U=E_4,V=E_6$ から従う。個別の表のモーメントを使う場合も同じ導出ができ、非退化な $X$ ならその四次・六次モーメントは正である。ただし差を使う場合は分母が零でないことが必要である。

この操作は校正によってグラフ依存の係数を除き、普遍的な $j$ を復元している。グラフに特有の情報は $D(1)$、$A_4(\rho)$、$A_6(i)$ などに含まれる。式 (7) の $j-744$ の展開はムーンシャインの既知の級数になる。符号付きグラフ自体にモンスター群が作用するという結論はない。

## 5　13スピンでの厳密値

正積の8列または負積の8列に全負の1列を加える。$\Delta$ は正積側から負積側を引く演算。全ての平衡 $s$ で正積側の電荷は $\pm4$ が各1個と零が7個、負積側は $\pm2$ が各4個と零が1個である。負六角形数の差は $50320-50272=48$。このとき

$$
\begin{aligned}
D(1)&=\frac{1111311706387}{11237826600000},\\
\beta_{4,9}&=\frac{73177997993}{752781496320000},\\
A_4(\rho)&=\frac{73177997993}{235244217600000},\\
A_6(i)&=\frac{102181643927232997}{784294811709696000000}.
\end{aligned}
$$

式 (7) の分母に使う校正値は両方とも非零である。

付属の verify.py を Python 3.10 以上で、assert を有効にして python3 -B verify.py と実行する。検算は Python 標準ライブラリのみ。結果は verification.txt。以下を独立の方法で比較した。

1. 辺の符号から長さ3〜6の単純閉路を直接数える。
2. 電荷の多重集合を一つずつ減らす漸化式で $F(1)$ と $c_4,c_6$ を有理数計算し、二つの試験電荷から $\beta_{4,9}$ も計算する。
3. [DLMF 20.2.1](https://dlmf.nist.gov/20.2#E1) の正弦級数から $Y=e^{iuX}$ の Laurent 多項式としてテータの対数を $q^{16}$ まで計算する。実際、$\sin((2m+1)uX/2)/\sin(uX/2)=\sum_{r=-m}^{m}Y^r$。この多項式を使って (1)–(3) と (5) の係数を照合し、(7) の初項

$$
q j=1+744q+196884q^2+21493760q^3+864299970q^4+20245856256q^5+\cdots
$$

を確認する。CM 値自体の評価には (5) とモジュラー変換則を使った。有限の $q$ 切断で CM 値の正確な有理数を推測する操作は行っていない。


## 6　4行の CM 値の一様下界を計算機なしで証明する

さらに全ての $N\ge9$ で

$$
\boxed{\beta_{4,N}>\frac{1}{4N^4},\qquad
|A_4(\rho)|>\frac{|\Delta b_6|}{60N^4}.}
$$

第3節の八列不等式を経由する下界を強化する。これは四次微分に関する主張で、有限の $z$ における高次項までを含めた下界ではない。

**証明。** 独立指数変数を列ベクトル $e=(U_1,\ldots,U_{N-1})^t$ に並べる。$N$ 個の相対位置を順に、隣り合う差が $N U_i/(i(N-i))$、和が零となるよう置き、一様にラベルを振ったものを $x_1,\dots,x_N$ とする。$X$ は $-\sum_j v_j x_j/N$ と分布が一致する。$d_1=x_1-x_2,d_2=x_3-x_4$、$M_4=\mathbb E d_1^4$、$M_{22}=\mathbb E d_1^2d_2^2$ とすると、分布は各対の交換で不変だから第3節の試験電荷から

$$
48N^4\beta_{4,N}=M_4-3M_{22}.
$$

$V=N^{-1}\sum x_j^2,\ \mu=\mathbb E V,\ T=\mathbb E V^2,\ K=\mathbb E x_1^4$ と書く。$H_r=\sum_{i=1}^{N-1}i^{-r}$ とする。[ordering](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/c135cc50bd30e02ea2ea50900a29c4c464f92fc2/research/fiber-rectangle/negative-cycles/core/ordering/ordering.tex) 第18頁の一粒子母関数と非復元抽出の式から

$$
\mu=2H_2,\quad K=3\mu^2+12H_4,\qquad
M_4-3M_{22}=
\frac{2N^2}{(N-1)(N-2)(N-3)}
\big((N+1)K-3(N-1)T\big).
$$

実際、一粒子母関数は $\prod_{i< N}(1-z^2/i^2)^{-1}$。位置のリストを固定して $(x_i-x_j)^4$ を足すと $M_4=2N(K+3T)/(N-1)$ となる。$i,j$ 以外の順序対について二乗差の和は $2(N-2)(NV-x_i^2-x_j^2)-2(x_i+x_j)^2$ であり、これに $(x_i-x_j)^2$ を掛けて平均すれば上の差を得る。

ここで分散を直接抑える。位置を展開すると $V=e^tGe$、

$$
G_{ij}=\frac1{\max(i,j)(N-\min(i,j))},\quad
w_i=\sum_j G_{ij}+G_{ii},\quad \sum_i w_i=\mu .
$$

指数変数の中心化二次、三次、四次モーメントは $1,2,9$。$e$ を平均と中心化変数に分け、一次項の分散、二次項との共分散、二次項の分散を足すと

$$
T-\mu^2=4\sum_i w_i^2+2\sum_{ij}G_{ij}^2+2\sum_i G_{ii}^2.
$$

行和を評価するため $g(y)$ を

$$
g(y)=\int_0^1\int_0^1
\frac{-\log t}{1-t}\,t^{u y+(1-u)N-1}\,du\,dt
$$

とする。被積分関数は $y$ について凸で、整数 $i=1,\dots,N-1$ で $g(i)=\sum_{j=i}^{N-1}j^{-1}/(N-i)$。従って $w_i=g(i)+g(N-i)$ は両端で最大となり、$w_i\le (H_1+1)/(N-1)$。さらに $G_{ij}\le1/(N-1)$ だから

$$
T-\mu^2\le\frac{(4H_1+6)\mu}{N-1}.
$$

最後に $H_1\le49/18+(N-9)/9$、$H_4>1+1/16+1/81+1/256>107/100$、$\mu<10/3$ を使う。初めの上界は最初の8項と残り各項の $1/9$ から、最後の上界は $H_2\le\sum_{i=1}^8 i^{-2}+\int_8^\infty x^{-2}dx<5/3$ から従う。$2x^2-(4H_1+6)x$ は $0\le x\le10/3$ で減少するので

$$
\begin{aligned}
\frac{(N+1)K-3(N-1)T}{3}
&\ge 2\mu^2+4(N+1)H_4-(4H_1+6)\mu\\
&> \frac{200}{9}+\frac{107}{25}(N+1)
-\frac{10}{3}\left(\frac{98}{9}+\frac{4(N-9)}9+6\right)\\
&>2N-\frac{86}{9}
\ \ge \frac{2(N-1)(N-2)(N-3)}{N^2}.
\end{aligned}
$$

最後の狭義不等式は $N=9$ で左辺が $1178/135$、右辺が $76/9$ であり、左辺の傾きが2より大きいことから従う。以上で $M_4-3M_{22}>12$ を得る。□


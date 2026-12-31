# 辺の格子、零横磁場の温度、ムーンシャインの 2A・2B

ここでは前節の電荷とは異なる格子を使い、温度をモジュラー変数に結びつける。$q=e^{2\pi i\tau},Q=e^{\pi i\tau}$。$\vartheta_j$ の引数を省略すると零での値。$n$ 頂点、辺集合 $E$ の単純符号付きグラフとする。

## 1　偶数部分グラフからテータ級数へ

$\partial m$ は頂点ごとの接続辺の整数ラベルの和を表す。
$$
 \Theta_G^{\rm edge}=\sum_{\substack{m\in\mathbb Z^E\\\partial m\equiv0\bmod2}}
 Q^{\sum_e m_e^2}\prod_e\sigma_e^{m_e},\qquad
 W_G(x)=\sum_{F\subset E,\ \partial F=0\bmod2}
 x^{|F|}\prod_{e\in F}\sigma_e.
$$
各辺で整数ラベルを偶奇分解すると
$$
 \Theta_G^{\rm edge}=\vartheta_3(0\mid4\tau)^{|E|}
 W_G\left(\frac{\vartheta_2(0\mid4\tau)}{\vartheta_3(0\mid4\tau)}\right).
$$
$W_G(x)=2^{-n}\sum_s\prod_{ij\in E}(1+x\sigma_{ij}s_i s_j)$ はスピン和で奇数次数の項が消えるため。純虚数 $\tau$ で上の引数を $x=\tanh K$ と書くと
$$
 y=e^{-2K}=\frac{1-x}{1+x}=\frac{\vartheta_4(0\mid\tau)}{\vartheta_3(0\mid\tau)},\qquad
 \boxed{\Theta_G^{\rm edge}=2^{-n}\vartheta_3(0\mid\tau)^{|E|}e^{-K|E|}Z_G(K)} ,
$$
ただし $Z_G(K)=\sum_s e^{K\sum_{ij\in E}\sigma_{ij}s_i s_j}$。物理的には $K=\beta J$、横磁場は零。Jacobi 積で $y$ は $\prod_{j\ge1}((1-Q^{2j-1})/(1+Q^{2j-1}))^2$ となり、$Q$ が0から1へ動くと1から0まで狭義に減少する。従って全ての正の $K$ がただ一つの虚軸上の点に対応する。

完全グラフの場合 $S_d$ を単純 $d$ 閉路の符号和とすると
$$
 [Q^6]\Theta_G^{\rm edge}=64[x^6]W_G
 =64\left(S_6+\frac{S_3^2-\binom n3}{2}-2S_4\right).
$$
平方和6で $2^2+1+1$ 型は奇数辺が2本となるため不可能。残りは各辺に $\pm1$ を置く64通り。六辺の偶数部分グラフは単純6閉路か、辺を共有しない二三角形に一意分解できる。全ての異なる三角形対から辺共有の対を引き、後者は4閉路の対角線の選択に対応する。よって $\Delta b_3=\Delta b_4=0$ の同じ頂点数の比較で
$$
 \Delta b_6=-\tfrac1{128}[Q^6]\Delta\Theta^{\rm edge}.
$$
13スピンで $[x^6]W_+=3345,\ [x^6]W_-=3441$ から $-6144$ を得る。三角形対のテータ級数の $[q^{11}]$ とは別の抽出である。

## 2　同一の温度における二つの指標

電荷の積の比は4行なら $R_*=y^{-8k}$。また $\lambda=1-y^4$ だから
$$
 H=\frac{256y^4}{(1-y^4)^2}=\frac{64}{\sinh^2(4K)}
 =\left(\frac{\eta(\tau)}{\eta(2\tau)}\right)^{24},
 \quad j(\tau)=\frac{(H+256)^3}{H^2},\quad
 j(2\tau)=\frac{(H+16)^3}H .
$$
イータ関数は標準的な $q^{1/24}\prod_{n\ge1}(1-q^n)$ の規約。イータ商は $\vartheta_2=2\eta(2\tau)^2/\eta(\tau)$ と $\vartheta_2\vartheta_3\vartheta_4=2\eta^3$ より、二つの $j$ はラムダ表示と倍角公式より得る。モンスター群の McKay–Thompson 級数の規約では
$$
 T_{2B}=H+24,\qquad T_{2A}=H+24+4096/H,\qquad
 (T_{2A}-T_{2B})(T_{2B}-24)=4096 .
$$
従って $T_{2A}-T_{2B}=64\sinh^2(4K)$。これは温度の取り方が定める同一式であり、グラフに依存するのは対応する点における $\Theta_G^{\rm edge}$ である。

- $\tau=i$ では $K=\log2/8,\ H=512,\ (T_{2B},T_{2A})=(536,544),\ j=1728$。
- $\tau=i\sqrt2$ では $\lambda(\tau/2)=1-\lambda(\tau)$ と倍角公式から $\sqrt\lambda=(1-\sqrt\lambda)/(1+\sqrt\lambda)$。従って $\lambda=(\sqrt2-1)^2,\ H=3584+2560\sqrt2,\ j=8000$。さらに $j(2\tau)=26125000+18473000\sqrt2$。この値の非自明な共役 $26125000-18473000\sqrt2$ は、一頂点を共有する負三角形対の格子の $j$ に一致する。こちらはグラフの重なりから同じ判別式 $-32$ が現れることによる。

参照先は [DLMF §20.5](https://dlmf.nist.gov/20.5)、[§20.7](https://dlmf.nist.gov/20.7)、[Govindarajan の講義](https://www.icts.res.in/sites/default/files/GTACM16-2016-11-07-Suresh-Govindarajan_0.pdf#page=17)、[2A の記述](https://intlpress.com/api/bgcloud-front/resource/pdf/volume/1805799692283887617-1805799692283887617-fdc612418870461532aaafb426e57c55.pdf#page=55)。

## 3　13スピンの自由エネルギー交点はこの対応では CM 点にならない

[既稿の零横磁場の反転](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/c135cc50bd30e02ea2ea50900a29c4c464f92fc2/research/fiber-rectangle/negative-cycles/core/reversals/reversals.tex) の二表について、$d(s)$ を不満足辺の本数とする。各8192状態を整数で加えると
$$
 \Delta\sum_s y^{d(s)}
 =-2y^{24}(1-y^2)^6(1+y^2)(2+y^2)f(y^2),\quad
 f(u)=u^7+7u^6+4u^5+5u^4-u^2+u-1 .
$$
これは $e^{-78K}\Delta Z$ である。$f(0)<0<f(1)$ で、導関数は $0\le u\le1/2$ なら $1-2u\ge0$、$1/2\le u\le1$ なら $20u^3>2u$ を使うと正。唯一の正温度交点について、$u_0$ を根として
$$
 K_*=-\tfrac14\log u_0=0.1571099764551789\ldots,\qquad
 j_*=\frac{256(1-u_0^2+u_0^4)^3}{(1-u_0^2)^2u_0^4}=3120.418308649137\ldots .
$$
この $j_*$ は代数的整数で、最小多項式の分解体のガロア群は $S_7$ である。実際
$$
 P(X)=\frac1{4096}\operatorname{Res}_u\big(f(u),X(1-u^2)^2u^4-256(1-u^2+u^4)^3\big)
$$
はモニック整数係数7次式。全係数は results.txt に記載した。有限体上の既約分解は
$$
 \begin{array}{ll}
 3:& X^7-X^6-X^5+X^3+X^2-X-1,\\
 7:& (X^2-2X-2)(X^5+2X^4+3X^3+X^2+X-2).
 \end{array}
$$
重根がなく、前者で有理数上の既約性が従う。[Dedekind の定理](https://jmilne.org/math/CourseNotes/FTe6.pdf#page=101) によりガロア群には7巡回と、2巡回・5巡回の積が存在する。後者の5乗が互換。この互換を7巡回で共役すると、7が素数なので連結なグラフの辺に沿う互換を得て、全対称群を生成する。ところが CM 点の $j$ は虚二次体上アーベルな環類体に入り、その有理数上の正規閉包のガロア群は可解である。[虚数乗法の主定理](https://math.mit.edu/classes/18.783/2023/LectureNotes21.pdf) に反するため、この交点は CM 点でない。ここで非可解なのは $j_*$ の最小多項式のガロア群であり、温度の数値計算を妨げない。

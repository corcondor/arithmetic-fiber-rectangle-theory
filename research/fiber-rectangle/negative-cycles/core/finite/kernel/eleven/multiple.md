# 11 が m を割る側での初期値の公式と二つの無限系列

2026年12月31日。原案・研究課題は柴原勇太（corcondor）、AI 共同研究。未査読。

[隣の層の定理](README.md)と同じ $W,V,B,\beta,K,U,G,T_m$ を使う。$D=x\partial_x,\ Q=\partial_x W^3\partial_x=(D+1)KD,\ P=(1+2Q)D$。

## 1　例外の固有方程式による曲率計算の初期値

[第6稿](../../sixth/ternary.md)と[第7稿](../../seventh/eleven.md)の係数抽出に現れる $C=(1+2Q)^{-1}B$ について

$$
\boxed{5C=(2D+3)B=(3D+1)\left(\frac{V^2}{2x}\right)-D(V/x).} \tag{1}
$$

実際 $P_{3/2} B=B$ の両辺を2倍して $3B$ を足すと $(1+2Q)(2D+3)B=5B$ となる。第2の等号は $W'=V/W,\ V'=1/(2W)+(V-1)/(2x),\ B=W\partial_x(W\partial_x V)$ の代入である。[記号検算](../rigidity/check.py)も参照。

任意の奇素数 $p$ と $p\mid n,\ n>0$ に対して

$$
[x^n]\beta G(0)\equiv[x^n]C,\qquad
10[x^n]C\equiv[x^{n+1}]V^2\pmod p . \tag{2}
$$

実際、$G(0)=1-2D(D-1)K G(0)$。積の $n$ 次係数を取る対の下で $D$ は $-D$ に移る。従って $[x^n]\beta G(0)$ は $[x^n] (1+2KD(D+1))^{-1}\beta$ と等しく、後者に $D+1$ を作用させても法 $p$ の当該係数は変わらない。作用させた級数は $C$ である。残りは (1) から従う。

付随して $S_m=(m+1)T_m$、$p\mid m,\ a=\nu_p(m),\ e=\min(a,2a-\lfloor\log_p(m-1)\rfloor)$ として $e\ge1$ なら

$$
S_m\equiv[x^m]C\pmod{p^e},\qquad
10S_m\equiv[x^{m+1}]V^2\pmod{p^e}.
$$

実際 [経路漸化式](../../sixth/lift.md)で各辺の $i^2/(m-i)=-i-m+m^2/(m-i)$ を $-i$ に置き換えられる。残った漸化式は $(1+2Q)C=B$ であり (1) を使えばよい。$p=5$ では10で除してはならない。

## 2　任意の高さに対する判定

以下 $p=11,\ h=\nu_p(m)\ge1,\ H=p^h,\ J=H^2,\ M=pJ$ とする。$1\le d< pH,\ p\nmid d$ とし

$$
m=dH+(b+kq)M,\quad 0\le b<k,\quad q\ge0,\qquad
k=\begin{cases}1&5\nmid h,\\2&5\mid h.\end{cases}
$$

これは $11\mid m$ の全ての添字を一意に表す。[第11稿](../../eleventh/all11.md)の $s=2h$ の曲率差が初めて非零になる番号が $k$ である。

法11で $u_i=[x^{Ji}]U(0)$ とし、$\ell=\lfloor d/H\rfloor\le10$、$e_0=1$ と置く。

$$
i e_i=2d^2\sum_{j=1}^i u_j e_{i-j}\quad(1\le i\le\ell),\qquad
A_{h,d}=\frac1{10}\sum_{i=0}^{\ell}e_i[x^{1+dH-iJ}]V^2 .
$$

**定理。** $A_{h,d}\ne0$ なら $b=0$ の全ての $q$ で $L_m\ne0$ である。さらに $k=2,\ b=1$ では同じ仮定の下で $L_m=0$ となる $q$ は高々一つである。

**証明。** [隣の層の証明](README.md)第3、4節で $H$ を $J$、$dH$ をここでの $dH$ に取り、係数抽出の添字を $m+1$ から $m$ に、$x\beta$ を $\beta$ に替える。基準は $r=dH+bM$。この場合にも $J\mid f(m)$ で $f(m)/J\equiv2d^2$。固定積の指数は整で、$M\nmid i$ の残りの指数の変動は $p$ で割れる。法 $p$ の固定積は第5節同様に $x^J$ の級数となる。次数 $\ell$ までの係数は上の $e_i$ である。そこで (2) を使うと $R_0\equiv A_{h,d}$。第4節の $\mathcal F$ を使えば $b=0$ で $\mathcal F\equiv R_0$ が従う。

$k=2$ なら $s=2h\equiv0\bmod10$ で、$w_j=[x^{pJj}]U(0)$ として $w_j-u_j$ の最初の三つは $0,10,5$ である。[検算](check.py)で第11稿の多項式から同じ周期を使って確認している。今度は $f'(r)$ が $p$ の倍数なので $\sigma_1/p$ の変動も法 $p$ で零となる。実際 $N_{M}(m)-N_{M}(r)$ は $pM$ で割れる。従って第6節と同じ計算で $b=1$ での $\mathcal F\bmod p$ は一次式であり、その傾きは

$$
A_{h,d}\frac{2(w_3-u_3)}{3(w_2-u_2)}=4A_{h,d}\ne0\bmod11 .
$$

よって高々一つの根しかない。□

## 3　明示的な無限系列

$h\ge2$ で $d=1,2$ なら $\ell=0$ で $A_{h,d}=[x^{dH}]C\bmod11$。[第7稿の二周期](../../seventh/eleven.md)から二つの値は偶数 $h$ で $(10,1)$、奇数 $h$ で $(5,1)$。従って各 $d=1,2$ に対し

* $5\nmid h$ なら $m=d\,11^h+11^{2h+1}n$ の全ての $n\ge0$ で非消滅。
* $5\mid h$ なら同じ系列の偶数 $n$ で非消滅、奇数 $n$ では整数零点は高々一つ。

一般の $d$ で $A_{h,d}=0$ になる可能性が残るので、$11\mid m$ 全体の零点数に隣の層の対数上界を適用してはいない。

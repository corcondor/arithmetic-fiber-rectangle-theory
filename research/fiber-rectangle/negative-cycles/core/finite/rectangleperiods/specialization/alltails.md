# 深さ以上の外側の重みで全ての末尾を扱う

柴原勇太の一般化した等重み評価に対する未査読の証明案。記号は [線形領域](linear.md) および [最後の誤差での分解](sublinear.md) に従う。

**定理。** $m\ge3000$ とし、$a,b\ge3$ は異なる奇数、$d=a-1\ge m$ とする。末尾の重み $b$ を自由に動かして

$$
\operatorname{sgn}L_m^{(a,b)}
=\begin{cases}
+1 & b-a\le m-1,\\
(-1)^{m-1} & b-a>m-1 .
\end{cases}
$$

以下の証明には $\lambda=\log m\ge8$ で十分である。この定理は固定した $(3,5)$ の全深さには適用できない。

## 1　誤差評価

$d\ge12m$ なら線形領域の定理で足りる。$m\le d<12m$ とし、$s=d+2\le13m$、$T=b-a$、$r=m-1$ と置く。[経路分解](sublinear.md) 第3節の $D_m,P,Z,N_M,N,N_*$ を使う。$m^2s2^{-d}<1/8$ と $2(1+\lambda)/s<1/2$ なので、同じく $D_m,b_m\ge1/2$。$J_M=\max(2,M-1)$ と置けば $l\ge2$ の項の分母には少なくとも $(M-1)^d$ があり、$l=1$ の誤差は $2M^{-d}$ 以下となる。従って経路分解の (1) を強めて

$$
|Z-D_mP|\le4m^4\sum_{M=2}^m A_M J_M^{-d}N_M,
\qquad
A_M=\min\{(3m)^M,(3\exp(1)m/M)^M,6^m\}. \tag{1}
$$

追加した第2の上界には $u=M-n-1$ として $\binom{m-n-1}{m-M}\le(\exp(1)m/u)^u\le(\exp(1)m/M)^M$ を使った。$u=0$ の中辺は1とする。

$\log(4m^5)/m<0.015$、$(\lambda+\log3)/\sqrt m<0.17$ が $\lambda\ge8$ で成立する。従って (1) の $M\le\sqrt m$ からの寄与は $e^{-0.50m}N_*$ 以下である。$\sqrt m< M< m/8$ では $\log J_M\ge\lambda/2+\log(1-e^{-4})>3.97$ と $\log A_M\le m\log(24\exp(1))/8<0.53m$ を使う。$M\ge m/8$ なら $J_M\ge m/9$、$A_M\le6^m$ を使う。両範囲をまとめて

$$
|Z-D_mP|\le e^{-0.50m}N_*+e^{-3.4m}N. \tag{2}
$$

## 2　正の差が深さ以上の場合

$T\ge m$ とする。$s\ge m+2$ なので $T-\lceil T/s\rceil\ge r$。これは $T=m$ で成立し、整数 $T$ に関し左辺は非減少である。線形領域の第4節より $(-1)^r P\ge N/(2\cdot144^r)$。この場合は (1) に直接戻る。$N_j$ の隣接比について

$$
\frac{N_j}{N_{j+1}}=\left(\frac j{j+1}\right)^T\left(1+\frac{T-2}{sj}\right)
$$

は $T$ について減少する。実際、対数微分は $-\log(1+1/j)+1/(sj+T-2)<0$。従って $T=m$ で上から抑え、積の第2因子を $1+1/j$ 以下とすれば $N_M/N\le(m/M)(M/m)^m$。常に $M/J_M\le3/2$ なので

$$
|Z-D_mP|/N\le4m^6(9/m)^m<e^{-5.7m}<1/(4\cdot144^r).
$$

これで符号が従う。

## 3　残りの場合

$T<0$ なら [経路分解](sublinear.md) 第4節で $q\le4\ell$ の際に必要な不等式は $(4\ell+2)(1+\lambda)/s\le(8\lambda+2)(1+\lambda)/m<1/2$ で満たされる。その余の条件も同じであり $P\ge1/(13m^2)$。$N_*=N=1$ なので (2) は $D_mP$ より小さい。

$0< T\le r$ なら $\delta=T/s<1$ で、ベータ展開の全項が正である。$\mathrm B(1-2/s,\delta)\le4/\delta\le2s$、$h_T\ge(1-\delta)/T\ge1/(sT)$。経路分解の (3) の $k=T$ において $m+T\le2m$ を使い

$$
P\ge\frac1{2m^2s^2}\left(\frac{T^2}{12m}\right)^T.
$$

$T\log(X/T^2)\le2\sqrt X/\exp(1)$、$N_*\le m^{T/2}$、$N\le m^T$ より

$$
\frac{|Z-D_mP|}{P}
\le 2m^2s^2\left(e^{-0.50m+2.6m^{3/4}}+e^{-3.4m+2.6m}\right)<\tfrac12.
$$

最後は $m^{-1/4}\le e^{-2}$ と $s\le13m$ から従う。以上で全ての末尾の重みについて結論を得た。

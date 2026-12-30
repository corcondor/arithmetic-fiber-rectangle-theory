# The divergent velocity series, its first Borel singularity and a certified constant

Original idea by Yuta Shibahara. Research developed jointly with AI.

## 1. An integer recurrence and a restriction on modular interpretations

Consider the [distinguished differential equation](../sixth/next.md)

$$
 W=x+W^2W'-2xW(WW')',\qquad W=x+O(x^2).
$$

Write $A(z)=-W(-z)/z=\sum_{n\ge0}a_n z^n$, and put

$$
 t_n=(n+1)(2n-1),\qquad D_n=\prod_{i=1}^n t_i=(n+1)\frac{(2n)!}{2^n}.
$$

For $n\ge1$ the following exact identity holds:

$$
 [x^n]\frac{x}{W}=\frac{t_n}{2}[x^{n+1}]W^2.
 \tag{1}
$$

Indeed $x/W=1-(W^2)'/2+x(W^2)''$. In particular, modulo any odd prime $p$, the reciprocal series vanishes coefficientwise at positive indices congruent to $-1$ or $1/2$ modulo $p$. More generally the valuation is at least $\nu_p(n+1)+\nu_p(2n-1)$. At $p=3$ the two classes coincide. For even $n$ the coefficient $[x^{n+1}]W^2$ has no diagonal term and is even. For odd $n$ the factor $n+1$ is even. Integrality follows inductively from

$$
 a_0=1,\qquad a_n=\sum_{i+j+k=n-1}\frac{t_{j+k+1}}2\,a_i a_j a_k.
 \tag{2}
$$

Here and below all triple indices are nonnegative. This is the Cauchy product after substituting $x=-z$ in (1) and clearing $1/A$. Every summand is positive. The first terms are $1,1,10,229,8894,516762$.

**Theorem.** There is a positive real constant $C$ such that

$$
 c_n:=\frac{a_n}{D_n}
 =C\left(1-\frac{3}{2n}+\frac{7}{4n^2}+O(n^{-3})\right).
 \tag{3}
$$

The sum $W$ as a formal series has radius of convergence zero and exact Gevrey order 2, using the convention $|a_n|\le B^{n+1}(n!)^\sigma$ for order $\sigma$. Indeed $\binom{2n}n$ lies between $4^n/(2n+1)$ and $4^n$, which gives the upper bound for $\sigma=2$ and rules out $\sigma<2$. In particular direct identification with a meromorphic germ of $j$, even after a convergent nonconstant local change of variable, is impossible. The conclusion concerns this series. It does not address modularity of a different generating function obtained by a divergent or factorial transform.

For the factorial transform $\mathcal B(\xi)=\sum_{n\ge0}a_n\xi^n/(2n)!$ the radius is exactly 2. As $s\uparrow1$ along the real axis,

$$
 \mathcal B(2s)=\frac C{(1-s)^2}-\frac{3C}{2(1-s)}
                 -\frac C4\log(1-s)+O(1).
 \tag{4}
$$

Indeed $(n+1)c_n=C((n+1)-3/2+1/(4n))+O(n^{-2})$. The remainder is summable even at $s=1$. The logarithmic term rules out meromorphy and even an algebraic relation over meromorphic germs at $s=1$. Subtract the two poles and suppose the remainder satisfies such a relation. Clear all coefficient poles and divide by the common power of $1-s$, leaving at least one coefficient nonzero at 1. Divide the relation by the highest power of the remainder with coefficient nonzero at 1. Lower powers tend to zero and every higher power has a vanishing coefficient that beats any power of the logarithm. This contradicts the surviving nonzero term. Equation (4) is a radial estimate, with no assertion here of analytic continuation across the circle.

## 2. Endpoint estimates

Fix $K\ge1$ with $n\ge2K+1$. Split (2) according to whether one index equals $n-1-s$ with $0\le s<K$. This index, when present, is unique. Write

$$
 A_{n,s}=\sum_{i=0}^s a_i a_{s-i}\left(t_{n-i}+\frac{t_{s+1}}2\right),
 \qquad b_{n,s}=\frac{A_{n,s}}{\prod_{i=0}^s t_{n-i}} .
$$

The factor $t_{s+1}/2$ is for a large first index, and $t_{n-i}$ combines the two choices of large second or third index. Then

$$
 c_n=\sum_{s=0}^{K-1} b_{n,s}c_{n-1-s}+e_{n,K},\qquad e_{n,K}\ge0.
 \tag{5}
$$

If $c_i\le2$ through $n-1$, then

$$
 e_{n,K}\le
 2n(n+1)\frac{D_K}{[2(n-K)^2]^K}.
 \tag{6}
$$

In fact every remaining index is at most $n-1-K$. Since the ratios $t_i$ increase, transferring one unit from a smaller positive index to a larger one cannot decrease the product of the $D$'s. Fill the largest index to the cap, then combine the remaining $K$ units. Thus $D_i D_j D_k\le D_{n-1-K}D_K$. Bound the number of terms by $n(n+1)/2$, use $t_{j+k+1}\le t_n$ and $a_i a_j a_k\le8D_iD_jD_k$, and use $t_i\ge2i^2$ for $i\ge1$.

For $n\ge2$, the three terms with index $n-1$ alone contribute $(1+1/t_n)c_{n-1}$, so $c_n$ increases from $c_1=1/2$. The direct check $a_{20}<D_{20}$ is in [the log](borel.txt). To continue the bound inductively for $n\ge21$, take $K=3$ and note $\sum_{i=0}^s a_i a_{s-i}=2,21$ for $s=1,2$. Since $t_{n-i}+t_{s+1}/2\le 3t_n/2$, (5) and (6) give

$$
 0<c_n-c_{n-1}
 \le\frac1{n^2}+\frac3{(n-1)^2}+\frac{63}{4(n-2)^4}
      +\frac{90n(n+1)}{(n-3)^6}
 \le\frac6{n^2}.
$$

For the final inequality multiply by $n^2$. Every term is nonincreasing for $n\ge21$ and their sum at 21 is less than 6. The whole tail is at most $6/20$ by integration. This closes the induction with $c_n<2$ and gives a positive limit $C$.

## 3. The first two corrections

With $K=3$ the contributions of $s=2$ and $e_{n,3}$ are $O(n^{-4})$. As $c_n\ge1/2$ for $n\ge1$ and the increments are $O(n^{-2})$, it follows that

$$
 \frac{c_n}{c_{n-1}}
 =1+\frac1{t_n}+\frac{t_n+t_{n-1}+9}{t_n t_{n-1}}+O(n^{-4})
 =1+\frac{3}{2n^2}+\frac{1}{4n^3}+O(n^{-4}).
$$

Take logarithms and sum from $n+1$ to infinity. The sums of $k^{-2}$ and $k^{-3}$ on this range equal $1/n-1/(2n^2)+O(n^{-3})$ and $1/(2n^2)+O(n^{-3})$, respectively, as is seen by differencing those expansions and summing the errors. Hence $\log(C/c_n)=3/(2n)-5/(8n^2)+O(n^{-3})$. Exponentiating gives (3).

## 4. All orders in the large-index expansion

Here $n$ is the coefficient index of the velocity series. This expansion is distinct from the finite-particle expansion in the physical model.

For any $K\ge4$ put $d=2K-4$, $X=1/n$ and

$$
 T_i(X)=X^2t_{n-i}=2(1-(i-1)X)(1-(i+1/2)X),
$$

$$
 B_s(X)=\sum_{i=0}^s a_i a_{s-i}\big(2T_i(X)+t_{s+1}X^2\big),\qquad
 b_s(X)=\frac{X^{2s} B_s(X)}{2\prod_{i=0}^s T_i(X)} .
$$

Thus $b_s(1/n)=b_{n,s}$. For a polynomial $P$ put

$$
 \mathcal R(P)(X)=P(X)-\sum_{s<K} b_s(X)\,
                 P\left(\frac X{1-(s+1)X}\right).
 \tag{7}
$$

There is a unique polynomial $P=P_d$ of degree at most $d$ with $P(0)=1$ and $\mathcal R(P)=O(X^{d+2})$. Indeed $b_0=1+O(X^2)$ and $b_s=O(X^{2s})$ for $s\ge1$, so $\mathcal R(X^j)=-j X^{j+1}+O(X^{j+2})$. Solve the triangular equations starting at $j=1$. In particular $P=1-3X/2+7X^2/4-31X^3/8+\cdots$.

**Claim.** For each fixed $K$,

$$
 c_n=C P_d(1/n)+O(n^{-d-1}).
 \tag{8}
$$

For large $n$ write $r_n=c_n/P_d(1/n)$ and $u_{n,s}=b_s(1/n)P_d(1/(n-1-s))/P_d(1/n)$. These are bounded and the $u_{n,s}$ are nonnegative. By (6) and (7),

$$
 e_{n,K}=O(n^{-d-2}),\qquad
 \sum_{s<K}u_{n,s}=1+O(n^{-d-2}),\qquad
 \sum_{1\le s<K}u_{n,s}=O(n^{-2}).
$$

Equation (5) gives

$$
 r_n-r_{n-1}=\sum_{1\le s<K}u_{n,s}(r_{n-1-s}-r_{n-1})+O(n^{-d-2}).
$$

If the first differences are $O(n^{-a})$, the finite sum on the right is $O(n^{-a-2})$ by telescoping over at most $K-1$ steps. Starting at $a=0$, finitely many iterations give $r_n-r_{n-1}=O(n^{-d-2})$. Sum to infinity using $r_n\to C$ to get (8). Uniqueness of asymptotic coefficients gives consistency as $K$ increases. This is an expansion to arbitrary fixed order and entails no assertion of convergence of the resulting series in $1/n$.

## 5. A rational enclosure of the limit

The [verification program](borel.py) takes $N=640$, $K=80$, $d=156$. Both rational endpoints agree through 121 digits after the decimal point. The log rounds outward to those 121 decimal places. In particular

$$
 1.023015858209230412597182701723004372712
 <C<
 1.023015858209230412597182701723004372713 .
$$

For the complete endpoints see [borel.txt](borel.txt). Run the following command in this directory using Python 3.10 or later. Only the standard library is needed.

~~~sh
python3 -B borel.py
~~~

The certificate below is independent of the unspecified constants in (8). The program computes the exact $a_n$ up to $N$ by (2), grouping $j+k$ first. To compute $P$, it forms $2(\prod_{i<K}T_i)\mathcal R(X^j)$ for $0\le j\le d$ modulo $X^{d+2}$. For each $s$, its contribution to the shifted term is obtained from $X^{2s}B_s\prod_{s<i<K}T_i$ by $j$ successive divisions by $1-(s+1)X$ and multiplication by $X^j$. Truncations at each step retain all needed coefficients. The program checks the cancellation through degree $d+1$.

For a polynomial $V$ let $V^+(x)=\sum_j |[X^j]V|x^j$. Put $M=N+1$, $R=3/(4K)$ and

$$
 p_*=2-P^+(1/(M-K))>1/2.
$$

This checked bound implies $P(1/n)\ge p_*$ for all $n\ge M-K$. Thus $0<r_n<4$ throughout that range. Define

$$
 U=\frac1{R^{d+2}}\left(P^+(R)+
 \sum_{s=0}^{K-1}
 \frac{R^{2s}B_s^+(R)P^+(R/(1-(s+1)R))}
 {2\prod_{i=0}^s 2(1-|i-1|R)(1-(i+1/2)R)}
 \right).
$$

The quantity in parentheses bounds the sum of the absolute Taylor coefficients of $\mathcal R(P)$ weighted by powers of $R$, by the geometric series and $R<1/K$. Its first $d+2$ coefficients vanish, so $|\mathcal R(P)(1/n)|\le U n^{-d-2}$ for $n\ge M$. From (6), $e_{n,K}\le V n^{-d-2}$ there, with

$$
 V=\frac{2D_K(1+1/M)}{2^K(1-K/M)^{2K}}.
$$

The nonnegative weights $u_{n,s}$ have sum $1-\mathcal R(P)(1/n)/P(1/n)$. Their weighted average after dividing by that sum lies in the range of the preceding $K$ values of $r$. By (5), its difference from $r_n$ is at most $(4U+V)n^{-d-2}/p_*$. Hence the range from the initial $K$ indices $M-K,\ldots,M-1$ encloses all subsequent $r_n$ when enlarged on each side by

$$
 E=\frac{4U+V}{p_*(d+1)N^{d+1}},
$$

by the integral bound on the sum of $n^{-d-2}$. This range contains the limit $C$. The two endpoints and all preceding calculations are exact rationals. The program scales both endpoints by powers of 10 and takes their integer parts to certify the common decimal digits. Only the separately marked size estimates use rounded decimal arithmetic.

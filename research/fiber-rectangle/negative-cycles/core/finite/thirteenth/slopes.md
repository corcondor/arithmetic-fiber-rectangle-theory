# A single slope controls every offset of a nonstructural residue

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

This concerns the integer $L_m$ of the original word. Use the [ordinary discrepancies](curvature.md) for $1\le r\le p-2$ and write $k$ for the first nonzero one. The [earlier short-residue argument](../twelfth/anchors.md) handles $m=r+kpT$ for small $r$ and $k$. Here we include every offset

$$
m=r+p(e+kT),\qquad 0\le e<k,\quad T=0,1,2,\ldots
$$

and obtain a leading coefficient common to all of them.

## 1. Statement

Assume $k\ge2$ is finite and $p>(k+1)^2$. We also allow $(p,r,k)=(13,5,3)$. Define $N_i(m)=f(m)[x^i]U(x;m)$ as an integer polynomial before reduction. A prime denotes differentiation with respect to that polynomial parameter. Set

$$
C_0=\frac{L_r}{4^{r-1}(r-1)!(r+1)}\bmod p,\qquad
\Lambda=k N_p'(r)+\frac{k\delta_{k+1}}{(k+1)\delta_k}\bmod p.
$$

**Theorem.** On offset $e$ there is a restricted integral $p$-adic series $F_e(T)$ with zeros on the nonnegative integers exactly at $L_m=0$. Its coefficientwise reduction is a polynomial of degree at most $e$ and

$$
\boxed{[T^e]\overline F_e(T)=C_0\frac{\Lambda^e}{e!}.}
\tag{1}
$$

If $C_0\Lambda\ne0$, the **entire residue class** $m\equiv r\pmod p$ has at most $k(k-1)/2$ integer zeros. In particular a first nonzero discrepancy at two in this case leaves at most one integer zero, necessarily in the opposite parity to $r$. When the leading coefficient in (1) vanishes the lower coefficients can still suffice.

## 2. The integral interpolation before reduction

Use the [exponential factorization](../eleventh/layers.md) over the rationals with $D=x\partial_x$,

$$
S_m=\frac{L_m}{4^{m-1}(m-1)!},\quad
\frac{S_m}{m+1}=[x^m]\beta G(m)\exp\Big(\sum_{i\ge1}N_i(m)x^i/i\Big).
$$

Here $K=W^3/x^2$, $G=U/K$, $V=WW'$, $\beta=(W^2 V'-V^2/2)/x$, and this prime on $V$ or $W$ means $x$-derivative. The coefficients of $G$ are integral polynomials in $m$, and $\beta$ is integral at odd primes.

Fix $m_0=r+ep$ and $a=kp$. Form the fixed product

$$
C=\prod_{1\le i<a}\mathcal A(x^i)^{(N_i(m_0)-N_{i/p}(m_0))/i},
\qquad \mathcal A(x)=\exp\Big(\sum_{l\ge0}x^{p^l}/p^l\Big)
$$

with $N_{i/p}=0$ for nonintegral subscripts. The [Artin–Hasse product argument](../eleventh/layers.md) gives integral coefficients. Indeed all exponents are integral by $\delta_j=0$ for $j< k$ and $a< p^2$. If $h_i=[x^i]D\log C$, telescoping gives $h_i=N_i(m_0)$ for $i< a$, and $h_{jp}=N_j(m_0)$ for $k\le j< p$. With $m=m_0+aT$, put

$$
\sigma=(N_a(m)-h_a)/k,\quad
E_i=\frac{N_i(m)-h_i}{i},\quad
R=\beta G(m) C\exp\Big(\sum_{i\ne a,\ i\ge1} E_i x^i\Big).
$$

Then $\sigma$ reduces to the constant unit $\sigma_0=f(r)\delta_k/k$. Its inverse is a restricted integral series in $T$. For $T$ a variable define

$$
F_e(T)=\sum_{\ell\ge0}p^\ell T_{\underline\ell}\sigma^{-\ell}[x^{m_0+a\ell}]R,
\qquad T_{\underline\ell}=T(T-1)\cdots(T-\ell+1).
\tag{2}
$$

For a nonnegative integer $T$ the sum stops at $\ell=T$. Restoring $\exp(\sigma x^a/p)$ in the coefficient extraction gives

$$
F_e(T)=p^T T!\,\sigma^{-T} S_m/(m+1),
$$

so the zero sets agree.

All valuations in the next argument are lower bounds for **every coefficient** in $T$. For $i< a$ and $p\nmid i$ we have $p\mid E_i$. For $i=jp< a$, $E_i$ is integral and

$$
E_{jp}\equiv (k/j)N_{jp}'(r)T\pmod p.
$$

For $i>a$ we have $\nu_p(E_i)\ge-\nu_p(i)$. Let $c=1/(p-1)$ and $\theta=k(1+c)/(k+1)<1$. For $i>a$,

$$
(\nu_p(i)+c)a/i\le\theta.
$$

The three cases $\nu_p(i)=0,1,\ge2$ have upper bounds $c,\theta,k(2+c)/p$ respectively, since $(j+c)/p^{j-1}$ decreases past $j=2$. For $i=jp< a$ the bound $ca/i\le ck\le\theta$ suffices. The remaining $i< a$ give integral exponential factors. By $\nu_p(n!)\le cn$ the $\ell$th summand in (2) has valuation at least

$$
(1-\theta)\ell-\theta m_0/a .
$$

This tends to infinity and is strictly greater than $-1$. Hence (2) is a restricted integral series. The bound is positive from $\ell=k+1$ onward, since $(1-\theta)(k+1)-\theta>0$ for $p>(k+1)^2$. For $(13,5,3)$, $\theta=13/16$ and $m_0/a\le31/39$, so $(1-\theta)4-\theta m_0/a>0$ as well.

## 3. Why the same slope occurs to the power $e$

It remains to consider $0\le\ell\le k$. Required degrees are $< k(k+1)p< p^2$. All exponential factors of degree $i\ge p$ can occur only with multiplicity below $p$. The only losses are thus from $E_{jp}$ for $j\ge k+1$, each costing at most one $p$-adic digit. To contribute modulo $p$ the product must contain at least $\ell$ such factors because of $p^\ell$. There cannot be more, since

$$
(\ell+1)(k+1)>k\ell+e+r/p.
$$

After exactly $\ell$ of them, the remaining degree is at most $r+(e-\ell)p$. In particular $\ell\le e$. The reductions of $p E_{jp}$ for $j\ge k+1$, $j< p$, of $G(m)$ and of $\sigma$ are constant in $T$. Of the remaining factors only $E_{jp}$ for $j< k$ can introduce $T$ modulo $p$. Each is linear and uses degree at least $p$. The degree in $T$ including $T_{\underline\ell}$ is therefore at most $e$.

For degree $e$, the $\ell$ costly terms must all be at $(k+1)p$, and the other $e-\ell$ linear terms must all be at $p$. This leaves degree $r< p$, contributing

$$
[x^r]\beta G(m_0) C\equiv C_0
$$

by the original coefficient formula at $m=r$. The two factors per occurrence, including the appropriate powers of $p$ and $\sigma^{-1}$, are

$$
pE_{(k+1)p}/\sigma\equiv\frac{k\delta_{k+1}}{(k+1)\delta_k},
\qquad [T]E_p\equiv kN_p'(r).
$$

Their powers have factorial denominators $\ell!(e-\ell)!$. Summing over $0\le\ell\le e$ proves (1).

If the reduced polynomial has exact degree $d$, the series has at most $d$ distinct roots in $\mathbb Z_p$. Indeed division by $T-u$ at an integral root uses the convergent coefficient formula $b_i=\sum_{j>i}a_j u^{j-i-1}$ for a series with coefficients $a_j$. The quotient is integral and restricted, and its reduction lowers the degree by one. A nonzero constant reduction has no integral root. Summing the bounds $e$ gives the theorem.

## 4. Exact examples, including the large anchors

The following values come from [the Newton recurrence](resonance.cpp) and [independent differentiation of the original series](slopes.cpp).

| $p$ | $r$ | $k$ | $\delta_k$ | $\Lambda$ | $C_0$ | Maximum integer zeros in the residue |
|---:|---:|---:|---:|---:|---:|---:|
|11|6|2|6|2|8|1|
|13|5|3|5|0|1|1|
|43|3|2|38|0|35|0|
|109|34|2|91|0|46|0|
|509|56|3|379|252|47|3|
|9043|1|2|7134|3072|4522|1|
|11423|15|2|4760|10856|226|1|
|19543|15|2|13614|8140|13540|1|
|26489|20|2|8183|7359|23014|1|

For the three rows with $\Lambda=0$, the [explicit reductions](reductions.txt) supply the additional bounds. At $(13,5)$ they are $1,11,12+T$ for $e=0,1,2$. The last has nonzero slope and its only root modulo 13 is 1. Thus an integer zero in this whole residue requires $m\equiv70\bmod507$. At $(43,3)$ and $(109,34)$ both offsets have nonzero constant reduction. At $(11,6)$ the second polynomial is $7+5T$, agreeing with [the previous exceptional root](../eleventh/exception.md). At $(509,56)$ the other two reductions are $40+137T$ and $276+140T+465T^2$, with roots 22 and $293,358$ respectively. These roots are residues, not proven integer zeros.

## 5. Reproduction

~~~sh
c++ -std=c++17 -O3 -march=native resonance.cpp -o /tmp/resonance
/tmp/resonance > /tmp/resonance.txt
diff -u resonance.txt /tmp/resonance.txt
c++ -std=c++17 -O3 -march=native slopes.cpp -o /tmp/slopes
awk '/^[0-9]/' resonance.txt | /tmp/slopes > /tmp/slopes.txt
diff -u slopes.txt /tmp/slopes.txt
python3 -B reductions.py | diff -u reductions.txt -
~~~

[The first pass](resonance.txt) uses (9) of [the curvature proof](curvature.md) for all 1657 nonstructural pairs through 127 and five selected larger pairs. Only first failures are printed. In the two infinite cases the cutoffs are those of (1) in that proof. [The second pass](slopes.txt) recomputes all finite first failures on this list using $U$, and differentiates its triangular equations through degree $p$ by the product rule. In particular the derivative is taken before evaluating at $r$. In these two programs all convolutions are sums of fewer than 130000 products of residues below 32000. We reduce dot products before multiplying by another large scalar. Signed 64-bit arithmetic suffices.

[The final pass](reductions.py) uses Python 3.10+ and computes every coefficient of the reduced polynomials for the finite rows up to 509. The inputs are checked against (1). For offset $e$, it suffices to compute values at $T=0,\ldots,e$, as $e< p$. Use $m=r+p(e+kT)< p^2$, $q=\lfloor m/p\rfloor$ and the [reversed recurrence](../eighth/method.md) for $z$. Store $p^{\lfloor i/p\rfloor}z_i$ at step $i$, so divisions are by units. At the end, the scaled answer is $p^q[x^m]\beta z$. Divide by $p^{q-T}$, checking exactness, and multiply by $T!\sigma_0^{-T}$ modulo $p$. Computing through modulus $p^{q-T+1}$ suffices. The class $(19,8)$ has $C_0=0$, so the stated bound requiring a nonzero seed does not apply there.


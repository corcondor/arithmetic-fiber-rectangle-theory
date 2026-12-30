# The two vanishing slopes in the ODE parameter

Original idea by Yuta Shibahara (corcondor). Research developed jointly by Yuta Shibahara and AI. 31 December 2026. Unrefereed.

The [ordinary-row calculation](cells.txt) contains the rows

~~~text
83 65 2 77 27 0
5113 3788 1 1979 774 0
~~~

The last zero says only that the first tested digit of the parameter derivative vanishes. We resolve the next digit for both rows. Throughout, use [the same $L_m(t)$](../sixteenth/norms.md) as for the original iterated bracket. All congruences of series are coefficientwise.

**Theorem.** With $m=65+83(1+2T)$ or $m=3788+5113T$, $T\ge0$, any zero $L_m(1)=0$ is simple as a root of the polynomial in $t$. More precisely:

| $p$ | Necessary condition on $m$ | Other root in $1+p\mathbb Z_p$ if $L_m(1)=0$ |
|---:|---|---|
|83|$287992\bmod1143574$|$1+83Z$, $Z\equiv66\bmod83$|
|5113|$16606086996\bmod133667977897$|$1+5113Z$, $Z\equiv3666\bmod5113$|

Under the condition $L_m(1)=0$, exactly these two roots including 1 occur in this disc, both simple. The necessary progression alone already guarantees two simple roots in this disc, with $Z$ in the indicated residue and in residue 0 respectively. The latter root need not be exactly $1$.

## 1. A common local equation

Use the notation $f(x)=2x^2(x+1)$, $S_m(t)=L_m(t)/(4^{m-1}(m-1)!)$ and $z_j$ of [the joint interpolation](../sixteenth/eleven.md). Set $t=1+pZ$. For the first-discrepancy row at 5113 and the second-discrepancy row at 83, respectively, define
$$
 A(T,Z)=
 \begin{cases}
 S_m(t)/(p(m+1)z_{pT}) & p=5113,\\
 p^T T!\,6^{-T} S_m(t)/(m+1) & p=83 .
 \end{cases}
$$
These analytic normalizations do not change the zeros or their multiplicities in $Z$ at fixed nonnegative integer $T$. For 5113 the denominator uses the last full pivot, and $p^T T! z_{pT}$ is a unit throughout the disc by the first-discrepancy path contraction. For 83 the multiplier is constant in $Z$.

The restricted series $A$ have reductions $1979+774T$ at 5113 and $77+27T$ at 83. Thus only $T=T_0+pY$ with $T_0=1061,74$ respectively can give zeros. The new computation yields
$$
 \boxed{
 \frac{A(T_0+pY,Z)}p\equiv
 \begin{cases}
 4471+774Y+1361Z+3697Z^2 &\pmod {5113},\\
 41+27Y+51Z+3Z^2 &\pmod {83}.
 \end{cases}}
 \tag{1}
$$
In particular the two derivatives at $Z=0$ are units. Setting $Z=0$ forces $Y\equiv635,20$ respectively. This gives the stated progressions. On either progression the polynomial in $Z$ on the right has two distinct roots. Simple-root lifting gives two analytic zeros, and no further zeros are possible in the disc since reduction after division by each linear factor lowers the degree by one. The unit derivative at the zero of residue 0 proves simplicity in $t$ as well. No existence of an ordinary integer zero is assumed by the calculation.

## 2. Degree bounds for interpolation

At 5113 the [path argument for $k=1$](../sixteenth/eleven.md) shows the coefficient of total degree $d$ of $pA$ lies in $p^d\mathbb Z_p$, and its reduction is zero by the seed calculation. The same argument works unchanged for this prime, since the first discrepancy is a unit. Consequently $A\bmod p^2$ has total degree at most two, and $p^{-1}\partial_Z A\bmod p$ has degree at most one.

At 83 take $a=2p$, $m_0=r+p=148$ and the Artin–Hasse factor $H$ and logarithmic coefficients $E_i=(N_i-h_i)/i$ as in [the case of later discrepancies](../sixteenth/eleven.md). The first discrepancy vanishes and $\sigma_0=pE_a\bmod p=6$ by the finite check below. Subtract the **constant** $6/p$ from $E_a$, keeping all other $E_i$ unchanged, and denote the result by $E'_i$. Use
$$
 R'=\beta_t G H\exp\left(\sum_{i\ge1} E'_i x^i\right),\qquad
 A=\sum_{\ell\ge0}p^\ell T_{\underline\ell}6^{-\ell}\,[x^{m_0+a\ell}]R'.
$$
At integer $T\ge0$ this terminates and agrees with Section 1 by restoring $\exp(6x^a/p)$. This choice keeps the normalizing factor independent of $Z$.

For a polynomial in $T,Z$ take the minimum of coefficient valuations minus $\gamma=13/40$ times total degree. Put $c=1/82$, $\theta=2(1+c)/3$. The coefficients of $\beta_t,G,H$ have nonnegative weighted valuation. If $p\nmid i$ the bound on $E'_i$ is zero, improved to $1-\gamma$ for $i<a$ since its constant term then cancels. The bound for $i=p,2p$ is $-\gamma$ by the two subtractions at these degrees. For $i=jp$, $j\ge3$, use $-1-\nu_p(j)$. A factorial costs at most $c$ per factor. Thus the cost per unit $x$-degree multiplied by $a$ is at most $\theta$, since
$$
 2(c+\gamma)<\theta,\qquad
 2(1+\nu_p(j)+c)/j\le\theta\qquad(j\ge3).
$$
For $j\ge p$ one may use $\nu_p(j)\le j/p$. The $\ell$th summand has weighted valuation at least
$$
 (1-\gamma-\theta)\ell-\theta m_0/a .
$$
Here $1-\gamma-\theta>0$, so the sum converges and is restricted and integral. Moreover $5\gamma-\theta m_0/a>1$, so $A\bmod p^2$ has total degree at most four. Its affine reduction is verified below, so $p^{-1}\partial_Z A\bmod p$ has total degree at most three.

## 3. Exact calculation

Run [the verifier](transverse.py) with Python 3.10 or later, NumPy and assertions enabled.

~~~sh
python3 -B transverse.py | diff -u transverse.txt -
~~~

The [output](transverse.txt) gives the samples, including the next digit beyond the [original rows](cells.txt). They certify
$$
 p^{-1}\partial_Z A(T,Z)\equiv
 \begin{cases}
 3419-3409T+2281Z&\pmod {5113},\\
 60+22T+30T^2+6Z&\pmod {83}.
 \end{cases}
$$
Indeed the verifier checks the derivative before division modulo $p^2$ on grids $0\le T,Z\le1$ and $0\le T\le4,\ 0\le Z\le3$, respectively. Interpolation is unique since the degree bounds hold coefficientwise and all node differences are units. The zero derivative modulo $p$ proves independence of $Z$ modulo $p$, as the degree is below $p$. The samples of $A(T,0)$ modulo $p^2$ on $T=0,\ldots,2$ and $T=0,\ldots,4$ give the linear reductions and
$$
 A(1061,0)\equiv4471p\bmod p^2\quad (p=5113),
 \qquad A(74,0)\equiv41p\bmod p^2\quad(p=83).
$$
The values are calculated by forward-difference interpolation. Integrate the derivative in $Z$ using only unit denominators and use the slopes in $T$ modulo $p$ to obtain (1).

For completeness, the entire computation uses the recurrence
$$
 z_0=1,\quad jz_j=f(m-j)[x^j](K_t z),\qquad
 S_m(t)/(m+1)=[x^m]\beta_t z .
$$
The coefficient of $x^i$ in either $K_t$ or $\beta_t$ scales by $t^{i-1}$, so we evaluate the derivative by the product rule. The stored quantities are $p^{\lfloor j/p\rfloor}z_j$ and its $t$ derivative; $m<p^2$ in each sample. During the convolution all terms are first scaled by $p^{\lfloor(j-1)/p\rfloor}$, so the subsequent division is only by the unit part of $j$. At 5113 the two scaled values in the ratio defining $pA$ have the same scaling. We use modulus $p^3$ for the values at $Z=0$ and $p^2$ for their $t$ derivatives, since $\partial_Z A=\partial_t(pA)$. At 83 the scaled numerator is divided exactly by $p^{T+1}$ and multiplied by $T!6^{-T}$, so working modulo $p^{T+3}$ suffices. The check at $m=r+2p$ computes $p z_p\equiv0$ and $p z_{2p}\equiv6$ modulo $p$. The first is $f(r)\delta_1$ by the path calculation. For the second, factor the exponential through degree $2p$ as above using $m_0=r+2p$. After removing $\exp(E_{2p} x^{2p})$ the remaining coefficients through $2p$ are integral: $E_p$ is integral and occurs at most twice, while the other lower coefficients are divisible by $p$. Hence $p z_{2p}\equiv pE_{2p}\equiv f(r)\delta_2/2$ as required.

The large dot products at modulus $5113^3$ are split in base $2^{24}$ into four signed 64-bit dot products of nonnegative digits. Even the longest one has $14014\cdot2^{48}<2^{63}$ as an upper bound. Other native dot products are checked by the bound $m M^2<2^{63}$ with working modulus $M$. The larger-precision samples at 83 use Python integer objects. The recombination, modular reductions, powers, products and exact divisions outside the dot products use Python integers.

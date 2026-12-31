# From a single parity exchange to arbitrary common charges

Original idea by Yuta Shibahara (corcondor). Joint research by Yuta Shibahara and AI. 31 December 2026. Unrefereed computer-assisted proof.

## 1. The uniform comparison

Let $h=6,8,10,12$ and $M=2^{h-1}$. Let $E,O$ contain one parity batch each, with charges $h-2j$ repeated $\binom hj$ times for even and odd $j$ respectively. Add the same **arbitrary real list** $b$ of $N-M$ charges in $[-h,h]$ of sum zero to both. For a list $q$ with labelled orders $\pi$, $S_t=\sum_{i=1}^t q_{\pi(i)}$, write

$$
 F_q(z)=\mathbb E_\pi\prod_{t=1}^{N-1}\left(1-\frac{zS_t}{t(N-t)}\right)^{-1}.
$$

**Proposition.** For every integer $N\ge M$ and every $0<z\le1$,
$$
 \boxed{\quad\frac{N^h(F_E(z)-F_O(z))}{2^h(h-1)!\,z^h}>1.\quad} \tag{1}
$$

The variable $z$ scales **all** charges here. Reversing the order changes its sign. All factors are regular since $|S_t|/[t(N-t)]\le2h/N<1$. The proof bounds a polynomial over all possible backgrounds at once. In particular the list can include other complete batches, even when the number of those batches grows with $N$.

We use the [fixed cut](../alternation/slab.md) for the moment calculation and the [Laguerre estimate](../alternation/contract.md) for its tail. The new point is to keep the full expansion in power sums instead of evaluating it on two charge vectors. This avoids enumerating common columns and handles backgrounds of either skewness.

## 2. Universal coefficient intervals

Write $p_j(q)=\sum_iq_i^j$. For each even $d\ge6$ through $D$ compute intervals $[l_\lambda,u_\lambda]$ for the rational coefficients in
$$
 N^d[z^d]F_q(z)=
 \sum_{\lambda\vdash d,\ \min\lambda\ge2} a_\lambda(N)
                      \prod_{j\in\lambda} p_j(q). \tag{2}
$$
Multiplicity in a partition is always retained. The unused power sum $p_1$ vanishes. We explain the implementation in [mom.cpp](mom.cpp).

Make a cut into $t=\lfloor N/2\rfloor$ labels from the beginning and $v=N-1-t$ from the end in reverse order, leaving one pivot. With $z=Ny$, let $A_\lambda(t)$ be the prefix coefficient of $y^{|\lambda|}$ times one specified charge monomial of shape $\lambda$ before averaging the set of labels. Put $W_\lambda(t)=(t)_\ell A_\lambda(t)/N^\ell$, where $\ell$ counts the parts, $(t)_\ell$ is falling, and $\operatorname{aut}\lambda$ is the product of factorials of multiplicities. A term too long for its prefix is zero. The coefficient on the left of (2) equals
$$
 \sum_{|\lambda|+|\mu|=d}
 \frac{(-1)^{|\lambda|}W_\lambda(t)W_\mu(v)\,D_{\lambda\cup\mu}(q)}
 {\operatorname{aut}\lambda\operatorname{aut}\mu
 \prod_{i=0}^{\ell(\lambda)+\ell(\mu)-1}(1-i/N)}. \tag{3}
$$
Here $D_\nu$ sums ordered products over **distinct** labels. Indeed the suffix uses the negative charges by the zero total, and $|\lambda|,|\mu|$ have the same parity. Ordered samples concatenated from disjoint sets are uniform. We only use $d\le D\le N$.

For a single $N$, the routine point propagates $g_\lambda=W_\lambda/\operatorname{aut}\lambda$. At rank $t$ retain the previous values and add contributions from degree one lower **at the current rank**. A source $\nu$ contributes to an appended part 1 with multiplier $(t-\ell(\nu))/[t(N-t)]$. It contributes to increasing a part $j$ with multiplier $N\,\mathrm{mult}_\nu(j)/[t(N-t)]$. The initial value is 1 at the empty partition and 0 elsewhere. To verify these rules, apply the deletion and multiplication identities in [Section 2](../alternation/contract.md) to the coefficients in the basis $D_\lambda/(t)_\ell$, then multiply by $N^{|\lambda|-\ell}$. This also handles $d>t$.

For a whole range $N\ge m$ the routine half instead uses the falling factorial expansion and uniform bin for the absolute remainder in [Sections 1–3](../alternation/slab.md). It keeps $R=9$ terms in $x=m/N$, with $j\le J-d$ in that expansion. Both parities of $N$ are processed. The last bin bounds the absolute error on the entire interval $0<x\le1$. The factors in (3) have nonnegative geometric series in $x$ after the displayed sign and the distinct sum have been removed.

For the change of basis, fix a last part $s$ and use
$$
 D_{\nu\cup(s)}=p_sD_\nu-\sum_{i=1}^{\ell(\nu)}D_{\nu+s e_i},\qquad D_\varnothing=1.
$$
These are exactly the forbidden collisions of the last label. The polynomial for a partition of length $l$ has sign $(-1)^{l-j}$ on products of $j$ power sums, by induction. The sum of absolute integer multiplicities before omitting $p_1$ is $l!$, again by the recursion. Thus transform can store unsigned counts in 128 bits ($l\le30$ in the certificates) and scatter can restore the sign. Omitting a factor $p_1$ means dropping the entire term.

Signs are accumulated separately. Combine (3) and the change of basis before bounding the result on $0<x\le1$. A polynomial with signed coefficient intervals $[L_i,U_i]$ and uniform absolute error $e$ has bounds
$$
 L_0-e+\sum_{i=1}^{R-1}\min(0,L_i),\qquad
 U_0+e+\sum_{i=1}^{R-1}\max(0,U_i).
$$
For a single size use the constant only. These are the intervals in (2).

## 3. The common columns in a box

Both batches have second power sum $hM$. Let $c=M(1-1/h)$. For either list and all $j\ge2$,
$$
 |p_j|\le h^{j-2}p_2\le h^j(N-c).
$$
Also $\delta_j=p_j(E)-p_j(O)=\sum_i(-1)^i\binom hi(h-2i)^j$ is zero below $h$ and at odd $j$, and nonnegative at every $j$. Its exponential generating function is $(2\sinh t)^h$. Thus (2) cancels below $h$. At $d=h$ the only contributing monomial is $p_h$ with $\delta_h=2^h h!$, giving a lower bound $h l_{(h)}$ in (1).

For each $\lambda\vdash d$ with $d>h$, telescoping the two products gives
$$
 |\Delta\prod p_j|\le(N-c)^{\ell-1}
              \sum_{j\in\lambda} h^{d-j}\delta_j .
$$
For all-even $\lambda$ the difference is nonnegative, so the possible loss multiplier is $\max(0,-l_\lambda)$. Otherwise use $\max(|l_\lambda|,|u_\lambda|)$. For the upper bound on the last coefficient of $F_O$, use $h^D(N-c)^\ell$ with multiplier $\max(0,u_\lambda)$ in the all-even case and the absolute bound otherwise.

Include the factors of $N$ in (1)–(2). To maximize $(N-c)^l/N^k$ take $v=1/N$ and maximize $v^{k-l}(1-cv)^l$. Here $k=d-h$, $l=\ell-1$ for a nonzero difference and $l=\ell$ for the last coefficient. In either case $k>l$ for these uses. For a single size evaluate at $1/N$, and for the full interval use the minimum of $1/m$ and $(k-l)/(kc)$. All these comparisons are rational.

## 4. The omitted terms

The exponential representation of the path average gives nonnegative even coefficients, so only the $O$ tail can hurt the lower bound. As in [Section 5](../alternation/contract.md), bound $|S_t|/[t(N-t)]$ by $u_t$, and let $B=\sum_t u_t$, $V=\sum_tu_t^2$, $U=\max_t u_t$. An upper ratio $\rho=b_*^2<1$ for successive even coefficients starting at degree $D$ is valid if
$$
 \frac{Bb_*}{D+1}+\min\left(2V,\frac{2V}{D+1}+2U^2\right)< b_*^2 .
$$
The argument there uses only an absolute envelope for every partial sum. The list itself need not be symmetric.

For one size, among $n=N-M$ common charges, the sum of any $j$ is bounded in absolute value by $h\min(j,n-j)$. The list with $\lfloor n/2\rfloor$ charges of each sign $\pm h$ and a zero if needed attains all those bounds in descending order. The $O$ batch is centrally symmetric. Sorting the union of this extremal list and the $O$ batch therefore provides simultaneous envelopes, even when the actual background is asymmetric.

For a range use $u_t=h/\max(t,N-t)$. The inequalities
$$
 B\le1.4 h,\qquad V\le h^2(2/m+2/m^2),\qquad U\le 2h/m
$$
follow by integral comparison. For even $N$ sum the decreasing functions $1/t$ and $1/t^2$ over the right half by the left neighboring unit intervals and add the midpoint separately, subtracting the two missing endpoint terms. For odd $N$ use convexity on the centered unit intervals. This gives $B\le 2h\log 2<1.4h$.

Subtract $\rho/(1-\rho)$ times the last upper bound from Section 3 after normalization by $2^h(h-1)!$, and also subtract all the possible losses above $h$ with the same normalization. The remaining powers of $z$ are bounded by 1. The following lower bounds are rounded down from [the rational calculation](power.txt).

| $h$ | $N$ | $D$ | $J$ | lower bound in (1) |
|---:|---:|---:|---:|---:|
|6|32–127|20|direct|2.0733|
|6|128–511|24|direct|2.0452|
|8|128–511|24|direct|2.0222|
|6|all from 512|26|148|2.0346|
|8|all from 512|26|148|2.0078|
|10|all from 512|26|148|1.1656|
|12|all from 2048|30|160|1.9578|

## 5. Arithmetic certificate

[dyadic.hpp](dyadic.hpp) uses nonnegative numbers $n2^e$ with $2^{62}\le n<2^{63}$, plus exact zero. For addition shift the smaller mantissa, retaining a flag for all discarded bits, and renormalize on overflow. Products use a 128-bit integer with either 62 or 63 low bits removed. For division by a small positive integer, shift the numerator so that the quotient has the required size, then round by ordinary integer division. Exact rational factors are first bracketed on a grid of step $2^{-384}$. All operations are monotone on nonnegative inputs, so two full passes with downward and upward rounding suffice. The final additions and subtractions use GMP integers after outward rounding to the grid of step $2^{-192}$. [power.py](power.py) uses fractions, checks that every partition with parts at least two is present exactly once, and tests strict positivity with the stronger threshold 1. No floating-point library, statistical test or random selection is required.

Run [check_power.sh](check_power.sh) with a 64-bit C++17 compiler supporting unsigned 128-bit integers, GMP, Python 3.10+ and assertions enabled.

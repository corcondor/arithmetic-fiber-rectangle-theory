# No fixed precision on the unscaled integers separates the three branches from zero

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

Consider any positive modulus $M$. It may be the least common multiple of any finite list of moduli. Each of the following families contains an infinite arithmetic progression of positive indices satisfying
$$
                        0\ne L_m\equiv0\pmod M .
$$

* $m=c11^h$ with any prescribed $h\ge1$ and any prescribed unit class of $c$ modulo $11^b$, $b\ge1$.
* $m+1=c11^h$ with the same freedom.
* $m=17+22t$ with $t\equiv\alpha\bmod11^b$ for any fixed $b\ge1$, where $\alpha$ is the [unique interpolated root](../eleventh/exception.md).

Here $L_m$ is the integer of the original bracket. The conclusion concerns examining $L_m$ modulo a fixed integer together with the stated 11-adic information. It makes no claim about the effectiveness of tests on normalized coefficients, primes chosen as a function of $m$, comparisons of valuations or analytic estimates.

## A uniform divisibility estimate

Let $n=m-1$, $s=\nu_p(2m^2(m+1))$, and $\epsilon=1$ for $p=2$ and 0 otherwise. At every prime
$$
 \boxed{\nu_p(L_m)\ \ge\ \nu_p(n!)+\nu_p(m+1)+(2n-1)\epsilon
               -\left\lfloor\frac{n}{p^s(p-1)}\right\rfloor .}
$$
Indeed by [the integral factorization](../eleventh/layers.md),
$$
 L_m=4^n n!(m+1)[x^m]\beta G\exp\left(\sum_{i\ge1} N_i x^i/i\right)
$$
where $G$ is integral, $N_i\in p^s\mathbb Z_p$ and $\beta$ starts in degree one with $2\beta$ integral. The last claim follows from $x\beta=W^2(WW')'-(WW')^2/2$. In a term with $a_i$ copies of the $i$th exponent monomial we have $\sum i a_i\le n$. The loss in valuation at that index is bounded by
$$
 a_i(\nu_p(i)-s)+\nu_p(a_i!)\ \le\
 a_i\left(\nu_p(i)-s+\frac1{p-1}\right)
 \ \le\ \frac{i a_i}{p^s(p-1)}.
$$
For $\nu_p(i)<s$ the middle expression is nonpositive. Otherwise put $j=\nu_p(i)-s$ and use $1+(p-1)j\le p^j$. Summing and using integral valuations proves the bound. When $s\ge1$ the right side goes to infinity with $m$ at fixed $p$. For $p\ge3$ it suffices to keep $\lfloor n/p\rfloor$ in the factorial valuation. At 2 the additional $2n-1$ already suffices.

## Constructing actual nonzero indices

At 11 impose the specified congruence by setting $m\equiv 11^h c$ or $11^h c-1\bmod11^{h+b}$ in the first two cases. In the last case impose $m\equiv 17+22u_b\bmod 22\cdot11^b$ with $u_b$ the least nonnegative representative of $\alpha$. Impose also
$$
 m\equiv12\bmod169,\qquad
 m\equiv0\bmod p\quad\text{for all odd }p\mid M,\ p\notin\{11,13\}.
$$
The Chinese remainder theorem gives one progression in each case. The congruence at 13 gives $\nu_{13}(m+1)=1$, so the [first layer of the 13-adic bound](minus13.md) proves **nonvanishing on the entire progression**. At every $p\mid M$ we have $s\ge1$, including at 2, except possibly for 11 on the last branch. There the exceptional valuation formula gives
$$
 \nu_{11}(L_m)\ge\nu_{11}((m-1)!)-t-\nu_{11}(t!)
 \ge\lfloor(m-1)/11\rfloor-t-\lfloor t/10\rfloor\ \longrightarrow\ \infty .
$$
Thus deleting an initial finite segment suffices. In the third family the same argument works with an arbitrary fixed prefix in place of $u_b$.

## Checks

[precision.py](precision.py) checks the bound by [exact integer intervals](../fourth/intervals.py) at the first 160 indices and 37 primes (5920 comparisons). It also constructs three progressions for $M=(\prod_{p<160}p)^{100}$, with $h=27$, $c\equiv1+11+11^3\bmod11^4$ in the first two, and 512 prescribed digits of $\alpha$ in the third. For the first two representatives of each it checks the congruences and lower bounds. It does not construct the integers $L_m$ at hundreds-of-digits indices. See [the exact output](precision.txt).

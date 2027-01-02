# Inert primes through 200000 and the original single bracket

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

Fix $\chi(p)=(p/167)(p/193)$ in Legendre notation. This is the Kronecker character of $D=-32231$. With $f(r)=2r^2(r+1)$ and $u_n(r)$ as in the [original equation](../thirteenth/curvature.md), write $\delta_i(p,r)=u_{ip}(r)-u_i(r)\bmod p$.

**Finite theorem.** For every inert prime $32000< p\le200000$ and every $r=1,2,3$,

$$
\delta_1(p,r)\ne0,\qquad p\nmid L_{2p+r}.
$$

In particular $p^2\nmid L_{2p+1}$ in this range. This follows from the [prime-step recurrence](../fifth/scalar.md), the unit seeds $L_1,L_2,L_3=1,-36,1728$ and the [multiplier formula](../thirteenth/scan.md)

$$
L_{2p+r}\equiv L_r\big(-4 f(r)\delta_1(p,r)\big)^2\bmod p .
$$

| Range, always restricted to $\chi(p)=-1$ | Primes | Rows | First discrepancy zero |
|---|---:|---:|---|
| $5\le p\le32000$ |1775|5325|only $(43,3)$|
| $32000< p\le100000$ |3014|9042|none|
| $100000< p\le200000$ |4184|12552|none|

The first two lines use the [preceding table](../fourteenth/residues.txt). The last uses [signed.txt](signed.txt). The last column in each data file is $-1$ if a nonzero first discrepancy made a second pass unnecessary. This sentinel conveys no value of $\delta_2$. Each of the 7198 primes above 32000 passes already at the first step in all three rows. In row 1, including the earlier interval, all 8973 inert primes from 5 to 200000 pass. We have no result here on the next prime of failure in row 1, or whether one exists.

## Reproducibility and independent arithmetic

The [program](signed.cpp) uses the [block algorithm](../fourteenth/scan.md) with the Newton recurrence described there. It computes to $N=p$ using centered signed convolution with block size 512 and transform length 1024. Here

$$
N\lfloor p/2\rfloor^2\le2\cdot10^{15}
<74100737\cdot74592257/2,
$$

and $(1+\lfloor N/512\rfloor)74592257^2<2^{62}$. The second pass uses the [direct convolution](../fourteenth/wide.cpp) if invoked. The [range verifier](range15.py) recomputes the prime list by trial division and the sign separately by $(-32231)^{(p-1)/2}\bmod p$. It checks keys and rows, then in direct mode recomputes row 1 at $100003,149771,199999$ without the block transform. All three [results](range15.txt) agree. The full mode regenerates every new row. To regenerate earlier rows use the [previous driver](../fourteenth/reproduce.sh).

The [original triangular calculation](square15.cpp) also evaluates two actual integers modulo $p^2$, independently of the Newton recurrence. The endpoints are the first and last inert prime in the new interval.

| $p$ | $\delta_1(p,1)$ | $m=2p+1$ | $L_m\bmod p^2$ | $L_m\bmod p$ |
|---:|---:|---:|---:|---:|
|100003|96293|200007|757326614|3895|
|199999|142366|399999|14672626642|100005|

The [two residues](square15.txt) agree modulo $p$ with $256\delta_1^2$. To see the scaling directly use $K=W^3/x^2$, $z_0=1$, $jz_j=f(m-j)[x^j]Kz$ and $\beta_0=(W^2(WW')'-(WW')^2/2)/x$ in the [reversal formula](../eighth/method.md). Store $Z_j=p^{\lfloor j/p\rfloor} z_j\bmod p^2$ for $j< m< p^2$. Divide by the unit part of $j$ and multiply earlier terms $Z_i$ by $p^{\lfloor(j-1)/p\rfloor-\lfloor i/p\rfloor}$. Only two blocks contribute. Likewise in $p^2[x^m]\beta_0 z$ the indices $i< p$ drop out. Multiply by the unit part of $(m-1)!$, by $m+1$ and by $4^{m-1}$. The widened version uses unsigned 128-bit products. For $p\le200000$, $m<600000$, even sums with an extra factor $p$ are less than $600000p^5<2^{108}$. Single 64-bit operations before widening, including $2(m-j)^2(m-j+1)$, are below $2^{64}$.

## Effect on the integer-zero problem

At any positive integer zero $L_m=0$, the [three-shift argument](../fourteenth/scan.md) gives for each $r=1,2,3$ a prime $p_r$ with

$$
\boxed{p_r>200000,\quad\chi(p_r)=-1,\quad
\nu_{p_r}(m-r)>0\ \text{odd},\quad\delta_1(p_r,r)=0.}
$$

Indeed $\chi(m-r)=-1$ by the four signs at the two factors of the discriminant. Apply the [valuation theorem](../fourteenth/sampling.md) to any odd-exponent inert divisor of $m-r$. A unit first discrepancy excludes a zero. The separate [offset test](../fourteenth/scan.md) handles the only earlier hit $(43,3)$. No prime can divide two of the three consecutive shifts since these primes exceed 2. If $m\equiv r\bmod2$, the same valuation theorem also forces $\delta_2(p_r,r)=0$ or equivalently $p_r^2\mid L_{2p_r+r}$.

In particular any odd zero would require simultaneous failures at two distinct primes in rows 1 and 3. An even zero would require a failure in row 2. For $m=17+22\alpha$ with $\alpha$ a nonnegative integer, division of $m-1$ and $m-3$ by 2 gives the consecutive integers $11\alpha+8$ and $11\alpha+7$ with these respective mandatory divisors. This is a necessary condition. The [uniform algebraic result](reflection.md) does not exclude these failures.

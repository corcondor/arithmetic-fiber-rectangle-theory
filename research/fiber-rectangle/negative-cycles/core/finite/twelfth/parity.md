# Separating the two parities and translating the polynomial by the 11-adic root

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

**Finite theorem.** Let $L_m=L_{G_m}$ for $G_m=\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5$. The following three zero-free bounds hold.

| Positive index $m$ | Inclusive upper limit |
|---|---:|
| Even | $10^{745}$ |
| Odd | $10^{740}$ |
| $11\nmid m(m+1)$ | $10^{819}$ |

The first two give an unconditional bound of $10^{740}$ on the whole positive axis. The last uses the [512-digit lift](root.md). The proofs are finite integer calculations with congruences. They require neither testing every integer up to the bound nor a statistical model for the lift.

## 1. A second discrepancy and the parity of the index

Use the notation of [the two-step interpolation proof](../eleventh/layers.md) including the series $U$, and write $\delta_j=[x^{jp}]U(x;r)-[x^j]U(x;r)\bmod p$. Here $U_p$ in the [old prime tables](../eighth/method.md) denotes the set of initial roots, not a coefficient of that series. $W_p$ is the set of multiplier roots.

**Lemma.** Suppose $p\ge11$ is prime, $1\le r\le p-2$, $p\nmid L_r$, $\delta_1=0$ and $\delta_2\ne0$. For every $q\ge0$, at $m=r+2pq$,

$$
\nu_p(L_m)=\nu_p((m-1)!)-q-\nu_p(q!).
$$

In the interpolation proof take $s=0$, $a=2p$, $q=b+pT$, $0\le b< p$, and $m_0=r+ab$. At nonnegative integer $T$ we have

$$
F(T)=\sum_{l\ge0}p^l q_{\underline l}\sigma^{-l}[x^{r+al}]R.
$$

For $l\ge2$ each term has valuation at least $(1-\theta)l-\theta r/a>0$, since $\theta\le11/15$ and $r/a<1/2$. At $l=1$ the required degree is less than $3p$. In the logarithm of the residual exponential each $e_d$ for $d<2p$ is divisible by $p$ since its numerator is $N_d(m)-N_d(m_0)$, divisible by $p^2$, and $\nu_p(d)\le1$. Their exponentials have integral coefficients. Degree $2p$ has been removed. For $2p< d<3p$ all $e_d$ are integral and occur at most once. Hence $[x^{r+2p}]R$ is integral, and the $l=1$ term vanishes modulo $p$ as well. At $l=0$,

$$
[x^r]R=[x^r]\beta z\equiv
\frac{L_r}{4^{r-1}(r-1)!(r+1)}\not\equiv0\pmod p
$$

by the triangular recurrence in degrees below $p$. This makes $F$ a unit and proves the lemma by (5) of the cited proof.

Any hypothetical positive zero has $m>10000$ by the [earlier bound](../eleventh/sieve.md). For each $11\le p\le10000$ with $U_p$ empty and $W_p$ nonempty and of a single parity $e$, test both discrepancies for all $r\in W_p$. There are 256 tests at 205 primes. Exactly $(13,5)$ and $(509,56)$ fail the nonzero second discrepancy. Discard **both primes entirely**. For every remaining such prime, and $m\equiv e\bmod2$, a zero requires

$$
p\mid m(m+1).
$$

Indeed the [prime-step formula](../fifth/scalar.md) would otherwise give $m\bmod p=r\in W_p$. Then $m-r$ is even and divisible by $p$, contradicting the lemma. The use of parity is essential here.

Let $Q_e$ be the product of the 450 primes of the [previous certificate](../eleventh/sieve.md) times these extra primes of parity $e$. The added sets have sizes 105 and 98 for $e=0,1$, respectively. The products have 1946 and 1933 decimal digits.

## 2. One polynomial for both parities, a second for the exceptional root

For the 450 original primes with $W_p$ empty, the only alternative to $p\mid m(m+1)$ at a zero is $m\equiv t_{p,r}\bmod p^{B_p}$ at one of the 445 simple branches. The [corrected interpolation proof](../eighth/lift.md) and [earlier verifier](../eleventh/sieve.py) give these residues. We recalculate them from the stored nodes.

Write $m=a+My$.

* In the common case take $a=0,M=1$ and $K=30$. The degree-17 polynomial $D$ has coefficients in [part 1](common1.txt), [part 2](common2.txt) and [part 3](common3.txt), concatenated in ascending degree. It has no root modulo 11.
* In the exceptional case $11\nmid m(m+1)$, the [uniqueness theorem](../eleventh/exception.md) forces $m=17+22\alpha$ at a zero. Set $a=17+22(\alpha\bmod11^{512})$ using the least nonnegative residue, and $M=22\cdot11^{512}$. Then $y\ge0$, $e=1$. Take $K=20$. The [degree-20 polynomial](exceptional.txt) has no root modulo 3.

Both choices have $\gcd(M,Q_e)=1$ for the parities used. At each original branch set $z=(t_{p,r}-a)M^{-1}\bmod p^{B_p}$. For $D(Y)=\sum c_iY^i$ the verifier checks every congruence

$$
\sum_{i\ge j}\binom ij c_i z^{i-j}\equiv0\bmod p^{K-jB_p},
\qquad 0\le j\le\deg D,\quad jB_p<K.
$$

These are 2104 and 1401 checks respectively. They are linear constraints on the integer vector $(c_i)$. As in the earlier search one may impose the constraints one digit at a time and seek short vectors after weighting column $i$ by the expected scale of $y^i$. Only the displayed coefficients and tests are needed for the proof.

At any zero, each $p\mid Q_e$ not dividing $m(m+1)$ must be an original prime with $y\equiv z\bmod p^{B_p}$. Taylor expansion gives $p^K\mid D(y)$, including the terms with $jB_p\ge K$. Thus, putting $R=\gcd(Q_e,m(m+1))$,

$$
Q_e^K\mid R^K D(y),\qquad D(y)\ne0.
$$

For $1\le m\le T$ we have $0\le y\le\lfloor T/M\rfloor$, so a contradiction follows whenever

$$
(T(T+1))^K\sum_i |c_i|\lfloor T/M\rfloor^i<Q_e^K.
$$

The right side divided by the left side is larger than $10^{59}$, $10^{61}$ and $10^4$ in the order of the theorem. All comparisons are integer comparisons. The same test fails at the next power of ten in each case. A failure of this sufficient test says nothing about the existence of zeros.

## 3. Checks and scope

Run `python3 -B parity.py` for the [certificate](parity.py) and compare with [the output](parity.txt). Use `python3 -B parity.py full` to regenerate [the table](second.txt) by [the integer recurrence](second.cpp) through degree $2p$. In the latter the convolution sums are bounded by $20000\cdot10000^2$ and all scalar products fit signed 64-bit arithmetic. For the inherited data see [the previous computation](../eleventh/sieve.md). To reconstruct the 512-digit residue see [the root proof](root.md).

In particular, if $\alpha$ is an ordinary nonnegative integer, it satisfies $17+22\alpha>10^{819}$. This is strictly weaker than proving that its digits never terminate.

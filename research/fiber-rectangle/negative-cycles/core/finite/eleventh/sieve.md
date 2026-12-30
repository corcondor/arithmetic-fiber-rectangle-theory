# An auxiliary polynomial for the original bracket

Original idea by Yuta Shibahara. Research developed jointly with AI. 31 December 2026. Unrefereed.

**Finite theorem.** For the unmodified word $G_m$, its integer $L_m$ is nonzero for every $1\le m\le10^{581}$. A second theorem below bounds the number of zeros in an interval arbitrarily far out. Neither theorem proves nonvanishing in all degrees.

## 1. The local information

Use the conventions and exact computations of [the two prime tests](../eighth/method.md), [the interpolation theorem](../eighth/lift.md) and [the earlier certificate](../eighth/certificate.md). For each prime $p$, write $U_p$ for the zeros of $L_r$ and $W_p$ for the zeros of the multiplier $\lambda_p(r)$ modulo $p$, both for $1\le r\le p-2$. Take all primes $5\le p\le10000$ with $W_p$ empty, and the additional good prime $14407$ from [the ninth calculation](../ninth/reproduce.sh). Write $Q$ for their squarefree product.

| Number of initial roots | 0 | 1 | 2 | 3 | 4 | 5 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Number of primes | 152 | 187 | 85 | 17 | 8 | 1 |

Suppose $p\mid Q$ and $p\nmid m(m+1)$. If $p\mid L_m$, then $r=m\bmod p$ belongs to $U_p$ by [the prime-step formula](../fifth/scalar.md). Write $m=r+pq$. For each of the 445 pairs $(p,r)$ we verify that the local function $F$ of the interpolation theorem has $(F(1)-F(0))/p$ a unit. Consequently there exists a unique $\alpha_{p,r}\in\mathbb Z_p$ such that

$$
 \nu_p(L_{r+pq})=1+\nu_p(q-\alpha_{p,r}).
$$

Here $\nu_p(0)=+\infty$. In particular **at most one integer zero in the entire progression** is possible. To locate it modulo $p^{B_p}$ we compute $a_{p,r}=r+p(\alpha_{p,r}\bmod p^{B_p-1})$. At the 182 branches already covered in [digits.txt](../eighth/digits.txt), keep the previous precision. For the 263 added branches use $B_p=7$ for $p<1800$ and $B_p=5$ otherwise. If $U_p$ is empty put $B_p=1$. The [extra nodes](nodes.txt) give $p,r,B_p$ and $F(0),\ldots,F(B_p-1)$ modulo $p^{B_p}$. The verifier uses [Newton interpolation and successive lifting](../eighth/bounds.py), checks $B_p<p$ on every branch, and rejects a missing branch or singular slope.

## 2. One polynomial instead of subsets of exceptional primes

Let $K=20$, $T=10^{581}$, and let $D(X)=\sum_{i=0}^{14} c_i X^i$ have [these fifteen integer coefficients](witness.txt), constant term first. Its defining tests are the following linear congruences for each branch $a=a_{p,r}$ and every $j\ge0$ with $j B_p<K$:

$$
 [X^j]D(a+X)=\sum_{i\ge j}\binom ij c_i a^{i-j}
       \equiv 0 \pmod{p^{K-jB_p}}.
$$

We sought coefficients small after weighting column $i$ by $10^{580i}$, imposing one digit of a congruence at a time by integer linear combinations. The explicit coefficients are a certificate. No success estimate or rounding assumption from the search enters the proof.

**Divisibility lemma.** Put $e_p=\min(B_p,\nu_p(L_m))$, $R=\gcd(Q,m(m+1))$. For every positive $m$ we have

$$
 \prod_{p\mid Q}p^{\lceil K e_p/B_p\rceil}\mid R^K D(m).
$$

Indeed primes dividing $R$ contribute through $R^K$. For other primes with $e_p>0$, the valuation formula gives $m\equiv a\pmod{p^{e_p}}$. Each term in the Taylor expansion at $a$ has valuation at least $\max(0,K-jB_p)+j e_p\ge K e_p/B_p$, which proves the lemma.

The [exact check](sieve.txt) finds no root of $D$ modulo 2, so $D(m)$ never vanishes on the integers. For $1\le m\le T$ it checks

$$
 0< |R^K D(m)|\le (T(T+1))^K\sum_i |c_i|T^i < Q^K.
$$

If $L_m=0$, every $e_p=B_p$, impossible by the lemma. In fact even simultaneous divisibility of $L_m$ by all $p^{B_p}$ is impossible in this range.

## 3. Any interval, with no bound on its location

**Theorem.** Suppose $m_1<\cdots<m_s$ are positive zeros. Then

$$
 (m_s-m_1)^{\binom{s}{2}}\ \ge\ \prod_{i<j}(m_j-m_i)
 \ \ge\ \prod_{p\mid Q}p^{\lfloor\max(0,s-|U_p|-1)^2/4\rfloor}.
$$

For each $p$, at most $|U_p|$ zeros lie outside the two classes $0,-1$ modulo $p$ by the global uniqueness on each simple branch. If $b,c$ count the zeros in those two classes, at least $\binom b2+\binom c2$ differences are multiples of $p$. For fixed $b+c$ this is minimized at the most even split. With $b+c\ge s-|U_p|$ this gives the stated exponent. Multiply the divisibilities for distinct primes. This argument applies to **any** finite collection of empty-multiplier primes with verified simple branches.

In particular the checker proves that every interval of length $10^{585}$ contains at most ten positive zeros, and every interval of length $10^{600}$ contains at most eleven. These facts are independent of the polynomial search.

## 4. Counting exceptional primes across different zeros

For a zero $m$ call a prime $p\mid Q$ absent if $p\nmid m(m+1)$. Each such prime uses a simple branch that no other zero can use. Therefore the sum of the numbers of absent primes over **all** positive zeros is at most 445. All but at most 445 zeros must satisfy $Q\mid m(m+1)$.

For $m\le X$, the absent primes have product at least $Q/(X(X+1))$. If even the $d-1$ largest primes of $Q$ have product smaller than this, every such zero uses at least $d$ branches. Thus $Z(X)\le\lfloor445/d\rfloor$. Exact integer comparisons give the following bounds.

| $X$ | $10^{600}$ | $10^{650}$ | $10^{700}$ | $10^{750}$ | $10^{780}$ | $10^{789}$ |
|---|---:|---:|---:|---:|---:|---:|
| Minimum absent |96|71|45|20|5|1|
| Upper bound for $Z(X)$ |4|6|9|22|89|445|

These bounds use the absolute location of the interval, unlike Section 3. They are upper bounds only. No positive zero has been found.

## 5. Reproduction

From this directory run `python3 -B sieve.py | diff -u sieve.txt -` with Python 3.10 or later and assertions enabled. This checks the saved data, every Taylor congruence, the root obstruction and all size comparisons by integer arithmetic. To regenerate the 263 additional rows from the series and re-evaluate $14407$, use `python3 -B sieve.py full` with a C++17 compiler and GMP. The previously computed tables are unchanged. For their original generation see [sixth](../sixth/README.md), [seventh](../seventh/README.md) and [eighth](../eighth/reproduce.sh). No sampling model for primes, modular-form conjecture, or physical experiment is used.

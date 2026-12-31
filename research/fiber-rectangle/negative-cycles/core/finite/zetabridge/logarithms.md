# Ordinary discrepancies at nearly every shift via a lower bound for logarithms

An extension of [the shift estimate](shifts.md) for Yuta Shibahara's conjecture. AI-assisted research draft, unrefereed. The additional input is Matveev's theorem. No assumptions on the distribution of prime divisors of a candidate integer are used.

## 1. Result for the original integer sequence

Let $L_m=0$ be a hypothetical sufficiently large zero. Fix any $0<\alpha<1$. Write
$$
\begin{gathered}
 L=\log m,\quad T=\log L,\quad F=T/\log T,\\
 R=\lfloor L e^{-F}\rfloor,\quad k=\max\{j:\Lambda(j)\le R^\alpha\},
 \quad A=\Lambda(k),\quad X=R/A,
\end{gathered}
$$
where $\Lambda(j)=\operatorname{lcm}(1,\ldots,j)$. Here $L$ without an index is a real parameter. The estimates of [the shift argument, Section 3](shifts.md) give
$$
 A=L^{\alpha+o(1)},\qquad X=L^{1-\alpha+o(1)},\qquad k\asymp_\alpha T .
$$
The usual prime number theorem would give $k\sim\alpha T$. The elementary estimates suffice below.

**Theorem.** For all but $o(X)$ of the $X+O(1)$ shifts $u$ with $1\le u\le R$ and $u\equiv m\bmod A$, let $\mathcal P_u$ consist of the primes $p>X$ dividing $m-u$ such that $p\nmid m(m+1)$ and
$$
 \delta^{[0]}_1(p,u)=\cdots=\delta^{[0]}_k(p,u)=0.
$$
Then, with $D=\lceil 3/(1-\alpha)\rceil$,
$$
 \boxed{\quad
 \sum_{p\in\mathcal P_u}\nu_p(m-u)\log p\ \ge\ 
 \frac{\log m}{(\log\log m)^{2D+2}}.\quad} \tag{1}
$$
The sets $\mathcal P_u$ are pairwise disjoint. For each such prime put $r_p=u\bmod p$ in $[1,p-2]$. The ordinary curvature and integer tests are
$$
 \operatorname{ord}_{z=0}\det\Psi_{r_p}\ge(2k+3)p,\qquad
 \nu_p(L_{r_p+Ap})\ge A-\left\lfloor\frac{pA}{(p-1)(k+1)}\right\rfloor .
 \tag{2}
$$
For $A<p$ the floor can be replaced by $\lfloor A/(k+1)\rfloor$. These follow from the curvature formula and [the all-layer sample estimate (6)](shifts.md), since $\nu_p((r_p+Ap-1)!)\ge A$.

**Number or size of primes.** On the same rows, for every fixed $B>0$, either $\mathcal P_u$ contains a prime exceeding $(\log m)^B$, or
$$
 \#\mathcal P_u\ge (1/2-o(1))\frac{\log\log m}{(\log\log\log m)^2}.
 \tag{3}
$$
Multiple occurrences of one prime are counted only once in (3). The estimate does not require the large-prime alternative to fail. More precisely, Section 3 gives an inequality that remains valid after deleting any specified subset of primes of sufficiently small total weight.

This allows all $0<\alpha<1$ for **ordinary** discrepancies, and improves the proportion of successful shifts to $1-o(1)$. Compared with the elementary result the parameter $R$ is slightly smaller, and the lower bound (1) for the logarithm of the product is weaker than a fixed positive multiple of $\log m$.

## 2. Separating two shifts

Use [the finite estimate (3)](shifts.md) with these $R,k$. Its hypotheses hold for large $m$, and only $o(X)$ rows are discarded since $\pi(X)=o(X)$ and the [interval theorem](../cusp/README.md) bounds the number of zero anchors by $o(X)$. In particular the two isolated 7-adic branches admit the exact anchor formula (4) of the shift estimate without discarding any zero anchor. On each retained row write
$$
 m-u=B_u \prod_{p\in\mathcal S_u\cup\mathcal P_u}p^{\nu_p(m-u)},
 \qquad B_u=(m-u)/H_u,\qquad
 \log B_u=O(R\log R).
$$
Here $\mathcal S_u$ consists of the structural primes of $H_u$, meaning those with $s_p(u)>0$. They divide $u(u+1)$ and are greater than $X$. Consequently
$$
 \#\mathcal S_u\le\frac{2\log(R+1)}{\log X}\le D,\qquad
 p\le R+1\quad(p\in\mathcal S_u)
$$
for large $m$. The factorization and the bound on $\log B_u$ follow from the finite estimate and its height proof. The ordinary primes in it are exactly $\mathcal P_u$, because $\nu_p(m-u)\ge1$ already preserves layer zero.

We use [E. M. Matveev, Izvestiya Mathematics 64 (2000), 1217–1269, Corollary 2.3](https://doi.org/10.1070/IM2000v064n06ABEH000314), choosing $B^*$ in equation (1.4) and the second constant in (2.6). In degree one it gives the following bound for $n\ge2$ positive rational bases $\gamma_i\ne1$. For integer exponents $b_i$, put $B^*=\max_i|b_i|$ and let $H_i$ be the larger of the coprime numerator and denominator of $\gamma_i$. If $\ell=\sum_i b_i\log\gamma_i\ne0$ then
$$
 -\log|\ell| < 2^{20}(1+\log B^*)\prod_{i=1}^n(64\log H_i).
 \tag{4}
$$
Indeed the absolute logarithmic height is $\log H_i$, at least both $|\log\gamma_i|$ and $0.16$. Independence of the logarithms is not assumed. For $n=1$ the same weaker bound follows from $|\log\gamma_1|\ge1/H_1$.

## 3. A bound after deleting arbitrary small sets of primes

For a subset $S\subseteq\mathcal P_u$, set
$$
 w(S)=\sum_{p\in S}\log(64\log p),\qquad
 M_u(S)=\sum_{p\in\mathcal P_u\setminus S}\nu_p(m-u)\log p.
$$
For each integer
$$
 0\le Z\le Z_*=\lfloor F/2-(D+2)\log T\rfloor,\qquad
 h(Z)=L e^{-2Z}/T^{2D+2},
$$
there is at most one retained row $u$ on which some $S$ satisfies both
$$
 w(S)\le Z,\qquad M_u(S)<h(Z).
$$

Suppose two distinct rows $u,v$ admit such subsets $S_u,S_v$. Absorb all the ordinary factors outside $S_u$ into $B_u$, writing the resulting integer as $B'_u$, and do the same for $v$. For either row we have
$$
 \log B'_u\le O(R\log R)+h(Z)\le 2h(Z)
$$
for large enough $m$ uniformly in $Z$, because $h(Z)\ge L e^{-F} T^2\ge R T^2$. Now the real logarithm
$$
 \ell=\log\frac{m-u}{m-v}
 =\log\frac{B'_u}{B'_v}+
 \sum_{p\in\mathcal S_u\cup S_u}\nu_p(m-u)\log p
 -\sum_{p\in\mathcal S_v\cup S_v}\nu_p(m-v)\log p
$$
is nonzero and $|\ell|\le 2R/m$ by the mean value theorem. In (4) drop the rational base $B'_u/B'_v$ if it equals one. Otherwise its $\log H_i$ is at most $2h(Z)$, because cancellation can only decrease the numerator and denominator. There are at most $2D$ structural bases with $\log p\le 2T$. The ordinary bases left in the two sums cost a combined product $\prod(64\log p)\le e^{2Z}$. All integer exponents have absolute value at most $L/\log 2$ for large $m$. Consequently
$$
 L-\log(2R)\le -\log|\ell|
 \ll_\alpha T\,h(Z)\,T^{2D}e^{2Z}
 =\frac{L}{T}.
$$
This contradicts $\log(2R)=O(T)$ for sufficiently large $m$. The bound is uniform over the number of ordinary bases because the factor $64$ for each is included in $w$.

Remove the at most $Z_*+1=O(T)=o(X)$ exceptional rows for these choices of $Z$. On every remaining row, **simultaneously for all these $Z$ and all subsets**,
$$
 \boxed{\qquad w(S)\le Z\quad\Longrightarrow\quad
 M_u(S)\ge h(Z).\qquad} \tag{5}
$$
The empty set with $Z=0$ gives (1). Taking $S=\mathcal P_u$ shows $w(\mathcal P_u)>Z_*$. If all the primes are at most $(\log m)^B$, each costs at most $\log(64BT)$. Since $Z_*\sim T/(2\log T)$ we obtain (3). Even if a few primes are much larger than $(\log m)^B$, (5) controls the prime powers left after all the smaller primes are removed whenever their total weight is at most $Z_*$.

The argument applies uniformly to all four 7-adic possibilities. It would suffice to preclude such large systems of ordinary prime discrepancies for large candidate indices and then settle the remaining bounded cases. The argument itself gives no such upper bound and does not prove all-order nonvanishing.

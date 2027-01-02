# Exact degree for the outer letters of weights 5 and 7

**柴原勇太 (Yuta Shibahara, corcondor) × AI** · 2 January 2027 JST.
Unrefereed. Shibahara proposed the weight variation and the question
about loss of information. AI made the large-prime argument below.

**Theorem.** Let $D=4$ or $6$, and $E\ge2$ even, $E\ne D$.
At every $r=k+1\ge2$ the polynomial in the [two-coefficient
theorem](proof.md) loses its highest power if and only if
$D\mid E$ and $k>E-D$.

By the shift computation, the question is whether
$\nabla^k R(2)=0$ with $R(x)=(x^E-1)/(x^D-1)$. If $D\mid E$,
the assertion follows just by the degree and positivity of the
polynomial coefficients. For $k\le E-D$, the polynomial part
dominates by §5 of that proof. Otherwise the polynomial part makes
no contribution. We prove nonvanishing of every difference of
the remaining proper fraction at 2. The upper node is $N=k+2$.

## 1. An isolated prime

Put $Q_4(j)=j^2+1$ and $Q_3(j)=j^2+j+1$.
We need a prime $p>2N+1$ dividing $Q_l(j)$ for some $2\le j\le N$.
For $l=4$ we suppose $N\ge4$. For $l=3$ take $N\ge3$, and require
$2j\ne N+1$. An elementary proof, including the extra exclusion, is
given below. The idea of comparing a quadratic product to a
factorial is in [J. Cilleruelo, *Squares in*
$(1^2+1)\cdots(n^2+1)$](https://www.sciencedirect.com/science/article/pii/S0022314X07002235).
See also his [work on least common multiples of quadratic sequences](https://arxiv.org/abs/1001.3438).

For $D=4$ the proper fraction is $1/Q_4(x)$. If $N=3$ compare
$1/5$ with $1/10$. Otherwise, among the nodes, only $j$ is a root
modulo $p$ because another root would be $-j$. Multiplication of
the difference by $Q_4(j)$ and reduction modulo $p$ leaves the
nonzero signed binomial coefficient at $j$.

For $D=6$ use $Q=Q_3$. The proper fraction is
$$
             \frac{u(x)}{Q(x)Q(x-1)},\qquad
 u(x)=\begin{cases}
 1&E\equiv2\pmod6,\\
 x^2+1&E\equiv4\pmod6 .
 \end{cases}
$$
The other root $-1-j$ is absent on $1,\ldots,N$. Multiplication by
$Q(j)$ and reduction modulo $p$ leaves just the terms at $j$ and,
if $j<N$, at $j+1$. Neither numerator vanishes at a surviving node.
If $j=N$ we are done. Otherwise the consecutive signed binomial
weights have ratio $-(N-j)/(j-1)$. The respective partner
denominators are $Q(j-1)=-2j$ and $Q(j+1)=2(j+1)$ modulo $p$.

* If $u=1$, cancellation would require $jN-1=0\bmod p$,
  so $N\equiv j^{-1}\equiv-1-j\bmod p$. This contradicts
  $0<N+1+j<p$.
* If $u=x^2+1$, then $u(j)=-j$ and $u(j+1)=j+1$ modulo $p$.
  Both fractions left after removing $Q(j)$ are $1/2$.
  Cancellation would require $2j=N+1$, which we excluded.

This proves the theorem once the large-prime assertion is checked.

## 2. Finding the prime without an asymptotic input

The [interval certificate](quadratic.py) covers $N<2^{18}$
with just 13 tuples. A tuple $(a,b,j,p)$ verifies the same prime
and root throughout $a\le N\le b$. In the $l=3$ case this interval
avoids $2j-1$. The proof below only uses the second computation in
that certificate for a short rational inequality on primes.

For $N\ge2^{18}$ put $x=2N+1$ and $Q=Q_l$.
Let $U=\prod_{j=1}^N Q(j)$, and use binary logarithms throughout.
Call $p\equiv1\bmod l$ split, $p\equiv-1\bmod l$ inert,
and the remaining prime ramified. Inert primes do not divide $U$,
since a root would have multiplicative order $l$. At the ramified
prime each divisible factor has valuation one, by inspection modulo
4 or 9, and $\nu_p U\le\nu_p(x!)$.
At a split prime there are two simple roots when roots exist.
The derivative is a unit and each root lifts uniquely by solving the
linear congruence for one more digit. The involution exchanging
the roots is $t\mapsto-t$ or $t\mapsto-1-t$. At $q=p^s$, reflect
the hits on the second root to the first. The two sets of positions
are disjoint and lie in an interval of endpoint distance $\le x$.
There are at most $\lfloor x/q\rfloor+1$ hits.
It follows that
$$
 \nu_p U\le\nu_p(x!)+\lfloor\log_p((N+1)^2)\rfloor.
$$

Write $\theta_2(y)=\sum_{p\le y}\log_2 p$. The elementary bound
$\theta_2(y)\le2y$ follows by induction. For $y=2t+1$ the primes
in $(t+1,2t+1]$ divide $\binom{2t+1}t<2^{2t}$ for $t\ge1$.
For an even integer $>2$ no prime is added. The number of split
primes $\le y$ is at most $y/l$. Thus the total possible excess
of split primes $\le x$ over the factorial on the logarithmic scale
is at most
$$
 2\sum_{p\le x,\ {\rm split}}\log_2 x
 \le 2\theta_2(x)+\frac{2x}{l\ln2}<5x.
$$
For the integral here, sum $\int_p^x dt/t$ over split primes.
For the saving just use inert primes up to $2^{16}$. Rounding each
summand down to a multiple of $2^{-24}$, the certificate gives
$$
 \sum_{p\le2^{16},\ {\rm inert}}\frac{\lfloor\log_2p\rfloor}{p}
 \ \ge\ \frac{108822576}{2^{24}}\ >\ 6.4 .
$$
For $l=3$ the numerator is $114295175$. Using only
$\lfloor x/p\rfloor$ from the factorial saves more than
$6.4x-2^{17}$.

Finally $U>(N!)^2$ and $x!\le x4^N(N!)^2$.
Consequently the log of the part of $U$ supported on primes
$>x$ is greater than
$$
       0.4x-2^{17}-\log_2 x>2\log_2 x\qquad (x\ge2^{19}+1).
$$
The last inequality holds at the endpoint and the gap increases.
One term has logarithm less than $2\log_2 x$. Thus one can even
exclude a specified term, in particular the possible middle term.
The term at 1 has no large factor. This finishes the proof.

[Certificate output](quadratic.txt) · [Other outer weights](tail.md)

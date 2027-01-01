# The natural law of the binary valuation error

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Unrefereed.
We use the original single Lie word throughout. The question here
is how well a specific binary binomial predicts its valuation as
the **depth** varies. Probabilities below are limiting frequencies
or normalized Haar measures. There is no randomness hypothesis.

## 1. Result

With $S_m,B_m,E(m)$ of [the lifting theorem](lifting.md), the
natural densities of all the events $S_m B_m\ne0,\ E(m)=h$,
$h\in\mathbb Z$, exist, are strictly positive, and sum to one.
They are unchanged by imposing any one fixed progression modulo an
odd positive integer, with densities then relative to that progression.
All of this also holds separately in either parity. In particular
both exceptional events $S_m=0$ and $B_m=0$ have density zero.

There is an effectively approximable constant $C$ such that
$$
\begin{aligned}
 0&\le C-\Pr(E\ne0) \le 2^{-39},\\
 0&\le C2^{-h}-\Pr(E\le-h)\le 2^{1-h-5\cdot2^{h+3}}
                              &&(h\ge1),                       \tag{1}\\
 \Pr(E\ge h)&\le 2^{-c h/(1+\log^* h)} &&(h\text{ large}).
\end{aligned}
$$
Here $c>0$ is absolute and $\log^*$ counts iterations of
$\log_2$ down to 1. In particular the law has finite absolute
moments of all orders. This last assertion concerns the limiting
law. We do not claim convergence of unbounded empirical moments.
We prove the positive-tail estimate in [the separate Gauss-norm
argument](tail.md), which does not use any previous sparsity
bound for integer zeros.

## 2. Truncations and frequencies

Fix $Q=2^a$, $a\ge1$, and $\delta=0,-1$. Use the progression
$m=Qk+\delta$, $k$ odd. From [the one-end formula](left.md) put
$$
 b=2m-\Lambda(m),\quad i_0=2Q+2\delta,\qquad
 w=\frac{b-i_0}{4Q}=\frac{F_\delta(k)-1}{2}.
$$
Thus $w$ is an isometric coordinate on the parameter $(k-1)/2\in
\mathbb Z_2$. Every fixed binary class of $w$ has its usual
frequency among positive odd $k$, even in a fixed odd-modulus
progression. Conversely $m=m(w)$ takes values throughout the
chosen chart and $\nu(m(w)-m(w'))=a+2+\nu(w-w')$.

Truncate (7) of the one-end formula to $1\le i\le I$ in both
fractions. On the chart use the constant $(-1)^{m+1}$, the
analytic removals at the lower end proved there and the same
upper terms. The upper denominators that have a zero on the
chart are precisely
$$
                i=i_n=i_0+4Qn,\quad n=0,1,\ldots,
       \qquad b-i_n=4Q(w-n).                                 \tag{2}
$$
Remove these finitely many points for now. The remaining
truncation is continuous, so a test of its valuation against
a fixed integer has the Haar frequency. Indeed outside arbitrarily
small balls about the removed points the test is a finite union
of classes by compactness.

**Tail transfer.** For every fixed integer $h$, errors made by
truncating in the test $\nu(S_m/B_m)\ge h$ have upper relative
density tending to zero as $I\to\infty$. Here and in this assertion
we can ignore $B_m=0$, a set of density zero as proved below.
For the analytic bounds on all lower terms at once see §1 of
[the tail proof](tail.md). They tend uniformly to zero on the
chart after removal, and at positive integers with $B_m\ne0$ the
terms with $i\ge m$ vanish. Indeed a lower denominator cannot
vanish there for $i\ge m$ unless $s=-i$, in which case the factor
$p_i=i\binom{m-1}i$ still vanishes outside the removed quotient.
The same is true for the upper terms with $i\ge m$ away from
the removed points.

For the upper terms with $I<i<m$, an exceptional denominator
for this test would require
$$
                 \nu(2m-i-\Lambda(m))\ge \lceil 11i/16\rceil-h.  \tag{3}
$$
We used (6) in the one-end proof, weakening the necessary bound by
a digit if needed. At large $i$ this costs one class of relative
density at most $2^{a+2+h-\lceil11i/16\rceil}$ by (2). The
series converges. To justify a union bound with infinitely many
classes for ordinary integer inputs, the following uniform tail
estimate is useful.

**Four points.** For $m\le X$ set $P=\lceil6\log_2 X+8\rceil$.
There are $O(X^{2/3})$ integral pairs
$$
 1\le m\le X,\quad 0\le u\le2X,\quad
                        \nu(u-\Lambda(m))\ge P.              \tag{4}
$$
At most one $u$ occurs for each $m$. In fact every third divided
difference of $\Lambda$ at distinct binary integers has valuation
exactly three. The coefficient of $m^3$ is $2(r_0+r_1)$ of
valuation three and all higher coefficients belong to $16\mathbb Z_2$
by [the radius theorem](radius.md). Divided differences of
monomials have integral coefficients, by expanding $(1-tm)^{-1}$.
Take four pairs with all $m$ congruent modulo $2^A$ where
$A=\lceil(4\log_2 X+6)/6\rceil$. The determinant with rows
$(1,m,m^2,\Lambda(m))$ has valuation between $6A+3$ and
$6\log_2 X+3$ by the Vandermonde formula. Replacing the last
column by $u$ preserves this valuation. But the nonzero integer
determinant then has magnitude at most $48X^4<2^{6A+3}$,
a contradiction. There are at most three pairs per class,
which proves (4).

Consequently the part of (3) whose required precision exceeds
$P$ costs zero density, by taking $u=2m-i$. The rest costs the
sum of the relative densities plus $O_{Q,h}(1+\log X)$ in
**counting** errors, with the same argument in each fixed
odd-modulus progression. Exact zeros of $B_m$ are already
covered by (4). This proves tail transfer.

On the Haar side the series converges almost everywhere. Indeed
$\nu(w-n)\ge n$ happens for only finitely many positive $n$ off
a null set, by the geometric series. Nonpole upper terms have
uniformly decaying tails since $\nu(b-i)\le a+1$ for those.
Thus for every fixed threshold the natural frequency agrees
with the valuation test on the almost-everywhere limit, taking
$\nu(0)=\infty$. Convergence gives eventual agreement at each
point where the series converges. The upper-tail bound of
[the tail proof](tail.md) shows there is no atom at infinity.
This proves existence and total mass one per chart. It also
proves that zeros of $S_m$ have density zero, since for each
$h$ they are included in the upper-tail test or $B_m=0$.
The weight of the chart among all $m$ is $2^{-a-1}$. The
weights sum to one and the tail $a>A$ has density $2^{-A}$.
This justifies taking the mixture over all charts.
The strict positivity for each integer, in each parity and
each prescribed odd-modulus progression, follows from the
[lifting theorem](lifting.md). We do not use strict positivity
in every individual chart.

## 3. A sum of simple fractions and an odd term

In (7) of the one-end proof let
$$
 A_n(w)=(-1)^{i_n}p_{i_n}B_{i_n}^+(m(w))/(4Q),\quad
 c_n=A_n(n),\qquad v_n=\nu(c_n).
$$
We use $2^{-\infty}=0$ and put
$$
 C_{Q,\delta}=\sum_{n\ge0}2^{-v_n},
 \qquad C=\sum_{a\ge1}\sum_{\delta=0,-1}2^{-a-1} C_{2^a,\delta}.
$$
These are counts of binary balls with multiplicities. A residue here
is the residue in the **$w$ coordinate**. For $n=0$, the evaluations
at the first pole in [the even note](count.md) and
[the odd note](odd.md) give $v_0=T-1\ge3$. The shift of one comes
from $F-1=2w$. The valuations extend to that point by continuity,
using the values for arbitrarily close positive integer parameters.
For $n\ge1$ we have
$$
 v_n\ge \nu(i_n)+\lceil11 i_n/16\rceil-a-2
      \ge 5n,\qquad v_n\ge5n+1\quad(n\ge8).                  \tag{5}
$$
The weakest lower bound is at $Q=2,\delta=-1$, where it is
$\lceil 11n/2-5/8\rceil$.

Moreover $A_n(w)-A_n(w')$ is divisible by $2(w-w')$.
Indeed $B_i^+$ is 1-Lipschitz in $m$, by (6) of the one-end proof
and the binomial difference estimate there. Its multiplier $p_i$
is even for $i=i_n$. In the other difference the possible loss
of $\lfloor\log_2 i\rfloor$ digits in the binomial is covered by
$\nu(i)+\lceil11i/16\rceil\ge1+\lfloor\log_2 i\rfloor$ for even
$i\ge2$. Changing from $m$ to $w$ pays for $4Q$.
Thus after subtracting $c_n/(w-n)$ the summand is even. Every
nonpole upper term is also even, by (10) in the one-end proof.
This follows at general binary inputs too, since the bound
forcing (2) precedes the integer constraint $i<m$.
All lower terms are even by their removal. Almost everywhere
the sum therefore has the form
$$
                   U(w)+\sum_{n\ge0}\frac{c_n}{w-n},
                 \qquad U(w)\in\mathbb Z_2^\times .           \tag{6}
$$
There is no need for an assumption that all $c_n$ are nonzero.

For $h\ge0$ give index $n$ the ball
$\nu(w-n)\ge v_n+h$ (empty for a zero residue), of mass
$2^{-v_n-h}$. Outside their union the event in (1) does not occur.
When exactly one ball is present it does occur. For $h>0$ this
is strict domination. For $h=0$ the special case of a term of
valuation zero gives an even sum with $U$, hence $E\ne0$,
up to the null set of zeros. The balls with $n<2^{h+3}$
are pairwise disjoint because their valuations are at least
$h+3$. The difference between the sum of the masses and the
event probability is nonnegative and at most twice the sum
from $n\ge2^{h+3}$ on. One copy covers those balls and one
covers the possible loss from the disjoint balls. By (5) the
difference is at most $2^{1-h-5\cdot2^{h+3}}$, proving (1)
also for the mixture. This is a deterministic error estimate.

## 4. A strict imbalance between the two sides

The sign of the error is almost balanced, but it has a strict
bias. The first collision of two balls computes it:
$$
 \boxed{\displaystyle
 \left|\Pr(E<0)-\Pr(E>0)-\frac{3}{2^{57}}\right|
                        \le2^{-85}.}                        \tag{7}
$$
All probabilities here combine both parities. This is a bias
in the **valuation error**, not the real sign of $L_m$.

Restrict the balls for $h=0,1$ to $0\le n<16$. For $h=1$
they are all disjoint. For $h=0$ the only possible intersection
is $n=0,8$ on the chart $Q=2,\delta=-1$, by (5), since only
there $v_0=3$. On that chart the finite calculation gives
$$
                         v_8=54.                             \tag{8}
$$
In fact the center for this calculation is $F=17$, the
coefficient index $i_8=66$. It is enough to solve for $k$
modulo $2^{56}$ and use the Lipschitz bound for $A_8$,
retaining 55 digits after division by $4Q$.

On the smaller ball $\nu(w-8)\ge54$, $\nu(w)=3$.
The term at zero is an odd unit. Exactly half of this smaller
ball has $\nu(w-8)=54$. There the two odd terms and $U$ give
an odd unit and $E=0$. On the other half the term at eight
strictly dominates and $E<0$. This reasoning for the first
sixteen indices needs only that $U$ is odd, and applies outside
the omitted active balls. Therefore the loss relative to the sum
of masses for $E\ne0$ is $3\cdot2^{-55}$ on that chart,
or $3\cdot2^{-57}$ after multiplying by its weight $1/4$.

For $n\ge16$, the first bound of (5) is at least
$88+5(n-16)$. Using twice the omitted mass bounds the error
in this loss by $2^{-86}$ at $h=0$ and $2^{-87}$ at $h=1$.
If $D_0=C-\Pr(E\ne0)$ and $D_1=C/2-\Pr(E<0)$, then
$\Pr(E<0)-\Pr(E>0)=D_0-2D_1$, proving (7).
In particular this difference is positive. A finite frequency
comparison at the sizes used in the direct bracket checks could
not resolve that difference.

## 5. Numerical enclosures

The following are rigorous bounds within the argument above,
rounded outwards. See [the finite calculation](mass.py) and
[its output](mass.txt).

| Quantity | Lower bound | Upper bound |
|---|---:|---:|
| $C$ | 0.0487170310051557305141 | 0.0487170310051557305142 |
| $\Pr(E = 0)$ | 0.9512829689948442903025 | 0.9512829689948442903026 |
| $\Pr(E < 0)$ | 0.0243585155025778652570 | 0.0243585155025778652571 |
| $\Pr(E > 0)$ | 0.0243585155025778444403 | 0.0243585155025778444404 |

The first row is a sum of masses with multiplicity. The other
rows distinguish exact valuation agreement, a lower valuation
(large binary absolute value), and a higher valuation
(additional cancellation). The density in the second row is
**not** the density of nonzero Lie coefficients.

For $1\le a\le5$ use $v_0=T-1$ and (5), summing until the
first lower bound in (5) reaches 78. For fixed $Q,\delta$ this
bound increases by at least five per step, so twice the first
omitted bound on the mass suffices. Compute the retained $v_n$
with cap 78 by lifting $F(k)=2n+1$ to 79 digits and evaluating
$A_n(w)$ there to 78 digits. The estimate on $A_n$ proves that
this recovers each capped value. For capped terms use the interval
$[0,2^{-78}]$. For $a\ge6$ the first valuation is at least 97
and $v_n\ge97+5n$ for $n\ge1$ by the first bound of (5).
With chart weights this is an error of at most $2^{-101}$
per parity. Apply §4 for the losses $D_0,D_1$.

All these enclosures are for the limiting law. They are not
estimates of the sampling error in a finite run.

# When the binomial test fails but the bracket survives

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Unrefereed.
Notation and the definition of a failure are from [the one-end theorem](left.md).
This note is about even depths and does not count binomial failures
as zeros of the original coefficient.

## 1. Three possible outcomes

Let $Q=2^a\ge2$, $m=Qk$ with $k\ge3$ odd. Define
$$
 F(k)=k-\Lambda(Qk)/(2Q),\qquad D_1=\nu(F(k)-1),
 \quad T=3Q/2+a+1,\quad \gamma=3Q/2-1/(4Q).
$$
Call $j$ a secondary candidate if
$$
 3\le j<k/2,\quad j\text{ odd},\qquad
                      \nu(F(k)-j)\ge\lceil\gamma j\rceil .     \tag{1}
$$
If there is **no secondary candidate**, then
$$
 \begin{array}{c|c|c}
 \text{range}&\text{valuation}&\text{conclusion}\\ \hline
 D_1<T&\nu(S_m)=\nu(B_m)<\infty&L_m\ne0\\
 D_1=T&\nu(S_m)>\nu(B_m),\quad\nu(B_m)<\infty&\text{possible zero}\\
 T<D_1<\infty&\nu(S_m)=\nu(B_m)+T-D_1&L_m\ne0\\
 D_1=\infty&B_m=0,\ S_m\ne0&L_m\ne0 .
 \end{array}                                                   \tag{2}
$$
In particular in this range a failure is equivalent to $D_1\ge T$.
A zero requires the equality $D_1=T$. There are actual integer inputs
in the last two rows taken together, even at arbitrarily large $a$.

## 2. The leading residue is exactly computable

The decisive assertion is
$$
                        \nu(B_{2Q}^+(Qk))=3Q/2.                \tag{3}
$$
Recall the static factor $a(u)^m T(u)/(v(u)\zeta'(u))$
from (3) of [the one-end theorem](left.md). In this paragraph
$T(u)$ means the series in that formula. Scaling by
$X=2^{3/4}u$ and reducing as in [the inverse proof](inverse.md),
write $A=A(X^4)$, so $A=1+X^4 A^9$. Then $a,v$ both reduce to
$A$ and $T(u)/v(u)$ reduces to $A^2$ by (2) there, since
$\delta_u A=0$ in characteristic two.
Change coefficient variable from $\zeta$ to $u$:
$$
 [\zeta^l]\frac{a^m T}{v\zeta'}=[u^l]\frac{a^{m-l-1}T}{v}.
$$
For $l=2Q$, $p=m-2Q+1$ and $d=Q/2$, the leading coefficient
after scaling is
$$
 [z^d]A(z)^p=\frac{p}{9d+p}\binom{9d+p}{d}\equiv1\bmod2.
$$
For $Q=2$ the coefficient is just the odd number $p$. For
$Q\ge4$, $p$ is positive odd, $d$ is even and the single one bit
of $d$ is absent in $8d+p=m+2Q+1$. The coefficient formula
follows by reversion of $A-1=z A^9$ over the integers.
Replacing $\zeta$ by $1-y$ does not affect this conclusion,
as all higher coefficients have strictly higher valuation.

The nonstatic multiplier minus one has weight-$\tau$ valuation
at least one by §3 of the one-end theorem. Here
$\tau=3/4-1/(8Q^2)$, so $1+2Q\tau>3Q/2$ and
$(2Q+1)\tau>3Q/2$. Thus the term $t_{2Q}$ retains valuation
$3Q/2$ and all $t_{2Q+r}$ with $r>0$ have higher valuation.
This proves (3). The bound on the other terms in (7) of the
one-end theorem is exactly what gives (1), since any possible
upper witness has $i=2Qj$, $\nu(i)=a+1$.

We have
$$
 \nu\binom{Qk-1}{2Q}=\nu(k-1)-1,\qquad
                  \nu(F(k)-k)=a+2.
$$
For the first equality use
$\binom{Qk-1}{2Q}=\big(\prod_{h=1}^{2Q}(Qk-h)\big)/(2Q)!$. The only atypical factor is $h=Q$.
For $D_1\le a+2$ the first upper summand ($i=2Q$)
is even since $3Q/2>a+2$ for $Q\ge4$. For $Q=2$ use
$3Q/2=3$ and, when $D_1=3$, $\nu(k-1)\ge3$. For $D_1>a+2$ we have
$\nu(k-1)=a+2$. Thus when $D_1$ is finite the first upper
summand has valuation exactly $T-D_1$ in this second range.
Under the hypothesis excluding (1) every other fraction in (7)
is even. The constant is odd. This proves the first three rows,
including the strict inequality at the tie. At an exact resonance
use the simple linear factor in $B_m$ and the nonzero residue (3).
This proves (2).

## 3. Infinite families of genuine failures

The map $F$ is a bijective isometry of $\mathbb Z_2$ congruent
to the identity modulo two, by the coefficient bound on $\Lambda$.
Let $d\ge T$ and take the unique odd integer $1\le k_d<2^d$
such that $F(k_d)\equiv1\bmod 2^d$. It exceeds one since
$\nu(F(1)-1)=a+2$. No $j$ in (1) can occur: otherwise
$$
 \nu(j-1)\ge\min(d,\lceil\gamma j\rceil)>\log_2(j-1).
$$
The same exclusion works for any positive solution $k<2^{d+1}$
of this congruence since $j<k/2$. For each $Q$ take the two
solutions with $d=T$ in this larger interval. Exactly one has
$D_1=T$, the other $D_1>T$. **Both** exhibit a failure, and the
latter **cannot** be a zero. The depths thus obtained are distinct
as $a$ varies by their exact 2-adic valuations. No assertion that
$k_d$ is always a new integer for fixed $Q$ is needed.

## 4. Relative frequency

Among odd $k$ in any fixed progression modulo an odd positive
integer, the relative lower and upper densities of failures
are both in
$$
 \boxed{\displaystyle
 \left[2^{1-T}-E,\ 2^{1-T}+E\right],\qquad
 E=\frac{2^{1-3\gamma}}{1-2^{-2\gamma}}.}                       \tag{4}
$$
In particular the leading term is asymptotically sharp as $a$
increases. This statement concerns failures of the binomial
formula. For actual zeros a much stronger general bound is
available in [the interval paper](../cusp/README.md).

Indeed $D_1\ge T$ is one class modulo $2^T$ and a particular
$j$ in (1) costs at most one class modulo $2^{\lceil\gamma j\rceil}$.
To sum an infinite family of classes a tail argument is needed.
Here is the determinant argument of [the adjacent-depth note](../adjacent/edges.md)
in the present normalization. Restrict to $k\le K_0$ and put
$H=QK_0$. For $\gamma j>3\log_2 H+6$ the pair
$(m,n)=(Qk,2Q(k-j))$ has $m\le H,\ 0<n\le2H$ and
$\nu(n-\Lambda(m))>3\log_2 H+6$. For fixed $k$ there
is at most one such $j$. The second divided difference
of $\Lambda$ at any three distinct multiples of $Q$ has
valuation three: the quadratic coefficient is $2R(0)$ of
valuation three and the higher terms have second divided
differences belonging to $2^3 Q\mathbb Z_2$. This follows by
expanding a monomial, using its homogeneous second divided
difference and the bounds in [the radius proof](radius.md).

Consequently for three such pairs whose first coordinates are
congruent modulo $2^A$, $A=\lceil(2\log_2 H+5)/3\rceil$,
the determinant with rows $(1,m,n)$ has valuation between
$3A+3$ and $3\log_2 H+3$. Indeed the determinant with
$\Lambda$ in place of $n$ is the Vandermonde determinant
times this divided difference, and the errors have higher
valuation. This is impossible since the nonzero integer
determinant would have absolute value at least $2^{3A+3}$
and at most $12H^2$. Thus the tail contains $O(H^{2/3})$
pairs. The other $O_Q(1+\log K_0)$ possible values of $j$
can be counted one at a time with bounded rounding errors.
Summing the geometric series gives (4) by (2).

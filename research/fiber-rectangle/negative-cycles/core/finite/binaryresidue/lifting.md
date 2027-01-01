# Every integer occurs as a valuation error

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Unrefereed.
This note concerns the original single bracket. It uses the cancellation
at **every** lower pole proved in [the one-end theorem](left.md). All
valuations are binary. We compare with the moving binomial coefficient,
not with the sign or magnitude of a real number.

## 1. The theorem

Use
$$
 S_m=\frac{L_m}{4^{m-1}(m-1)!},\qquad
 B_m=\binom{2m-1-\Lambda(m)}{m-1}.
$$
Write $E(m)=\nu(S_m)-\nu(B_m)$ only when both numbers are nonzero.

**Theorem.** For every integer $h$, for each choice of parity,
there are infinitely many $m$ of that parity with
$$
                 S_m B_m\ne0,\qquad E(m)=h.                    \tag{1}
$$
In fact the set in each parity has **positive lower natural
density**. The assertion persists in every prescribed residue
class modulo a fixed odd positive integer.

More precisely, let $Q=2^a\ge16$, $m=Qk+\delta$ with positive
odd $k$, and
$$
 \begin{array}{c|cc}
    &\delta=0 &\delta=-1\\ \hline
 T &3Q/2+a+1 &3Q/2+2
 \end{array}
 \qquad F(k)=k-\Lambda(m)/(2Q).
$$
For $0<h\le2^T$ and for every negative integer $h$ we produce
an example with
$$
                  1<k<2^{T+|h|+2}.                             \tag{2}
$$
An explicit rule for choosing its bits is given in §4.
For $h=0$ one can simply take $k=3$. For any fixed $h$ the
condition on $T$ holds for all sufficiently large $a$.

In particular one can force arbitrarily many additional binary
zeros after division by $B_m$ without the Lie coefficient being
zero. This rules out any **constant** bound on the amount of
cancellation at the first upper pole. It does not rule out a
true integer zero.

## 2. A regular part with controlled variation

Use $i_0=2Q+2\delta$, $s=m-\Lambda(m)$ and $b=m+s$.
On odd $k\in\mathbb Z_2$ the map $F$ is a bijective isometry
onto the odd elements, by [the radius estimate](radius.md).
On the ball $\nu(F(k)-1)\ge T$, parametrize by
$$
 x=(F(k)-1)/2^T\in\mathbb Z_2,\qquad b=i_0+2Q\,2^T x .
$$
Hence $\nu(k-k')=T+\nu(x-x')$. In (7) of
[the one-end proof](left.md), write $p_i=i\binom{m-1}{i}$ and
extend the lower summands to all $i\ge1$ by their removable
values. Put
$$
 M=i_0+2Q\,2^T .
$$
Define $R_*(x)$ as the constant $T_m(1)$ plus **all** lower
summands and the upper summands with $1\le i<M$, $i\ne i_0$.
Define
$$
 A_*(x)=\frac{(-1)^{i_0}p_{i_0} B_{i_0}^+(m)}{2Q\,2^T}.
$$
We claim both functions are odd units and that for each of them
$$
               \nu(g(x)-g(x'))\ge1+\nu(x-x').                 \tag{3}
$$

### The lower terms

Use $z=(k-1)/2$ on the whole odd ball. Work with restricted
power series in $z$ (coefficients tend to zero); their Gauss
valuation is the minimum coefficient valuation. A series of Gauss
valuation at least $v$ has differences of valuation at least
$v+\nu(z-z')$. Here $m=Q+\delta+2Qz$.

In this norm, the Laurent coefficients in (3) of the one-end proof
satisfy
$$
       \nu_{\rm G}(t_j)\ge j/2,\qquad
       \nu_{\rm G}(t_{-j})\ge j/4\quad(j>0).                  \tag{4}
$$
Indeed $f(m)$ has Gauss valuation at least $a+1\ge5$.
The iteration for $G$ converges in ordinary Gauss valuation
on coefficients and gives (5) of that proof in Gauss valuation.
After integration the nonconstant coefficients of $J$ have
at least two digits left at weights $1/2$ on the positive side
and $1/4$ on the negative side. Use
$j/4-\nu(j)\ge-1$ for $j\ge1$. The same holds for the constant
by summation. Exponentiation preserves these two digits.
For the static power of the inverse series $a(u)$ write
$a(u)^{Q+\delta}\exp(2Qz\log(-a(u)))$.
The constant of $-a(u)$ at $\zeta=0$ is 1; its difference
from 1 has weighted valuation at least $1/4$ at positive
weight $1/2$, by the scaled inversion. The logarithm therefore
has weighted valuation at least $-1$. The displayed exponential
converges in the parameter and the stated weights. This proves
(4), using also the static bounds and the multiplier estimate
for $U$.

For any ordinary integer $l$,
$$
        \nu_{\rm G}\binom{m+l}{i}\ge-i/(2Q).
$$
In the numerator each block of $2^j$ consecutive factors contributes
at least one multiple of $2^j$ for $1\le j\le a+1$; count
divisibility level by level. The omitted factorial contributions
are at most $\sum_{j>a+1}i/2^j=i/(2Q)$. Consequently
$$
 \nu_{\rm G}(B_i^-)\ge i/4,\qquad
 \nu_{\rm G}(B_i^+)\ge i/2,\qquad
 \nu_{\rm G}(p_i)\ge-i/(2Q).
$$
The sums defining $B_i^\pm$ converge in this parameter norm.

Either $s+i$ has constant term of valuation less than $a+1$
and all other coefficients of higher valuation, or it is
$2Q$ times a linear factor $z-z_0$ times a unit of Gauss
valuation zero with inverse integral. Indeed after removing the
constant, $s$ is $2Q(z+8g(z))$ with integral restricted $g$,
by the coefficient bound on $\Lambda$. In the second case solve
for $z_0$ by contraction and divide the difference by $z-z_0$.
The lower numerator $B_i^-$ vanishes there by (8) of the
one-end theorem. Division by this linear factor preserves the
Gauss bound by expanding differences of powers. In both cases
$$
       \nu_{\rm G}\frac{p_i B_i^-}{s+i}
                    \ge i(1/4-1/(2Q))-a-1 .
$$
The series over $i$ converges. Since
$\nu(z-z')=T-1+\nu(x-x')$, its differences satisfy (3).
At integer $m$ terms beyond $m-1$ vanish even after removal of
the pole because the factor $p_i$ is kept outside the quotient.
The terms are even by the original argument and continuity.

### The other upper terms

For $i\ne i_0$ below $M$, put $d_i=\nu(i_0-i)<a+1+T$.
Then $\nu(b-i)=d_i$ is constant. Write $\eta=1/2-1/(2Q)$.
In taking differences of $p_i B_i^+/(b-i)$ the numerator
and denominator changes respectively gain at least
$$
            T-1+\eta i-d_i,\qquad
            T+a+1+\eta i-2d_i
$$
in addition to $\nu(x-x')$. Both are at least one:
if $i\le i_0$ use $d_i\le a+1$; if $i>i_0$ use
$\eta i\ge 2\log_2 i$ for $i\ge30$.
All these upper summands are even. For a noneven summand the
argument of (10) in the one-end theorem requires
$i=2Qj+2\delta$ with $j$ odd and $j\ge3$. But $j<1+2^T$
would give $\nu(F(k)-j)=\nu(j-1)\le\log_2(j-1)$,
too small in both [the even](count.md) and [the odd](odd.md)
criteria. This reasoning uses only integrality of integer-valued
binomials, so also holds at 2-adic inputs. The constant
$T_m(1)=(-1)^{m+1}$ is fixed on this ball by parity. Hence
$R_*$ is an odd unit satisfying (3).

### The first upper numerator

By the evaluations in [the even](count.md) and [the odd](odd.md)
notes the three valuations on this ball are
$$
 \begin{array}{c|ccc}
 \delta & \nu(i_0)&\nu\binom{m-1}{i_0}&\nu(B_{i_0}^+)\\ \hline
 0 & a+1 & a+1 &3Q/2\\
 -1& 1 & 2 &3Q/2+a.
 \end{array}
$$
For the odd row the error in the outer formula has valuation
at least $a+T$. The computations extend by continuity from positive
odd integers. Each row sums to $a+1+T$, proving the unit assertion
for $A_*$. Also the product estimate in the parameter Gauss norm
above gives a gain of at least $\eta i_0-a-2$ in addition to
$\nu(x-x')$ for $A_*$, since $\nu(z-z')=T-1+\nu(x-x')$.
For $R_*$ we can retain a gain of $T-a-2$ from the same
proof. These stronger estimates are used for the examples. In differences $B_{i_0}^+$ gains
$\nu(m-m')=a+T+\nu(x-x')$ by the Lipschitz estimate; the binomial
gains this much less at most $\lfloor\log_2 i_0\rfloor$.
Applying these two estimates separately to the numerator proves
(3) for $A_*$.

## 3. Lifting one digit at a time

It follows that
$$
                      \Psi(x)=x R_*(x)+A_*(x)
$$
is a bijective isometry of $\mathbb Z_2$ with $\Psi(x)\equiv x+1\bmod2$.
Indeed in the difference the term $(x-x')R_*(x)$ strictly dominates
the others; each finite quotient is therefore permuted.
There is precisely one root $\xi$ of **this truncated function**,
and it is odd. For a positive integer input on the indicated ball
with $x\ne0$, if
$$
        \nu(b-i)<i/2\qquad(M\le i\le m-1),                    \tag{5}
$$
then $B_m\ne0$ and
$$
         S_m/B_m=\Psi(x)/x+\text{a term of valuation }>2^T.   \tag{6}
$$
Indeed for $i\ge M$ the bounds on the upper coefficients give
strictly more than $(\tau-1/2)i\ge3i/16>2^T$ for each remaining
summand. The lower terms have all been included. Therefore for a
unit $x$ an integer zero with (5) would require
$x\equiv\xi\bmod 2^{2^T+1}$. Without (5) a further upper pole
interferes, so $\xi$ is not asserted to be a zero of the bracket.

## 4. Realizing the specified errors

For $0<h\le2^T$ specify $\nu(\Psi(x))=h$. Modulo $2^{h+1}$
this determines exactly one class of $x$, and it is odd. Put
$L=T+h+2$. The condition prescribes $F(k)$ modulo $2^{L-1}$.
Choose its next bit to be one and take the representative
$0<k<2^L$ of the unique corresponding class under the isometry
$F$. It is odd and exceeds one because
$\nu(F(1)-1)<T$. For $i\ge M$, a violation of (5) would
require $i=2Qj+2\delta$, $j<k/2$, and
$$
              \nu(F(k)-j)\ge i/2-a-1>L .
$$
But $j<2^{L-1}$ and $F(k)$ has its top bit one modulo $2^L$.
This is impossible. Now (6) gives (1).

For $h=-n<0$ take $L=T+n+1$, prescribe
$F(k)\equiv1+2^{T+n}\bmod 2^L$ and use the representative
$0<k<2^L$. Then $\nu(x)=n$. To apply the first-residue tables
directly, any secondary candidate would have
$\nu(F(k)-j)>\log_2(j-1)$ and therefore $j-1$ divisible by
$2^{T+n}$. This contradicts $j<k/2<2^{T+n}$.
Thus $E(m)=-n$ without any restriction on $n$.

## 5. Positive density, including in progressions

For positive $h$ the specified class before the top-bit choice
has relative density $2^{-T-h}$ among odd $k$, also in any fixed
progression modulo an odd number. The union violating (5) has
upper relative density bounded by
$$
    \sum_{i\ge M}2^{a+2-\lceil i/2\rceil}
             \le 2^{a+4-M/2} <2^{-T-h}.
$$
An integer denominator imposes at most one class because $F$ is
an isometry. To justify the infinite sum use the determinant
tail argument below. For $h=-n<0$ the class of $k$ given by
$\nu(F(k)-1)=T+n$ has relative density $2^{-T-n}$. Any secondary
candidate in it must have $j\ge1+2^{T+n}$. Its necessary
precision in either table is at least $j$. The total upper
relative density is at most
$\sum_{j\ge1+2^{T+n}}2^{1-j}<2^{-T-n}$.
For $h=0$ discard the class $\nu(F(k)-1)\ge T$ and the secondary
candidates $j\ge3$. Their combined upper relative density is
at most $2^{1-T}+\sum_{j\ge3}2^{1-j}<1$.
Removing finitely many small inputs never affects the argument.
Since $Q$ is a power of two, progressions of $m$ modulo an odd
integer correspond to progressions of $k$.

Here are the details for all three tails. Restrict to $k\le K_0$,
write $H=QK_0$, and split at required denominator precision
$3\log_2 H+7$. Below this cutoff there are $O_Q(1+\log H)$
indices, with bounded counting error for each. Above it a pair
$(m,2m-i)$ is an integral approximation to $(m,\Lambda(m))$
of that precision, with both entries bounded by $2H$. For
secondary candidates use $i=2Qj+2\delta$ and the actual
lower bound on $\nu(b-i)$, at least $a+1+j$.
The second divided difference of $\Lambda$ on the ball
$m\equiv\delta\bmod Q$ has valuation 3 at $\delta=0$ and 4
at $\delta=-1$. Indeed the quadratic coefficients are
$2R(0)$ and $2(R'(-1)-2R(-1))$. For the second use
$\nu(R'(-1))\ge4$ by (2) of [the radius estimate](radius.md).
Higher terms have second divided differences divisible by $8Q$.
The determinant argument of [§4 of the even note](count.md)
now bounds this tail by $O(H^{2/3})$. Its density is zero.
This completes the proof of (1).

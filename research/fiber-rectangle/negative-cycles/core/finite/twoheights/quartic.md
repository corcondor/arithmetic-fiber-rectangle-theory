# The fourth-power denominator

**柴原勇太 (Yuta Shibahara, corcondor) × AI** · 2 January 2027 JST.
Unrefereed. Weight variation and information recovery were proposed
by Shibahara. AI derived this calculation.

**Theorem.** At all positive integers $k$,
$$
         A(k)=\frac1{k!}\nabla^k\left(\frac1{x^4+1}\right)(2)\ne0.
$$
Consequently for $D=8$ and all positive even $E\ne D$ the top
coefficient of $J_{k+1}(2,q)$ drops exactly when $D\mid E$ and
$k>E-D$. Indeed the [short interval proof](short.md) covers
$E=2,6\bmod8$. When $E=4\bmod8$ the residual rational part is
$(x^4-1)/(x^8-1)=1/(x^4+1)$, and the polynomial range was
settled in [the first variation argument](proof.md).

## 1. One coordinate of a product

In $\mathbb Q[X]/(X^4+1)$ write
$$
    V(k)=\prod_{j=2}^{k+2}(j-X)^{-1},\qquad A(k)=[X^3]V(k).
$$
The coefficient refers to the monic remainder. The equality follows
from the identity $[X^3](x-X)^{-1}=1/(x^4+1)$ and the elementary
difference formula for the simple inverse. Extend $V$ backwards by
the same recursion, so $V(-1)=1$, $V(-2)=1-X$ and
$V(-3)=-X(1-X)$. All three have zero third coordinate.

Modulo 5 every factor is invertible. The product of 40 successive
factors is 1: a block of five denominators gives $X-X^5=2X$,
and $(2X)^8=1$. The ten values for $k=0,4,\ldots,36$ are
$3,2,4,3,1,2,3,1,2,4$. This settles $4\mid k$.

## 2. Scaling the dyadic product

Work in $\mathcal O=\mathbb Z_2[X]/(X^4+1)$ with $\nu_2(2)=1$.
The translated polynomial at 1 is Eisenstein at 2. More explicitly,
$X-1$ has valuation $1/4$, and the four summands in the basis
$1,(X-1),(X-1)^2,(X-1)^3$ over $\mathbb Q_2$ have distinct
fractional parts of their valuations when nonzero. Thus valuation
$\ge n$ for integral $n$ is equivalent to membership in $2^n\mathcal O$.
This also means divisibility in the monomial basis.
For odd $j$, $j-X$ has valuation $1/4$, and for even $j$ it is a unit.

Take $-3\le a\le60$, $n(k)=\lfloor(k+1)/2\rfloor$. Define
$$
 U(t)=2^{\lceil n(a)/4\rceil+8t}V(a+64t)\in\mathcal O,\qquad
 u(t)=[X^3]U(t),\qquad t\ge0.
$$
Here $n(a)$ counts odd factors with a minus sign for the backwards
extension. The ratio from one block to the next is
$$
 R(z)=2^8\prod_{j=a+3}^{a+66}(j+64z-X)^{-1}.
$$
The [certificate](quartic.py) gives $R(0)\equiv1\bmod4\mathcal O$
for all 64 classes. The degree-$i$ coefficient for $i\ge1$ has
valuation at least $(6-1/4)i\ge4i$ by expanding the factors
relative to their constants.

Put $\mathcal T g(z)=R(z)g(z+1)$. The degree-$i$ coefficient of
$(\mathcal T-1)^j1$ has valuation at least $2(j+i)$.
For translation minus identity the input degree is at least $i+1$.
For multiplication by $R-1$ the gain at degree $l$ is at least
$2+2l$, including $l=0$. These two facts give the induction, and
justify convergence under translation. Thus the $j$-th forward
difference $d_j$ of $u$ at 0 has valuation at least $2j$ by
evaluation at zero and multiplication by the integral initial value.
Every monomial in $d_j\binom tj$ has valuation at least
$2j-\nu_2(j!)\ge j+1$ for $j\ge1$.

## 3. Exact bounds on each class

It suffices to check the first 16 differences modulo $2^{40}$.
For all 45 nonnegative representatives not divisible by four,
$\nu_2(u(0))\le6$, strictly less than the bounds
$\nu_2(d_j)-\nu_2(j!)$ for every $j\ge1$.
For the other three representatives $a=-3,-2,-1$ the constant is
zero and $\nu_2(d_1)=7,5,6$, respectively, strictly less than all
these bounds for $j\ge2$. Since every $\binom tj$ with $j>0$
has a factor $t$ over the rationals, Newton's formula gives
$$
  \nu_2 u(t)=
  \begin{cases}
   \nu_2 u(0)&a\ge0,\ 4\nmid a,\\
   \nu_2(d_1)+\nu_2(t)&a<0,\ t\ge1 .
  \end{cases}
$$
For the untested tail $j\ge16$ use the bound $j+1$. All these
valuations are finite. The exact zero at the negative anchor
exhausts the possible dyadic root on its progression.

In the [implementation](quartic.py), eight successive factors
are multiplied with each odd inverse first scaled by 2. To keep
only one power of 2 per four odd inverses, divide the result by
8. The raw calculation is carried out with three extra bits and
divisibility is checked before division. The same rule with a
smaller divisor handles partial blocks. [Output](quartic.txt).

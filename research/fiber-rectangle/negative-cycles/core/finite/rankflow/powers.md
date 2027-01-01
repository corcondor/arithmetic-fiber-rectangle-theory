# Only one number of power sums survives

Yuta Shibahara (corcondor) × AI. Unrefereed proof, 1 January 2027.
Here is a use of the full collision polynomial which does not require
dividing by $L_m$. We keep the entire rational expansion in $1/N$.

## 1. An exact identity for the projected series

Use $h=4m+2$, $k=m+1$, the rank-lift test $\mathcal G_m$ and
$H_m$ from [cut.md](cut.md). For the actual centred sample write
$$
    P_j=\sum_{i=1}^N X_i^j,\qquad
    U(t)=\frac1N\sum_{i=1}^N(e^{tX_i}-1).
$$
We have $P_1=0$. For fixed $\ell$ and marks $a_i$ the identity is
$$
 \boxed{\displaystyle
 \mathcal G_m [z^h]\mathbb E\prod_{i=1}^{\ell} U(a_i z)
 =\begin{cases}
      N^{-m} H_m(a_1,\ldots,a_k)&\ell=k,\\
      0&\ell\ne k .
   \end{cases}}                                                \tag{1}
$$
In particular, for $j_i\ge2$ with $\sum j_i=h$,
$$
 \boxed{\displaystyle
 \mathcal G_m\,\mathbb E\prod_{i=1}^{\ell} P_{j_i}
 =\begin{cases}
       N\,(\partial_1^{j_1}\cdots\partial_k^{j_k} H_m)(0)&\ell=k,\\
       0&\ell\ne k .
   \end{cases}}                                                \tag{2}
$$
The coefficient of $N$ in (2) is the **only** possible term. The
test is evaluated on the formal expansion in $1/N$, with finite
negative powers allowed. The factor $N$ comes from the use of sums.
It does not mean a motive has been assigned to a rational number at
a single $N$.

**Proof.** Introduce $V(c)=\sum_{i=1}^N e^{zcX_i}=N+NU(cz)$.
For distinct labels on the left, equality-pattern inversion gives
$$
 \sum_{\substack{i_1,\ldots,i_b\\\text{distinct}}}
    \exp(z\sum_j c_j X_{i_j})
    =\sum_{\pi\vdash[b]} \mu(\pi)\prod_{B\in\pi} V(c_B),\qquad
 \mu(\pi)=\prod_{B\in\pi}(-1)^{|B|-1}(|B|-1)! .                 \tag{3}
$$
This follows by cancellation of permutations with their signs
on each equality class. It is an invertible triangular change of
coordinates, with leading term $\prod_i V(c_i)$.
After expectation the left side is
$(N)_{\underline b}M_N$ by exchangeability. Use (3) also to specify
the lift of the right side from its distinct-label expansion.

Propose the rule that a product of $V(c_i)-N$ gives $NH_m(c)$ at
length $k$, zero at all other lengths, on this cut. Substituting on
the right of (3) chooses $k$ blocks with union $T$ and contributes
$NH_m((c_B)_{B\subseteq T})$ on them. The leftover sum is
$\sum_{\rho\vdash[b]\setminus T}\mu(\rho)N^{|\rho|}
 =(N)_{\underline{b-|T|}}$ by (3) at zero marks.
What remains is exactly [cut.md, (11)](cut.md).
Invertibility proves the proposed rule. Division by $N^\ell$
proves (1). Taking the coefficient of $\prod_i a_i^{j_i}$ gives (2).

In particular the polynomials in $P_j$ which are products of
**more** than $m+1$ power sums are killed, not just those with too
few factors. Equality of the individual labels in a repeated draw is
essential to the exact cancellation. Replacing the independent
draws in (1) by draws without replacement generally introduces
additional terms. For instance at $b=k$ the distinct-label transform
has factor $N/(N)_{\underline k}$ in place of $N^{-m}$.

## 2. A positive observation with exactly one surviving order

For $1\le\ell\le h/2$ define
$$
      B_{h,\ell}(N)=[z^h]\mathbb E\,U(z)^\ell .
$$
Every $B_{h,\ell}(N)$ is strictly positive for $N>1$. To see this,
use centring and Taylor's integral remainder to write
$$
 U(z)=z^2\int_{\mathbb R} e^{zu}\,d\nu_X(u),\qquad
 \int g\,d\nu_X=\frac1N\sum_i X_i^2\int_0^1(1-v)g(vX_i)\,dv .
$$
Therefore
$$
 B_{h,\ell}(N)=
 \frac{\mathbb E\int u^{h-2\ell}\,d\nu_X^{*\ell}(u)}
      {(h-2\ell)!}>0.                                         \tag{4}
$$
The convolution is conditional on the **same** sample $X$. A
nonzero coordinate supplies an interval, the integrand has even
degree and $X$ is almost surely nonzero. This is also a function
of the distances with their order since
$X_i=N^{-1}\sum_j (X_i-X_j)$.

From (1) and the normalization of $G_m$,
$$
 \boxed{\displaystyle
 \mathcal G_m B_{h,\ell}(N)=
   {\bf1}_{\ell=m+1}\,
       \frac{(-1)^{m+1}8m\,m!}{N^m}\,L_m.}                      \tag{5}
$$
At the indicated length **every higher power of $1/N$ cancels** on
this test. Thus nonvanishing is exactly whether the one possible
coefficient survives. This is a positive integral at finite $N$
including collisions. It is not a formula for $L_m$ as the integral
of a positive function after projection. The neighboring positive
quantities in (4) are annihilated identically. Even at length $k$,
unequal positive arguments in (1) preserve strict positivity by the
same proof and give projected values of both signs for $m\ge2$
by [the two-coordinate bound](../squareprobe/kernel.md).
The obstruction is present at a single surviving order.

## 3. Random charges and ordinary cumulants

A useful check of the coefficient normalization uses independent
identically distributed auxiliary marks $Q_i$ independent of $X$,
with moments through degree $h$. Define $\kappa_j$ by the formal
logarithm of the scalar moment generating series through this degree.
Then
$$
 \mathcal G_m [z^h]\mathbb E_{Q,X} \exp(z\textstyle\sum_i Q_iX_i)
   =\frac{N}{k!}
           \sum_{\substack{|\alpha|=h\\\alpha_i\ge2}}
               [a^\alpha] H_m(a)\prod_{i=1}^k \kappa_{\alpha_i}. \tag{6}
$$
Indeed average over $Q$ first. The conditional series is
$\exp(\sum_{j\ge2}\kappa_j z^j P_j/j!)$ through the required order,
and (2) retains precisely the $k$th term of the outer exponential.
These are auxiliary scalar parameters. For real parameters apply the
functional to the polynomial before evaluating them.

For ordinary Poisson marks of mean $\lambda>0$ the right side is
$N\lambda^k H_m(\mathbf1)/k!$. Equivalently the conditional series
is $\exp(N\lambda U(z))$. A Gaussian law gives zero because all
higher cumulants vanish and $h>2k$. For a compound Poisson law with
jump $J$ the answer is $N\lambda^k\mathbb E H_m(J_1,\ldots,J_k)/k!$
for independent jumps. No Poisson distribution of primes is being
assumed. No random law is needed for (1)–(5).

### Compatibility with the earlier expansion

The $N^{-m}$ coefficient in (1) at $\ell=k$ also follows in the
previous lift. The rank lift and the earlier one agree on all tests
on at most $k$ labels as [specified here](overlap.md). More directly,
in the earlier chamber expansion fewer than $k$ labels cannot reach
depth $m$, and the all-distinct term at the first possible order
is the original mixed-moment theorem. The same first coefficient
at all lengths follows from the leading labelled rule. At later
orders with more than $k$ labels the identity here is for the
rank lift. We do not infer equality of arbitrary motivic lifts from
equality of their real periods.

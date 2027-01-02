# Finitely many exceptions and the sign of the leading coefficient

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Unrefereed. The two-weight problem is Shibahara's. AI derived the
following interpolation and sign distributions.

Let $k=r-1\ge1$, $D=a-1,E=b-1$ be unequal positive even integers
as in [the variation theorem](proof.md). Take $D\nmid E$ and
$s=E\bmod D$, $0<s<D$. Here $s$ is an exponent residue.
We consider the leading coefficient $[q^k]J_{k+1}(2,q)$, not $L_{k+1}$.

**Theorem.** For each fixed outer exponent $D$ there is a finite
set of positive integers $I_D$, independent of $E$, such that the
leading coefficient is nonzero whenever $D\nmid E$ and $k\notin I_D$.
There is a terminating way to bound $|I_D|$ from above. It need
not give the largest member. For $D=4,6$ one can take the empty
set by the [quadratic argument](quadratic.md). When $D\mid E$ the
leading coefficient vanishes at every $k>E-D$.

For each fixed pair with $D\nmid E$ the leading signs change infinitely
often. Put $\omega=\sin(2\pi/D)$ and $A=\exp(\pi/\omega)$.
The positive set has logarithmic density $1/2$, but its lower and
upper natural densities are $1/(1+A)$ and $A/(1+A)$, respectively.
In particular the existence of the nonzero coefficient does not
provide an eventual sign.

## 1. A rational function with a moving endpoint

By (3) in the [coefficient proof](proof.md) divide by the positive
number $P_{k+1}(2)k!$. For $k>E-D$ the result is
$$
 H_s(k)=\frac1{k!}\nabla^k\frac{x^s-1}{x^D-1}\bigg|_{x=2}
       =\sum_{\rho^D=1,\ \rho^s\ne1}
        \frac{\rho(\rho^s-1)}{D}
        \frac1{\prod_{j=2}^{k+2}(j-\rho)}.                     \tag{1}
$$
Indeed the polynomial part has degree at most $E-D$, and the
residues of the proper part give exactly these terms. At
$k\le E-D$ the polynomial part dominates by §5 there.
There are only $D/2-1$ possible proper fractions, even when the
inner letter is unbounded.

For exact computations one can avoid choosing any roots. Work in
the quotient by $C_D=(X^D-1)/(X^2-1)$ and take ordinary monic
remainders. Then
$$
 H_s(k)=[X^{D-s-1}]\prod_{j=2}^{k+2}(j-X)^{-1}\pmod{C_D}.      \tag{2}
$$
The notation means a coefficient of the reduced polynomial,
not a reduction of a number. To prove (2), apply the functional
$\sum_{\rho^D=1}\rho(\rho^s-1)g(\rho)/D$ to each monomial $X^i$
with $0\le i<D-2$. It gives exactly $\mathbf1_{i=D-s-1}$ by
orthogonality. This is the same extraction by a Kronecker delta
that motivates the rectangle construction. The formula holds
even though $s$ need not be relatively prime to $D$.

## 2. Oscillations exclude an entire progression

Let $\xi=\exp(2\pi i/D)$ and $c=\Re\xi$. The pair
$\xi,\bar\xi$ has strictly greatest real part among the poles.
Neither residue is zero. The standard
[gamma ratio estimate](https://dlmf.nist.gov/5.11#iii) applied to (1)
gives, with $b=\xi(\xi^s-1)\Gamma(2-\xi)/D\ne0$,
$$
   \frac{\Gamma(k+3)}{k^c} H_s(k)
   =2|b|\cos(\omega\log k+\arg b)+O_D(k^{-\eta})                \tag{3}
$$
for some $\eta>0$ (take the smaller of one and the real-part gap,
or just one in the absence of other poles). Each fixed open phase
interval recurs on real intervals of lengths tending to infinity.
In particular no infinite arithmetic progression of positive step
has only zeros, even after deletion of finitely many terms.

The cosine is positive on intervals $[u A^{2j},u A^{2j+1})$ for
a suitable $u>0$, apart from endpoints. Summing lengths as a
geometric series gives the two extremal ratios, at the starts
and ends. Between them the proportion is monotone up to rounding.
The logarithmic lengths of the positive and negative intervals are
equal. The error in (3) can change signs only in neighborhoods
of the endpoints of relative width $O_D(k^{-\eta})$.
Up to $X$ these contain $o(X)$ integers, and their total reciprocal
sum over all sufficiently large endpoints is finite, by geometric
growth. Rounding endpoints likewise has zero effect on both limits.
This proves the distribution assertions.

## 3. Why a progression is the only obstruction to finiteness

Choose $p\ge5$, $p\equiv-1\bmod D$ by
[Dirichlet's theorem](https://dlmf.nist.gov/27.11).
More generally an odd $p$ with $D\mid p^2-1$ and
$\gcd(D,p-1)=2$ works. In the ring of integers $\mathcal O$ of the
unramified quadratic extension of $\mathbb Q_p$, all $D$-th roots
of unity are present with distinct residues, by simple lifting
from $\mathbb F_{p^2}$. Apart from $\pm1$ none reduces to the
prime field. Thus all factors in (1) are units.

We give the interpolation argument explicitly. It is the difference
method of [B. Poonen, *p-adic interpolation of iterates*](https://arxiv.org/abs/1307.5887),
applied to a block of factors. Take $M=2p(p-1)$ if $p\ge5$, and
$M=36$ if $p=3$. For $a_0=0,\ldots,M-1$, the evolution from index
$a_0+pz$ to index $a_0+pz+M$ in a single product of (1) has multiplier
$$
        R_\rho(z)=\prod_{j=3}^{M+2}(j+a_0+pz-\rho)^{-1}.
$$
It is a restricted power series in $z$, with degree-$i$
coefficient divisible by $p^i$. Its constant term is 1 modulo $p$:
a block of $p$ consecutive denominator factors reduces to
$\rho-\rho^p$, which changes sign under Frobenius. Hence its
$2(p-1)$-st power is 1.

Write $\lambda=M/p$ and act by
$\mathcal T g=R_\rho(z)g(z+\lambda)$.
At $z=0$, $(\mathcal T-1)^n1$ gives the $n$-th forward difference
on this progression divided by the initial factor. For $p\ge5$
its degree-$i$ coefficient has valuation at least $(n+i)/2$.
Indeed translation minus identity uses an input of degree at least
$i+1$ for the coefficient at $i$, while multiplication by $R_\rho-1$
adds at least $\max(1,j)$ in degree $j$. Use
$\mathcal T-1=({\rm translate}-1)+(R_\rho-1){\rm translate}$.
For $p=3$ the translation itself is the identity modulo 3, so
each application of $\mathcal T-1$ gains a full digit on integral
restricted power series.

Let $d_n$ be the $n$-th forward difference at $t=0$ of
$H_s(a_0+Mt)$. Applying the result to (1),
$$
 \nu_p(d_n)\ge
 \begin{cases}\lceil n/2\rceil&p\ge5,\\ n&p=3.\end{cases}
$$
Consequently
$$
       G_{a_0}(t)=\sum_{n\ge0}d_n\binom tn                     \tag{4}
$$
is a restricted power series on the closed unit disk.
Every ordinary monomial of degree $i$ has coefficient of valuation
at least $c_p i$, with $c_p=1/2-1/(p-1)$ for $p\ge5$ and
$c_3=1/2$, by $\nu_p(n!)\le n/(p-1)$.
It interpolates by Newton's identity at nonnegative integers.
By (3) it cannot vanish identically.

For clarity, a nonzero restricted series with last coefficient of
maximum norm at index $d$ has at most $d$ distinct zeros on the
closed unit disk. Indeed division by $t-\alpha$ at a root of norm
at most one gives coefficients
$\sum_{j>i} a_j\alpha^{j-1-i}$ in degree $i$.
For $d=0$ the constant term dominates so there is no root. Otherwise
the maximum norm persists and its last index decreases by one.
This proves the required form of Strassmann's theorem by induction.

In particular, find any $t_0\ge0$ giving a nonzero rational in each
progression by sequential search. Termination follows from (3).
If that rational has valuation $h$, the maximum norm of the
coefficients is at least $p^{-h}$, so at most $\lfloor h/c_p\rfloor$
zeros can occur on this progression. Sum over the $M$ progressions
and the $D/2-1$ choices of $s$. This bound is on the **number** of
exceptions, without any assertion on their possible heights.

The fixed-pair finiteness theorem and the oscillation law use
neither the small certificate in [the variation theorem](proof.md)
nor a numerical assumption on high depths. They give no finiteness
result for the zeros of the original integer at $(3,5)$.

# Two real periods on the Shibahara lattice

**Yuta Shibahara (corcondor) × AI**, 1 January 2027, unrefereed.
Shibahara asked about $L_3=1728$, complex multiplication, the cubic
$R$, its role in Ising dynamics, and higher variation of the period
data. This note derives a common parametrization and a positive measure
for the Taylor coefficients. The accompanying [arithmetic note](orbit.md)
lists the external inputs for its further conclusions.

For a different question, namely integral recovery at every prime,
[move the third branch point to the argument $ct^2$](moving.md).
This changes the limiting geometry from $j=1728$ to a pole of $j$.

## 1. One path visits all three normalizations

We use the **left anchored** lattice of
[the latest bridge, §§1,5](../rectangleperiods/elliptic/bridge.md), with
$$
 y(t)=\frac{1-\sqrt{1-4t}}2,\quad Y_j=y(jt)/t,\qquad
 d=1-2Y_1/Y_2,\qquad \lambda_\pm=(1\pm d)/2.
$$
At $t=0$ take the removable limits. Marking the branch points
$0,Y_1,Y_2,\infty$ in that order gives parameter $\lambda_-$.
Reversing the finite endpoints gives $\lambda_+$. The curve's invariant is
$$
 J(t)=64\frac{(3+d^2)^3}{(1-d^2)^2}=\sum_{n\ge0}J_n t^n.
$$
Changing the marking leaves this invariant but can change the real
period being measured. The lattice identity $y(1-y)=t$ gives
$$
 d(t)=\frac{\sqrt{1-4t}-\sqrt{1-8t}}{1+\sqrt{1-4t}},
 \quad t=\frac{d(1-d^2)}{(1+2d-d^2)^2},
 \quad y(2t)=\frac{2d}{1+2d-d^2}.                            \tag{1}
$$
Indeed insert $y(t)=(1-d)y(2t)/2$ into the two quadratic equations.
For $0\le t\le1/8$ the marked parameter $d$ grows from 0 to
$\sqrt2-1$, strictly by the positive coefficients in the cited bridge.

* At zero, $J_0=1728$, $J_2=5184$, and the earlier inverse-jet
  identity gives $L_3=J_2/3$. The normalization is essential here.
* At $t=6/49$, $y(t)=1/7$, $y(2t)=3/7$ and $d=1/3$. Hence
  $(\lambda_+,\lambda_-)=(2/3,1/3)$ and $J=21952/9$.
  For $X=4-6Y/7$ one has the identity of cubics
  $$
     R(X)=(X-1)(X-3)(X-4)
         =(-6/7)^3Y(Y-7/6)(Y-7/2).
  $$
  The negative factor matters. This branch map gives a twist over the
  reals for the displayed ordinates and an isomorphism over
  $\overline{\mathbb Q}$. In particular the curve for $R$ is obtained
  at a specific parameter. Coincidence of decimal values of $j$ is not
  being used to identify a physical time.
* At $t=1/8$, $\lambda_+=1/\sqrt2$ and
  $J=2432+384\sqrt2$. This is a regular elliptic curve at a
  **ramification point of the lattice parameter**. It has no complex
  multiplication, as shown in [the arithmetic note](orbit.md).

For any odd prime $p$ the middle calculation extends to
$$
 t_p=\frac{p(p^2-1)}{(p^2+2p-1)^2},\quad
 y(t_p)=\frac{p-1}{p^2+2p-1},\quad y(2t_p)=\frac{2p}{p^2+2p-1},
 \quad d=1/p .
$$
All are on the small branch. Here $p$ indexes a family of points.
**No** distribution or primality statement about the primes in a
different nonvanishing sieve follows.

## 2. Which period is the magnetic period?

Use the parameter convention
$$
 K(x)=\int_0^{\pi/2}\frac{d\theta}{\sqrt{1-x\sin^2\theta}},\qquad
 P_\pm(t)=K(\lambda_\pm(t)).
$$
In [DLMF §19.2](https://dlmf.nist.gov/19.2) the corresponding modulus
is $\sqrt x$. Let $\tau$ denote time. For the [stated collective model](../ninth/ising.md), take a
quench with all spins initially up, set $x=4\Gamma^2\in(0,1)$.
The orbit with
$$
 (\partial_\tau m_z)^2=(1-m_z^2)(m_z^2-1+x)
$$
has turning points $1,\sqrt{1-x}$ on the positive well. Taking
$m_z=\sqrt{1-x\sin^2\theta}$ on a half-cycle gives
$d\tau=d\theta/\sqrt{1-x\sin^2\theta}$. Thus
$$
  \Gamma_\pm(t)=\tfrac12\sqrt{\lambda_\pm(t)},\qquad
  T(\Gamma_\pm(t))=2P_\pm(t).
$$
At $6/49$ the plus field is $1/\sqrt6$. In this case $X=4-3m_z^2$
gives $(\partial_\tau X)^2=4R(X)/3$ and $1\le X\le3$.
The complementary field is $1/(2\sqrt3)$. The map from the
quartic in $m_z$ to $X$ has degree two. The time integral just
computed fixes the period convention without a choice of square
root for the twist. At $\Gamma=\sqrt3/4$ the same $T$ formula
gives $2K(3/4)$, and $X=2+2m_z$ gives
$(\partial_\tau X)^2=-X R(X)/4$.

This is a statement about the dimensionless **classical collective**
orbit. It neither measures the finite-spin tunnelling gap nor
identifies the lattice-coordinate change with a physical evolution.

## 3. Reflection and an exact moment theorem

In reciprocal coordinates,
$$
 \frac1t-4=\frac{(1+d^2)^2}{d(1-d^2)} .
$$
The right hand side is odd. The small branch therefore satisfies
$$
 d\!\left(\frac{t}{8t-1}\right)=-d(t),\quad
 J\!\left(\frac{t}{8t-1}\right)=J(t),\quad
 P_+\!\left(\frac{t}{8t-1}\right)=P_-(t).                    \tag{2}
$$
In particular, in $v=t/(1-4t)$, the series $J$ is even. This proves
the exact binomial constraints
$$
       \sum_{i=1}^n\binom{n-1}{i-1}(-4)^{n-i}J_i=0
                         \qquad(n\text{ odd}).
$$
For instance $J_3=8J_2=41472$. In the [triangular transform](../rectangleperiods/elliptic/bridge.md)
these constraints determine all even indexed $\ell_m$ for $m\ge6$
from the odd indexed ones and the fixed low-order normalization.
To see this inductively, use $\ell_3$ for $J_3$, use
$\ell_{2j+1}$ for $J_{2j}$ when $j\ge2$, and (2) for $J_{2j+1}$.
The constraints hold on this reflection locus only.

**Moment theorem.** On $[0,8]$ there are finite positive measures
$\rho,\mu,\nu$, each with full support and with $\mu,\nu$ probability
measures, such that for $n\ge0$
$$
 \begin{aligned}
 [t^{n+1}]P_+&=\int x^n\,d\rho(x),&
 -[t^{n+1}]P_-&=\int(8-x)^n\,d\rho(x),\\
 \frac{J_{n+2}-4J_{n+1}}{5184}&=\int x^n\,d\mu(x),&
 \frac{J_{n+2}}{5184(n+1)}&=\int x^n\,d\nu(x).
 \end{aligned}                                               \tag{3}
$$
Both $\mu$ and $\nu$ are invariant under $x\mapsto8-x$.
Consequently **all** four sequences in (3) have strictly positive
Hankel minors with strictly increasing nonnegative row and column
indices. This strengthens coefficientwise positivity, including
$J_{n+2}>4J_{n+1}$. The factor $n+1$ in the last sequence matters.

**Proof.** Use the analytic continuation in the cut plane
$\mathbb C\setminus [1/8,\infty)$ from (1). On the upper bank
at real $\xi>1/8$, put $B=\sqrt{8\xi-1}$. Then
$$
 d(\xi+i0)=
 \begin{cases}
 (A+iB)/(1+A),\quad A=\sqrt{1-4\xi},&\xi\le1/4,\\
 (B-A)(-A+i)/(1+A^2),\quad A=\sqrt{4\xi-1},&\xi>1/4.
 \end{cases}
$$
The imaginary part is strictly positive. The real part has the
sign of $1-4\xi$. The modulus is at most one, with equality only
at $\xi=1/4$ where $d=i$: for the second branch use
$B=\sqrt{2A^2+1}$ and $B-A<\sqrt{1+A^2}$ for $A>0$.
The lower bank is conjugate, and $d$ tends to $1-\sqrt2$ at
infinity. The maximum principle gives $|d|<1$ in the cut plane.
Consequently the three functions $J,P_+,P_-$ are holomorphic
there and bounded up to both banks and infinity. The integral
for $K$ gives $\Im P_+>0$ and $\Im P_-<0$ on the upper bank.

For $u=d^2$ one has
$$
 \frac{J}{64}=u+11+\frac{48}{u-1}+\frac{64}{(u-1)^2},
 \qquad
 \frac{\Im J}{64}=\Im u\left(1-\frac{48}{|1-u|^2}
                 +\frac{128(1-\Re u)}{|1-u|^4}\right).
$$
As $2(1-\Re u)\ge |1-u|^2$, the parenthesis is positive.
Thus the sign of $\Im J$ is exactly that of $1-4\xi$.

For any of the three functions $F$, deform the Cauchy contour to
the banks and set $x=1/\xi$. Boundedness removes the outer circle
and small circles about the finite branch points. This gives
$$
 [t^{n+1}]F(t)=\int_0^8 x^n q_F(x)\,dx,\qquad
 q_F(x)=\pi^{-1}\Im F(1/x+i0).
$$
Take $d\rho=q_{P_+}\,dx$. The reflection $t\mapsto t/(8t-1)$
interchanges the banks and sends $x$ to $8-x$, so that
$q_{P_-}(x)=-q_{P_+}(8-x)$ and $q_J(x)=-q_J(8-x)$.
Now take $d\mu=(x-4)q_J(x)\,dx/5184$. This density is strictly
positive off the midpoint in the open interval. It is symmetric
and has total mass $(J_2-4J_1)/5184=1$.

Finally take independent $X\sim\mu$ and $U$ uniform on $[0,1]$.
The law $\nu$ of $4+U(X-4)$ is symmetric with full support.
Its $n$th moment is
$$
  \int\frac{x^{n+1}-4^{n+1}}{(n+1)(x-4)}\,d\mu(x)
       =\frac{J_{n+2}}{5184(n+1)}
$$
using $J_1=0$. For strict positivity of any $l$ by $l$ minor
expand the determinant under the integrals and symmetrize.
The result is the integral over $0<x_1<\cdots<x_l<8$ of
$\det(x_j^{a_i})\det(x_j^{b_i})$ for its row and column indices.
Both are positive: divide each alternant by the Vandermonde to
obtain a Schur polynomial with nonnegative coefficients. The
ordered region contains a box of positive measure.

## 4. What the moments imply for reconstruction

Let $v_n=J_{n+2}/(5184(n+1))$. There is a second proof of the
reflection recurrence: all odd centered moments of $\nu$ vanish.
Moreover every finite prefix of these moments satisfies **strict**
interval inequalities. For example, for $n,k\ge0$,
$$
       \sum_{i=0}^k(-1)^i\binom ki 8^{k-i}v_{n+i}>0
$$
by integrating $x^n(8-x)^k$. The two actual periods have the
analogous inequalities after the indicated sign changes.
Consequently the standard Hankel and interval tests can be
applied directly to proposed higher jets obtained by inverting
the Lie triangular map. These are necessary tests on a proposed
cancellation. They are not a proof that the offending jet is
outside the allowed interval.

The symmetric probability law $\nu$ determines $J$ and hence all
the bracket evaluations once the orientation is specified. Conversely
the odd-depth evaluations at depths $5,7,\ldots$ together with the
fixed first-order normalization, the reflection, and $J_2=5184$
determine all moments and hence the law. For uniqueness, polynomials
are uniformly dense on the compact interval. This statement is
restricted to the marked orientation $d'(0)=1$.
See [edge.md](edge.md) for the coefficient limits, [jets.py](jets.py)
for exact checks, and [the output](jets.txt).

# A single moving branch point works at every prime

**柴原勇太 (Yuta Shibahara, corcondor) × AI** · 2 January 2027 JST.
Unrefereed. Shibahara proposed the nonvanishing problem, the links
with the elliptic invariant, the quench and information recovery.
This derivation takes up the one-digit ambiguity in
[the fixed-dilation theorem](../rectangleperiods/elliptic/recovery.md)
(commit `c6a10b2`). All evaluations are those of the **original** grid.
The new family changes what is measured to recover the grid.

## 1. Moving the argument, without an extra observed coefficient

Write $f(t)=tF(t)$, $F(t)=1+\sum_{j\ge1} A_jt^j$. Even $A_1$
may vary. For a positive integer $c$ use the four branch points
$$
     0,\quad f(ct^2),\quad f(t),\quad\infty,\qquad
     \lambda=\frac{f(ct^2)}{f(t)}=ct\,G,\qquad
     G=\frac{F(ct^2)}{F(t)} .
$$
This is an elliptic curve over the Laurent series field in
characteristic zero. At $t=0$ it has a degeneration. In the old
problem both arguments were linear in $t$, and the invariant had
value 1728. Here the parameter goes to 0 and $j$ has a pole.
The two questions have different initial geometries.

Here are two integral triangular changes of coordinates. Neither
requires choosing a prime or a primitive root.

* **Period.** At $c=16$ let $P_n$ be the coefficients of
  $$
   P_f(t)=\frac{(2/\pi)K_{\rm par}(\lambda)-1}{4t}
             =1+\sum_{n\ge1}P_nt^n .
  $$
  For every $N\ge1$, $(A_1,\ldots,A_N)\leftrightarrow
  (P_1,\ldots,P_N)$ is a polynomial automorphism over $\mathbb Z$
  with diagonal $-1$ in every position.
* **Invariant.** At $c=2$, remove the pole by putting
  $$
   \mathcal J_f(t)=\frac{t^2}{64}j(\lambda),\quad
   K_i=[t^i]\mathcal J_f,\quad X_i=i!K_i/2,\quad U_i=i!A_i\quad (i\ge1).
  $$
  Then $(U_1,\ldots,U_N)\leftrightarrow(X_1,\ldots,X_N)$
  is a polynomial automorphism over $\mathbb Z$ with diagonal $+1$.
  This assertion concerns independent divided-power coordinates.
  It is stronger than an interpolation of integral $f$ alone.

Consequently either observation suffices for all grid evaluations
$\ell_m^{a,b}(f)$ with $m\le N+1$, including the equal-weight ones,
by integer polynomials in the observed coordinates. The period even
recovers $f$ itself through order $N+1$. The formulas can be reduced
over **any** commutative ring, including composite moduli. This means
reduction of the universal polynomials, not integration on a singular
fiber in characteristic two.

## 2. The period coordinates

$K_{\rm par}(\lambda)$ denotes the complete elliptic integral
with **parameter**, that is, with squared modulus $\lambda$.
Use the expansion in [DLMF 19.5.1](https://dlmf.nist.gov/19.5.E1).
It also follows by integrating the binomial series for
$(1-\lambda\sin^2\theta)^{-1/2}$ from 0 to $\pi/2$.
For $c=16$,
$$
 P_f=\sum_{k\ge1} q_k t^{k-1} G^k,\qquad
 q_k=\left(\tfrac12\binom{2k}k\right)^2
     =\binom{2k-1}{k-1}^2.                                      \tag{1}
$$
The first $q_k$ is one. In degree $n$ the first term has coefficient
$-A_n$ plus a polynomial over $\mathbb Z$ in earlier variables,
because $[t^n]F(16t^2)$ uses at most $A_{\lfloor n/2\rfloor}$.
All other terms use only those earlier variables. This proves
both directions by induction. Equivalently recover $G$ first
from (1), then use the successive equation $F(t)G(t)=F(16t^2)$.
For general $c$ with divisor $ct/4$ in the definition of $P$,
the coefficient of $t$ is $9c/16-A_1$. Thus among positive integer
dilations, **16 is the least** making this normalization integral
for every $F$, and the admissible integers are exactly $16\mathbb N$.

For a real convergent input in a sufficiently small positive interval
we have $0<\lambda<1$. Under the quench equation in
[the period calculation](curve.md) set $\Gamma(t)=\sqrt{\lambda(t)}/2$.
Then the nonconstant all-up solution has return time
$$
                 \frac{T(t)}\pi=1+4tP_f(t).
$$
Indeed $\operatorname{dn}(u\mid\lambda)$ solves
$\dot m^2=(1-m^2)(m^2-1+\lambda)$ and has real period
$2K_{\rm par}(\lambda)$, see [DLMF 22.13](https://dlmf.nist.gov/22.13)
and [22.4](https://dlmf.nist.gov/22.4). At zero field the solution
is constant, so the limiting period is understood by continuation.
For the Catalan lattice the interval can be taken to be $0<t<1/16$,
since $0<16t^2<t<1/4$ and $f$ increases. As $t\uparrow1/16$,
$\lambda\uparrow1$ in the limiting sense and the period diverges
logarithmically ([DLMF 19.12](https://dlmf.nist.gov/19.12)).
Here the field protocol depends on $f$. This is a mathematical
encoding by a specified mean-field protocol. It is not a way to
identify an unknown graph from periods of a fixed experimental scan,
or an exact finite-spin level splitting.

## 3. The invariant coordinates

Write $V=G^{-1}$ at $c=2$ and $W=V-t$. Substitution into
$j=256(1-\lambda+\lambda^2)^3/(\lambda^2(1-\lambda)^2)$ gives
$$
 \begin{aligned}
 \mathcal J_f
 &=\frac{(W^2+3t^2)^3}{(W^2-t^2)^2}\\
 &= W^2+11t^2+\frac{48t^4}{W^2-t^2}
                  +\frac{64t^6}{(W^2-t^2)^2}.                  \tag{2}
 \end{aligned}
$$
Work first in characteristic zero with the $U_i$ independent and
with coordinates $\widehat a_i=i![t^i]a(t)$. Products use the
binomial coefficients, and inversion of any series of constant
term one uses no division. The substitution $F(2t^2)$ has
$2i$-th coordinate $2^i(2i)!U_i/i!$. Therefore
$\widehat W_n=U_n+$ an integer polynomial in earlier $U_i$.

Now $\widehat{(W^2)}_n/2$ has the same form. Terms off the middle
occur twice, and the middle coefficient $\binom{2i}i$ is even
for $i>0$. The term $11t^2$ contributes 11 after scaling at
$n=2$, and the last two terms have explicit even numerators.
This proves triangularity over $\mathbb Z$ without extracting a
square root in a residue ring. In particular the inverse remains
valid modulo two. More generally replace $2t$ by $ct$ and
$t^2/64$ by $c^2t^2/256$. The argument uses $W=V-ct/2$ and
$t$ replaced by $ct/2$ in (2); it works for every even integer
$c>0$. For odd $c$ the first coordinate is $A_1-c/2$, so the
parity requirement is sharp in this normalization.

For ordinary integral $F$ the raw integers $K_i$ determine $X_i$
without dividing residue classes by 2: the first is $K_1/2=A_1-1$,
known in advance on the normalized lattice $A_1=1$. The factor
$i!/2$ is integral for $i\ge2$. For arbitrary $A_1$ the observation
is the **already normalized** $X_1$ or, equivalently, the supplied
quadratic coefficient. The period measurement requires neither
supplement.

## 4. Passing to the unchanged Lie evaluations

Use the [symbol recurrence](../rectangleperiods/order/audit.md)
and [its factorial argument](../rectangleperiods/elliptic/recovery.md).
For clarity, $f^{(i+1)}(0)=(i+1)U_i$.
Composition of two series with zero inner constant term in the
coordinates $\widehat a_i$ uses integral Bell polynomials: the
coefficients count partitions into blocks of prescribed sizes.
Solving successively for the composition inverse of $f$ uses
$f'(0)=1$. Differentiation shifts these coordinates by one.
Hence all $v^{(i)}(0)$ of $v=f'\circ f^{-1}$ are integer
polynomials in $U_1,\ldots,U_i$.

With $H=\exp(\xi v(x))$, $A=\partial_\xi^{a-1}H$, start at
$\partial_\xi^{b-1}H$ and iterate
$$
  R\longmapsto D_A R-\partial_\xi^{a-1}\{R,H\}_0+\{R,A\}_0 ,
  \qquad \{B,C\}_0=B_\xi C_x-B_x C_\xi .
$$
Here $D_A$ varies one copy of $H$ at a time by $\{A,H\}_0$,
including in differentiated copies. At step $m$ take the value
at $(0,0)$. At most $m-1$ derivatives in $x$ occur. The product
rule and $\partial_\xi^j H|_{\xi=0}=v^j$ show the assertion for
$U_i$, hence also for $X_i$. For $P_i$ one may also use the
original integer grid polynomials directly, since they depend on
$A_i$ only up to $i=m-1$.

For a modulus $M>1$ define
$$
 N(M)=\min\{N\ge2:M\mid N!/2\}.
$$
In the ordinary integral case all $X_i$ with $i\ge N(M)$ vanish
modulo $M$. Thus the **entire infinite table** of equal-grid
evaluations modulo $M$ is determined by the single moving curve.
For $A_1=1$, knowing
$$
 K_i\bmod \frac M{\gcd(M,i!/2)}\qquad(2\le i<N(M))
$$
suffices. The period observation recovers the needed $U_i$
just from $P_i$ with $i<N(M)$. These are sufficient lengths.
In particular the $p$-adic accuracy issue from a fixed dilation
disappears without choosing a primitive root. There is no bound
here on the modulus needed to decide an integer zero uniformly in $m$.

## 5. The first tests and the original lattice

Let $f=t+t^2+Bt^3+Ct^4+\cdots$. Equations (1) and (2) give
$$
 \begin{array}{ll}
 P_2=99-B,& P_3=1223-16B-C,\\
 K_2=7+2B,& K_3=2C-4.
 \end{array}
$$
We obtain, in the normalization of [the original problem](../tenth/bridge.md),
$$
 \ell_3=576(100-P_2)=288(K_2-5),\qquad
 \ell_5=3079296K_2^2-37884672K_2-5474304K_3+112482432.
$$
The second follows from [the two-curve identity](../rectangleperiods/elliptic/recovery.md).
For $f-f^2=t$ the first period coordinates are
$1,8,97,1186,15673,\ldots$ and $(K_2,K_3)=(11,6)$.
They give $\ell_3=1728$ and $\ell_5=35500032$.
The two grids $f,\tilde f=f(1+7^{q-1}t^3)$ in the old test have
the same old $J_2$ modulo $7^q$. The new differences are exactly
$\Delta P_3=-7^{q-1}$ and $\Delta K_3=2\cdot 7^{q-1}$.

For the original pair $(3,5)$ and $m\ge5$ write
$H_m=12(3m-4)((m-1)!)^2(m+1)!/m$.
By [the second-variation calculation](../rectangleperiods/order/audit.md),
$$
 \ell_m=H_m P_{m-2}+\text{an integer polynomial in earlier period coordinates}.
$$
Indeed $\ell_m$ is independent of $A_{m-1}$ and its slope in
$A_{m-2}$ is $-H_m$ at $A_1=1$. Thus the last period coordinate
is necessary in the initial-segment sense on the unrestricted
normalized grids, in characteristic zero. It need not be necessary
after modular reduction. The earlier terms can have either sign.
[The binary laws](period_bits.md) concern $P_f$ itself.

[Code](moving.py) · [output](moving.txt). The checks include
composite moduli, independently varied divided powers, two Lie
identities from the original insertion algorithm, and the old
modulo-seven ambiguity. They are not assumptions of the proof.

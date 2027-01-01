# What the finite computations certify

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Unrefereed.
All arithmetic affecting assertions is exact integer or fixed
modulus arithmetic. The final decimal bounds in [mass.py](mass.py)
use outward rounding of dyadic rationals with more than enough
decimal digits for the terminating expansions.

## 1. Laurent calculation

In [series.py](series.py) a coefficient dictionary has its full
support at the stated precision. No arbitrary window of exponents
is dropped. The packed integer multiplication reserves the bit
length of the smaller support in addition to twice the precision.
Hence no carry enters a consecutive coefficient slot.

At working precision $P$ the static series after inversion in
$\zeta$ have coefficient bounds $3j/4$, or $3(j-1)/4$ for the
two series containing an extra $u$. Hence the static cutoff
$\lceil4P/3\rceil+2$ is sufficient by [the inverse proof](inverse.md)
and §2 of [the one-end proof](left.md). Composition uses the residue
identity
$$
 [\zeta^i]r(u(\zeta))=[u^i]r(u)\zeta'(u)a(u)^{-i-1}.
$$
Here $x=u(1-u a(u))$, $\zeta=u a(u)$. The iteration for $G$
gains at least one digit per replacement. The script stops on
actual equality.

For $p\ge2$ output digits use $P=p+\operatorname{bitlength}(p)+4$.
In the logarithmic primitive the only divisions are by nonzero
indices $l$. For $|l|\le 4P$, $\nu(l)\le P-p$, so the guard
is sufficient even for a coefficient zero modulo $2^P$.
For larger $|l|$ the lower bound on $H_l$ from (5) of the
one-end proof gives
$$
 \nu(fH_l/l)\ \ge\ 1+|l|/2-\log_2|l|\ \ge\ p .
$$
Thus no hidden high exponent can reappear after integration.
The constant is fixed by $J(1)=0$.

An exponent divisible by four needs only powers below $p$, since
$\nu(4^j/j!)\ge j+1$ for $j>0$. Dividing its coefficients by
four before exponentiation loses at most two digits and these
are restored by the same bound. In the exceptional case remove
the Artin--Hasse factor of §3 of the one-end proof. The recurrence
for its integral coefficients through $j=p-1$ loses at most
$\nu((p-1)!)<p$ digits and starts with $2p$. Substitution of
an argument divisible by two permits truncation before degree $p$.
Raising the static factor to the power $m\bmod 2^p$ is valid by
repeated squaring, since it is congruent to one modulo two.

## 2. A second computation of the overlap

The crucial sign imbalance in [the law](law.md) comes from the
coefficient at $i=66$ in the odd chart $Q=2$. The script
[old.py](old.py) returns to $x=z(1-z)$ with $y=1-z$. It shares
basic modular Laurent arithmetic and the lifted parameter with
the inverse calculation, but changes the static recurrence,
the coordinate, the derivative, the calculation of $G$ and
the exponential algorithm.

Compute $W,C$ by forward recursion in $x$ and substitute
$x=z-z^2$. By the [static digit bound](../sixth/unit.md) it
suffices to work through degree $5P+1$ at precision $P$. Put
$w=W/z$ and $A=(1-2z)C/z$. In this coordinate
$$
 D=\frac{y(1-y)}{1-2y}\partial_y,\quad K=zw^3/y^2,\quad
 H=(1-2y)w^3G/y^2.
$$
We compute $T^{\rm old}=A(1-2m(m+1)U)e^J$ and take its upper
residue as in §4 of the one-end proof. By
[the earlier bounds](../hamming/dyadic.md) the supports of
$H$ modulo $2^{r+1}$ are contained in $[-2r-2,5r-2]$.
For $p$ digits $P=p+\operatorname{bitlength}(p)+5$ covers
all indices up to $16P$ for integration. For still higher indices
use $\nu(f H_l/l)\ge 2+(|l|-2)/5-\log_2 |l|\ge p$.

For these inputs the integrated exponent has only exponents
$-2,-4$ at valuation one, verified in the program. Set $s=y^{-2}$.
Expand
$$
       D_0(s)=\exp(2s-2s^2)=\sum a_j s^j
       \quad\text{at }s=0,\qquad
       ja_j=2a_{j-1}-4a_{j-2}.
$$
It matters that $D_0(1)=-1$ in the binary field. To verify this,
divide by the Artin--Hasse series $E_*(2s)$. The exponent of the
quotient is $-4s^2-\sum_{r\ge2}2^{2^r-r}s^{2^r}$. Its weighted
valuation at slope $1/4$ is at least one, and its unweighted
valuation is at least two. This proves $\nu(a_j)\ge j/4$
and $D_0(s)\equiv1+2s\bmod4$. The logarithm converges and its
formal identity gives $\log D_0(1)=0$. Squaring, and using
injectivity of the logarithm on $1+4\mathbb Z_2$, gives
$D_0(1)=-1$. The normalized factor is $-D_0(s)$.
No substitution into the characteristic-zero formal exponential
at a point outside the radius of that scalar exponential is needed.

Use $4p$ terms with $4p$ extra digits for the recurrence, enough
by the factorial valuation. For the remaining exponent divisible
by four the program uses Horner evaluation with the common
denominator $p!$, at twice the precision. Its normalized value
is fixed by the differential equation and its value at $y=1$.

Here is also why comparison of upper residues is appropriate.
For either coordinate, writing its second branch variable as
$y_j$ and writing $J_j$ for the corresponding primitive, the
integrand for the upper coefficient contains the differential
$$
  C(1-2m(m+1)U)\,x^{-m}y_j^{2m-i}\exp J_j\,d\log x
$$
up to the common sign $(-1)^{m+1}$ as in
[the outer identity](outer.md). The units $y_1/y_2$ are one
modulo two and equal one at the original $x=0$.
The ratio of the two factors $y_j^{2m-i}\exp J_j$ is therefore
$(y_1/y_2)^{2m-i-\Lambda(m)}$ by differentiation and the
value at the original origin. For integral $m$ one can first
compare at that origin, then expand on a sufficiently small
outer annulus. Equivalently reduce at finite precision, where
the bounded Laurent expansions are identified by their Taylor
series at the origin after clearing the branch denominators.
Here the ratio uses the binomial series of a unit congruent
to one. It is one modulo $2^{p}$ if $\nu(2m-i-\Lambda(m))\ge p$.
All remaining factors, including $x^{-m}$ on the outer annulus,
have integral Laurent coefficients. One can expand the latter at
the outer end using $(1-y^{-1})^{-m}$ and then take the
coefficient, since positive Laurent tails decay. Consequently
the comparison survives at the requested precision before the
final division by eight. We check actual residues, including
their odd parts, at all the printed digits.

## 3. Parameter and guards

[digits.py](digits.py) uses the same 140
[saved evaluations](../momenttransfer/dyadic_window/samples.txt)
as the earlier determinant calculation. The interpolation uses
Newton divided differences. Each step $k$ divides by a difference
of valuation $\max\{j:4^j\mid k\}$, since the two base-2 digits
of every base-4 digit are coordinates in the unramified quadratic
ring. The precision loss is at most
$\sum_{j\ge1}\lfloor139/4^j\rfloor=44$. Reducing modulo $2^{84}$
is valid. Terms of degree at least 140 already vanish at this
precision by the earlier radius bound. Reducing a series by a
monic polynomial with these interpolation nodes does not
increase its Gauss norm. Thus the output is coefficientwise
correct, not just correct at the nodes. We compare $\Lambda(m)$
with a fresh Laurent evaluation at each small integer input.

[checks.py](checks.py) uses the integer recurrence, the two
candidate families, the lower residues and the complete cleared
partial fractions. Equality of valuations of the exact input
and the residue modulo $2^{21}$ is asserted only below that cap.
The finite-class part for $Q=2,4$ in [the odd proof](odd.md)
uses the Lipschitz assertion to exhaust all necessary classes.
[outer.py](outer.py) is the separate symbolic check for that proof.

[lift.py](lift.py) works in the two charts $Q=16$.
The omitted regular terms at the displayed precision are bounded
by the Gauss estimates of [the lifting proof](lifting.md).
The assertions check the cutoff inequalities. If a denominator
has valuation $d$, the numerator needs $h+d$ binary digits and
the denominator $h+2d$ digits for $h$ digits of the quotient.
The lifted examples also satisfy the top-bit condition of that
proof. For $\nu(B_m)$ use the count of
$1\le b\bmod 2^r\le (m-1)\bmod 2^r$ over $r\ge1$.
It follows by taking the valuation of the factorial product.
Once $b\bmod 2^r>m-1$ no later contribution is possible.

[mass.py](mass.py) instead uses the pole coordinates, which
are integral isometries in $(k-1)/2$. The output cap 78
requires only 79 parameter bits. Computing the upper coefficient
with $78+a+2$ digits covers the division by $4Q$. For all
tails and rounding bounds see §§4–5 of [the law proof](law.md).

For the compiled method see [the digit formula, §§3–4](packet.md).

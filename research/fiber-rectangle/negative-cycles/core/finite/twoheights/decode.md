# Two known coefficients replace two measurements

**柴原勇太 (Yuta Shibahara, corcondor) × AI** · 2 January 2027 JST.
Research draft. Shibahara proposed recovering lost information with
several observables and Hamming distances. AI derived the formulas
below and carried out the independent grid checks.

## 1. The correction known in advance

Use [the variation proof](proof.md), with $r\ge2$ and $k=r-1$.
We allow a **specified** rational linear combination of repeated
pairs at the same $K=(r-1)D+E$ and depth $r$. The coefficients and
labels of this expression must be known. Put $M=K+2r-2$, $X=(r+1)^2$,
$f=2^{1-r}L_F$, $Z(x)=W(x-1)$ and $I(n,q)=J_r(n,q)-rf$. Then
$$
 \boxed{ Z(x)=2M(X^x-1)L_F-2^{r+1}x I(2,2x+2). }                \tag{1}
$$
Only the samples $x\in\mathbb Z_{\ge1}$ use genuine generators
$\sigma_{2x+1}$. At the formal boundary we have $Z(0)=0$.

For each summand compute $C_r(n),B_r(n)$ by (5) of the variation
proof and its preceding formulas. They use just the exponents and
the integer nodes $n,\ldots,n+r-1$, not the grid value $L_F$.
The two leading coordinates of $I(n,q)$ for $n\ge2$ are
$$
 a_n=P_r(n) C_r(n),\qquad
 b_n=P_r(n)(B_r(n)-M C_r(n)).                                 \tag{2}
$$
Indeed the numerator of the linearized vector field is
$(q+M)I(n,q)+M(r+n) f$. Compare the coefficients in powers $r,r-1$
of $q$. Subtracting $rf$ makes this valid even at $r=2$. Add
the answers with the supplied weights. The shift products $P_r$
are formed **before** summation. With
$$
 A=-2^{2r}a_2,\quad B=-2^{2r-1}(b_2+2k a_2),
 \qquad U(x)=Z(x)-Ax^r-Bx^{r-1},
$$
the sequence $U$ has form $2M L_F X^x$ plus a polynomial of
degree at most $r-2$. This assertion needs none of the large
finite checks for [non-simultaneous vanishing](proof.md). The
corrections are allowed to be zero.

## 2. Arbitrary nodes and an exact inversion

Given **any $r-1$ distinct positive integers** $x_1,\ldots,x_{r-1}$
and the samples there, set $x_0=0$. Then
$$
 \boxed{ L_F=\frac{[x_0,\ldots,x_{r-1}]U}
                {2M[x_0,\ldots,x_{r-1}]X^x}. }                 \tag{3}
$$
The bracket in (3) is a divided difference. It kills the polynomial
part, and the denominator is strictly positive by the derivative
formula for divided differences since $X>1$. For the first $r-1$
nodes this becomes $\Delta^{r-1}U(0)/(2M(X-1)^{r-1})$, with
$\Delta u(x)=u(x+1)-u(x)$. If $L_F$ is given, **$r-2$** legal
samples suffice for everything below, including zero samples at $r=2$.

Interpolate $U(x)-2M L_F X^x$ on $0$ and any $r-2$ legal nodes.
Add back the three known terms to obtain $Z(x)$ at every point.
Equation (1) reconstructs the polynomial $J_r(2,q)$ by the affine
change $q=2x+2$, dividing out $x$ after subtracting the exponential.
In particular the [one-position moment](../onebracket/readout.md)
with the marked position doubled is
$$
 Q_F(2)=(-1)^{r+1}\frac{r!M}{r+2}
 \left(Z(-1)+2L_F(2r+M+4-M/X)\right).                          \tag{4}
$$
The negative label is evaluated on the formula, never measured.
No assumption that all of these tests are nonzero is needed.

For the prescribed motivic spin coefficient with order $r+1$,
$x$ uses $K+2r+2+2x$ rows or that number plus any even surplus
by [transfer](../pathlength/transfer.md). Thus all the data
in (3) can come from $K+4r$ rows, and $K+4r-2$ if $L_F$ is given
and $r\ge3$. This means evaluations of several derivations at
one and the same coefficient. It does not perform a motivic
projection on a measured energy alone.

## 3. The lost 16-row example

For $F=77\operatorname{ad}_{\sigma_3}^2\sigma_7
-157\operatorname{ad}_{\sigma_5}^2\sigma_3$ we get $r=3$, $M=14$ and
$$
 (A,B)=(-17832960,205130880),\qquad
 (Z(1),Z(2))=(381841920,1066947840).
$$
Equation (3) gives $L_F=0$ from these **two** samples without
taking the cancellation on trust. If that one bit of information
is already given, one extra measurement suffices:
$$
 \begin{aligned}
 Z(-1)&=2B-Z(1)=28419840,\\
 Q_F(2)&=(84/5)Z(-1)=477453312 .
 \end{aligned}
$$
Only the second coefficient $B$ was needed here. It is calculated
from the input expression by (2), not fitted using $Z(2)$.
In spin language the latter inversion uses a single extra
$\sigma_3$ at **20 rows**, versus 24 in the earlier three-test
reconstruction. As a check the cubic is
$x(-17832960x^2+205130880x+194544000)$, giving $Z(3)=1948320000$.

## 4. Reproduction

[Code](decode.py) · [output](decode.txt). The rational computation
of (2) and the raw insertion computation of $Z$ share only the
input exponents. For each of 64 expressions in depths 2 through 8
we compare consecutive and even sampling, each with $L_F$ known
and unknown. The target in (4) is computed also from the marked
Catalan grid. The comparisons include the zero described above.
These results count extra scalar evaluations given the explicit
expression. The arithmetic for computing (2) is additional work.

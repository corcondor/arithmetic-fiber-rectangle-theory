# Resolving many ordered zeta coefficients at the same weight and depth

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Unrefereed.
The ordered observation and the question of separating collisions come
from the [rectangle project](../rectangleperiods/README.md).
We extend its diagonal test (9) to the entire matrix of tests. All
statements in §§1–4 are in the depth-graded motivic setting with the
[cut convention](../rectangleperiods/order/audit.md) of that project.

**Further result.** [Changing the primitive tests](dual.md) gives
independence of **all** the columns in depths at least three, including
both orientations. The specific repeated-test determinant remains
a separate question.

## 1. Set-up

Fix $m\ge2$, $r=m-1$, and an even $D$. For positive even $p,q,d,e$
with $p<q,\ d<e$ and $rp+q=rd+e=D$, let
$$
 H_p=\operatorname{ad}_{\sigma_{p+1}}^{r}\sigma_{q+1},\qquad
 Z_d=\zeta^{\mathfrak m}(\{d+1\}^{r},e+1).
$$
Here $q$ depends on $p$ and $e$ on $d$. The weight is $w=D+m$.
In a sum defining a multiple zeta value we take the indices in
strictly **decreasing** order.

Another choice of observable is
$$
 C_d=[X^rY]\log\left(\prod_{j=\infty,\ldots,1}
            \exp(X/j^{d+1}+Y/j^{e+1})\right).
$$
This notation means the limit of finite descending products. Every
coefficient converges absolutely before expanding the logarithm, by
comparison with the exponential of the sum of the two single zetas.
Use the lift of the [original paper, pp. 7–8](../rectangleperiods/NCV_rectangles_and_periods_ja.pdf).
Modulo products of positive weights, the logarithm can be replaced by
the product minus its constant term. Equal indices in the word merge
into shorter zeta words. Thus $Z_d$ and $C_d$ give identical columns
under depth-$m$ primitive tests. These are two choices **per column**.

## 2. All cross entries

Write $M_{pd}=-\langle H_p,Z_d\rangle$. Then
$$
 \boxed{
 M_{pd}=
 \begin{cases}
 \big(\binom qd-\binom pd\big)\left(\binom pd\right)^{r-1},&p\ge d,\\[2pt]
 \big(\binom qd-\binom qe\big)
             \displaystyle\prod_{i=1}^{r-1}\binom p{i(d-p)},
                    &p<d,\ r(d-p)<d,\\[3pt]
 0,                 &p<d,\ r(d-p)\ge d.
 \end{cases}}                                                  \tag{2}
$$
In the first case the last factor denotes the $(r-1)$-st power of
the binomial coefficient. Every entry in the first two cases is
strictly positive. For the second, $q=e+r(d-p)$ and
$q-e<d<e$, so $\binom q{q-e}<\binom qd$.

**Proof.** Write a target for the cut rule in reverse order. The
initial word is $(e,d,\ldots,d)$. The commutator gives the sum
of the successive cuts
$$
 (p^s,q,p^{r-s})\quad\text{with multipliers}\quad
             (-1)^{r-s}\binom rs\qquad (0\le s\le r),
$$
where powers in a word mean repetition. For clarity a cut of size $u$
at a letter $v\le u$ removes it and subtracts $u-v$ from a neighbor.
The coefficient is $+\binom uv$ to the left or $-\binom uv$ to the
right. Negative exponents are forbidden, the initial left boundary
accepts only a zero subtraction, and there is no final right boundary.
The usual factor $(-1)^v$ is one here, since all exponents remain even.

On a word $(E,d,\ldots,d)$ with at least two letters, cuts on the
adjacent equal letters cancel in pairs towards one another. If $u\ge d$
the net result is the word $(E+d-u,d,\ldots,d)$ of length one less with
coefficient $\binom ud-\binom uE$, provided $u\le E+d$.
For $u=E$, the left boundary supplies a further $+1$, so the
coefficient in that case is $\binom ud$. For $u>E+d$ this rule
requires $E\ge d$ to rule out two-$d$ terms individually; in fact
the equal-letter terms always cancel. On the last letter a cut
of precisely its size acts by one.

For $p\ge d$ and $s<r$, successive early $p$ cuts leave first
exponent $e-s(p-d)=q+(r-s)(p-d)$ with multiplier
$\left(\binom pd\right)^s$. The $q$ cut contributes $\binom qd$ including the
boundary case $p=d$. After that the leading exponent is
$d+(r-s)(p-d)$. Each further $p$ cut except the last contributes
$\binom pd$. For $s=r$ the answer before the commutator multiplier
is $\left(\binom pd\right)^r$. Summing gives the negative of the first line.

For $p<d$, the first cut must be $q$. Put $\Delta=d-p$.
If $r\Delta\ge d$ the result vanishes, including equality
where $\binom qd=\binom qe$. Otherwise the multiplier is
$\binom qd-\binom qe$, and the new first exponent is $d-r\Delta$.
Each subsequent $p$ cut before the last can only remove the first
letter and send the excess to its right. This raises the first exponent
by $\Delta$ each time, with multipliers
$-\binom p{j\Delta}$ for $j=r-1,\ldots,1$. The last exponent is $p$.
The sign $(-1)^r$ from the commutator leaves a net minus sign.
This proves (2). It also explains the exact boundary of the zero region.

## 3. Binary ordering and independence

Hereafter $m\ge3$. Take any finite set $I$ of distinct positive
even integers $p$ with $mp<D$, and use the same list for rows and
columns. Order the indices by reading binary digits **from the
least significant end**, with zero before one at the first difference.
Modulo two the matrix (2) is lower triangular in this order. Indeed,
for $p>d$ an odd entry requires $\binom pd$ odd, since $r-1\ge1$.
Thus each bit of $d$ is a bit of $p$, by the expansion of
$(1+x)^p$ over the binary field. For $p<d$ an odd entry requires
$\binom p{d-p}$ odd, from the $i=1$ factor. The least set bit of
$d-p$ is a set bit of $p$, which flips to zero when adding $d-p$.
In either case at the first differing bit $p$ has one and $d$ has zero.

Consequently
$$
 \det M_{I,I}\equiv\prod_{p\in I}
                 \left(1+\binom{D-rp}p\right)\pmod 2.         \tag{3}
$$
In particular each of the following yields an odd determinant.

* Take $p\equiv2\pmod4$ and $D\equiv2r\pmod4$. Then $q\equiv0\pmod4$.
  This works in **every** depth $m\ge3$ with arbitrarily large lists.
* For **odd** $m\ge3$, take $D$ a power of two. All admissible
  $p$ can be used simultaneously. Indeed $q=D-rp$ lacks the least
  set bit of $p$.
* More generally, in odd depth it suffices that
  $\nu_2(D)>\max_{p\in I}\nu_2(p)$.

A separate integral criterion, valid without congruences, comes
from ordering the list by ordinary size. If consecutive $p<d$
satisfy $r(d-p)\ge d$, the matrix is triangular already over
the integers with nonzero diagonal. This works in particular for
the entire initial segment $p\le2r$ with $mp<D$.

For any fixed list $I$ and $m\ge3$, the determinant is nonzero for
**all sufficiently large even $D$**, without residue restrictions.
In fact multiply column $d$ by $d!$ and regard it as a polynomial
column in $D$. In the second case of (2) write
$\binom qe=\binom q{r(d-p)}$ with $r(d-p)<d$. The leading
degree-$d$ coefficient in the scaled column is then respectively
$\left(\binom pd\right)^{r-1}$, $\prod_{i=1}^{r-1}\binom p{i(d-p)}$, or zero.
Its matrix is lower triangular modulo two in the same binary order
and has diagonal one. Thus the scaled determinant has degree
**exactly** $\sum_{d\in I}d$ with odd leading coefficient. There are
at most this many exceptional common weights for the list. The
polynomial even gives a finite bound by the usual root bound.

This argument needs $m\ge3$. For $m=2,D=10$ the two rows
$p=2,4$ of $M$ are $(27,42)$ and $(9,14)$, which are proportional.
This is consistent with the familiar weight-twelve period-polynomial
relation. At depth two a **single** diagonal column is always nonzero.

## 4. A consequence for equal-weight superpositions

In all the full-rank cases, the $H_p$ are independent **as depth-graded
Lie elements**. In particular, for the first family in §3, impose
also
$$
       2^{\max(2,\lfloor\log_2m\rfloor)}\mid D+2m-2 .
$$
By [the row criterion](../rectangleperiods/rows/README.md),
$\nu_2 L_{H_p}=3r-\nu_2(m)$ for every $p$. Equal weights therefore
leave an exact kernel of dimension $|I|-1$ over $\mathbb Q$, with
basis
$$
 2^{-(3r-\nu_2(m))}
 \big(L_{H_{p_0}} H_p-L_{H_p}H_{p_0}\big),\qquad
   p\in I\setminus\{p_0\} .
$$
These are genuine linear combinations of the brackets. In every
nonzero element of this kernel the real polynomial $Q(t)$
of the marked measurement has $Q(1)=Q'(1)=0$ by homogeneity
and symmetry. For an explicit choice where $Q$ itself cannot
vanish identically see [the spin reconstruction](spinbasis.md).
There is no counterexample here to nonvanishing for one bracket.

## 5. Arithmetic of the ordered coefficients

For every distinct odd pair $a,b\ge3$ and every $m\ge2$, the
single ordered coefficient $C_{m,\infty}^{(a,b)}$ has nonzero
depth-$m$ primitive test. For $a<b$ use (2), and for $a>b$
use the other case of [formula (9) and its audit](../rectangleperiods/order/audit.md).
It gives $(1-\binom{a-1}{b-1})^{m-1}$.
A single column can therefore be chosen at each such bidegree,
including reversed weight pairs. Where §3 supplies a full-rank
list, **all** of its columns can be used together. Combine different
bidegrees freely, choosing just one such list per bidegree.

These families are algebraically independent in the ordinary
motivic MZV algebra over the field of single zetas. In detail,
pass first to the indecomposable quotient by products of
positive-weight elements. In a finite relation, use the largest
depth present and split by weight. Each full-rank test then
eliminates the coefficients at that depth. Descending in depth
leaves independent single-zeta classes. The polynomial-algebra
argument of [the previous proof, §§3–4](../squareprobe/periods.md)
now gives algebraic independence, including over algebraic constants.
It uses Brown's description of the motivic algebra and the polynomial
structure of a shuffle algebra, without a dimension conjecture for
the depth grading.

**Numerical consequence, using H and S** as stated with references
in [the period note](../crossings/periods.md). The same lists of
actual ordered real coefficients are jointly algebraically independent
over $\overline{\mathbb Q}(\pi,\zeta(3),\zeta(5),\ldots)$ under H.
Every nonconstant rational function of them over the real part of
this field has irrationality exponent exactly two under H and S.
This includes each $C_{m,\infty}^{(3,5)}$, and any one fixed outer
weight with **all** other terminal odd weights, at all depths $m\ge2$.
Indeed, with a fixed outer weight there is only one column per
bidegree. The [single-loop construction](onepath.md) places the
numbers in the field permitted in S. Algebraic independence first
establishes irrationality. Apply S to the two forms
$u,u\xi-v$ on integer pairs. Infinitely many power-saving rational
approximations would force a rational line with limiting slope $\xi$.
Dirichlet gives the opposite inequality. Further simultaneous
consequences follow from the [moving-window theorem](../crossings/digits.md).

For $m\ge2$ and distinct fixed odd $a,b$, consider the value
$L_m^{(a,b)} C_{m,\infty}^{(a,b)}$. It is either **zero** or,
under H and S, **transcendental with irrationality exponent two**.
The first alternative remains open for particular equal-weight
evaluations. No division by that integer was used to prove (2).

[Verification code](ordered.py) checks (2) against the original
cut recursion, tests the binary ordering and searches the remaining
finite cases. [Output](ordered.txt). A finite search has no bearing
on possible exceptional large weights unless the cutoff is proved.

# How a detected component propagates to larger graphs

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Research draft. The signed graphs, question about preserving a signal
at equal weights, and the link to quantum physics originate with
Shibahara. AI derived and tested the factor retained below.

## 1. The two questions about products

Use the [fourth paper, pp. 1–4](../fourth/fourth.tex) with the
[third paper's expansion and prescribed lift](../third/third.tex).
At even $h=2a\ge4$ compare the positive and negative parity tables on
$h$ rows. In each table append one all-minus column and common
opposite constant pairs up to odd $N>2h$. Row edges have negative,
column edges positive and cross edges the indicated signs. With
$g$ the dimensionless transverse field, first extract the coefficient
$\gamma_N$ of $g^N$ in the gap divided by $J$, at fixed graph. Only
then expand at fixed $h$ in $\varepsilon=1/N$. Denote by $S_{h,r}$
the motivic coefficient of $\varepsilon^r$ in **either**
$$
 \frac{N^h\Delta\gamma_N}{A_N\Delta b_{3a}},
 \qquad
 \frac{N^h\Delta\gamma_N}{\bar\gamma_N\Delta b_{3a}},\qquad
 A_N=\frac{N}{2^{N-1}(N-1)!},\qquad c_h=\frac{(-1)^a\,2h}{(a-1)!}.
$$
Differences are in the order positive parity minus negative parity.
The bars are arithmetic means. These are expansion coefficients
in a specific spin model, not measured gaps.

The previous selection rule killed **all** positive-weight products.
For example that would discard $\pi^2\zeta(5,3)$. We instead allow
all values of depths $<r$ and their products as known data. A
Tate factor times a new depth-$r$ generator can then still be
detected. We use the derivation and notation of
[simultaneous budgets](budgets.md), with $T=6\zeta^{\mathfrak m}(2)$
standing for $\pi^2$. Keep the convention for $F$ of the fourth
paper, so that applying $\partial_F$ to a depth-$r$ word with
no explicit Tate factor takes its primitive coefficient in weight
$w$. Write
$$
 k=r+1,\quad M(z)=\frac{\pi z}{\sin\pi z},\qquad
 Q_k(z)=\frac{M(kz)}{M(z)^k}.
$$
A formal even power of $\pi$ in these series means the corresponding
power of $T$ in the motivic formulas.

## 2. Transfer theorem

For every $r\ge1$ and weight-$w$ depth-$r$ dual Lie element $F$, take
$A_i+xA_i(k-A_i)=i$, $A_i(0)=i$ and put
$L_F=[x^{r-1}]P_F(A_1,\ldots,A_r)$. Then
$$
 \boxed{\quad
 \partial_F S_{h,r}
 =-c_h\,\frac{2r!}{r+1}(w+r-2)L_F
       [z^{\,h-w-r}]Q_{r+1}(z).\quad}                       \tag{1}
$$
Negative exponents give zero. The same equality holds for the
single-power coefficient $[\varepsilon^r z^h]C_N$ after deleting
$c_h$. The arithmetic factor $L_F$ is exactly the old equal-weight
evaluation. There is no change of a mark in this statement.

As $\log Q_k=\sum_{i\ge1}(k^{2i}-k)\zeta(2i)z^{2i}/i$,
**every even coefficient starting at zero is positive** in the real
specialization. The coefficient of $z^{2j}$ is a positive rational
multiple of $T^j$. Thus, if $L_F\ne0$, the test gives a nonzero
answer for every even $h\ge h_0=w+r$. Conversely if $L_F=0$,
increasing the row count at that same order never repairs this
particular test. A different Lie direction can still succeed.

## 3. Keeping the factors in the chamber calculation

Here are the details of what must be restored to the earlier
primitive calculation. We rely on the analytic expansion with
remainder in [the earlier depth proof](../third/depth.md), including
the treatment of collision faces.

1. The change in the first power sum requiring all the rows is
   $\Delta P_h=c_h\Delta b_{3a}$. At total charge degree $p$ and
   $l$ factors the extra order costs at least $p-h-l+1\ge(p-h)/2$
   since the first changed factor uses $h$ slots and others at least
   two. Extra positive order in the mean has the same effect since a
   nonconstant unchanged monomial costs at least one. Thus away from
   the single $P_h$ the transforms in a term of order $r$ need
   orders at most $r-1$, and belong to $\mathcal P_{<r}$. Rational
   table statistics here have expansions with rational coefficients.
   This proves agreement of the two normalizations after the cut.
2. At order $r$ the log transform on equal marks is polynomial
   of degree $\le k$ in their count. Interpolation for its linear
   coefficient uses $(-1)^r/k$ at $k$ marks. Lower label counts have
   fewer than $r$ gaps. Dividing the $k$-label moment by its order-zero
   term contributes **$M(z)^{-k}$**. In its logarithm all products of
   two or more positive orders have individual orders $<r$.
   The $k!$ chambers contribute equally.
3. Contacts and zero or tied indices reduce the number of nested
   summation indices. The interior translation pivots give products
   of two strictly shorter chains, possibly with Tate factors.
   These terms all belong to $\mathcal P_{<r}$. When $r=1$ there is
   no interior pivot. Changing the harmonic to the shuffle prescription
   for the surviving strict chains is harmless: the correction removes
   at least two initial ones and contributes single values and their
   products, hence lower depths for $r\ge2$, and at $r=1$ the
   prescriptions agree. Crucially, the common translation integral
   contributes **$M(kz)/(kz)$**, not just its simple pole.
4. With $x=\varepsilon z$ let $F_*(x)=P_F(A_1(x),\ldots,A_r(x))$.
   In the two strict positive chains the denominators are expanded
   in the rescaled roots $zA_i$ or their reflections. The cut can
   act only on a chain of exact weight $w$, leaving $z^{w-r}$.
   On $D_r\mathcal H$ it takes a scalar, so no other weights occur
   in this cut. In particular no even factor from $Q_k$ has to be
   absorbed into the chain indices.

For clarity the scalar $B_r$ of [equation (7)](../third/third.tex)
before translation is, through order $r$,
$$
 (1-\varepsilon^2 k^2 z^2)
 \sum_{l=0}^{r}\frac{(-\varepsilon)^l}
          {l!\prod_{j=1}^l(1+j\varepsilon)}
 \sum_{L\in([k]^2)^l}
 \prod_{i=1}^k d_i^{\overline{a_i}}d_i^{\underline{b_i}}(d_i+\sigma_i).
$$
Here $d_i=z(A_i-A_{i-1})$ with $A_0=0,A_k=k$,
$a_i,b_i$ are outdegree and indegree and $\sigma_i$ is the
integer shift of the $i$th exponential from the directed edges.
Only $B_r(0,z)=z^k$ will enter. Combining the preceding four steps,
the result before multiplication by $c_h$ is
$$
 \frac{(-1)^r r!}{k}
 [\varepsilon^r z^h]\ z^{w-r-1}B_r(\varepsilon,z)\,Q_k(z)
 \big(F_*(-x)+(-1)^r F_*(x)\big).                           \tag{2}
$$
The $k!$ from the chambers, $(-1)^r/k$ from interpolation and $1/k$
from the translation pole give the prefactor. In the fourth paper
the factor $Q_k$ was replaced by 1, correctly for that quotient.

For a nonzero direction use depth parity $w-r$ even. The grid
calculation in [the fourth paper](../fourth/fourth.tex), pp. 3–4,
gives
$$
 F_*(x)=L_F x^{r-1}-(w+r-2)L_F x^r+O(x^{r+1}).
$$
The same equation for $r=1$ follows from $A_1=1-x+O(x^2)$.
The parentheses in (2) cancel the term of degree $r-1$ and use
*all* $r$ powers of $\varepsilon$. Thus only $z^k$ from $B_r$
remains, but **all** of $Q_k$ survives. This proves (1). No
independence of numerical periods is used in this calculation.

## 4. Inversion and independence

Take zero for missing rows below 4. The triangular inverse at fixed
$r$ is a finite sum at each output row,
$$
 S^\circ_{h,r}
   =\sum_{j\ge0}([z^{2j}]Q_k^{-1})
                   \frac{S_{h-2j,r}}{c_{h-2j}}\quad(h-2j\ge4).
$$
By (1) and the constant term 1 of $Q_k$, the only surviving cut is
at $w=h-r$. Terms outside $\mathcal D_r$ in the original graph
calculation have already been accounted for in $\mathcal P_{<r}$.
Thus over the fraction field of $\mathcal P_{<r}$, the transcendence
degree of all the rows $4\le h\le H$ (even) at this fixed order is
**exactly**
$$
 \#\{w\le H-r:\text{ some depth-}r\text{ direction }F
                      \text{ of weight }w\text{ has } L_F\ne0\}.
$$
Indeed, at each such weight we have one nonzero *linear form* in a
disjoint set of polynomial generators. All other inverse rows lie in
the base field. Either choice of normalization can be made separately
at each row. Including both at the same row does not count twice.
This counts tests on the physical row family. There may be more
independent directions if one can also vary the marks.

For any set of distinct leading weights with nonzero directions
the original rows at those weights are independent by triangularity.
The same assertion across orders follows by adjoining orders in
increasing order, since every earlier row belongs to the lower-depth
algebra of the next order. For a numerical version assume O and D of
[the field theorem](theorem.md). At fixed $r$ one can even adjoin
all loops of lengths $\le n$ and all lower-depth values to the
numerical base field, deleting weights $<n$ in the count for the full
initial segment ($n\ge2$). See [the proof](budgets.md).
These lower bounds concern exact period expressions. They give no
numerical conditioning or approximation guarantee.

## 5. Stable coefficients in three examples

* The $w=3,r=1$ zeta component has coefficient $-16$ at $h=4$.
  $Q_2(z)=\tan(\pi z)/(\pi z)$ gives $4\pi^2$ at $h=6$.
* For the class of $\zeta(5,3)$ at $r=2$, the coefficients at
  $10,12,14$ rows are $-64,384T/25,-3136T^2/1125$. Here and below
  take a homogeneous basis adapted to depth and containing the
  indicated representative. At larger $h$ the same expression may
  contain **other** new classes as well.
* At $r=3$ the class of $\zeta(5,3,3)$ starts at $-12096/25$ in
  14 rows, and gives $27648T/175$ in 16 rows. The exceptional class
  at $r=4$ starts with $352256/15$ on $\zeta(8,2,1,1)$ in 16 rows.

[transfer.py](transfer.py) verifies (2) on small brackets before
and after collapsing the grid, the formal inversion and the
[values](transfer.txt). [check_second.py](check_second.py)
cuts the **old double-sum expression** using shuffle and series
relations at weight eight. It recovers all these order-two
coefficients through 20 rows, including the zero coefficients
below threshold, without using (1) in the input.

# Two small determinants for unbounded weights

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
A finite, rational proof for the two low orders left in the
[joint theorem](joint.md). Shibahara's comparison problem, AI
derivation and implementation. [Code](small.py) · [output](small.txt).

## 1. The rows and the support bound

Write $r=3$ or 4, $d=w-3r$ even, $D=w-r=2r+d$, and abbreviate
$\sigma_{p+1}$ to $s_p$ or just $p$ inside brackets.
The ordered columns of the bidegree have repeated exponent $j$
and exceptional exponent $e=D-(r-1)j$, both even and at least
2 and $e\ne j$. The reversed exponent word is $(e,j,\ldots,j)$.
Append the column $L$ of scalar grid values; the nonzero normalization
of the spin column does not affect rank.

It suffices to find some rows on which the new column is not in the
span of the old columns. An Ihara bracket is expanded as a commutator of
ordered cuts. With at least two letters left, the cut $u$ replaces
the leading exponent $E$ by $E+j-u$ and multiplies by
$$
           \binom uj-\binom uE+\mathbf1_{u=E}.                \tag{1}
$$
A binomial outside its range is zero. An update to a nonpositive
exponent vanishes (at equality the binomials cancel). The last
cut of matching size on a singleton gives one. This is
[(3) in the triangular cut proof](../weightflow/dual.md).
All tests used here are genuine Ihara brackets of odd generators.

At $d\ge32$ we use:

* $r=4$: two rows $[2,[2,[2,d+2]]]$, $[2,[2,[4,d]]]$.
  The only possible ordered support is $j=2$. Indeed a 2 cut
  must be last when $j>2$, even if $E=2$. Both rows use it twice.
* $r=3$: five rows
  $[2,[2,d+2]]$ followed, in order $p=4,6$, by
  $[p,[2,q]]$, $[q,[2,p]]$, where $q=d+4-p$.
  Only columns
  $$
         j=2,4,6,\quad j_*=2\lfloor(d+4)/4\rfloor
  $$
  can survive. To see this for $j>6$, the final cut must be 2.
  The suffix $(p,2)$ is impossible since the exponent just before
  it would be $p+2-j\le0$. In the remaining sequence $(p,q,2)$,
  the first cut needs $e<p$. Only the smallest allowed $e$, 2 or
  4 according to $d\bmod4$, can contribute. This is $j_*$.

Keep the columns in the order indicated and the spin column last.
This gives one square matrix in either case.

## 2. A bounded-degree certificate

Use $d=32+4t,34+4t$ separately at depth three, and $d=32+2t$ at
depth four, $t\ge0$. The small ordered columns are polynomials in
$d$ of degree at most 8 at depth three and at most 2 at depth four.
Indeed, in each cut sequence just one cut is large. Before it, the
leading exponent is $d$ plus a constant. It is at least $d-6$
at depth three since $j\le6$ and each small cut is at most 6.
At depth four with $j=2$ it is at least $d$ since at most one
small cut is 4. Each large cut has size at most $d+2$. Thus
the large binomials can be read with lower arguments $j$ or the
constant complementary index (at most 8 or 2). All subsequent
cuts see constant exponents. The error terms outside the ranges
of (1), and the indicator there, are constant choices on each
progression.

At depth three multiply the last **ordered** column by
$$
      \frac{d(d-1)(d-j_*+1)(d-j_*+2)}{\binom d{j_*}}>0 .
$$
It becomes polynomial of degree at most 4. Indeed after the small
cut $p$ on the only possible sequence, the large multiplier is
$\binom q{j_*}-\binom q{j_*-2}$. This follows from the complementary
index in (1). For $q=d$ divide the second binomial by $\binom d{j_*}$
to get $j_*(j_*-1)/((d-j_*+1)(d-j_*+2))$.
For $q=d-2$ the two ratios have numerators
$(d-j_*)(d-j_*-1)$ and $j_*(j_*-1)$ over $d(d-1)$.
The earlier multiplier is a constant on the progression.

For the new column use the [ordered insertion formula](operation.md)
on grid entries
$Y_i=(1-\sqrt{1-4i x})/(2x)$, $0\le i\le r$.
The first possible order $r-1$ agrees with the original grid.
There is just one large power, of exponent $d+c$ with $c$ fixed.
Group the expanded terms by its integer gap $b\in\{1,\ldots,r\}$
at $x=0$. In each group factor out $b^d$. The remaining power is
a fixed factor times $(1+O(x))^d$ on every such gap; the Taylor
coefficient at order $r-1$ has degree at most $r-1$ in $d$.
This explains the gap filter in the program. Summing all groups
without that division is checked against the ordinary unfiltered
calculation.

By linearity in the last column our scaled determinant has the form
$$
              \sum_{b=1}^r b^d P_b(d)
$$
where the degrees are bounded by $k=3\cdot8+4+2=30$ at depth
three and by $k=2+3=5$ at depth four. Interpolate each polynomial
by rational forward differences at $k+1$ consecutive points on
the respective progression. The program takes two further points
and checks the excess coefficients vanish. The degree proof, not
extrapolation from the samples, licenses the computation.

## 3. The finite inequalities

Let $\delta$ be the progression step and $\epsilon$ the sign in
the last column of the table. At the displayed cutoff $a$, check
all coefficients of $\epsilon P_r(a+x)$ are nonnegative, its
constant term is positive, and
$$
 \sum_{b<r}b^a \sum_i |[d^i]P_b|a^i
     < r^a |P_r(a)|,\qquad
 (a+\delta)^k(r-1)^\delta\le a^k r^\delta .
$$
These inequalities give strict dominance forever, as the polynomial
majorant grows by at most $(1+\delta/a)^k$ per step, while the main
polynomial does not decrease in absolute value. The remaining
samples before $a$ are checked directly.

| $r$ | start | step | actual degrees $P_1,\ldots,P_r$ | $a$ | sign |
|---:|---:|---:|:---|---:|:---|
|3|32|4|17, 16, 15|76|+|
|3|34|4|17, 16, 15|74|−|
|4|32|2|5, 4, 3, 2|32|−|

For $2\le d<32$ even, keep all legal labels and compute the
difference of ranks with and without the final column, using
rational elimination. At depth three the same short rows give
one additional rank for $d\ge6$, omitting rows with a nonpositive
exponent. At depth four use all right-nested depth-one rows
with exponents summing to $D$ for $d=4,6$, and the two short
rows for larger $d$. The increase is one for all $d\ge4$.
The three lower exceptions are proved to be genuine dependencies
in [the joint theorem](joint.md). The special cell $r=4,d=0$
uses the exceptional element. The
[second program](verify_columns.py) checks small entries by direct
coefficient extraction from the full cumulative polynomials. No
large-weight rank assumption is used.

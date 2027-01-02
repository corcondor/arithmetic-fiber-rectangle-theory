# Exactly which rows add information to the ordered two-letter family?

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Research draft. The question of comparing the ordered and equal-weight
specializations, starting from rectangles and the signed graph, is
Shibahara's. AI developed the rank argument and exact computations.
All formulas below use decreasing indices and the [spin coefficient
convention](family.md). Results on numerical independence are
conditional on [O and D](../pathlength/theorem.md).

## 1. Joint theorem

Include at every $r\ge3$ and every ordered pair of distinct odd
$a,b\ge3$ the value
$$
 C_r^{a,b}=[X^{r-1}Y]\log
           \prod_{j=\infty,\ldots,1}\exp(X/j^a+Y/j^b)
$$
in the prescribed motivic lift. For each label one may independently
replace this by $\zeta^{\mathfrak m}(\{a\}^{r-1},b)$.
Use one representative per label, and **one** normalization at each
included spin cell.

**Theorem.** The entire ordered list together with the following
$S_{h,r}$ is algebraically independent over the fraction field of
the motivic MZVs of depths at most two and their products.
All row counts $h$ in this table are even.

| correction order | additional row counts |
|---|---|
| $r=3$ | all $h\ge18$ |
| $r=4$ | $h=16$ **or** $18$ (choose one), and all $h\ge20$ |
| $r\ge5$ | all $h\ge4r$ |

The same list gives numerical algebraic independence over the
corresponding field including $\overline{\mathbb Q}$ and $2\pi i$,
**assuming O and D**. There is no assumption about the nonvanishing
of the particular scalar $L_{\operatorname{ad}_A^{r-1}B}$.

The exactness of the row prescription concerns the following fixed-order
problem. At each $r\ge3$ adjoin *all* lower-depth data and the indicated
ordered list at depth $r$, and restrict to $h\ge4r$. Then the table
gives a basis of additional independent spin coordinates in the sense
of algebraic recovery over this enlarged field. If both 16 and 18
are supplied at order four they add only one coordinate. We do not
claim maximality across orders when only depths one and two are
supplied, or a statement about rows below $4r$.

## 2. The low-order dependencies, with coefficients

Here $\equiv$ denotes equality up to an element of the
[lower-depth algebra](../pathlength/budgets.md) $\mathcal P_{<r}$
at the order on that line, **without** allowing the new ordered
values in that error. Set $T=6\zeta^{\mathfrak m}(2)$.
$$
\begin{aligned}
 S_{12,3}&\equiv0,\\
 S_{14,3}&\equiv-\frac{12096}{25}C_3^{3,5},\\
 S_{16,3}&\equiv\frac{27648}{175}T C_3^{3,5}
              +\frac{40192}{35}C_3^{3,7}
              -\frac{1481728}{875}C_3^{5,3},\\
 S_{18,4}+\frac{15}{32}T S_{16,4}
                &\equiv -\frac{27648}{7}C_4^{3,5}.
\end{aligned}                                                    \tag{1}
$$
The last line is a concrete cancellation between observations at
**different row counts**. Fixed depth with a shift of *row count*
has a different meaning from varying the weights at fixed depth.

To verify that the displayed tests exhaust all possible new
directions, the total dimensions from [the counting proof](dimension.md)
at weights 9, 11, 13 and 14 are respectively $1,2,3,3$.
At each odd weight the depth-one class consumes one. At weight 14
the two depth-two rows of tests $\{\sigma_3,\sigma_{11}\}$
and $\{\sigma_5,\sigma_9\}$ give the nonsingular matrix
$\left(\begin{smallmatrix}-44&-165\\-22&-69\end{smallmatrix}\right)$
on $(3,11),(5,9)$. This leaves at most one direction for depth
four. A depth-four direction exists there. No smaller odd weight
gives depth three before 11 and no smaller even weight gives depth
four before 12, by the same dimensions and the nonzero depth-two
directions at 8 and 10. For smaller weights this also follows from
the known low-weight depth calculation used in the fourth paper.
At $(12,4)$ only the transfer of the row 16 is needed, irrespective
of the dimension.

At $(11,3)$ and $(14,4)$ use $H=\operatorname{ad}_A^{r-1}B$.
Its ordered pairing is $-5$ in both cases, its grid values are
$1728,144000$ and the factors multiplying $L_H$ in the transfer
formula are $7/5,24/175$ respectively. At $(13,3)$ the two rows
$\{A,\{A,\sigma_7\}\}$ and $\{B,\{A,B\}\}$ give the following
matrix on $(3,7),(5,3)$, spin column, and factor:
$$
 \begin{pmatrix}-14&0\\-30&-25\end{pmatrix},
 \qquad \binom{60288}{-29568},\qquad -4/15 .
$$
Now solve the linear systems and use the order-two Taylor
coefficient $(k^2-k)T/6$ of $Q_k$ in
[the transfer formula](../pathlength/transfer.md), with $k=r+1$,
to transfer the preceding weights. For instance at order four
the ratio of normalizations is $c_{18}/c_{16}=-9/64$ and
$[z^2]Q_5=(10/3)T$, giving $-15T/32$.
This proves (1), also when changing between the two spin normalizations.
[Direct cumulative coefficient check](verify_columns.py) ·
[output](verify_columns.txt).

## 3. Why there are no other losses in the stated range

At a fixed bidegree the ordered columns are independent by the
[triangular cut proof](../weightflow/dual.md). At order $r\ge5$
and also for $(16,4)$, [the uneven theorem](uneven.md) supplies a
Lie direction zero on all those columns but nonzero on the spin column.
For $r=3,\ h\ge18$ and $r=4,\ h\ge20$ the [short determinant
proof](small.md) supplies the required additional rank.
The new column is the top-weight component of a spin coefficient.
It has weight $w=h-r$ because the constant of $Q_{r+1}$ is 1.
Lower-weight components do not affect the test.

Order the replacement of the polynomial generators by depth and
then by weight, as in [the family proof](family.md). At a common
bidegree, take all the ordered columns and any additional spin
column of the table in a basis of the linear forms on the new
coordinates. Terms of lower depth or lower weight at that depth
have already been dealt with. The logarithm and strict sum differ
only by products of lower-depth terms. This gives a triangular
polynomial change of generators with the lower-depth variables
unchanged. If 18 is chosen instead of 16, apply the last identity
of (1) over the field containing $T$ and the earlier variables.
The nonzero coefficient of $S_{16,4}$ suffices. In the numerical
case use the simultaneous independence theorem from the linked
preprints with the stated assumptions, then the same algebra.

## 4. Scope for the original conjecture

In weight $3r+2$, $r\ge5$, there is exactly one ordered pair on
the list, $(3,5)$. Its ordered cut on the single repeated bracket
is $-5$ for every such $r$. An uneven direction gives another test
whose two outputs are 0 and a nonzero number. The determinant
$$
 \det\begin{pmatrix}
 -5& L_{\operatorname{ad}_A^{r-1}B}\\
 0 & L_{F_b}
 \end{pmatrix}=-5 L_{F_b}
$$
does not depend on the unknown entry. Thus even a proof of the
stronger joint rank cannot, on its own, decide whether that entry
ever vanishes. The obstruction is explicit and present at every
one of those depths.

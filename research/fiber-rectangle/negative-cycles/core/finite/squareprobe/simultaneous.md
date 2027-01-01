# All the depths of a fixed row size in one experiment

**Yuta Shibahara (corcondor) × AI.** Unrefereed proof, 1 January 2027.
Here the graph is sampled with the **same** law at every depth. There
is no change of the matching, the variable columns, or the averaging
rule when taking different coefficients of a given response.

## 1. Simultaneous construction

Fix even $h$ and any nonempty subset of $2\le m$ with $2(m+1)\le h$.
Use the tests of [universal.md](universal.md) at each $m$ and keep its
two support assumptions. Set $k=m+1$, $K=\max k$, and choose a different
rational homogeneous form $P_k$ of degree $h$ in $k$ variables for each
selected depth. The value zero is allowed. There are rational laws
$R^+,R^-$ with **$h$ extra columns** and one positive rational number
$b$ such that for all selected $m$ at once
$$
         \mathscr D_m R^\pm=\pm b\,\Lambda_m P_k.                 \tag{1}
$$
The two laws have identical distributions on every proper row subset.
Their finite sign-corrected responses satisfy $R_N^\pm\ge R^0_N>0$ at
every admissible size, with the same reference as in the preceding note.

**Proof.** Use $n=h-2$ mask columns and two reference columns. Apply
[the Taylor procedure](universal.md#4-recovering-all-uncentered-linear-probes-from-differences)
first at $K$. All its differences use at most $h-K\le n$ columns.
The resulting form in differences has the right test at $K$.
More generally at any step $k$ the same construction leaves zero on
all larger selected supports, since every auxiliary label has exponent
at most one before applying the cut. A monomial surviving any test
can therefore use only the first $k$ labels. At a smaller selected
support $l$ the contamination can be written as a rational homogeneous
form in $l$ labels: expand into monomials, keep only support $l$ with
each exponent at least two, and relabel by exchangeability. Subtract
this form from the target at $l$. Descending induction realizes all
targets by one form in differences. All operations work even with
formal monomial coordinates modulo permutation symmetry.

The two-label powers are invisible at **all** selected depths. Thus
the same square decomposition, balanced mask law and normalization $b$
work simultaneously, by §§2–5 of that note. This proves (1). $\square$

## 2. Two fixed positive measurements per row size

Take
$$
 \mathcal I_h=\{(m,a):4m+2a=h,\quad m\ge2,\quad a\ge1
                       \text{ or }(m\ge4,\ a=0)\},
$$
where the equation $4m+2a=h$ applies in both cases. Use the tests
$F_{m,a}$ and, where available, $H_{m,a}$ from [weights.md](weights.md).
For every pair in $\mathcal I_h$ use a first target $Y^2$. On the subset
$$
              (m\ge5,\ a\ge1)\quad\text{or}\quad(m\ge9,\ a=0)
$$
also use a second target $YZ$ there. These are rational monomials
$Y=X_1^{m+a}X_2\cdots X_k$, $Z=X_1^{m+a-1}X_2^2X_3\cdots X_k$,
which vary with $m$. Applying §1 once to the first list and once to the
second produces at most **two positive responses per $h$**, retaining
only the positive choices in (1). Use zero for unused second targets.
The two positive rational scalings can even be made identical, by using
the same larger $T$ in [the final mixture](universal.md).
Both laws agree on every proper row subset. The second target need not
itself be a square. It is implemented on the projection by a positive
mixture of binomial squares.

At each selected pair the first test on the first response is nonzero.
At each pair in the second list the two columns have rank two, by (2)
of [weights.md](weights.md). Hence the **ordinary coefficients**
$$
                [N^{-(h+m)}] R_{h,N}^{(i)}, \qquad i=1,2
$$
(one coefficient where only the first list applies) are jointly
algebraically independent in the motivic sense of [periods.md](periods.md),
also across different $h$. Under the additional Hoffman input there,
this holds for the real numbers over
$\overline{\mathbb Q}(\pi,\zeta(3),\zeta(5),\ldots)$. The triangular
proof in that note applies verbatim: choose the largest depth in a
finite relation of indecomposable classes and then the matching weight.
One does not need to project the numbers before making this statement.

For instance, at $h=22$, depths $2,3,4,5$ occur. The first response
supplies orders $24,25,26,27$, and the second supplies an independent
order $27$. At $h=16$ the first response alone supplies orders $18,19,20$,
the last using the exceptional element. At $h=14$ it supplies orders
$16,17$. The comparison is with the lower-depth bound and the
[support theorem](../support/README.md) for the earlier parity contrast.
The new observations select a **common signed-table law** and specify
a second independent reading in the displayed range. They do not give
a lower bound on $h$ for an arbitrary depth-graded Lie element.

## 3. Keeping Shibahara's equal-weight column in the same construction

At $a=1$ take $P_k=(X_1+\cdots+X_k)^h$ as the first target instead.
At $m=2,3,4$ the known values $-36,1728,144000$ ensure detection.
At $m\ge5$ the two tests $(G_m,H_{m,1})$ on this first column have
nonzero **sum**, since $L_{G_m+H_{m,1}}\ne0$ by
[the fifth paper, Theorem 1](../fifth/fifth.pdf). The second column
can be chosen with values exactly $(1,-1)$ before the common positive
rescaling. In fact solve the invertible rational two-by-two system (2)
of [weights.md](weights.md) for a linear combination of $Y^2$ and $YZ$.
The resulting determinant is minus the nonzero sum. Thus all rank and
independence statements survive this replacement, using only rational
probabilities, without having to compute $L_m$ in the construction.

In this version the first measurement has $G_m$-coordinate proportional
to $L_m$ and the second has a guaranteed nonzero $G_m$-coordinate,
even though the two ensembles agree after any row is deleted. An
all-depth theorem about the first coordinate alone is still missing.


## 4. Smaller realizations and a reference value

The full formal rank for a given number of mask columns is computed in
[labels.md](labels.md). For the tests of (1) in [weights.md](weights.md)
we can exploit the missing-input identity, giving
$2\lfloor h/4\rfloor$ masks and two reference columns by
[the normal derivative argument](hooks.md). The
[same-law ratio](calibration.md) implements *equal* marks at all
the specified depths when $h=4m+2$ and supplies a nonzero reference at
depth two. It is illustrated by a [14-row certificate](design14.txt).

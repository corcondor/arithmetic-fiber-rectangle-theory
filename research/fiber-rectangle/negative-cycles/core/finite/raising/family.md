# A two-dimensional family for the same physical measurement

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Research draft. Original signed-spin construction, project direction and
the question of retaining equal weights by Shibahara. The argument in
this note and its tests were developed with AI. This is not a claim
by OpenAI about the spin model.

## Statement

Use the fixed opposite-parity signed tables and either normalization
of [the transfer proof](../pathlength/transfer.md). Thus $S_{h,r}$
is the coefficient of $N^{-r}$ **after** extracting the leading
transverse-field power $g^N$ at fixed system size, and normalizing
the difference by the cycle count difference. Use the prescribed
motivic lift. Look at the index set
$$
 \mathcal I=\{(h,r): h\text{ even},\ r\ge1,\ h\ge4r\}
                      \setminus\{(8,2),(12,3)\}.
$$
Use one normalization at each index, with any choice from cell to
cell. In particular there is no need for independently tunable
couplings or the directed ordered observable of the rectangle note.

**Motivic conclusion.** The $S_{h,r}$ for $(h,r)\in\mathcal I$ are
jointly algebraically independent over $\mathbb Q(T)$, where
$T=6\zeta^{\mathfrak m}(2)$. The assertion means every finite subset.
There is a choice of polynomial generators of the motivic MZV algebra
including this whole family, with $T$ retained. These generators need
not be homogeneous in weight. For each $r$ one may even work over the
field of *all* lower-depth motivic MZVs and $T$, if only orders at least
$r$ from $\mathcal I$ are to be adjoined.

**Numerical conclusion conditional on [O and D](../pathlength/theorem.md).**
All the corresponding real expansion coefficients are jointly
algebraically independent over $\overline{\mathbb Q}(2\pi i)$.
Given every ordinary MZV of depth $<r$ and $2\pi i$ for free, the
least maximum lengths of ordinary iterated integrals needed for
$S_{h,r}$ are
$$
      \boxed{h-r\ \text{on open paths},\qquad h-r+1\ \text{on loops}.}
$$
These lengths concern algebraic recovery from ordinary path data
in the precise curve model of the field theorem. The upper bounds
already follow from the explicit constructions, without O or D.
The numerical lower bounds allow arbitrarily many shorter curves.
Under the same assumptions, over the field of all loops of length
at most $n\ge2$ and all lower-depth data of depth $<r$, all the
cells $(h',r')\in\mathcal I$ with $r'\ge r$ and $h'-r'\ge n$
remain jointly algebraically independent.

## Proof by replacing generators

For a cell put $w=h-r$. Then $d=w-3r=h-4r$ is a nonnegative
even integer. The [raising theorem](operation.md) and
[initial strip](initial.md) give a motivic $F$ with $L_F\ne0$.
From [(1) of the transfer proof](../pathlength/transfer.md),
$$
 \partial_F S_{h,r}=-c_h\,\frac{2r!}{r+1}(h-2)L_F\ne0.
$$
This uses only the constant term of $Q_{r+1}$. Every cut of depth
$r$ and weight **larger** than $w$ gives zero. By the decomposition
in [the budget proof](../pathlength/budgets.md), $S_{h,r}$ is a
nonzero linear form with rational coefficients in the variables of
bidegree $(w,r)$ plus terms depending on $T$, lower depths, and
lower weights at the same depth. Here the lower order graph and
normalization terms are included in the lower-depth algebra.

There is one selected cell per bidegree. Choose coordinates so
the indicated linear form is one of the generators. Replacing it
by the actual $S_{h,r}$ is triangular in the order (depth, weight).
It is invertible: proceed depth by depth, then weight by weight,
keeping all unselected variables unchanged. At each step only a
finite polynomial in previously recovered quantities is used.
This proves the motivic claims. It even works with a lower-depth
algebra supplied beforehand. One does not obtain two variables
by taking both normalizations at a cell.

For the numerical assertions, the simultaneous field theorem and
budget proof apply to the MZV coordinates. Higher weights at each
depth are independent even over the field of the stated loops and
the lower-depth algebra. Adjoin the available low weights first,
then repeat the triangular argument. Equivalently, in any putative
relation on a finite list, its last new coordinate cannot cancel:
its coefficient in that last row is a nonzero rational and earlier
rows are independent of that coordinate. The lower bound on path
length uses $n=w$. For the upper bound the lower-depth terms are
supplied and the remaining variables have weights at most $w$.
Use [ordinary endpoints](../pathlength/ordinary.md) or
[the based loop](../pathlength/readout.md).

## How many?

Given a row bound $H$, put $M=\lfloor H/2\rfloor$ and
$u=\lfloor H/4\rfloor$. The exact size of the family through $H$ is
$$
  \sum_{r=1}^u(M-2r+1)-\mathbf1_{H\ge8}-\mathbf1_{H\ge12}
  =u(M-u)-\mathbf1_{H\ge8}-\mathbf1_{H\ge12}
  =\frac{H^2}{16}+O(H).
$$
For example $H=16$ gives 14 independent coordinates in the motivic
calculation and $H=100$ gives 623. This is a lower bound on what is
present in *all* orders. We take no position here on the possibility
of further cells below the line $h=4r$. The two omissions at
$w=6,9$ have no new Lie direction at the designated depth, by the
total dimensions (0 and 1) and the weight-nine depth-one generator.
The nonzero directions above the line need not be the single
repeated bracket even when $w=3r+2$.

None of this shows independence at finite $N$ (where finite
perturbative sums can be rational), a lower bound on experimental
precision, or nonvanishing of every individual Lie projection.

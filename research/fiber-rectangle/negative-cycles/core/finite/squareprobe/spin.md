# A positive average of actual spin responses with the equal-weight cut

**Yuta Shibahara (corcondor) × AI.** Working proof, 1 January 2027.
Shibahara asked about transporting a positive measure through the
single-bracket projection. The following uses only signed entries and
row sums $-1$. It implements the integral in [kernel.md](kernel.md)
inside the tunnelling experiment. The projection itself still has both
signs.

## 1. Statement

Use $m\ge2$, $k=m+1$, $d=2m+1$, $h=2d$, $D_m=2^{2m+1}m^2(m-1)!$,
$\sigma=(-1)^{m+1}$. Use the standard parity table with either parity,
one all-negative column and arbitrary padding by pairs of opposite constant
columns. We will insert another $4k+2$ columns. Thus $N$ is odd,
$N\ge 2^{h-1}+4k+3>2h$. The finite response being probed is the ratio
$\Gamma_N(T)=\gamma_T/A_N$ from
[Odd forests and brackets, (8)](../hamming/Odd_forests_and_brackets.pdf).
It is the leading tunnelling coefficient at fixed $N$ as the transverse
field tends to zero. All $N$-asymptotics below apply to this coefficient.

Write $\mathscr D_m$ for taking order $N^{-(h+m)}$ and pairing with
$G_m$ at depth $m$, weight $3m+2$ in the prescribed expansion, killing
products and lower depths. Thus $\mathscr D_m$ uses $h$ more inverse
powers of $N$ than the functional on the internal moments in
[kernel.md, §1](kernel.md). We use the previous papers' spin path
formula, fixed-mark depth bound and endpoint formula as inputs.

There is an explicit randomization of signed tables and a perfect matching
of the rows, each matched edge read at one specified column. The **product
of the triangle characters** (each is $+1$ on a negative triangle) times
the known sign $(-1)^d$ is denoted by $J$. For any
$c\in[-1,1]^k$ the same matching gives
$$
 \begin{split}
 \mathcal R_N(c)&=\mathbb E[J\Gamma_N(T)]>0,\\
 \boxed{\mathscr D_m\mathcal R_N(c)
   = 4^k \sigma D_m(2m)!\,\mathcal P_m(c).}                     \tag{1}
 \end{split}
$$
The expectation is over **tables**, not an average of their Hamiltonians.
For each realization of the auxiliary signs this is a Walsh contrast
over $2^h$ graphs. Some of the coefficients of individual $\Gamma_N(T)$
are negative. The positivity claim is for the resulting correlation.

The endpoints are particularly simple:
$$
 \boxed{\displaystyle
   \mathscr D_m\mathcal R_N(\mathbf1)
       =16\sigma D_m(2m)!\,L_m, \qquad
   \mathscr D_m\mathcal R_N(e_1)
       =4^k \sigma D_m(2m)!(2m-3)!! .}                          \tag{2}
$$
The second one never vanishes. For the **same matching**, $\mathcal R_N(0)$
is strictly positive and its cut is exactly zero. The cut at $e_1+e_2$
is nonzero and opposite in sign to the one at $e_1$, by
[kernel.md, (4)](kernel.md). Perturbation gives both signs and an exact
zero at unequal, strictly positive marks as well. Thus positivity of this
class of experiments alone cannot exclude a zero at $\mathbf1$.

## 2. Signed columns and the probability law

Number the $h$ rows in pairs. The first $k$ pairs are indexed by $j$.
The other $m$ pairs are called the extra pairs. Give each row $i$ its
own independent uniform sign $\omega_i$. Use two primary columns $P_j,Q_j$
and two auxiliary columns $R_j,S_j$ per $j$, and a final pair $A,B$.

* In each row of pair $j$ put $(\omega_i,-\omega_i)$ in $P_j,Q_j$.
  Put $(+1,-1)$ in **every other pair** of the new columns.
* In every extra row $i$ put $(\omega_i,-\omega_i)$ in $A,B$.
  Put $(\omega_i\rho_{ij},\omega_i\rho_{ij},
          -\omega_i\rho_{ij},-\omega_i\rho_{ij})$ in
  $P_j,Q_j,R_j,S_j$ for every $j$.

Every added row sum is zero. There are no zero entries and no continuously
varying couplings. Match the two rows in each pair. Read the edge of pair
$j$ at $P_j$, and every extra edge at $A$. The row-row sign is $-1$,
so each negative-triangle sign is $\omega_i\omega_l$. Their product is
$\prod_i\omega_i$, the full Walsh character for this matching. The observed
triangles may use **different** columns. This distinguishes the experiment
from adding one variable antipodal column pair.

First fix $u\in[-1,1]^k$. Take the signs $\rho_{ij}$ independent over
all extra rows and $j$, with mean $u_j$. Denote the resulting response by
$R_N(u)$. To form $\mathcal R_N(c)$, sample independent $t_j$ of density
$2(1-t_j)$ on $[0,1]$ and put $u_j=c_jt_j$ **once for all extra rows**.
In particular the masks in a coordinate are generally correlated after
mixing. The continuum is optional. For each specific column of $2m$
mask signs $r_1,\ldots,r_{2m}$ its probability is
$$
 \begin{aligned}
  2^{-2m}\int_0^1 2(1-t)\prod_i(1+r_i c_j t)\,dt
     &=2^{-2m}\sum_{S\subset[2m]}
          \frac{2c_j^{|S|}\prod_{i\in S} r_i}{(|S|+1)(|S|+2)}.
 \end{aligned}                                                   \tag{3}
$$
These are nonnegative and sum to one. At rational marks this is an exact
finite rational rule.

## 3. Finite positivity

Put $\varepsilon=1/N$ and use the centered positions from
[kernel.md](kernel.md). The spin path formula is
$$
    \Gamma_N(T)=\mathbb E_{s,X}\exp(-\varepsilon\sum_\ell
                                  (s\cdot T_\ell)X_\ell)
$$
where $s$ is uniform among balanced row spins. Indeed the exponential
gap of rank $j$ has mean $N/(j(N-j))$ in these coordinates, and the
total charge is zero. Integrating the gaps gives the path denominators.
The bound $|S_j|\le h\min(j,N-j)<j(N-j)$ ensures integrability. The
opposite sign of the exponent gives the same expectation by reflection.

Write $D_j=X_{P_j}-X_{Q_j}$, $D_*=X_A-X_B$ and
$M_j=X_{P_j}+X_{Q_j}-X_{R_j}-X_{S_j}$. The part of the exponent
independent of the random signs is denoted by $B_0$.
Averaging $\omega_i$ with the Walsh factor gives one hyperbolic sine per
row and extracts $\prod_i(-s_i)=(-1)^d$. Conditional independence of
the masks with the same law on the extra rows therefore gives
$$
 R_N(u)=\mathbb E_{s,X}\left[e^{B_0}\prod_{j=1}^k\sinh^2(\varepsilon D_j)
       \left(\mathbb E_\rho\sinh\left(
           \varepsilon(D_*+\sum_j\rho_j M_j)\right)\right)^{2m}\right].
                                                                    \tag{4}
$$
Here the inner expectation uses **one** mask row. The new coordinates
have full support. Setting each $M_j=0$ with $D_j,D_*$ nonzero gives
a strictly positive value continuing to a nonempty open set. This proves
strict positivity even when $u=0$. The final pair provides this last
property and an unmasked matching edge.


### Why row sums suffice for the spin formula

We spell out the physical input also for the modified parity experiments
in [complement.md](complement.md). Suppose the $h$ row spins are coupled
with signs $-1$, the $N$ column spins with $+1$, and the cross-table
has row sums $-1$. Use
$H/J=-\sum_{i<j}\sigma_{ij} Z_iZ_j-g\sum_i X_i^{\rm Pauli}$.
Here $h$ is even, $N>2h$, and $g\downarrow0$ at fixed finite size.

For fixed row spins and $l$ minority column spins, the penalty from
column edges is $2l(N-l)$, strictly greater than the possible cross
gain $2hl$ for $0<l\le N/2$. Thus every classical minimum has uniform
columns. With all columns $+$ the row energy up to constants is
$u^2/2+u$, $u=\sum s_i$. Its minimizing layers are $u=0,-2$.
With all columns $-$ they are $0,2$. Within either valley the first-order
negative perturbation is the adjacency operator between consecutive
levels in the Boolean lattice (with sign $-g$). This incidence graph
is connected: swaps between two subsets of the same size use their
common neighboring level. It is biregular, so its largest adjacency
eigenvector is simple, uniform on each level, and has squared mass
$1/2$ on each. The global spin flip identifies the two valleys.

For clarity, eliminate the excited classical states by the Schur
complement at a spectral parameter near the classical minimum. Their
block stays invertible there. The two diagonal valley blocks agree
after spin flip, while a term between valleys must flip all $N$ columns,
so starts at order $g^N$. At order $N$ there are no row flips and
every intermediate state is outside the minima. Only $u=0$ is shared.
The coefficient of the off-diagonal transition at fixed balanced $s$
is negative, of absolute value
$
   \sum_\pi\prod_{t=1}^{N-1}
     \frac{1}{2(t(N-t)+\sum_{j\le t}s\cdot T_{\pi(j)})}.
$
Evaluate the denominators at the classical energy. Their variation
along the eigenvalue branch is $O(g)$ in this coefficient. The two
lowest branches are simple in their respective spin-flip sectors
after subtracting the common energy and dividing by $g$. The remaining
within-valley eigenvalues are separated at order $g$. The diagonal
Schur correction has energy derivative $O(g^2)$. Thus taking the
difference of the two lowest roots doubles the displayed coupling
averaged against the limiting valley eigenvectors, with error
$O(g^{N+1})$ in the splitting. The factor two cancels the balanced
mass $1/2$. Finally $N!/\prod_{t=1}^{N-1}(2t(N-t))=
N/(2^{N-1}(N-1)!)=A_N$. This proves the normalized path formula
above for all these experiments. No equality of higher perturbation
coefficients is needed.

## 4. The depth argument and why auxiliary columns drop out

All factors in (4) together start at degree $h$ in the explicit
$\varepsilon$. The coefficient at that degree is the moment of
$$
              \prod_j D_j^2 \left(D_*+\sum_j u_j M_j\right)^{2m}.
                                                                    \tag{5}
$$
Higher Taylor degrees leave less than order $m$ available in the
internal-position expansion and give zero upon pairing. The same applies
to every nonconstant term of $e^{B_0}$. This is legitimate at fixed $m$
as only a bounded number of columns have nonzero charges, independently
of $N$. The single-label exponential bound and Hölder estimate in
[centered.md, §1](../momenttransfer/centered.md) give a uniform Taylor
remainder through $h+m$. Alternatively apply that estimate to each of
the finitely many tables from (3).

We recall explicitly the two support rules for evaluating (5).

1. **Exactly $k$ labels.** A monomial at order $m$ can have a new depth-$m$
   indecomposable only on a connected set of $m+1$ marked particles.
   Fewer labels leave fewer internal gaps. More labels require at least
   one additional positive-order dependence or a disconnected factor.
   In a product, every factor other than the depth-$m$ factor must have
   order zero, hence is a product of Taylor coefficients of
   $\pi z/\sin(\pi z)$. A nonconstant term is killed as a positive-weight
   product. A constant term supplies no additional label. This uses
   [the depth argument, §§2,6](../third/depth.md).
2. **No singleton.** On $k$ labels each surviving exponent is at least
   two by the square factors in [the endpoint formula](kernel.md).

The first $k$ squares in (5) already require one distinct label from each
disjoint primary pair. Thus precisely one of $P_j,Q_j$ can be used for
each $j$, and no other label can occur. For a fixed choice the surviving
term of $D_j^2$ is the square of the chosen variable with coefficient 1.
The term of $M_j$ on it also has coefficient 1, regardless of the choice.
All $2^k$ choices agree by exchangeability. In particular this step would
fail with a *difference* instead of a sum in $M_j$: odd powers could
cancel. We conclude
$$
   \boxed{\mathscr D_m R_N(u)=2^k \Lambda\left(
                          \prod_j X_j^2\,(u\cdot X)^{2m}\right).}   \tag{6}
$$
The same conclusion uses only rule 1, since the surviving terms already
satisfy rule 2. Finally average (6) against the $k$ beta densities and
use [kernel.md, (3)](kernel.md). The $2^k$ from densities and $2^k$
from choices give $4^k$. Since $k=m+1$, dividing by $4^{m-1}$ gives
16 in (2). This is an identity **after** the specified projection.

## 5. Variants

For different vectors $u^{(l)}$ for the extra pairs, use the indicated
mean independently in each of the two rows of pair $l$. The last power
in (4) becomes a product of squares and (6) holds with
$\prod_l(u^{(l)}\cdot X)^2$. This also holds in the
[other weights](weights.md), with $h=4m+2a$ and $m+a-1$ extra pairs.
If a vector is outside the cube, divide it by a positive scalar to fit
and restore the square of that scalar after extraction. The construction
therefore realizes the square measurements used in the rank theorem.
The equal-weight claim in (2) still concerns **one** bracket, and the
zero question for that response is exactly Shibahara's conjecture.

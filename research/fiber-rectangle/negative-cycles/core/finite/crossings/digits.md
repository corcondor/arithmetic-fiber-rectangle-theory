# Several moving digit windows on a single orbit of real periods

**Yuta Shibahara (corcondor) × AI.** Conditional application of the
integer subspace theorem in the [period note](periods.md).
The proof uses a fixed number of windows. Repeated use of the same
number gives exact Fourier resonances. The comparison measure retains
all those resonances.

## 1. Counting theorem

Assume **S** as stated in the [period note](periods.md). Let
$1,\alpha_1,\ldots,\alpha_d$ be linearly independent over $\mathbb Q$,
with each $\alpha_i$ a real element of $K$. Fix bases $b_i\ge2$ and
a fixed number $s_i\ge1$ of intervals per coordinate. Write
$D=\sum s_i$. Let $H\ge2$ be an integer. For every $i,j$ let
$M_{ij}=b_i^{k_{ij}}\le H^C$ with $k_{ij}\ge0$. Let $B$ be a product
of half-open arcs on $\mathbb T^D$. Define
$$
       \Phi(x)=(M_{ij}x_i\bmod1)_{ij},\qquad
       \nu=\Phi_*(dx_1\cdots dx_d)
$$
with probability Haar measure on $\mathbb T^d$.

**Theorem.** For any interval $I$ of $H$ consecutive integers,
uniformly in its starting point, in the displayed multipliers and in
the arcs, one has for every fixed $\epsilon>0$
$$
   \#\{n\in I:\Phi(n\alpha)\in B\}
       =H\nu(B)+O_{\alpha,b,s,C,\epsilon}(H^\epsilon).        \tag{1}
$$
The same assertion allows a fixed finite set of primes and any
divisibility chain of positive multipliers within each coordinate,
supported on those primes and bounded by $H^C$. One can translate the
arcs separately.

**Digits.** In base $b_i$, prescribing a word of length $t$ starting
at fractional position $k+1$ means exactly such an arc of length
$b_i^{-t}$ with multiplier $b_i^k$. Use terminating expansions at
endpoints. For disjoint words within each coordinate,
$\nu(B)=\prod b_i^{-t}$, with one factor for each word. For compatible
overlaps count only the union of prescribed positions. Incompatible
overlaps give zero identically. Thus every allowed pattern of total
information at most $(1-\eta)\log_2 H$ bits occurs with relative
error $O(H^{-\eta+\epsilon})$ for fixed $\eta>0$. This is a statement
about **multiples** in long intervals. It asserts neither normality of
a single number nor any distribution law for an unknown two-adic root.

Under H of the period note one can take, for example, $\zeta(3)$ and
$\zeta(5,3)$, with two windows on the former and one on the latter.
The Hoffman spanning theorem of [Brown](https://arxiv.org/abs/1102.1312)
and H suffice here since the nonzero periods have distinct weights
3 and 8 and the empty word has weight 0. With the earlier spin
argument one can instead take any fixed finite list of different $A_m$.
The case of $\pi$ alone uses only S and classical irrationality.
With a single coordinate and one scaling this is the familiar
Kronecker discrepancy argument. We include the reductions needed
for multiple scalings of the same coordinate.

## 2. A product bound even with repeated coefficients

Let $S_0$ be the finite allowed prime set. For integers use
$F(u)=|u|\prod_{p\in S_0}|u|_p$ for $u\ne0$ and $F(0)=1$. Fix a
real linear form $\Lambda=x_0+\sum_{i=1}^D\beta_i x_i$ with
$\beta_i\in K$. There is no independence requirement here. For
every $\delta>0$ and **every** integer vector with $\Lambda(x)\ne0$,
$$
     |\Lambda(x)|\prod_{i=1}^D F(x_i)
        \gg_{\Lambda,S_0,\delta}\|x\|_\infty^{-\delta}.       \tag{2}
$$

To see this, argue on each rational subspace $V$ of dimension $r$
by induction. If $\Lambda$ vanishes identically, there is nothing to
check. In dimension one use that each $F$ is at least one and the
restricted form on a lattice generator is nonzero. Otherwise choose
$r-1$ of the coordinates with indices $i>0$ which together with
$\Lambda$ form a basis on $V$. This is possible since the full list
spans. At each finite place use these same coordinates and complete
them with one coordinate from $0,\ldots,D$. Their independence is
over the rationals. Use a lattice basis for $V\cap\mathbb Z^{D+1}$.
The forms pulled back to this basis have coefficients of the required
types. The resulting product of local absolute values is bounded above
by the left side of (2). Indeed every added finite factor is at most
one, and omitted factors $F$ are at least one. If a selected coordinate
vanishes, the local product is zero. Apply S with $\delta/2$ and use
equivalence of the fixed norms. Outside finitely many proper rational
subspaces and finitely many small vectors the desired bound follows,
and on the finite list of smaller spaces induction applies. Absorb
finitely many remaining nonzero values in the constant.

In particular for any fixed list of real coefficients in $K$,
including repeated $\alpha_i$, and integers $y_j$ of polynomial size
in $H$,
$$
 \left\|\sum_j\beta_j y_j\right\|_{\mathbb R/\mathbb Z}
      \gg_\epsilon H^{-\epsilon}\Big/\prod_j F(y_j)           \tag{3}
$$
unless the left side is exactly zero. Use the nearest integer in
(2) and rescale $\delta$. Multiplication by allowed smooth integers
does not change $F$. The finitely many lists needed below permit a
common constant. The dependence on the fixed data in (1) is
ineffective in this argument.

## 3. Compress a box of frequencies before counting resonances

In a dyadic frequency box let $|h_{ij}|\le R_{ij}$ with $R_{ij}\ge1$,
using either a zero frequency or one dyadic magnitude range in each
slot. Use $R=1$ for zero. We will use cutoffs at most $2H^3$. Put
$P=\prod_{ij}R_{ij}$ and
$$
       u_i=\sum_j M_{ij}h_{ij}.
$$
The naive count of the multiplicity of a given $u$ can be large.
For each $i$ sort the pairs by $M$, and group the intervals
$[M,MR]$ into connected components. For each component $g$ let $A_g$
be its leftmost and $B_g$ its rightmost endpoint, $W_g=B_g/A_g$.
Write $W=\prod_g W_g$. Then:

1. $1\le W\le P$. This follows by taking lengths after logarithms.
   The contribution in $g$ is $A_g y_g$ with $y_g$ integral and
   $|y_g|\le D W_g$, because the scales form a divisibility chain.
2. A given vector $u$ is taken at most $O_D(P/W)$ times. First fix
   the total $v_g=A_g y_g$ of every component. In one component keep
   the first pair and then only those whose right endpoints are
   successive strict records. Choose the other frequencies freely.
   Among the retained pairs, in order, each nonlast $h_j$ has a
   prescribed residue modulo $M_{j+1}/M_j$ once the previous choices
   are fixed. Here $j+1$ means the next retained pair. Connectivity
   gives $R_j\ge M_{j+1}/M_j$, so there are at most
   $3R_j M_j/M_{j+1}$ choices. The last frequency is forced. Thus
   the multiplicity within $g$ is at most a constant times
   $(\prod_{j\in g}R_j)/W_g$. For a fixed $u_i$, the component totals
   themselves have only $O_D(1)$ possibilities. Starting at the
   smallest component, its total is determined modulo the next left
   endpoint, and has size at most $D B_g$ with $B_g<A_{\rm next}$.
   Subtract it and repeat. The final total is fixed. Multiplying gives
   the claim.
3. Distinct vectors $u$ give phases $\sum_i\alpha_i u_i$ separated
   on the circle by $\gg_\epsilon H^{-\epsilon}/W$. The same bound
   holds against zero for every nonzero vector. Independence of
   $1,\alpha_1,\ldots,\alpha_d$ rules out exact equality for distinct
   vectors. In (3) use one slot per component with input
   $A_g(y_g-y'_g)$, of $F$-size at most $2D W_g$ even for a zero
   difference. This is why the compression must precede separation.

The Fourier transform of $\nu$ at $h$ is precisely
$\mathbf1_{\{u=0\}}$. At those frequencies the empirical sum and
$H\nu$ agree. At all others the geometric series is bounded by
$1/(2\|\sum_i\alpha_i u_i\|_{\mathbb R/\mathbb Z})$ in absolute
value. Spacing and the harmonic sum over the $O_D(P)$ distinct
frequencies give a total at most $O_\epsilon(H^\epsilon W\log(2P))$
before multiplicities. Including them costs $O_D(P/W)$. A box
indicator has Fourier coefficients bounded by
$\prod\max(1,|h_{ij}|)^{-1}=O_D(P^{-1})$ on this dyadic range.
The two losses cancel, leaving $O_\epsilon(H^\epsilon\log(2P))$.
Summing $O_D((1+\log H)^D)$ ranges and taking a smaller initial
$\epsilon$ absorbs all logarithms.

## 4. Passage to sharp intervals

For clarity this last step needs no absolute continuity of $\nu$.
Use the product of one-dimensional Fejér kernels
$$
    \frac1T \left|\sum_{j=0}^{T-1}e^{2\pi\mathrm i j x}\right|^2,
       \qquad T=H^3.
$$
The kernel is nonnegative with integral one and coefficients bounded
by one. Outside distance $\delta=1/H$ in some coordinate its total
mass is $O_D(1/(T\delta))$, by integrating
$1/(4T\|x\|_{\mathbb R/\mathbb Z}^2)$ and a union bound. Expand or shrink
each arc by $\delta$ at both ends, saturating at the full or empty
circle. The convolution with the expanded box plus this tail majorizes
the original indicator. The shrunk version minus the tail minorizes it.
Under $\nu$ the integrals of these bounds differ from $\nu(B)$ by
$O_D(\delta+1/(T\delta))$, since each marginal is uniform and only
coordinate boundary strips of width $2\delta$ and the tail can matter.
Thus the additional error on the counting scale is $O_D(1)$.
The frequency estimate in §3 proves (1).

## 5. What is actually computed

[windows.py](windows.py) tests the counting and multiplicity steps,
including coinciding endpoints, gaps, nested ranges and exact
resonances. It also counts joint windows using certified enclosures
of two MZVs from [loops.py](loops.py). The finite experiment has
no dependence on H or S and supplies no effective threshold in (1).

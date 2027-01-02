# The missing weight of a closed path on any curve

**Yuta Shibahara (corcondor) × AI**, 2 January 2027. Unrefereed.
This geometric lemma addresses the ordinary endpoint condition in
[the comparison with the OpenAI manuscripts](theorem.md).
It does not require the numerical period orbit bound. It describes
precisely the systems to which that bound will be applied.

**Lemma.** On any smooth affine connected algebraic curve over
$\overline{\mathbb Q}$, all ordinary path entries of length $j\ge1$
are periods, or polynomials in periods, of compatible systems with
geometric Frobenius weights in $[0,2j]$. If the path is a loop, the
systems can be taken of weights in $[1,2j]$ and $[0,2j-2]$, separately.
All statements about weights are at common good finite places after
a finite extension. The semisimplicity of Frobenius is unnecessary.

## 1. A relative simplex for two distinct points

Take distinct ordinary endpoints $a,b$ and a path from $a$ to $b$
on the curve $C$. We work over a number field large enough for all
algebraic data. On $X=C^j$ consider the $j+1$ divisors $D_i$ given by
successive equalities in
$$
                a,\quad t_1,\ldots,t_j,\quad b.
$$
Any proper subset of these equalities cuts out a copy of
$C^{j-|S|}$, connected and smooth. In coordinates along each string
of equal points the differences give independent differentials:
a component of a proper chain has at most one fixed end. The full
intersection is empty. Thus $D=\bigcup D_i$ is a simple normal
crossings divisor. Up to naming the letters in the reverse order,
the product form $\bigwedge_i \operatorname{pr}_i^*\omega_i$ and the
simplex of ordered times define a relative de Rham class and a relative
Betti cycle for $H^j(X,D)$. The form is closed, and its restriction to
each face is zero. The period is the iterated integral. We need only
this period realization, not an identification of the full path torsor.

## 2. The weight-zero line is independent of the path

Use the augmented alternating complex with $X$ in column zero,
and in column $s\ge1$ the disjoint sum of all $s$-fold intersections
of $D_i$. The spectral sequence for $H^*(X,D)$ has first page
$$
 E_1^{s,t}=\bigoplus_{|S|=s}H^t(C^{j-s}), \qquad 0\le s\le j .
$$
The row $t=0$ is the augmented cochain complex of the boundary of
the $j$-simplex with the augmentation in column zero. Its only
cohomology is a line at $(j,0)$. All other rows have positive
weights. Indeed the residue sequence of a smooth compactification
of the affine curve gives weights 1 and 2 for $H^1(C)$, and
$H^{\ge2}(C)=0$. Take products by Künneth. In $E_1^{s,t}$ all
weights thus lie in $[t,2t]$. For the arithmetic assertion one
can take a place of smooth proper reduction of the compactification
with distinct boundary points, use [purity for proper smooth curves](https://www.numdam.org/item/PMIHES_1974__43__273_0/)
and the Tate boundary term. Choose a common such place away from 2.
Only finitely many systems and algebraic points are needed at a time.

No higher differential into the line is possible by Frobenius
weights, and none goes out. The final column gives a subobject
$E_0=\mathbb Q(0)\subset H^j(X,D)$, leaving only weights in $[1,2j]$
on the quotient. This construction is compatible: the inclusion
comes from constants on the last intersections, modulo the alternating
incidences. It is defined by the same face complex for Betti, de Rham
and dyadic realizations, and is a morphism of mixed Hodge structures.
See [Deligne, Hodge III](https://www.numdam.org/item/PMIHES_1974__44__5_0/)
for the simplicial formalism. One can evaluate a last-column constant
on the simplex by taking its faces, then their faces, with the
alternating incidence convention. For the intersection missing
equality $i$, the resulting vertex consists of the prescribed string
of $a$'s followed by $b$'s. Its incidence number is fixed. In
particular it does not involve the path in between. Equivalently
push the relative simplex to the nerve, where this is the oriented
relative fundamental class of a simplex with its boundary.

It follows that the **difference** of the functionals of two paths
with the same endpoints kills $E_0$. Their difference of length-$j$
entries is a period of $H^j(X,D)/E_0$. For a loop $\delta$ at $a$,
choose $b\ne a$ and any ordinary path $\gamma:a\to b$. Compare
$\gamma\delta$ (first $\delta$) with $\gamma$. Chen multiplication
expresses their difference at length $j$ as the desired loop entry
plus a sum of products of shorter path entries. Induct on $j$,
starting with just the difference when $j=1$. This proves both
claims about the widths. In particular there is no need to use a
non-normal-crossing pair with $a=b$.

## 3. Why arbitrary affine curves give compatible systems

We include this step because a relative group with *crossing*
divisors is not one of the initial smooth pairs in O. The
[simultaneous suspension in the odd-zeta manuscript](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Algebraic-independence-of-odd-zeta-values-December-11-2026/build/main.tex#L784-L866)
uses principal divisors on a product of punctured lines.
Here the diagonals may be nonprincipal. Retain **one trivial
coordinate per divisor** when passing to line bundles.

Write $s_i$ for the canonical section of $\mathcal O_X(D_i)$. In the
total space of the sum of the trivial lines and these bundles impose
$$
    u_i v_i=s_i(x),\qquad u_i\in\mathbb A^1,\quad
        v_i\in\mathcal O_X(D_i)_x \qquad(0\le i\le j).
$$
Call the result $Y$, put $d=j+1$, $Y_D=Y\times_X D$, and use the
open $Y^\circ$ where all $u_i\ne0$. The base is affine, hence $Y$
is affine. The Jacobian has full rank in local trivializations:
among the equations only simultaneous zeros of $u_i,v_i$ need
base derivatives, and those are independent by normal crossings.
The commuting retractions $e_i:(u_i,v_i)\mapsto(1,s_i(x))$ are
global algebraic maps. Write $\epsilon=\prod_i(1-e_i^*)$.
Then
$$
 \epsilon H^{j+d}(Y)
   \ \simeq\ \epsilon H^{j+d}(Y,Y_D)
   \ \simeq\ \epsilon H^{j+d}(Y^\circ,Y^\circ\cap Y_D)
   \ \simeq\ H^j(X,D)(-d).
$$

For the first arrow the preimage of each nonempty intersection
$D_S$ has a zero product in some pair, where the corresponding
retraction is homotopic to the identity. Scale both factors to zero,
then move the trivial coordinate to one. The closed-cover complex
of $Y_D$ is therefore killed on its first cohomology page by the
projector. For the second arrow compare relative direct images on
$X$. They agree off $D$. On a sufficiently small polydisk about
a point of $D$, trivialize the line bundles and use the vanishing
sections as the first coordinates. Contract those base coordinates
by a factor $t^2$ with $t$ decreasing from 1 to 0, scaling the two
corresponding fiber coordinates by $t$ on $Y$. In the other pairs
keep $u_i$ fixed and solve for $v_i$. On $Y^\circ$ keep **every**
$u_i$ fixed and solve for every $v_i$. Each contraction preserves
its own relative pair and ends over $D$. The two relative stalks
are zero. Finally $Y^\circ=X\times\mathbb G_m^d$ via the trivial
coordinates. The projector retains exactly the product of the $d$
degree-one classes of the torus. This proves the last arrow.

The comparison maps in the display are induced by algebraic maps
of pairs, their inverses on the indicated images, and Künneth.
The local contractions are only used to prove that the maps on
Betti groups are isomorphisms. The mixed Hodge, de Rham and dyadic
realizations and comparison then give the required compatible
presentation using ordinary smooth cohomology, a Tate twist and a
projector. The quotient in §2 is a compatible subquotient.
The Tate twist shifts both ends of the weight interval by the same
amount and is undone in using the stated weights.

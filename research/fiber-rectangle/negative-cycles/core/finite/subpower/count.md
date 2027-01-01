# Integral points on a moving hyperbolic curve

**Yuta Shibahara (corcondor) × AI.** Working proof, 1 January 2027.
The original project and the nonvanishing question are due to Shibahara.
The argument in this note uses an external field-counting input. We state
the implication separately so that it can be checked independently of the
5-adic bracket calculation.

## 1. Inputs and statement

Write $U\ll_{B} M^{o(1)}$ for the assertion that for **each** $\delta>0$
we have $U\le C(B,\delta) M^\delta$ for $M\ge2$. All bounds on degrees in
this note are fixed before $\delta$ is chosen. In particular a fixed power,
or a product of a bounded number, of such bounds is still subpolynomial.

**Input NF.** In a fixed algebraic closure of $\mathbb Q$, the number of
fields of degree at most $b$ unramified at every finite prime outside
the divisors of $M$ is $\ll_b M^{o(1)}$.

This is precisely the quantifier order in
[Theorems.card_numberFields_unramified_outside](https://github.com/lsernau/abc-lean/blob/6b1a33c1a329/src/Theorems/NumberFields.lean)
in the rewrite by Luke Sernau with Claude of the work of Alpöge et al.
with Claude. See also the
[statement](https://github.com/lsernau/abc-lean/blob/6b1a33c1a329/Statements.lean#L777-L784),
[definition of the fields being counted](https://github.com/lsernau/abc-lean/blob/6b1a33c1a329/src/Definitions/NumberField/Subfield.lean),
[export](https://github.com/lsernau/abc-lean/blob/6b1a33c1a329/Check.lean#L388-L392)
and [Sutherland's verification report](https://math.mit.edu/~drew/abc-lean/).
The discriminant condition there is exactly the finite-prime ramification
condition, by Dedekind's discriminant criterion. A bound for every finite
subset is enough. This is a recent external input, not recompiled or
independently proved here. We give a theorem **assuming NF**. No claim of
formal verification of the argument below is intended.

**Input DGH.** For a smooth geometrically connected projective curve $Y/K$
of genus $g\ge2$ over a number field of degree $d$,
$$
   \#Y(K)\le c(g,d)^{1+\operatorname{rank} J_Y(K)} .
$$
This is [Dimitrov, Gao and Habegger, Theorem 1.1](https://arxiv.org/pdf/2001.10276#page=2),
[Annals of Mathematics 194 (2021)](https://annals.math.princeton.edu/2021/194-1/p04).
We only use this rank-dependent version.

**Proposition.** Assume NF. Fix $D$. Let $F\in\mathbb Z[u,v]$ be primitive,
geometrically irreducible of degree between 1 and $D$. Set
$H=\max(2,\|F\|_\infty)$. Let $C$ be the smooth projective normalization,
$g$ its genus, and $s$ the number of **geometric points** over the line at
infinity. If $2g-2+s>0$, then
$$
 \#\{(u,v)\in\mathbb Z^2:F(u,v)=0\}\ll_{D} H^{o(1)} .
$$
The same conclusion holds with $(H R)^{o(1)}$ for points with coordinates
in $\mathbb Z[1/R]$, $R\ge1$. The constant is uniform over the equation.
No bound on the heights of the points is needed.

## 2. From ramification to Mordell–Weil rank

Let $K\subset\overline{\mathbb Q}$ have degree at most $b$ and let $J/K$
be an abelian variety of dimension at most $G$. Suppose $K$ is unramified
and $J$ has good reduction outside the rational primes dividing an even
integer $M$. Then
$$
    2^{\operatorname{rank}J(K)}
         \le |J(K)/2J(K)|\ll_{b,G} M^{o(1)} .
$$
Indeed the first inequality is Mordell–Weil. By the Kummer exact sequence
the quotient injects into $H^1(K,J[2])$. For $P\in J(K)$ choose $Q$ with
$2Q=P$. Its class is represented by $\sigma\mapsto\sigma Q-Q$.
It factors through
$$
   \operatorname{Gal}(L/K),\qquad L=K(J[2], [2]^{-1}P).
$$
The action on the fiber is affine on a torsor under a vector space of
dimension at most $2G$ over $\mathbb F_2$. In particular $L/K$ is Galois of
degree bounded in terms of $G$. At each finite place over a prime away from
$M$, $P$ extends to the abelian scheme by properness. Multiplication by 2
is finite étale there, so its fiber, its kernel and their splitting fields
are unramified at that place. See e.g.
[Milne, Abelian Varieties, §§7 and 17](https://www.jmilne.org/math/CourseNotes/AV.pdf)
for isogenies and good reduction.

It follows by the tower law that $L/\mathbb Q$ has this same restriction.
NF bounds the number of possible $L$ by $O_{b,G}(M^{o(1)})$. For a fixed
$L$ there are boundedly many functions from its bounded Galois group over
$K$ to $J[2]$. This proves the displayed rank bound under the hypotheses above.
Consequently DGH gives
$$
       \# Y(K)\ll_{b,G} M^{o(1)}
$$
whenever $2\le g(Y)\le G$ and the Jacobian has the stated good reduction.
In using DGH take the maximum of $c(g,d)$ over the finite ranges, then
raise the bound on $2^{\operatorname{rank}}$ to a **fixed** power.

## 3. An étale cover away from infinity

Write $S$ for the reduced boundary of $C$, and $U=C\setminus S$.
Over a finite extension there is a finite map $Y\to C$ with $Y$ smooth,
projective and geometrically connected, of genus at least 2, étale above
$U$. We give the construction over an arbitrary characteristic-zero field
since we will use it at generic points of parameter spaces.

* If $g\ge2$, take the identity.
* If $g=0$, choose three boundary points and use them as $0,1,\infty$ on
  the parameter line. The Fermat quartic $a^4+b^4=c^4$ maps to that line
  by $(a/c)^4$. It has genus 3 and degree of map 16. Outside the three
  marked values the two fourth roots vary étale locally.
* If $g=1$, use a boundary point $O$ as origin. In a short Weierstrass
  model choose a nonzero point $T$ of order 3. The function $x-x(T)$ has
  divisor $(T)+(-T)-2(O)$. Adjoining its square root gives a geometrically
  connected double cover, branched exactly at $T,-T$ and of genus 2 by
  Riemann–Hurwitz. Compose with $[3]$ on $C$. The map of degree 18 branches
  only over $O$. Taking the square root with a single simple branch point
  would have been impossible.

Both degrees and genera are bounded in terms of $D$, using the plane
arithmetic genus bound. The finite extensions in the construction can also
be chosen with bounded degrees. The boundary has at most $D$ points, and
the nonzero 3-torsion points form a set of size eight.

## 4. Uniform control of the primes to invert

Here is the spreading argument in detail. We use only finite presentation,
openness after shrinking a base, and Noetherian induction. It is important
that the exceptional primes depend on the equation, **independently of the
integral point**.

For each exact degree $d\le D$, work on the geometrically integral locus of
degree-$d$ plane forms in affine coefficient space over $\mathbb Q$, with
the chosen line at infinity and a nonzero top coefficient. Use finitely
many charts. On an irreducible reduced piece with function field $K_0$,
normalize the generic projective curve. Over $K_0$ there is a finite
birational map from a smooth projective geometrically connected curve.
The pullback of the line at infinity has finite reduced support, étale over
the field. Spread these data over a nonempty open of the piece:

1. The curve is smooth proper with geometrically connected fibers and the
   normalization map finite. It stays birational on the fibers, by spreading
   an isomorphism on nonempty dense opens, and shrinking so these opens
   meet every fiber. Thus in characteristic zero we have the desired
   normalization on each fiber. The boundary is finite étale as a reduced
   marking with constant degree. The pulled-back divisor has exactly that
   support, allowing multiplicities. One can spread the equality of
   divisors after splitting the marking, then descend the equality of
   supports. Genus is constant after shrinking.
2. If the generic fiber is hyperbolic, choose the construction of §3 over
   a finite separable extension of $K_0$. A primitive element, with its
   discriminant and denominators inverted, gives a finite étale, surjective
   base change on a smaller open. Spread $Y$, its finite map and its
   Jacobian there. Require $Y$ smooth proper with geometrically connected
   fibers, the map finite étale away from the boundary, and the Jacobian
   an abelian scheme. For the last condition one may use the relative
   degree-zero Picard scheme of the smooth proper curve. Shrinking upstairs
   is allowed: the unwanted closed sets have proper closed images under
   the finite base change, after choosing its integral generic extension.

These spreading assertions can be obtained by taking projective equations,
maps, and affine charts over the function field, clearing denominators,
and removing the closures of constructible bad loci missing the generic
point. Finiteness can be imposed using properness and quasi-finiteness.
For étaleness over an open the bad locus has constructible image, which
also suffices. See [Stacks, limits of schemes](https://stacks.math.columbia.edu/tag/01YT)
and [Chevalley's theorem](https://stacks.math.columbia.edu/tag/054K).
On a nonhyperbolic piece the first step alone identifies its points, which
are irrelevant to the proposition.

Repeat on the closed complements. This gives finitely many locally closed
pieces and principal charts depending only on $D$. For each chart perform
the same spreading over $\mathbb Z$, inverting finitely many constant
primes as well as the defining nonvanishing polynomials. Equivalently take
the closure of the reduced piece over $\mathbb Z$, spread on a dense
principal open there, and continue on the complement of its rational
fiber. The latter procedure ensures that every additional localization
is accounted for in the stratification.

An integral coefficient vector in one of these charts gives a section over
$\mathbb Z[1/M_0]$, with $M_0$ a fixed nonzero integer times the absolute
product of the finitely many nonzero integral polynomial evaluations for
that chart. The defining equalities hold over the localization since they
hold in $\mathbb Q$. Include 2 and 3 among the inverted primes. Finiteness
of the list gives
$$
                       2\le M_0\le C_D H^{C_D}.
$$
In particular this is a height bound on the primes to invert, with no
control required on the coordinates of a chosen point or the size of a
rational parametrization.

## 5. Counting all lifts

Put $M=M_0R$. The singular affine points contribute $O_D(1)$ by Bézout
with a nonzero partial derivative. Each nonsingular affine
$\mathbb Z[1/R]$-point lifts uniquely to a rational point of the generic
normalization. It extends across every remaining prime by properness
over the Dedekind base. Its image agrees with the given section of the
plane curve by separatedness, including where the reduction is singular.
It therefore avoids the boundary at every such prime.

Choose one component of the finite étale base change in §4 after
specialization, with fraction field $K_1$. It is fixed for this equation.
The preimage of each section under the cover over $K_1$ is finite étale
and surjective over $\mathcal O_{K_1}[1/M]$. A component supplies a point
of $Y(K)$ for some $K\supset K_1$ of bounded absolute degree unramified
outside $M$. Embed the fields in a fixed closure. NF gives
$O_D(M^{o(1)})$ possibilities for $K$. The same $Y/K_1$ is used for
every section. For each $K$ the Jacobian has good reduction outside $M$,
so §2 bounds $\#Y(K)$ by $O_D(M^{o(1)})$. Distinct original points cannot
have the same lift. Summing and using the bound on $M_0$ proves the
proposition. $\square$

Only the two field counts use NF. For genus at least 2 the first count
of fields of lifts can be omitted, since the cover is the identity.

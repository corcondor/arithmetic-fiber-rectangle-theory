# Two distinct poles of the scaled binary graph

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Unrefereed.
This adds a conditional extension to the [exception count](near.md).
We use the [field-counting input NF](../subpower/count.md) only for
curves of positive genus. We state explicitly the part that needs it.

## 1. The assertion

Let $R,\Lambda=2X^2(X+1)R$ be as in [the annulus calculation](radius.md).
For any $H=H(Y)$ with $H/\log Y\longrightarrow\infty$ consider
$$
 1\le m\le Y,\quad |y|\le Y,\quad m,y\in\mathbb Z,\qquad
             \nu_2(y-\Lambda(m))\ge H.                      \tag{1}
$$
**Assuming NF**, for every $\epsilon>0$ there are
$O_\epsilon(Y^\epsilon)$ such pairs as $Y\to\infty$. Here the starting
scale can depend on the function $H$. In particular, in the notation
of [the determinant proof](near.md) this gives
$$
 \boxed{ A(L,2B_L+L+1+400(L+2))=O_\epsilon(2^{\epsilon L}).}   \tag{2}
$$
Take $Y=2^{L+2}$ and $H=B_L+400(L+2)$ and repeat §5 there with
cutoff $4(B_L+H)$. The assumption on $H$ holds because $J(L)$
tends to infinity, however slowly. In fact $400(L+2)$ can be omitted
in (2) for large $L$, by using $H=B_L$ instead. This concerns long
cancellations even in **nonzero** sums. For exact zeros alone see
[the stronger, earlier interval bound](../cusp/README.md).

## 2. Two poles in characteristic two

Fix $\pi^8=2$, put $r_0=R(0)$ and make a triangular polynomial
change of coordinates over $\overline{\mathbb Q}_2$,
$$
       M=\pi^7 X,\qquad
       Z=\pi^{-5}\big(Y'-2X^2(X+1)r_0\big).
$$
On the formal graph $Y'=\Lambda(X)$ the series in $M$ is integral.
Indeed the term from $r_j X^j$ for $j>0$ in the coefficient of
$M^{j+3}$ has $\pi$-order $8\nu_2(r_j)-7j-18$, and the contribution
in degree $j+2$ has order larger by seven. By [equation (9)](radius.md),
over $k=\overline{\mathbb F}_2$ the reduction is
$$
 Z_0=M^5(v^{16}+1),\qquad
 v=\sum_{n\ge0,\ n\,\&\,2n=0}M^n,\qquad M v^3+v+1=0.
$$
Here $M$ is still an indeterminate. Reducing at evaluated integral
points would discard the graph. The extension $k(v)/k(M)$ is
separable of degree three. Because $v^{16}\in k(M,Z_0)$ it follows
that $k(M,Z_0)=k(v)$. Equivalently
$$
 M=\frac{v+1}{v^3},\qquad
 Z_0=\frac{(v+1)^{21}}{v^{15}},\qquad
                    M^6(M^5+Z_0)^3+Z_0=0.                   \tag{3}
$$
In particular the *second* coordinate has poles of orders **15**
and **6** at $v=0,\infty$. The first coordinate has just one pole.
The cubic is a reduction only. It supplies no characteristic-zero
equation for $\Lambda$.

## 3. Which curves have to be counted?

If $\Lambda$ is transcendental over $\mathbb Q_2(X)$, take all
monomials up to large fixed degree $D$ in [the determinant lemma](near.md).
The exponent is $8/(3(D+3))$. This proves the assertion without NF.
For large $Y$ there is at most one $y$ per $m$ since $2^H>2Y$.

Otherwise take a primitive generator $P\in\mathbb Z_2[X,Y']$
of the ideal of relations, total degree $D$, normalizing one unit
coefficient to 1. This polynomial is absolutely irreducible. If a
factor over a finite Galois extension vanishes on the series then
all its conjugates vanish. Two distinct such factors would have a
common branch with transcendental first coordinate, contradicting
coprimality. In characteristic zero there are no repeated factors.

All monomials of degree at most $D$ except the normalized one are
independent on the graph. With more than a fixed number of pairs,
the corresponding evaluation columns on the pairs have full rank
by the small-value argument of [§3 there](near.md). In that argument
the inclusion of the constant monomial is unnecessary for the
divided-difference bound. Every maximal square minor after restoring
the normalized column vanishes. Replacing that column with $P$-values
gives valuation at least $H$, and the ordinary absolute value of
the initial integral minor is $Y^{O_D(1)}$. Thus a primitive integral
form $Q_Y$ of degree at most $D$ vanishes on all pairs. Its height
is $Y^{O_D(1)}$ by signed minors. Normalizing at the same coefficient
as $P$, Cramer's rule using any invertible nonpivot minor gives
$$
     \nu_2(Q_Y/Q_{Y,\mathrm{piv}}-P)\ge H-O_D(\log Y).
$$
The valuation of a polynomial denotes the minimum coefficient
valuation. Degree $D$ and geometric irreducibility persist for all
large scales. Homogenize to degree $D$ and use closedness of the
reducible locus, a finite union of images of projective multiplication
maps. This is the [moving-curve argument](../subpower/graph.md)
in binary coordinates.

Now apply the **same fixed** triangular change of §2 to both equations
and divide by a fixed constant making the transformed $P$ primitive
over the valuation ring. The normalized transformed $Q_Y$ then has
exactly the same nonzero reduction for large $Y$. Substitution of
the integral formal graph in the transformed $P$ shows that this
common reduction vanishes at $(M,Z_0)$. Neither an equality
$Q_Y(X,\Lambda(X))=0$ nor rationality of $r_0$ has been assumed.
Heights and integer points are always taken in the original coordinates.

## 4. A polynomial parametrization is impossible

Let $K=\overline{\mathbb Q}_2$, with valuation ring $\mathcal O$.
For a moving equation as above, use the primitive transformed equation
$Q^*$ in $M,Z$. The ring $\mathcal O[M,Z]/(Q^*)$ is a domain since
it injects into its generic fiber by multiplicativity of the Gauss
norm and primitivity. The map to $k((M))$ sending the coordinates
to $M,Z_0$ has prime kernel. Localize at that kernel and choose a
dominating valuation ring of the function field
([Stacks, Lemma 10.50.2](https://stacks.math.columbia.edu/tag/00IA)).
It restricts to $\mathcal O$ on $K$. The residues of the two
coordinates generate the subfield in (3), even if other components
or multiplicities occur in the special fiber.

Suppose the smooth projective normalization has genus zero and
only one geometric point above the original line at infinity.
Over $K$ it is a projective line. Send that point to infinity.
Both original coordinates and thus both $M,Z$ are polynomials in
the coordinate $t$. We explain why their residues can also be
parametrized by polynomials. Factor
$M(t)=c\prod_i(t-a_i)$ with repetitions. Choose a root $a$ maximizing
$\lambda=\nu(t-a)$. Each $\nu(t-a_i)$ equals
$\min(\lambda,\nu(a-a_i))$, including ties by maximality.
As $\nu(M)=0$, a **positive** multiple of $\lambda$ is in the
constant value group. That group is divisible and the ambient
ordered group is torsion free. Hence some $b\in K^\times$ has
valuation $\lambda$.

Write $u=(t-a)/b$. After division by constants of their values
the linear factors reduce to nonzero constants or linear forms
in $\bar u$. Their product times a unit has transcendental
residue $M$. Consequently $\bar u$ is transcendental. Evaluation
in $u$ therefore gives the Gauss valuation on polynomials.
Since $Z$ also has valuation zero, $Z_0$ is polynomial in $\bar u$.
But (3) now gives a nonconstant rational map
$\mathbb P^1_{\bar u}\to\mathbb P^1_v$. It is surjective, including
in the inseparable case. The two disjoint nonempty fibers above
$0,\infty$ are poles of $Z_0$, impossible for a polynomial.
This proves that a moving genus-zero curve has at least **two**
distinct geometric points above infinity.

## 5. Counting the genus-zero case without NF

We give details because two points at infinity alone do not ensure
finiteness of all integral points. The box in (1) matters.

For a geometrically integral rational plane curve of degree at
most $D$ and integral equation of height at most $Y^C$, with at
least two boundary points on the normalization, there are
$O_{D,C,\epsilon}(Y^\epsilon)$ integral points in the box of side
$2Y$. Singular points cost $O_D(1)$ by Bézout. On the normalization
send two distinct boundary points to $0,\infty$ by a coordinate $t$,
over a number field $K'$ of bounded degree. The coordinate separates
the remaining points. Both $t$ and $1/t$ are regular over the
affine chart and are integral over the affine coordinate ring by
finiteness of normalization.

Here is why the heights of the integrality equations can be controlled
**uniformly**. Use the finite stratification of the coefficient
space by the spreading construction in
[the counting proposition, §4](../subpower/count.md). On a genus-zero
stratum with two chosen boundary points after a finite field
extension at its generic point, take an isomorphism to the line
sending them to $0,\infty$. Choose monic integrality equations
for $t$ and $1/t$ with coefficients polynomial in the two original
coordinates. All these data are of finite presentation. After
shrinking the stratum they specialize, along with the inverse
isomorphism and the two sections. A primitive element of the
extension satisfies a fixed monic equation over the localized
base. The coefficients of the two integrality equations are
polynomials in that element with coefficients in this same
localized ring, shrinking once more if necessary. Apply Noetherian
induction to the excluded closed subset. This produces finitely
many lists of rational functions of the equation's coefficients,
independent of the integral point. For the limit argument see
[Stacks, Chapter 32](https://stacks.math.columbia.edu/tag/01YT).

At a specialization, a single nonzero integer $D_0\le Y^{O_{D,C}(1)}$
clears all base denominators by multiplying the finitely many
nonzero polynomial denominators by fixed constants. The specialized
primitive element has bounded degree and all conjugates at most
$Y^{O_{D,C}(1)}$ by the monic root bound. Multiplying it by $D_0$
makes it integral. Increasing $D_0$ to a bounded power clears all
remaining coefficient denominators, uniformly for integral inputs.
Apply the monic root bound again at those inputs. For some single
positive $D_1\le Y^{O_{D,C}(1)}$ this gives
$$
 D_1t,\ D_1/t\in\mathcal O_{K'},\qquad
 |\log|\sigma(t)||\ll_{D,C}\log Y\quad(\sigma:K'\to\mathbb C).
$$
The ideal $(D_1t)$ divides $(D_1^2)$, giving at most
$\tau(D_1^2)^{[K':\mathbb Q]}=Y^{o(1)}$ ideals by the elementary
divisor bound. Indeed for a rational prime of exponent $e$ and
ramification indices $e_i$ one has
$\prod_i(e_i e+1)\le(e+1)^{\sum e_i}$. For each ideal the quotients
are units. Their logarithmic vectors are uniformly separated modulo
roots of unity in bounded degree. To see this, the units with every
conjugate of modulus at most two have bounded integral minimal
polynomial coefficients, hence form a finite set over all such
fields. If every modulus is one, the same finiteness applies to all
powers, forcing a root of unity. Packing a box of side $O_{D,C}(\log Y)$
now gives only a power of $\log Y$ possibilities. This proves
the genus-zero claim.

## 6. What remains conditional

Positive genus always has at least one boundary point, so
$2g-2+s_\infty>0$. Apply [the counting proposition](../subpower/count.md)
to the original $Q_Y$ of polynomial height. Its proof uses the
[unramified field bound NF](https://github.com/lsernau/abc-lean/blob/6b1a33c1a329/src/Theorems/NumberFields.lean)
and [Dimitrov–Gao–Habegger (2021), Theorem 1.1](https://annals.math.princeton.edu/2021/194-1/p04).
See also [Sutherland's check of the external Lean statements](https://math.mit.edu/~drew/abc-lean/).
The translation from those statements to this appendix has no formal
verification. Together with §§3–5 this proves (1)'s count and (2)
under the indicated input. The proof does not require an irrationality
measure for the individual roots. It does not rule out one such root
being a positive integer.

[Exact finite checks](two.py) and [output](two.txt) test the scaled jet,
the two cubic identities and the pole orders. The infinite assertions
use the arguments above.

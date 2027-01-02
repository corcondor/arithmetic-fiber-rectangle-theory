# A longest word as a linear measurement

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
This note concerns the number of *scalar linear combinations* at
the last level. It counts neither arithmetic operations nor separate
coefficients making up one combination.

## 1. Reading off the last layer of the square

Keep the convention of [the one-loop construction](../weightflow/onepath.md).
Use $e_0=dz/z$, $e_1=dz/(z-1)$ as labels, with the later integration
on the left. Take the boundary of the square with vertices
$(\pm1\pm i)/2$, starting and ending at $1/2$, going upward at the start.
Let $M_v$ be its iterated integral of word $v$. Thus $M_0=\tau=2\pi i$.
Let $Q_w$ be the field over $\overline{\mathbb Q}$ of these particular
square entries of lengths $\le w$. The symbol $\equiv$ below means
equality modulo its **additive** subspace. We never form a quotient ring
of fields. Let $\iota$ interchange 0 and 1, preserving order.

For an admissible word $v=0^r s$ of length $w$ ($r\ge1$, $s$ begins and
ends with 1) with index sequence $\mathbf n$ and depth $d$, one has
$$
 \boxed{\quad
 (-1)^d\tau\,\zeta(\mathbf n)
  \equiv\sum_{j=0}^{r}M_{0^{r-j}s0^{j+1}}-M_{\iota(v)0}
  \pmod{Q_w}.\quad}
$$
Consequently a single sum of $r+2$ signed coordinates of length $w+1$
is enough in addition to the shorter entries. Its other terms can be
computed explicitly. No period conjecture is needed.

**Proof.** Write $D=(\log M)/\tau$ and solve $Dg=g e_0$ with $g$ of
constant term 1, all pure nonconstant zero-letter coefficients zero.
At a word $u$ containing a 1 the recursion is
$$
 g_u={\bf1}_{u=0p}g_{p0}+\sum_{ab=u0,\ |a|\ge2}D_a g_b .
$$
At $|u|=w$ all the terms with $b$ nonempty belong to $Q_w$ since $g_b$
uses only lengths through $|b|+1$. Further, $\tau D_{u0}\equiv M_{u0}$
by the logarithm expansion. Move the initial zeros of $v$ successively
to the end. At $\iota(v)$ none need to be moved. The degree-$w$
coefficient of $\iota(g)^{-1}g$ is $g_v-g_{\iota(v)}$ plus known products.
For admissible words it gives the stated MZV, with the sign coming from
$dz/(z-1)$. The outer exponential factors in the gauge normalization
have exactly zero contribution at such a word. This proves the formula.

For example put $v=00001001$ for $(5,3)$. The new measurement is
$$
 M_{000010010}+M_{000100100}+M_{001001000}
 +M_{010010000}+M_{100100000}-M_{111101100}.
$$
Its value divided by $\tau$ still needs the explicitly computable
lower-level correction. It is not the value of $\zeta(5,3)$ by itself.

## 2. A sharp count, with the lower bound separated

Let $d_w$ denote the number of weight-$w$ indecomposable motivic
generators after removing the weight-two Tate generator. A convenient
recursion for the integers follows by taking logarithms of
$$
 \prod_{w\ge3}(1-t^w)^{d_w}=1-t^3/(1-t^2).
$$
For $w\ge3$ one can read **all** ordinary MZVs through weight $w$
using the shorter square entries and $d_w$ scalar linear combinations
at length $w+1$. Choose a basis of convergent motivic words modulo
products. Products of smaller positive weights are already known by
the square recursion. The formula above supplies one top combination
for each basis element. The upper bound uses the motivic spanning
result and the period homomorphism, not its conjectural injectivity.

Under O and D of [the field theorem](theorem.md), even starting with
**every** shorter loop on all the allowed curves, at least $d_w$ new
scalar numbers are necessary if only field operations and algebraic
extensions are permitted. Indeed the desired field has transcendence
degree $d_w$ over that starting field after taking the compositum.
The two bounds agree. The lower statement is about algebraic recovery.
It does not constrain evaluation by arbitrary analytic operations or
by an infinite limiting procedure.

More selectively, any chosen ordinary MZV with nonzero motivic class
modulo products at weight $w$ costs precisely one new scalar at that
level under O and D. For joint recovery replace one by the rank of
their motivic classes at that weight. This includes the independent
[ordered-product columns](../weightflow/dual.md) and their chosen
placements. It need not include the equal spin evaluation, whose
projection has its own integer multiplier.

## 3. The same scalar count for ordinary inputs

Permit all ordinary coordinates of lengths $<w$. At length $w$
take one scalar combination per basis element used above, this time
by [partition descent](ordinary.md). Products at the last length can
be expanded by shuffle on the common arc. Only the common path and
rational forms are needed for these new combinations. By the same
field argument over $A_{w-1}\subseteq B_w$, O and D give the identical
lower bound $d_w$. For a prescribed list use the rank of its classes
as before. Thus the saving of one integration is compatible with
an optimal count of last-level scalars. Neither count bounds the
number of words or the bit complexity of the required combinations.

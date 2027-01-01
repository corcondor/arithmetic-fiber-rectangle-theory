# Consequences for asymptotic coefficients as numbers

**Yuta Shibahara (corcondor) × AI.** Research note, 1 January 2027.
This corollary has a motivic part and a part with an additional external
input. It does not infer an integer nonvanishing result from independence
of periods.

## 1. The actual coefficients to be compared

For $m\ge2$ let $\alpha(m)$ be the partition at the minimum $b$ from
[pairs.md](pairs.md), using $(6,4)$ at depth two. Let
$$
                  A_m=[N^{-(5m+2)}]R_{\alpha(m)}(N) .
$$
These are ordinary asymptotic coefficients of sign-corrected Walsh
responses of finite spin tables. For example $A_3$ comes from the ten-row
and four-row matching and the order is $N^{-17}$. It is **not** the
integer $1\,471\,492\,915\,200$: that integer is the value of one
linear functional on the chosen lift of this coefficient.

**Motivic statement.** In the prescribed lift of the earlier papers
the $A_m$ are jointly algebraically independent over the field generated
by algebraic coefficients and the single motivic zeta values. More
precisely we use the fraction field of the single-zeta subalgebra
of $\overline{\mathbb Q}\otimes\mathcal H$, where $\mathcal H$ is the
ordinary level-one motivic MZV algebra.

**Numerical implication.** Taking the Hoffman linear independence input
in §4, the real numbers $A_m$ are jointly algebraically independent over
$$
      \overline{\mathbb Q}\big(\pi,\zeta(3),\zeta(5),\ldots\big).
$$
The assertions are about the whole coefficients **before** taking
weight components. In particular, no claim that the positive finite
responses are transcendental at fixed $N$ is involved. They are rational
for the partitions in [pairs.md](pairs.md).

## 2. A larger family and the choice of observations

In the notation of [weights.md](weights.md) allow every
$(m,a)$ with $m\ge2,a\ge1$, and also $m\ge4,a=0$.
The order of the spin response is $h+m=5m+2a$. For each pair choose
as first measurement the [spin experiment](spin.md#5-variants) with
all extra pairs using $e_1$. Its degree-$h$ term on the cut is
$2^k\Lambda_F(Y^2)$ by that note. One may replace this first choice at
$a=1$ by $A_m$ above, or by the equal-mark beta mixture in (2) of
[spin.md](spin.md). For the beta mixture use $L_2,L_3,L_4\ne0$ at the
three small depths and the fixed-combination theorem from
[the fifth note](../fifth/fifth.pdf) thereafter. The nonzero first
column for this last option requires a second test and does **not**
assume $L_m\ne0$ for all $m$.

For $m\ge5,a\ge1$ and $m\ge9,a=0$, add one more measurement in the same
weight: take all extra pairs except the last with mean $e_1$ and the
last with mean $e_1+2^{-1/3}e_2$. Here the mask laws are used at their
fixed means, without the beta mixture. The degree-$h$ term on the cut
is $2^k\Lambda_F((Y+2^{-1/3}Z)^2)$. Given **any** of the nonzero
rational first columns above, (2) of [weights.md](weights.md) implies
that the determinant is a nonzero rational polynomial of degree at most
two in the last mark. Its constant and linear terms cannot both vanish
since the two columns on $Y^2,YZ$ span the plane. Thus it is nonzero
at $2^{-1/3}$. These choices define **one family at a time**. No claim
of independence of three measurements at the same $(m,a)$ follows.

Both statements of §1 hold for this larger family, for any of the
indicated choices. All table averages use algebraic weights. Every
finite-$N$ response is strictly positive.

## 3. Why the unprojected coefficients suffice

We use the [fixed-degree depth bound](../third/depth.md) for the
specified lift, the [spin extraction](spin.md) and the tests of
[weights.md](weights.md). At fixed $m,a$ the spin coefficient lies
in the ordinary MZV algebra after extension by algebraic constants.
The fixed rows of the table involve only a fixed number of nonzero
charges, the Taylor expansion starts at degree $h$, and every higher
term leaves an order less than $m$ for the position expansion.
Consequently the coefficient has depth at most $m$ modulo products,
with powers of $\zeta^{\mathfrak m}(2)$ counted separately. The same
applies to (2) of [pairs.md](pairs.md). A test of depth $m$ at weight
$w$ on any of these observations at the same $m$ can contribute only
if $h=w+m$. This follows from the endpoint degree in (3) of
[weights.md](weights.md) and the support argument in [spin.md](spin.md).
Only this statement for the tests used here is needed.

Subtract the weight-zero constant of each lifted coefficient. Consider
a finite linear relation among their classes modulo products of
positive-weight elements, allowing also the classes of
$\zeta^{\mathfrak m}(2)$ and $\zeta^{\mathfrak m}(2j+1)$ for $j\ge1$.
Take the largest depth $m\ge2$ represented in the relation.
Apply the test or the two tests of the matching weight to its depth-$m$
class. All lower depths vanish, and within this depth all other weights
of the input experiment give zero by the selection rule. The nonzero
column or the invertible two-column restriction forces the coefficients
of that pair $(m,a)$ to vanish. Descend in $m$. The remaining single-zeta
classes are independent by the structure of $\mathcal H$.
Indecomposable classes are taken *before* passing to the depth grading,
so we are not assuming a polynomial description of the depth-graded
algebra or a dimension conjecture for it.

For completeness, linear independence in this cotangent space gives
algebraic independence here. By
[Brown, Theorem 1.1 and (2.21)–(2.22)](https://arxiv.org/pdf/1102.1312)
the motivic algebra is a shuffle algebra on odd letters tensored with
a polynomial variable of weight two, with an isomorphism that can be
normalized on single zeta values. The shuffle algebra in characteristic
zero is polynomial on Lyndon words
([Radford's theorem, as given by Melançon and Reutenauer, p. 589](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/6422EA3BF2893083FA11949D56B81518/S0008414X00002297a.pdf/div-class-title-lyndon-words-free-algebras-and-shuffles-div.pdf#page=13)).
In a polynomial ring, independent linear parts of finitely many
constant-free elements cannot satisfy a polynomial relation: its lowest
ordinary homogeneous part would give a nonzero relation on independent
linear forms. Apply this to every finite set including the single zetas.
Clearing denominators gives the assertion over their fraction field.
Restoring the subtracted constants is an invertible translation.

## 4. What is needed to pass to real numbers

We state the extra assumption precisely. Use **linear independence over
$\overline{\mathbb Q}$ of all numerical Hoffman words across weights,
including the empty word**. The weaker assertion just about odd zetas
would be insufficient. The statement is given in
[OpenAI, Algebraic independence of odd zeta values, §1.2](https://github.com/openai/math/blob/0a7d702ba75d/preprints/Algebraic-independence-of-odd-zeta-values-December-11-2026/build/main.tex#L141-L162).
See also [Sutherland's verification report](https://math.mit.edu/~drew/leopoldt/)
under the Hoffman basis challenge, in particular the definition of
HoffmanBasisOver and the theorem hoffman_basis_alg. The index order in
that definition is increasing. Reversing a Hoffman word permutes the
family. We have checked the stated inputs, not rebuilt these Lean proofs.

Brown's motivic Hoffman basis spans $\mathcal H$. The extra input
therefore makes the ordinary period map on
$\overline{\mathbb Q}\otimes\mathcal H$ injective. It carries the
specified lifts to the observed numerical coefficients. Algebraic
independence from §3 passes to these coefficients. Adjoining $\pi$
instead of $\pi^2=6\zeta(2)$ amounts to an algebraic field extension
and preserves algebraic independence. This deduction uses neither a
period conjecture for general motives nor a numerical fit. All the
preceding spin and endpoint arguments remain unrefereed and unformalized.

Even an injective period map cannot decide the value of one chosen
coordinate on a nonzero indecomposable class. This is the logical
distinction between §1 and Shibahara's single-bracket conjecture.

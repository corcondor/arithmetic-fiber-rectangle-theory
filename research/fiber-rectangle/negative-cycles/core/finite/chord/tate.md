# Recovering the exact Tate constant of an integral path relation

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Unrefereed. Shibahara proposed using the order of the observations,
arithmetic after addition and the work on periods of curves to solve
more of the reconstruction problem. AI developed the proof and
implemented the exact reductions and interval checks here.

The [ordinary chord theorem](theorem.md) is a spanning statement.
A practical problem remains even for $\zeta(5,3)$. After all the
nontrivial cuts have been evaluated there can still be an unknown
**rational** multiple of $(2\pi i)^8$. We bound its denominator by
an integral argument on paths. This turns interval evaluation into
a proof of the exact coefficient. No injectivity conjecture for
complex periods is used.

## 1. A Galois denominator lemma

Let $K=\mathbb Q(i)$ with its given embedding in $\mathbb C$.
Take any finite collection of punctured projective lines over $K$,
with punctures individually rational over $K$. Allow ordinary
$K$-points or nonzero $K$-rational tangential basepoints at the
punctures. Choose integral logarithmic forms, meaning sums over
$\mathbb Z$ of $d\log f$ with rational functions supported in
the puncture set. The paths are topological paths with the given
endpoints. We work with **motivic** iterated integrals, with the
Betti framing given by the path and the de Rham framing given by
the word of forms. Write $\tau$ for the Tate period with complex
value $2\pi i$.

**Lemma.** Let $P$ be an integer linear combination of products of
such path integrals, of total word length $w$. Suppose
$$
              P=c\tau^w\quad\text{motivically},\qquad c\in\mathbb Q .
$$
Then
$$
 \boxed{D_w c\in\mathbb Z,\qquad
 D_w= 2^{2w+\nu_2(w!)}
       \prod_{\substack{3\le p\le w+1\\p\ \mathrm{prime}}}
          p^{r_p+\nu_p(r_p!)},\qquad
              r_p=\lfloor w/(p-1)\rfloor.}                    \tag{1}
$$
Powers of $\tau$ in the input can be counted as length-one
loop integrals. Integer coefficients and a motivic identity are
important. In particular (1) is not a test that infers a motivic
relation from numerical agreement.

Here are the comparison facts used. The mixed Tate path torsors
with ordinary and tangential basepoints, including their Betti,
de Rham and $\ell$-adic realizations and composition, are supplied
by [Deligne–Goncharov, §§3.12–4.4, especially Theorem 4.4](https://arxiv.org/pdf/math/0302267#page=42).
We use the $\ell$-adic action on the **Betti side** via comparison.
It respects identities: a Galois element acts in the tensor
automorphisms of the Betti fiber functor extended to $\mathbb Q_\ell$,
so acts on matrix coefficients on the Betti variable. We take
the action on paths themselves, with character $\chi_\ell$ on
the positive loop. Equivalently, invert the Galois elements if
using the contragredient convention. The argument is related to
using suitable Galois elements to estimate denominators in
[Alekseev–Podkopaeva–Ševera, §§1–3](https://arxiv.org/pdf/1002.2331#page=1).
Their theorem concerns a choice of rational associator. We bound
pure Tate relations of the given paths and use a different lattice.

**Proof.** Fix a prime $p$ and truncate the path module at
length $w$. On the Betti side this is the free module on paths
up to homotopy modulo the $(w+1)$-st power of the augmentation
ideal of based loops acting at the initial endpoint. Write
$F^j$ for the $j$-th power applied to this module, over
$\mathbb Z_p$. A reference path identifies it with the truncated
group ring of a free group. Choosing oriented loops $u_i$ around
all but one puncture identifies the ring with the noncommuting
polynomials in $u_i-1$ truncated above degree $w$. Indeed, the
substitution $u_i=1+X_i$ has the inverse substitution $X_i=u_i-1$,
with group inverses given by finite geometric sums. These are
integral identifications. For a product use the tensor product
and **total** degree, truncating at each factor's word length.

The absolute Galois group of $K$ acts on the $p$-adic completion
of this lattice. To see integrality directly, reduce the truncated
group ring modulo $p^e$. The units $1+$ augmentation ideal there
form a finite $p$-group. The Betti monodromy to it thus extends
continuously to the pro-$p$ geometric group, and the reference
path gives the analogous extension on the torsor. The Galois
image of each reference path differs from it by such a loop.
Taking inverse limits yields integral substitutions, compatible
with the rational unipotent comparison. This uses the comparison
of the profinite path groupoid as well as that for its unipotent
completion. Locally a circuit is detected on all covers
$t\mapsto t^{p^e}$ of a punctured parameter disk. Its Galois
image is conjugate to its $\chi_p$ power, since its puncture is
fixed. This also applies with a tangential reference path.
Consequently $g$ acts on $F^j/F^{j+1}$ by $\chi_p(g)^j$,
including $j=0$.

Choose $g$ with $u=\chi_p(g)$, a primitive root modulo $p^2$
for odd $p$ or 5 for $p=2$. These characters are available:
$\mathbb Q(i)$ is disjoint from the odd prime-power cyclotomic
tower and corresponds to $1+4\mathbb Z_2$ at 2. Now
$$
             \prod_{j=0}^{w-1}(g-u^j)\colon F^0\longrightarrow F^w
                                                                  \tag{2}
$$
**over the integers at $p$**, one filtration step at a time.
Each element of $F^w$ evaluated on its length-$w$ word gives
a $\mathbb Z_p$ multiple of $\tau^w$. Indeed, on a product of
$w$ loop differences, concatenation assigns at least one letter
to each difference and therefore exactly one. Each one-letter
period is its integral winding number times $\tau$. This is
also a motivic equality by functoriality of $d\log f$, or by
the top associated graded comparison. For a tensor product,
each factor must receive exactly its full length. There is
**no factorial from symmetrization**.

Applying (2) to the identity therefore gives
$$
                  c\prod_{j=0}^{w-1}(u^w-u^j)\in\mathbb Z_p .
$$
This comparison can be made inside the rational motivic period
space tensored with $\mathbb Q_p$, since $\tau^w$ is nonzero.
For odd $p$, $\nu_p(u^k-1)$ is zero unless $p-1$ divides $k$,
when it equals $1+\nu_p(k)$. For 5 as a 2-adic unit the
valuation is $2+\nu_2(k)$. These identities follow by powering
a unit congruent to one and applying the binomial formula.
Sum over $1\le k\le w$ to obtain (1). $\square$

Two useful variants follow from the proof.

* If the entire input is over $\mathbb Q$, the factor at 2 can
  be reduced by $2^{\lceil w/2\rceil}$. Use a unit $3\bmod8$
  of valuation one after subtracting 1 and valuation three
  after squaring and subtracting 1. This option is unavailable
  for data including the point $i$. Indeed the 2-part of (1)
  is sharp over $K$: the repeated logarithm along $1\to i$ on
  $\mathbb G_m$ is $\tau^w/(4^w w!)$.
* At $K=\mathbb Q(\mu_{p^a})$ for odd $p$, replace the exponent
  at $p$ by $aw+\nu_p(w!)$, using $1+p^a$, and take the
  $\mathbb Q$ version at 2. At $K=\mathbb Q(\mu_{2^a})$,
  $a\ge2$, take $aw+\nu_2(w!)$ at 2 and use (1) elsewhere.
  The ramified-prime bound is attained on the analogous arc.
  The proof at any prime uses the profinite action, with no
  assumption of good reduction at that prime.

## 2. A formula for every even weight double zeta

Let $w$ be even, $2\le s<w$, and normalize
$Z=\zeta^{\mathfrak m}(s,w-s)/\tau^w$. For $j,k\ge1,\ j+k\le w$ set
$$
  P_{jk}=I_{-1\to i}(0^{j-1}1\,0^{k-1}1),\qquad
  H_{jk}=\frac12\left(\frac{P_{jk}}{\tau^{j+k}}+
       \frac{\overline P_{jk}}{(-\tau)^{j+k}}\right).
$$
Words are written with latest letter first, with forms $dz/z$
and $dz/(z-1)$ on the straight chord. The bar reflects the path
and conjugates the data. On taking complex periods, $H_{jk}$
is the real part **after** division. The positive sign in $Z$
as a word on $0\to1$ results from the two occurrences of $dz/(z-1)$.

There are unique rational $f_{jk}$ and $c$ with
$$
            Z=\sum_{j+k\le w} f_{jk} H_{jk}+c.                \tag{3}
$$
All coefficients are effectively computable, including $c$.
For a statement at ordinary word length exactly $w$, multiply
(3) by $\tau^w$, replace each $\tau$ on the first chord by
$-4I_{-1\to i}(0)$ and shuffle; take the real part. The value
on $0\to1$ is not needed in the resulting formula.

**Proof.** For a word having two occurrences of 1, take the
coordinates of two successive nontrivial unipotent cuts with
letters of weights $(u,v)$ in order of removal. Normalize
each by $B_u(i),B_v(i)$ in the notation of the
[basis theorem](theorem.md), and retain the residual Tate power
by dividing it out. A residual word of $l$ zeros contributes
$(-1/4)^l/l!$ on our chord, or zero for $l>0$ on the tangent
path $0\to1$. For $l=0$ the contribution is one. Cuts need
one nonzero pole apiece: zero-only intervals have endpoints
with unipotent logarithm of the ratio zero. Thus the calculation
requires only the one-pole rule and is exact on coradical
order two. Use $u,v\ge1,\ u+v\le w$.

After multiplying by $\tau^w$, conjugation changes a pair
of letters and the residual Tate factor by
$(-1)^{u-1+v-1+w-u-v}=1$. Therefore $P$ after normalization
and its symmetric projection $H$ have the same two-cut outputs.
The matrix on all $(j,k)$ is block triangular by $j+k$,
with invertible diagonal blocks from the chord theorem. Solve
for $f_{jk}$ by exact arithmetic. The remainder has coradical
order at most one. Every one-letter graded term has opposite
parity, since $(-1)^{u-1+w-u}=-1$. Our expression is invariant
under conjugation. Hence no such term occurs and the remainder
is rational times the Tate line in weight $w$. This gives (3)
and proves uniqueness. In particular the argument determining
that it is rational precedes any numerics.

Take
$$
         A=2\operatorname{lcm}_{j,k}\operatorname{den}(f_{jk}),
             \qquad L=A D_w
$$
with an empty lcm equal to one. Then $Lc$ is an integer by (1).
Evaluate $L$ times the difference in (3) in a real interval of
width less than one and read its unique integer. Such a precision
is always attainable. This gives an algorithm in every even
weight, with no unproved independence premise.

## 3. The weight-eight calculation

For $Z=\zeta^{\mathfrak m}(5,3)/\tau^8$, the nonzero coefficients
are the following. All others vanish.

| $(j,k)$ | $f_{jk}$ | $(j,k)$ | $f_{jk}$ |
|---|---:|---|---:|
| $(1,1)$ | $15069125/11895287481$ | $(1,3)$ | $-278281600/11895287481$ |
| $(2,2)$ | $-278281600/11895287481$ | $(3,1)$ | $-570581120/11895287481$ |
| $(1,5)$ | $1817600/3029103$ | $(2,4)$ | $1817600/3029103$ |
| $(3,3)$ | $383902720/360463257$ | $(4,2)$ | $719119360/360463257$ |
| $(5,1)$ | $1462323200/360463257$ | $(3,5)$ | $-655360/64449$ |
| $(4,4)$ | $-655360/21483$ | $(5,3)$ | $-11386880/156519$ |
| $(6,2)$ | $-5324800/33201$ | $(7,1)$ | $-120012800/365211$ |

The integer test gives
$$
\begin{aligned}
 D_8 &=356725555200,\qquad A=23790574962,\\
 L&=8486706061846668902400,\\
 Lc&=-42956534054117376,\\
 c&=\boxed{-2522230657/498304406476800}.
\end{aligned}
$$
Multiplying by $\tau^8$ gives a concrete real formula for the
double sum occurring in the second-order spin calculation.
For example its coefficient there is $-64$ in the selected
weight-eight quotient. In (3) the Tate coefficient is retained,
so this is also an evaluation before passing to that quotient.
This last statement concerns $\zeta(5,3)$ itself, not the whole
spin coefficient.

## 4. Reproducible interval certificate

[twocuts.py](twocuts.py) performs the two-letter extraction.
[tate.py](tate.py) checks all 30 convergent double zetas of even
weight 4 to 12. The [certificate](tate.txt) lists each rational
constant and the detailed weight-eight example. The following
are the tail estimates used with outward-rounded ball arithmetic.

* On each of eight equal subsegments of the chord, write
  $z=z_0+ht$. For each pole $\alpha=0,1$ the code checks
  $|\theta|=|h/(z_0-\alpha)|\le1/4$. The value $F_U$ of
  the transported word has
  $(1+\theta t)F'_U=\theta F_{\mathrm{tail}(U)}$.
  On the complex disk $|t|\le2$ the triangular system has
  row-sum norm at most $1/2$. Integrating along each radius
  bounds every word by $e$ times the previous maximum, hence
  by $3^{i+1}$ on step $i$ starting at zero. The coefficients
  through degree $J$ at $t=1$ leave a tail of size at most
  $3^{i+1}2^{-J}$ by Cauchy's estimate.
* Independently split the defining interval at $1/2$ and
  reverse and swap 0 and 1 on the upper piece using forms
  $dz/z,dz/(1-z)$. This yields products of convergent
  multiple polylogarithms at $1/2$, since a nonempty suffix
  ends in 1 and a nonempty prefix begins in 0. At depth $r$,
  bounding every denominator by 1 gives a tail after outer
  index $H$ at most
  $(2/3)^{H+1}\sum_{j\ge1}\binom{j-1}{r-1}(3/4)^j
   =3^r(2/3)^{H+1}$.
* Each interval after scaling must have radius less than $1/8$
  and contain a unique integer. Empty or ambiguous intervals
  fail the test. This last step would not be justified by a
  close rational approximation without §§1–2.

The preliminary [shuffle calculation](double.py) with distribution
and two summation indices is also recorded. It supplies an
independent rational check at weights 4 and 6. Its list of
relations alone leaves a formal component at weight 8 in
[this elimination](double.txt). This is a limitation of the list,
not a counterexample to (3). The Galois denominator argument
is what lets us finish without a completeness claim for that
list of relations.

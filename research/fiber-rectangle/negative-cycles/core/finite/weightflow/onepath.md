# Only one ordinary loop, including the scale

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 1 January 2027.
The ordered measurements are from the [rectangle manuscript](../rectangleperiods/README.md).
This unrefereed extension supplies an elementary way to put their
limits in the field in OpenAI's
[curve-period approximation statement](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/ComparatorChallenges/CurvePeriodApproximation.lean).
A field-membership argument is different from a proof of algebraic
independence. The latter uses separate inputs.

## 1. Reflection eliminates a path, admissibility eliminates a logarithm

Let $S$ be a finite alphabet of algebraic complex numbers containing
$0,1$ and avoiding $(0,1)$. Enlarge it by $s\mapsto1-s$. On the
affine line with $S$ removed, put
$$
 dG=\left(\sum_{s\in S}e_s\,\frac{dz}{z-s}\right)G ,
$$
with noncommuting letters, truncating the tensor algebra at weight
$w+1$. For a convergent word of length at most $w$ between $0$ and
$1$ (first letter different from $1$, last different from $0$),
its iterated integral is a rational function over $\mathbb Q$ of
the integrals of length at most **$w+1$ along one fixed loop** based
at $1/2$. The only division by a period required is by powers of
the length-one entry $2\pi i$. No separate $\log 2$ or open-path
integral is required. For ordinary MZVs the same square works at
every weight.

**Proof.** Use a positive loop about $0$ with stem on the real
interval, winding about no other puncture. In the two-letter case
one may simply use the boundary of the square of side one centered
at zero. Denote its transport by $M$. The canonical solutions
normalized at $0,1$ on this interval have values $g_0,g_1$ at the
base point. Locally the normalized solution is a holomorphic factor
equal to one at the endpoint times $z^{e_0}$ or $(1-z)^{e_1}$ on
the right. This follows degree by degree by integration, or by the
power series recursion with invertible $n-\operatorname{ad}e_i$
for $n>0$ in the truncated algebra. Monodromy gives
$$
 M=g_0\exp(2\pi i e_0)g_0^{-1},\quad
 D=(\log M)/M_{e_0}=g_0 e_0 g_0^{-1}.
$$
The logarithm here is a finite sum in the augmentation ideal.
The pullback under $1-z$ permutes the forms by $s\mapsto1-s$.
Write $\iota$ for this permutation of letters, preserving their
order. Thus $g_1=\iota(g_0)$.

Use the unique solution $g$ of $Dg=g e_0$ through degree $w$
with constant coefficient one and **zero** nonconstant pure
$e_0$ coefficients. Existence follows from $g=g_0(1/2)^{-e_0}$,
since killing every other letter gives the pure factor.
For uniqueness and computation, put $c=e_0$. For a word $v$ with
another letter compare coefficients at $vc$:
$$
  g_v=\mathbf 1_{v=cu}\,g_{uc}+
                \sum_{ab=vc,\ |a|\ge2}D_a g_b .
$$
Moving the first $c$ to the end decreases the length of its initial
run. The remaining words $b$ are shorter. Now
$$
 \iota(g)^{-1}g=(1/2)^{e_1}\,(g_1^{-1}g_0)\,(1/2)^{-e_0}.
$$
The two outside factors do not contribute to any admissible word.
On those words the middle series gives the convergent integral by
the endpoint normalization. This proves the claim. The construction
does not require numerical input for either outside factor.
For background on tangents and the usual associator see
[Furusho, §1](https://www.math.nagoya-u.ac.jp/~furusho/paper/aprecis.pdf)
and [Brown, §2](https://www.imj-prg.fr/wp-content/uploads/2020/prix/brown2014.pdf).

For example the word $0^{n_1-1}s_1\cdots 0^{n_r-1}s_r$, with
$n_1>1$, all $|s_i|=1$ algebraic, gives
$$
 (-1)^r\sum_{j_1>\cdots>j_r\ge1}
 \frac{s_1^{-j_1}(s_1/s_2)^{j_2}\cdots(s_{r-1}/s_r)^{j_r}}
      {j_1^{n_1}\cdots j_r^{n_r}} .
$$
Expand the nonzero-letter forms radially inside the unit disk,
integrate from the right and use absolute convergence at the limit.
This handles arbitrary fixed cyclotomic twists as well. The ordinary
Hoffman independence statement is not thereby extended to twists.

## 2. A loop identity on other curves

There is also a short open-to-closed conversion for **ordinary**
endpoints. Let $\gamma$ run from $a$ to $b$ on a smooth affine
algebraic curve, both points algebraic, and let the forms of a word
$w$ be regular. For $a\ne b$ choose a regular function $f$ over the
algebraic numbers with a simple zero at $a$ and $f(b)\ne0$.
Indeed choose a nonzero cotangent vector at $a$ and prescribe it
modulo $\mathfrak m_a^2$ together with $f(b)=1$ by the Chinese
remainder theorem. Work on the component of the path. Add the marked
letter $* = df/f$, remove the zero set of $f$, and take the loop
$\delta$ from $b$ back towards $a$, once positively around $a$,
then back to $b$. Then, with later integration on the left,
$$
             \boxed{\ I_\gamma(w)= I_\delta(w*)/I_\delta(*)\ } .
$$
One may perturb the stem to avoid the other zeros, without changing
the old integrals on the unpunctured curve. Indeed the connections
are flat since these are holomorphic differentials on a curve.
In a local parameter $f$ the loop transport is
$g\exp(2\pi i e_*)g^{-1}$ with $g$ the regularized transport to
$b$. Killing $*$ in $g$ gives the original regular transport. The
only contribution to $w*$ is $2\pi i\,g_w$, proving the identity.
For coincident endpoints one already has a loop. Thus allowing
all curves, ordinary based loops generate the whole field of ordinary
curve periods, with an overhead of at most one letter per generator.
The first lemma treats the additional endpoint difficulty of MZVs.

## 3. A check independent of period tables

[onepath.py](onepath.py) uses just the square about zero and the
integer disk integration of [the two-path check](../crossings/periods.md).
The imaginary part of the linear entry bounds $2\pi$, with positive
lower endpoint. The reciprocal is enclosed by directed integer
division. No values of $\pi,\log 2$ or any zeta are supplied.
For a word of the ordered product, sum over its decompositions
into contiguous nonempty blocks. Each block merges into the sum
of its weights and contributes a reciprocal block-size factorial.
The resulting strict MZV is obtained by the lemma. Apply the
usual finite logarithm in word length.

As a separate check multiply the first 4096 exponentials (decreasing
indices) directly. The error in a product coefficient of length
$j$ from omitting indices $>N$ is bounded by
$j\,2^{j-1}/(2N^2)$ since each weight is at least three,
$\zeta(3)<2$ and $\sum_{n>N}n^{-3}\le1/(2N^2)$.
In a product of coefficients of total length $m$, telescope
over factors and use $2^j$ for a factor of length $j$.
There are $2^{m-1}$ splittings in the logarithm, all with multiplier
of magnitude at most one, giving the stated code bound
$m\,2^{2m-2}/(2N^2)$. This second enclosure is coarser. The
printed digits in [onepath.txt](onepath.txt) come from the loop
interval alone, by truncation. Both enclosures overlap in every case.
The signs agree with the earlier [Bernoulli proof](../rectangleperiods/NCV_rectangles_and_periods_ja.tex).

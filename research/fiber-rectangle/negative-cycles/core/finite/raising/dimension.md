# Where the observation space runs out of room

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Shibahara's information-theoretic question asks which information
is lost on adding many terms. This note gives AI-derived rank
bounds for two observations. The notions of order differ in the two
experiments. Ranks and dimensions are over $\mathbb Q$. No numerical
period conjecture or conjectural depth table is needed.

## Which input space?

Let $\mathfrak g_{w,r}$ be the weight-$w$, depth-$r$ component of
the depth-graded motivic Lie algebra for ordinary multiple zeta values.
Take the direct sum over $r$ with fixed $w$. Set $D_w=\sum_r\dim
\mathfrak g_{w,r}$. This counts **Lie directions**, not all periods.
By [Brown's motivic theorem](https://arxiv.org/abs/1102.1312) and
the faithful Lie realization and depth conventions in
[Brown, §§1–3](https://arxiv.org/abs/1301.3053), forgetting depth
gives the dimensions of the free Lie algebra on one generator per
odd weight from three on. Passing to an associated grading preserves
total dimension in each weight. Also $r\le R=\lfloor w/2\rfloor$
suffices. Indeed word duality by path reversal and $t\mapsto1-t$
represents a convergent word of depth $r>w/2$ in depth $w-r$.
Regularization gives no extra directions. These are the usual
depths on motivic multiple zeta values and the dual Lie space.

PBW therefore gives
$$
 \prod_{j\ge3}(1-z^j)^{D_j}=\frac{1-z^2-z^3}{1-z^2},\qquad
 D_w\sim\rho^w/w,\quad \rho^3=\rho+1,\quad\rho>1.             \tag{1}
$$
For the asymptotic, let $a_w$ be the sum of $w$-th powers of all
three roots of $x^3-x-1$. The other two roots have modulus
$\rho^{-1/2}$. Logarithmic differentiation gives
$\sum_{j\mid w}jD_j=a_w-2\mathbf1_{2\mid w}$. Proper divisors
contribute $O(w\rho^{w/2})$. This calculation does not assume
the Broadhurst–Kreimer dimension conjecture.

## 1. Arbitrary single grids need order quadratic in weight

Give the observer the coefficients through order $K$ on **all** grids
$f(z)=z+\sum_{j\ge2}a_j z^j$ of [the interpolation proof](orders.md).
Read each depth separately and do not precompose with brackets.
Let $k_w$ be the least sufficient order for injectivity.
The $h^i$ coefficient has weight $i$ in $a_j$ of weight $j-1$.
Its rank in a fixed depth is at most the partition number $p(i)$.
Using any number of grids does not increase this coefficient rank.
Consequently
$$
 D_w\le R\sum_{i\le k_w}p(i),\qquad
 \frac{3\log^2\rho}{2\pi^2}\le
 \liminf_{w\to\infty}\frac{k_w}{w^2}
 \le\limsup_{w\to\infty}\frac{k_w}{w^2}\le\frac14.           \tag{2}
$$
For the lower bound use
$$
 \log\sum_{i\le K}p(i)
 \le tK+\sum_{\ell\ge1}\frac{1}{\ell(e^{t\ell}-1)}
 \le tK+\frac{\zeta(2)}t ,
$$
and minimize over $t>0$. For the upper bound use
$\max_{1\le r\le R}(r-1)(w-r)=(R-1)(w-R)$ for $w\ge3$.
The exponent two is thus sharp, even though the constants in (2)
are far apart. For $K=o(w^2)$, the fraction of dimensions accessible
is at most $\exp(-w\log\rho+o(w))$.

## 2. The whole leading symbol is insufficient

Now allow **arbitrary iterated Ihara probes** and read the coefficient
at depth minus one, or at relative shifts $0,2,\ldots,2J$ on the
original quadratic grid. The same obstruction applies to the
independent mode experiment up to these orders. Write $j_w$ for
the least such $J$ that suffices. The [higher-order theorem](higher.md)
identifies the kernel through level $J$ as $\mathcal K_{J+1}$.
This is an exact equivalence, including when the outer probes are
required to be motivic.

The centered symbol of [§3](orders.md) at level $j$ is a symmetric
polynomial in $r$ **pairs** $(n_i,c_i)$ of bidegree
$(w-1+2j,r-1+2j)$. Count the orbits of monomials by multisets of
nonzero exponent pairs $(a,b)$, padding to length $r$ with $(0,0)$.
At given $j$ these multisets for different depths are disjoint because
$\sum b=r-1+2j$. Counting by $a+2b=k$ gives $1+\lfloor k/2\rfloor$
available pairs. Put
$$
 B(M)=\sum_{i\le M}[z^i]\prod_{k\ge1}
             (1-z^k)^{-1-\lfloor k/2\rfloor}.
$$
Dropping the length constraint only enlarges the count. Thus
$$
 D_w-\dim\mathcal K_{J+1,w}
 \le (J+1) B(w+2R-3+6J).                                    \tag{3}
$$
This counts polynomial data, not the number of formally distinct
probe sequences. No length of such a sequence can overcome (3).

With $t>0$ as before, sum the geometric series and its derivative.
Using $e^{-x}/(1-e^{-x})^2=(2\sinh(x/2))^{-2}\le x^{-2}$ gives
$$
 \log B(M)\le tM+\frac{\zeta(2)}t+\frac{\zeta(3)}{2t^2}
 \le \tfrac32\zeta(3)^{1/3}M^{2/3}+O(M^{1/3})
$$
where the last estimate chooses $t=(\zeta(3)/M)^{1/3}$.
In particular for $J=o(w^{3/2})$ the visible fraction is at most
$\exp(-w\log\rho+o(w))$. And
$$
 \liminf_{w\to\infty}\frac{j_w}{w^{3/2}}
 \ \ge\ \frac{(2\log\rho/3)^{3/2}}{6\sqrt{\zeta(3)}}.         \tag{4}
$$
The direct upper bound from the selector is
$\lfloor(R-1)(R-2)/4\rfloor$. The optimal growth in weight
for **motivic** probes and targets is not settled by (4).

[Exact computation](counts.py) · [values](counts.txt).
At weight 873, (3) first proves the leading kernel nonzero.
It can be nonzero earlier. At weights 1024 and 1536 the accessible
fractions at level zero are respectively below $1.522\cdot10^{-7}$
and $2.229\cdot10^{-34}$. The first levels not excluded by the
bounds give

| $w$ | necessary $k_w$ at least | necessary $j_w$ at least |
|---:|---:|---:|
|128|153|0|
|900|9266|3|
|1024|12057|25|
|1536|27482|170|

An entry zero only says the bound gives no restriction.
The rank assertions are simultaneous across all bidegrees of the
same weight. They say nothing by themselves about the vanishing
of a particular scalar such as $L_{\operatorname{ad}_A^{r-1}B}$.

## 3. At unrestricted weight the order is quadratic in depth

There is a different sharp exponent for the larger class of
**ordinary** Lie polynomials, when the depth $r$ is fixed and the
weight may be arbitrarily large. Let $H_r$ be the least shift
*power* in the independent mode experiment that suffices uniformly
on this class. Then
$$
 \boxed{\quad
 \binom{H_r+r-1}{r-1}\ge(r-1)!,\qquad H_r\le\binom r2 .\quad}    \tag{5}
$$
In particular $\liminf H_r/r^2\ge e^{-2}$, by
$\binom{H+k}{k}\le(H+k)^k/k!$ and Stirling.
For the original grid with probes this means that the least
**level** required in the worst case is also $\Theta(r^2)$, since
power and level are related by $r-1+2j$. This is a result about
orders, with as many frequency samples as necessary. It does not
posit an efficient search over all weights.

**Proof of necessity.** Work over the rational function field
$K=\mathbb Q(n_1,\ldots,n_r)$. Treat the masses $m_\pi$ in [(1) of
the selector theorem](orders.md) as independent coefficients of
words $Z_{\pi_1}\cdots Z_{\pi_r}$, subject to the resulting polynomial
being a multilinear ordinary Lie polynomial in the $Z_i$.
The subspace has dimension $(r-1)!$: right-nested brackets with the
last letter fixed span by Jacobi and are independent by reading
coefficients of words ending in that letter.

For centered moments the linear form in the $c_i$ belonging to
each permutation is unchanged by $\mathbf c\mapsto\mathbf c+t\mathbf n$.
Degree through $H$ therefore imposes at most
$\binom{H+r-1}{r-1}$ linear conditions, the dimension through that
degree in $r-1$ variables. If this is smaller than $(r-1)!$, take
a nonzero solution $m$ in the kernel over $K$. We explain why this
gives one genuine polynomial word, since it would not suffice to
have arbitrary masses at one numerical set of frequencies.

Simultaneous relabelling of $n_i$ and $Z_i$ preserves the kernel.
Clear denominators and take a nonzero homogeneous part in the $n_i$.
The conditions are homogeneous at each level. Multiply by a single
monomial $\prod n_i^{iD}$ with $D$ larger than the total degree of
that part, then sum over all simultaneous relabellings. This is
still a solution, and is nonzero because the translated exponent
boxes are disjoint. It is equivariant, so for one homogeneous
polynomial $F$ we have $m_\pi=F(n_{\pi_1},\ldots,n_{\pi_r})$.

Finally this $F$ really is a Lie polynomial in the gap letters.
Take in the multilinear Lie polynomial the coefficient of each
monomial $\prod n_i^{k_i}$, substitute
$Z_i=\partial^{k_i}U$, and sum. Equivariance makes every ordering
contribute the same associative gap polynomial $F$. Dividing by
$r!$ realizes $F$ as claimed. Its weight is $r+\deg F$.
The upper bound is the explicit selector. This proves (5).
There is no assertion that the high-weight obstruction so obtained
lies in the depth-graded **motivic** subspace.

An explicit low-depth example with the first possible nonzero test
one level above the leading term is [computed separately](words.md).

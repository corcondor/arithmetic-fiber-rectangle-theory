# A positive measure on the original one-pair variable

**Yuta Shibahara (corcondor) × AI.** Working proof, 1 January 2027.
Shibahara proposed linking the positive measure of T-join correlations
with the projection detecting the single bracket. We retain the original
scalar variable, use one variable column pair, and vary the **background**.
The new positive measures are differences of two background averages
multiplied by the scalar variable. They are not the unchanged measure
of either parity table.

## 1. What the theorem says

Use $m\ge2$, $k=m+1$, $d=2m+1$, $h=2d$. Use the normalization and the
specified motivic lift in [spin.md](spin.md). We write $\Lambda_F$
for the depth-$m$ internal moment test, $\mathscr D_F$ for the spin
test on the order $N^{-(h+m)}$ coefficient, both at weight $h-m$.
In the single bracket case $F=G_m$ write $\mathscr D_m$.
The spin average is normalized by $A_N$ throughout.

**Theorem.** There are three explicit rational laws on backgrounds,
a common reference $0$ and two choices $+,-$, chosen without knowing
any $L_m$. Each has the original parity block, a minus column, constant
padding pairs and the same $n$ balanced mask columns. The observed pair
is $(w,-w)$. One can take $n$ to be the least even integer $\ge 3m$.
With the variable $x=\tanh^2((X_+-X_-)/N)$ of
[Odd forests, Theorem 4](../hamming/Odd_forests_and_brackets.pdf#page=7),
let $\mu_N^i$ be the associated averaged measures. Then
$$
     d\rho_N^\pm(x)=x\,d(\mu_N^\pm-\mu_N^0)(x)                    \tag{1}
$$
are positive measures with full support on $[0,1]$ for every admissible
odd $N$. For a single positive rational $b$ and every polynomial
$p\in\mathbb Q[x]$,
$$
 \boxed{\displaystyle
   \mathscr D_m\int p\,d\rho_N^\pm
     =\pm b\,p(0)\,h!\,(-1)^{m+1}8m\,m!\, L_m .}                 \tag{2}
$$
In particular the left side needs just the **first moment** of the
original measures when $p=1$. This moment can be read with one triangle.
The added background carries the rest of the correlation. By contrast,
with the background fixed and unmodified, the full-boundary moment
alone is invisible to this projection by [pairs.md](pairs.md).

More generally replace $(\sum_{i=1}^k X_i)^h$ by **any** rational
homogeneous $P(X)$ of degree $h$. The construction can be made so that
for all the specified tests $F$ at once,
$$
   \mathscr D_F\int p\,d\rho_N^\pm
           =\pm b\,p(0)\,\Lambda_F P .                            \tag{3}
$$
The test hypotheses are the exact support size $k$, no singleton,
and the omitted-input identity in [hooks.md](hooks.md). At $m=2$ we
also use the opposite-mark zero of [pairs.md](pairs.md), which holds for
the odd-seed depth-two tests used here. Taking the corner moment
$X_1^{2m+2}\prod_{i=2}^k X_i^2$ gives a definite nonzero answer with
either sign at every depth. For the equal power, (2) says the total
mass after projection is the desired number up to scale. It does not
prove that this mass is nonzero.

## 2. The observed moment and its background

Use one variable pair with $U=X_+-X_-$, $\lambda=U/N$. Let
$Z=(Z_1,\ldots,Z_n)$ be the positions of the mask columns. The remaining
background has exponential argument $B_0$, independent of the mask rows
and of $w$. The mask rows $r_i$ have length $n$, entries $\pm1$ and
sum zero. All full table row sums are $-1$. Throughout
$N=2^{h-1}+1+n+2+2t$, $t\ge0$. With $\varepsilon=1/N$ the scalar
measure for a mask law $\mathcal L$ is
$$
 \int g\,d\mu_N^{\mathcal L}
  =\mathbb E_{s,X,r}\left[e^{B_0-\varepsilon\sum_i s_i r_i\cdot Z}
                \cosh^h\lambda\,g(\tanh^2\lambda)\right].         \tag{4}
$$
Finiteness follows from the same path bound as in [spin.md, §3](spin.md).
For $0\le l\le d$ its $l$th moment is the Walsh response with
$W_l$ in [replicas.md, (4)](replicas.md) on $w$. This is a symmetrized
triangle observation even for a deterministic extra background. In our
laws below the row indices are randomized. The parity block is invariant
under row permutations up to a column permutation, so any fixed boundary
of size $2l$ gives that moment after the factor
$(-1)^l\binom h{2l}/\binom dl$. In particular for $l=1$ one can use
$-(h-1)\mathbb E[w_1w_2\Gamma_N(T)]$. The integrals of higher powers
are well defined too. The graph formula needs only $l\le d$.

### An elementary example without correlated masks

Here take $q$ extra pairs in the background. Replace $j$ of their
constant pairs by a fixed one-minus column and its opposite. Call
the measure $\mu_{N,j}$, keeping $N$ fixed. Each replacement has
charges $\pm2$ for every balanced spin. Exchangeability within every
pair allows averaging the two orders separately. Consequently
$$
 \begin{split}
 \int g\,d\left(\sum_{j=0}^q(-1)^{q-j}\binom qj\mu_{N,j}\right)
   &=\mathbb E\left[e^{B_0}\cosh^h\lambda\,g(x)
        \prod_{i=1}^q\big(\cosh(2\varepsilon U_i)-1\big)\right]\\
   &=2^q\mathbb E\left[e^{B_0}\cosh^h\lambda\,g(x)
                        \prod_{i=1}^q\sinh^2(\varepsilon U_i)\right].
 \end{split}                                                      \tag{5}
$$
Here each $U_i$ is a disjoint background difference. The finite difference
of measures is positive. Choose $0\le q<d$ and $g=x^{d-q}$. The test is
$2^q\Lambda_m(U^{2(d-q)}\prod U_i^2)$. Since each additional square can
use only one label, this vanishes unless $q=m-1$ or $m$. At $q=m$ it is
nonzero, at $q=m-1$ it is nonzero exactly for $m\ge3$, by
[pairs.md, (2)–(4)](pairs.md). This is one way to see the role of
the background directly.

## 3. Producing a positive difference of measures

Take the reference law to have independent rows uniform on the balanced
mask set $\mathcal S_n$. Use $Y_i=Z_i-Z_n$. For a degree-$e$ monomial
$M=\prod_{j=1}^e Y_{i_j}$, where $e=2m$, write
$$
 H_M(r_1,\ldots,r_e)=\prod_{j=1}^e h_{i_j}(r_j),\qquad
          h_i(r)=\frac{n-1}{n}(r_i-r_n).
$$
Fix an ordering for each monomial. Extend by linearity to a sum or
difference $f$ of two monomials. With $\delta=2^{-e-1}$ the following
is a nonnegative density of mass one:
$$
  1+\delta^2 H_f(r_1,\ldots,r_e)H_f(r_{e+1},\ldots,r_{2e}).
                                                                    \tag{6}
$$
The last two rows stay uniform. Randomly permute all $h$ rows of the
mask array. This leaves the uniform product law on every subset of
at most $h-3$ rows, since omitting one active row kills the extra term.
This is a weaker marginal statement than the all-proper-subsets property
of [the other construction](universal.md).

Define
$$
  \psi=\mathbb E_r\cosh(\varepsilon r\cdot Z),\quad
  a_i=\mathbb E_r h_i(r)\sinh(\varepsilon r\cdot Z)
        =\varepsilon Y_i+O(\varepsilon^3)
$$
under one uniform row. The covariance computation in [universal.md](universal.md)
proves the linear term. Reversing the sign of the row gives
$\mathbb E_r h_i(r)e^{-\varepsilon s_jr\cdot Z}=-s_j a_i$.
The two active blocks therefore give $f(a)^2$ times the product of the
spins on their union $I$. The average of this product over all such
$I$, at **fixed** balanced $s$, is
$$
     \frac{[z^{h-2}]\,(1-z^2)^d}{\binom h2}
          =\frac{1}{h-1}.
$$
As $d=2m+1$ the sign is positive. Thus for (6) the exact change in (4) is
$$
  \int g\,d(\mu_N^f-\mu_N^0)=\frac{\delta^2}{h-1}
       \mathbb E\big[e^{B_0}\cosh^h\lambda\,g(x)\psi^2 f(a)^2\big].   \tag{7}
$$
It is nonnegative for every nonnegative $g$. If $f$ is nonzero, $f(a)$
is nonzero on an open set: the linearization of $Z\mapsto a$ at zero
is the surjection $Z\mapsto\varepsilon Y$. Independently $U$ can range
over any open interval because the selected coordinates have full
support. Thus both measures in (1) have full support provided each
mixture uses at least one nonzero square with positive mass.
All shifted Hankel matrices of each $\rho_N^\pm$ are strictly positive
definite, by testing nonzero polynomial squares.

For $g=x p(x)$ the explicit power of $\varepsilon$ in (7) starts at
$h=2+2e$ or later. The coefficient at order $h$ is
$p(0)U^2 f(Y)^2$. The test at depth $m$ on the order $h+m$ spin
coefficient therefore gives
$$
   \mathscr D_F\int p(x)x\,d(\mu_N^f-\mu_N^0)
     =\frac{\delta^2}{h-1} p(0)\Lambda_F(U^2 f(Y)^2).              \tag{8}
$$
Indeed, for $p$ of fixed degree the Taylor estimates of
[spin.md, §4](spin.md) apply also here. The real derivatives of
$\tanh$ of fixed order are bounded since they are polynomials in
$\tanh$. Taylor remainders are bounded by a fixed polynomial in the
finitely many active positions times an exponential with exponent
$O_h(\varepsilon)$ times the sum of their absolute values. The
uniform single-position exponential estimate bounds their expectations.
All higher Taylor terms leave fewer than $m$ orders in the internal
moment and are killed by the specified test. The conclusion concerns
individual polynomial moments. It does not assert weak convergence of
a sequence of measures after applying a Lie functional.

## 4. Why removing one square loses no information here

For each test let
$$
  \Lambda_F(c\cdot X)^h=\prod_{i=1}^{k}c_i^2\,B_F(c),\qquad
  S=\sum_{i=1}^k c_i,\qquad \partial_1\cdots\partial_k(SB_F)=0.
$$
The factorial and bracket constants are **included** in $B_F$. Let
$\mathcal A_F f=\Lambda_F(U^2 f(Z))$ on homogeneous degree $h-2$
polynomials in mask positions. The cross term of the square has two
singletons. The two other terms agree by exchangeability. Hence
$\mathcal A_F$ is supported on exactly $m$ labels, all exponents at
least two, and
$$
    \mathcal A_F(c\cdot Z)^{h-2}
        =\frac{4}{h(h-1)}\left(\prod_{i=1}^{m} c_i^2\right)
                         B_F(c_1,\ldots,c_m,0).                   \tag{9}
$$
Here the ordinary binomial factor for the distinguished square is
$\binom h2$, and there are two choices of its position.

Knowing the right side as a polynomial determines every $B_F(c)$.
Indeed $SB_F$ contains no full-support monomial. For $A\subset[k]$
let $c_A$ set all other arguments to zero and put $S_A=\sum_{i\in A} c_i$.
Inclusion-exclusion gives the following identity of polynomials:
$$
     S B_F(c)
       =\sum_{\varnothing\ne A\subsetneq[k]}
              (-1)^{k-|A|+1}S_A B_F(c_A).                         \tag{10}
$$
A monomial supported on a proper subset has coefficient one after
inclusion-exclusion. This operation, division by $S$ and recovery of
all coefficients are rational linear maps. Exchangeability suffices
to identify the faces in (9) and (10). For example
$$
      B_F(\mathbf1)=\sum_{j=1}^m(-1)^{m-j}\binom m{j-1}
                              B_F(1^j,0^{k-j}).                   \tag{11}
$$
All $j$, including $j=1$, refer to the polynomial *after* removing the
square factors. One may not substitute zeros before removing them.

By [the difference interpolation](universal.md#4-recovering-all-uncentered-linear-probes-from-differences)
applied to degree $h-2=4m$ and support $m$, $3m$ labels suffice to
recover the whole polynomial (9) from $\mathcal A_F$ on differences
alone. Concretely, give $2m$ auxiliary charges square zero, so all
terms containing one of their positions vanish. Taylor expansion
then moves the last primary charge off the zero-sum plane in all
orders up to $2m$. No hypothesis about omission is used for this
smaller support. This gives a single rational form $V(Y)$ such that
$\mathcal A_F V=\Lambda_F P$ simultaneously for all the tests in (3).
It works for $m=2$ too, since the interpolation requires at least two
primary positions.

Finally $\mathcal A_F Y_i^{h-2}=0$ for $m\ge3$ by support. At $m=2$
it follows from $B_F(1,-1,0)=0$ in (9). Thus the
[square decomposition](universal.md#3-an-explicit-construction-of-both-signs-using-only-squares)
expresses each of $\pm\mathcal A_F V$ as $\sum_f w_f\mathcal A_F f^2$
with $w_f>0$ rational, independently of $F$. One may include the
invisible square $(Y_1^{2m})^2$ on each side to ensure full support.
Choose the same rational $T$ larger than both sums of weights, put
probability $w_f/T$ on (6) and leave remaining mass at the reference.
Equations (7)–(8) prove (1) and (3) with
$$
                      b=\frac{\delta^2}{(h-1)T}.
$$
Using the equal normalization of [kernel.md](kernel.md) yields (2).
The printed coefficient $8m\,m!$ is $D_m/4^{m-1}$.

## 5. The example on fourteen rows

For $h=14$ one may use **six balanced background columns and one
variable pair**. The same laws give both the depth-two test ending
in $\sigma_9$ and the depth-three test ending in $\sigma_5$.
The [construction](scalar14.py) solves for the equal powers simultaneously
using (9) and (10), the opposite-mark zero for depth two and exchangeability.
It needs no measured $L$ values. It gives
[these two lists of eight squares](scalar14.txt), with five differences
$Y_i=Z_i-Z_6$, $f=Y^\alpha+tY^\beta$, $|\alpha|=|\beta|=6$, and
$$
 T=\frac{24087567593273}{288},\qquad
 \delta=2^{-7},\qquad b=\frac9{160326849900825088}.
$$
Take probabilities $w/T$ and the reference for the remainder. The
rational rank is eight after the eleven constraints in nineteen
coordinates. The resulting measurements on the positive **scalar**
measures, divided by $b\,14!$, are
$$
  (\mathscr D_2,\mathscr D_3)\int p\,d\rho^\pm_N /(b\,14!)
             =\pm p(0)(46656,248832).
$$
This gives the ratio $16/3$ and $L_3=1728$ as in
[calibration.md](calibration.md), now from one normalized triangle
on a variable pair with the backgrounds specified here. The two
constructions have different columns, weights and normalization.

[scalar_grid.py](scalar_grid.py) directly reads the weights and evaluates
the projected degree-fourteen monomials by mixed finite differences on
unequal ordered grids. It uses a large external mark of order two so that
total charges in all tested grids stay nonzero. Its
[output on 7,305 grids](scalar_grid.txt) is independent of the linear system.
The [finite spin check](scalar_finite.py) instead verifies (5) and (7)
before taking asymptotic coefficients. The latter test is on a smaller
table and does not require diagonalizing a fourteen-row Hamiltonian.

## 6. What remains of the positivity argument

For each fixed $N$ all moment Hankel matrices of (1) are positive definite.
After projection on polynomial moments the functional in (2) has rank at
most one: it is a scalar multiple of evaluation at $x=0$. On every moment
matrix with a positive shift it is identically zero. With no shift its
only possibly nonzero entry is the top left, and changing the background
law reverses that entry. The rank statement is entrywise and does not
apply a linear projection to a determinant. These facts isolate precisely
the extra arithmetic statement required at equal marks. They leave open
the existence of different integral representations that carry an
independent sign theorem for the chosen bracket.

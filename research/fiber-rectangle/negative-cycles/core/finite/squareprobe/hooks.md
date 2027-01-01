# Recovering the equal mark from the hyperplane of zero total charge

**Yuta Shibahara (corcondor) × AI.** Working proof, 1 January 2027.
Shibahara proposed using the generation equation of the bracket to
restrict what weight perturbations can do. Here we use its omitted-input
identity. It reduces the amount of data needed in the spin construction,
and yields a formula for the actual integer. We give a sharpness result
for the identity taken alone.

## 1. The formula

Let $m\ge2$, $k=m+1$, $u=2k-2$, $\ell=u+1$ and $S=\sum_{i=1}^k c_i$.
Take $P=\mathcal P_m$ from [kernel.md](kernel.md), a homogeneous symmetric
polynomial of degree $u$. In particular $P(\mathbf1)=L_m/4^{m-1}$.
From the [omitted input in the Lie recursion](../adjacent/steps.md),
$$
                  \partial_1\cdots\partial_k(SP)=0.               \tag{1}
$$
Indeed, each summand of (5) in [kernel.md](kernel.md) omits one input.
In general the same identity holds for the tests of [weights.md](weights.md).

Define commuting operators $T=\sum_i\partial_i$ and $D_i=k\partial_i-T$.
The $D_i$ differentiate only along $S=0$. For commuting variables $x$,
put $e_a=e_a(x)$ for the elementary symmetric functions and $h_a=h_a(x)$
for the complete homogeneous ones. Use the following hook Schur polynomials
(the formula suffices as a definition):
$$
    s_{(k,1^r)}(x)=\sum_{a=0}^r(-1)^{r-a}e_a(x)h_{k+r-a}(x).
$$
Then
$$
 \boxed{\displaystyle
 \frac{(-1)^k L_m}{4^{m-1}}
 =\frac1{(2k-1)!}
 \sum_{r=0}^{k-2}(k-1-r)
 s_{(k,1^r)}(D)\, T^{k-2-r}P.}                                  \tag{2}
$$
The operators on the right have total order $u$, so each output is a
constant. They are determined by the normal derivatives of orders $0$
through $k-2=m-1$ on the zero-sum hyperplane. The coefficients outside
the hook operators on the right are positive. This does **not** imply
a positive summand. Even the centered operators have mixed signs.
See [the calculation](hooks.txt).

### Proof

Write $c=y+z\mathbf1$ with $\sum_i y_i=0$ and $z=S/k$. Thus $\partial_z=T$
and $k\partial_i=\partial_z+D_i$. Let $Q=SP$,
$q_b(y)=\partial_z^b Q(y+z\mathbf1)|_{z=0}$. We have $q_0=0$ and
$q_j=kj(T^{j-1}P)|_{S=0}$ for $j>0$. By (1),
$$
        q_n+\sum_{a=1}^k e_a(D)q_{n-a}=0\qquad(n\ge k).
$$
Hence $\prod_i(1+D_i t)\sum_{n\ge0}q_nt^n$ has degree at most $k-1$.
The inverse factor is $\sum_b(-t)^b h_b(D)$. Consequently for
$\ell\ge k$,
$$
  q_\ell=\sum_{j=1}^{k-1}\sum_{a=0}^{k-1-j}
        (-1)^{\ell-j-a} h_{\ell-j-a}(D)e_a(D)q_j .
$$
For $\ell=2k-1$ put $r=k-1-j$. The inner operator is
$(-1)^k s_{(k,1^r)}(D)$. At the origin $q_\ell=k\ell!P(\mathbf1)$.
Substitution proves (2).

One can check the hook without any symmetric-function software.
In $e_a h_{k+r-a}$ the coefficient of a fixed monomial using exactly
$b$ variables is $\binom ba$. Alternating the sum gives
$\binom{b-1}r$. This is also how [hooks.py](hooks.py) evaluates it.
The coefficient calculation includes the scale $k$ in $D_i$.

## 2. The number of normal derivatives is necessary for (1) alone

More precisely, the $k-1$ summands of (2) are independent linear
functionals on the symmetric solutions of (1) in degree $u$.

In the coordinates above prescribe $q_0=0$ and prescribe $q_1,\ldots,q_{k-1}$
arbitrarily as symmetric tangential polynomials of degrees $\ell-j$.
The displayed recursion uniquely constructs the remaining terms through
degree $\ell$. Higher terms vanish by degree. The polynomial
$\sum q_j z^j/j!$ satisfies (1) for $Q$, and $q_0=0$ makes it divisible
by $kz=S$. Thus the corresponding $P$ exists over the rationals.

Each hook $s_{(k,1^r)}$ restricts nontrivially to the hyperplane
$\sum x_i=0$. For $r=0$ the coefficient of $e_k$ in $h_k$ is
$(-1)^{k+1}$. For $1\le r\le k-2$ use the monomial $e_{r+1}e_{k-1}$.
It appears in the $a=0$ term with nonzero coefficient, by expanding
$\sum h_jt^j=1/\sum(-t)^j e_j$. No $1\le a\le r$ can supply either
factor. This proves the assertion since $e_2,\ldots,e_k$ are independent
on $e_1=0$ by the fundamental theorem on symmetric polynomials.

Now let all free $q_i$ vanish except $q_j$ with $j=k-1-r$. Take $q_j$
to be this hook on the centered coordinates. The operator on it is
nonzero. In orthonormal coordinates on the real hyperplane it is $k^{k+r}$
times the sum of the squares of its coefficients times the corresponding
multi-factorials. Equivalently extend the polynomial to the whole space
by orthogonal projection, so $T$ kills it and $D_i$ acts as $k\partial_i$.
This is a rational example. It proves independence. In particular, when
only $q_{k-1}$ is prescribed nonzero, $P$ vanishes through normal order
$k-3$ but $P(\mathbf1)\ne0$.

The same construction can cancel the equal-mark value by altering just
the last normal datum. These arbitrary solutions need not come from a
Lie element. The argument says exactly what remains undecided if only
(1), symmetry, homogeneity and the lower normal data are kept.

## 3. Fewer actual columns for the simultaneous positive observations

Here is a more general consequence. At a given $k$ let $P$ have degree
$u=h-2k$ and satisfy (1). To determine it, normal derivatives through
$$
                   J=\min(u,k-2)                                 \tag{3}
$$
suffice. For $u<k-2$ this is ordinary Taylor expansion. Otherwise the
recursion of §1 determines $Q$ from $q_0,\ldots,q_{k-1}$ and hence $P$.
Equivalently, if $P$ were divisible by $S^{k-1}$, then $Q=SP$ would
vanish to order at least $k$. For $Q=S^a B$ with $a\ge k$ and $S\nmid B$,
the coefficient at order $a-k$ in the mixed derivative is
$a!B/(a-k)!$ modulo $S$ after removing $S^{a-k}$, a contradiction.

In [the procedure with auxiliary labels](universal.md#4-recovering-all-uncentered-linear-probes-from-differences)
use only $J$ such labels. At positive $c_1,\ldots,c_{k-1}$ it gives the
values of $\partial_k^i P$ at $c_k=-\sum_{l<k}c_l$ for all $0\le i\le J$,
up to the known common normalization. Here the derivatives are of the
polynomial **after** removing the square factors. Polynomial interpolation
in the first $k-1$ arguments determines these data on the whole hyperplane.
The identity $T=k\partial_k-D_k$ converts to the required derivatives,
since $D_k$ is tangential. Everything is rational and linear. Consequently
$k+J$ mask labels suffice (round up to even), in addition to the two
reference columns. All difference polynomials used still involve each
auxiliary label at most once. The descending construction of
[simultaneous.md](simultaneous.md) therefore applies with the maximum
of these bounds.

In particular, for $h=4m+2$, one can realize both signs of **any** moment
test in the selected image using $2m$ mask columns and two reference
columns. For all the tests $4m+2a=h$ in that note, simultaneously, use
$2\lfloor h/4\rfloor$ mask columns plus the same two reference columns.
Thus at $h=14$ one may use **eight** extra columns, read the matching
at one of them, and reverse the prescribed tests at depths two and three.
This is an upper bound in a problem different from the sharp threshold
for independent antipodal pairs. We have proved optimality of the order
of the normal data for (1) alone, not minimality of this column count.

The [14-row calculation](calibration.md) evaluates a low and a high
coefficient in one response. See [labels.md](labels.md) for an independent
description of the rank before using the omitted-input constraint.

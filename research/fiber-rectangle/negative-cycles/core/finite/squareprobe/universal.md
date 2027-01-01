# Positive finite responses give both signs of every accessible projection

**Yuta Shibahara (corcondor) × AI.** Working proof, 1 January 2027.
Shibahara's question is whether the positivity of T-join correlations can
control the equal-weight single bracket. We keep that bracket and its
weight fixed throughout the main example. The argument also works for
several tests at once. It uses Shibahara's one-row-deletion criterion a
second time, this time on the probability laws of entire signed tables.

## 1. Statement

Fix $m\ge2$, $k=m+1$, $h=2d\ge 2k$, $u=h-2k$. In the main application
$h=4m+2$. Write $\Lambda$ for the **vector** of order-$m$ internal moment
tests and $\mathscr D$ for the same vector of order-$(h+m)$ spin tests
at weight $h-m$, depth $m$, modulo products and lower depth, in
[the stipulated lift](weights.md). The following argument works for
every collection of linear tests with the two support properties of
[the spin construction](spin.md#4-the-depth-argument-and-why-auxiliary-columns-drop-out):

* a monomial of degree $h$ must involve exactly $k$ labels to survive,
* each of these labels must occur at least twice.

They hold simultaneously for the companion tests of [weights.md](weights.md).
We make no assertion that those tests are the whole motivic dual.
For polynomial identities one can take **formal coordinates**, one for
each allowed exponent pattern, without quotienting by any other relation.
All signs and probabilities in the construction may be chosen without
knowing a single bracket value.

**Theorem.** For every rational homogeneous polynomial $P$ of degree $h$
in $k$ positions there are two rational laws on signed tables and a
positive rational number $b$ such that:

1. Each law uses the standard background from [spin.md](spin.md) and just
   $n+2$ more columns, where $n$ is the least even integer at least
   $h-k$. The row sums are $-1$. All matched negative-triangle
   characters can be read at a **single common column**. The distribution
   of the remaining table after any row is deleted is identical for
   the two laws. Indeed even before the row signs are applied the mask
   rows are independent and uniform on every proper subset.
2. For every admissible odd $N$ the sign-corrected matching correlations
   $R^\pm_N$ are both strictly positive. They use the same $N$ and the
   same matching on $h$ rows.
3. Simultaneously on all the specified coordinates,
   $$
       \boxed{\mathscr D R^+_N=b\,\Lambda P,\qquad
              \mathscr D R^-_N=-b\,\Lambda P.}                    \tag{1}
   $$
   Thus the cone of positive finite responses, after applying these
   tests and allowing positive rational rescaling and addition, is the
   **whole linear image** of the degree-$h$ moments. We do not claim it
   fills a larger space on which those moments might have relations.

For example take $P=(X_1+\cdots+X_k)^h$ and the single test $G_m$.
In (1) the value $\Lambda P$ is
$$
         h!\,(-1)^{m+1}D_m\,L_m/4^{m-1},
           \qquad D_m=2^{2m+1}m^2(m-1)! .
$$
The two responses reverse this coordinate even if other tests are
recorded simultaneously. If $L_m=0$, both of these coordinates are zero.
For $P=X_1^{2m+2}X_2^2\cdots X_k^2$ the coordinate is provably nonzero
at every $m$. Equal mixing always gives a strictly positive response
with zero vector. The projection is not a positive functional on this
family in either choice of overall sign.

The two laws concern a random choice of signed graphs. They need not be
individual graphs with identical column-deletion data. The matching
statistic is a signed Walsh contrast on each graph. Its positivity holds
after averaging. No change to the magnetic field or to the unit strengths
of the couplings is used.

## 2. Exactly two invisible labels for the common reference

Use extra columns $A,B$ and $1,\ldots,n$. For row $i$ insert
$$
                (\omega_i,-\omega_i,\omega_i r_i),
   \qquad r_i\in\mathcal S_n=\{r\in\{\pm1\}^n:\ \textstyle\sum r_j=0\}.
$$
The $\omega_i$ are independent uniform signs, independent of the masks.
At column $A$ the product of the matched characters is $\prod\omega_i$.
We multiply this observable by $(-1)^d$. Let $D=X_A-X_B$,
$Y_i=X_i-X_n$ for $i<n$. Here $X$ in $r\cdot X$ refers only to the
$n$ mask columns. Split the rows into two blocks of $d$.

For any monomial $M(Y)=\prod_{\ell=1}^d Y_{i_\ell}$ put
$$
        H_M(r_1,\ldots,r_d)=
          \prod_{\ell=1}^d \frac{n-1}{n}(r_{\ell,i_\ell}-r_{\ell,n}).
$$
Under the product uniform law, each factor has mean zero and contracts
$r_\ell\cdot X$ to $Y_{i_\ell}$ in expectation. Indeed distinct
coordinates of a balanced sign vector have covariance $-1/(n-1)$,
by multiplying its row sum by one coordinate and averaging.
Use linearity to define $H_f$ for a monomial or a sum or difference of
two monomials $f$. With $\delta=2^{-d-1}$ we have $|\delta H_f|\le1$.

Choose a shared uniform sign $s=\pm1$. Given $s$, draw the two blocks
independently with the **same** density $1+s\delta H_f$ relative to the
uniform mask law. This is nonnegative of mean one. The unconditional
density of the two blocks together is
$$
                1+\delta^2 H_f(r_1,\ldots,r_d)
                             H_f(r_{d+1},\ldots,r_{2d}).          \tag{2}
$$
Summing out any one row gives density one. This property is preserved
by all convex mixtures used below. After multiplication by the
independent signs the assertion about row deletion follows too.

As in [spin.md, §3](spin.md), average the row signs first. The block
expectation at fixed positions and $s$ is
$$
  \Phi_s(X)=\mathbb E_r\left[(1+s\delta H_f)
       \prod_{\ell=1}^d\sinh\big(\varepsilon(D+r_\ell\cdot X)\big)\right],
                    \qquad\varepsilon=1/N ,
$$
with uniform masks in this display. The sign-corrected expectation
is $\mathbb E[e^{B_0}(\Phi_+^2+\Phi_-^2)/2]$, where $B_0$ is independent
of the row signs and masks. At equal mask positions and $D\ne0$,
$\Phi_s=\sinh^d(\varepsilon D)\ne0$. Positivity persists on an open set
of positive probability. The finite-$N$ response is therefore positive.
This also holds for the uniform law, denoted by $R^0_N$.

In degree $d$ the block gives $D^d+s\delta f(Y)$. Thus in degree $h$
we get $D^{2d}+\delta^2 f(Y)^2$ after averaging $s$. Higher degrees
are invisible to the test by the same depth estimate as in
[spin.md, §4](spin.md). Since $D^{2d}$ uses only two labels and $k>2$,
$$
        \mathscr D R^0_N=0,\qquad
        \mathscr D R_N(f)=\delta^2\Lambda(f(Y)^2).                \tag{3}
$$
This is the reason for the two reference columns. Without the sign
shared by the two blocks a mixed term may not cancel.

## 3. An explicit construction of both signs using only squares

Every $Y_i^{2d}$ is invisible, by the same two-label observation.
We show that for every degree-$2d$ monomial $Q$ in the differences,
both $\Lambda Q$ and $-\Lambda Q$ are nonnegative rational combinations
of the vectors $\Lambda(f^2)$ from (3).

First treat the negative of a monomial square by induction on the number
of distinct variables in the monomial. One variable is immediate because
the vector is zero. Select two variables with positive exponents. Write
the monomial as $M_j=Z Y_a^jY_b^{s-j}$ with $0<j<s$, where $Z$ uses
neither selected variable. Along $0\le i\le s$ we have the exact identity
$$
 M_{i+1}^2-2M_i^2+M_{i-1}^2=(M_{i+1}-M_{i-1})^2\quad(0<i<s).
$$
Solving this second-difference equation gives
$$
 -M_j^2=-\frac{s-j}{s}M_0^2-\frac{j}{s}M_s^2+
  \sum_{i=1}^{s-1}\frac{\min(i,j)(s-\max(i,j))}{s}
                                  (M_{i+1}-M_{i-1})^2 .         \tag{4}
$$
For example the displayed kernel has zero boundary and negative second
difference equal to a unit mass at $i=j$. The boundary terms now use fewer
variables, proving the induction after applying $\Lambda$.

Factor $Q=UV$ in any way into degree-$d$ monomials. Then
$$
            \pm 2UV=(U\pm V)^2-U^2-V^2 .
$$
Use (4) for the two negative squares. This proves the claim for $Q$ and
by taking each coefficient with its own sign for any rational homogeneous
form in the differences. There is no closure or limiting cone in this
argument.

## 4. Recovering all uncentered linear probes from differences

The last point is essential. A difference of two labels need not act
like a single label on the cut. We give an explicit right inverse using
at most $k+u=h-k$ labels. Work over $\mathbb Q$ and write
$$
   \Lambda\left(\sum_{i=1}^k c_i X_i\right)^h
              =\left(\prod_{i=1}^k c_i^2\right) B(c).
$$
The vector polynomial $B$ has degree $u$, by the no-singleton property.
Fix positive rational $c_1,\ldots,c_{k-1}$ and put $S=\sum_{i<k}c_i$.
Introduce $u$ extra parameters $y_1,\ldots,y_u$ with $y_i^2=0$, and
write $s=\sum y_i$. Consider
$$
                Z=\sum_{i<k}c_i(X_i-X_k)
                       +\sum_{j=1}^u y_j(X_{k+j}-X_k).
$$
Terms using $X_{k+j}$ are zero after projection: higher powers have
$y_j^2=0$, and the singleton cannot survive. Consequently in this
finite polynomial ring
$$
   \frac{\Lambda Z^h}{\prod_{i<k}c_i^2(S+s)^2}
                    =B(c_1,\ldots,c_{k-1},-S-s).                \tag{5}
$$
The denominator is a unit. The coefficient of $y_1\cdots y_j$ on the
right is $(-1)^j$ times the $j$-th derivative in the last argument at
$-S$ (also for $j=0$). Recover $B$ at any last argument by Taylor's
formula, which stops at $u$. All operations on the left are rational
linear combinations of degree-$h$ forms in differences. For the other
arguments, interpolation at the positive integers $1,\ldots,u+1$ suffices.
Thus the whole vector polynomial on the first display of this section,
and by the multinomial theorem every monomial test it contains, is in
the image of differences. No auxiliary label is silently discarded when
it occurs twice. This calculation explains the column bound. We make
no minimality claim for it.

## 5. Matching the positive prefactors and an exact finite consequence

Apply §4 and then §3 to the target and its negative. For each sign write
the result as a sum of nonnegative rational multiples of $\Lambda(f^2)$.
Take the same rational $T>0$ larger than both sums of multipliers.
Use the multipliers divided by $T$ as probabilities for the laws of §2,
and fill the remainder with the uniform law. Formula (3) proves (1)
with $b=\delta^2/T$. All laws are finite, and the common background can
be any one of the two standard parity tables with the specified padding.
The full-support argument uses $N>n+2$, satisfied here. This proves the
theorem. $\square$

In fact for each term the exact response from (2) equals
$$
 R_N(f)=R_N^0+\delta^2\,\mathbb E\left[e^{B_0}
 \left(\mathbb E_r H_f\prod_{\ell=1}^d
                 \sinh(\varepsilon(D+r_\ell\cdot X))\right)^2\right].
$$
Both sign choices satisfy $R_N^\pm\ge R_N^0>0$ for **every** admissible
finite size. The inequality is strict for a mixture containing a nonzero
$f$. To see this, at fixed $\varepsilon>0$ scale the positions near the
origin. The first homogeneous term inside the square is
$\varepsilon^d f(Y)$ and does not vanish identically. A nonzero target
forces such a term in both mixtures. This proves failure of sign
preservation even for nonnegative increments from a common reference.

This simultaneous sign reversal addresses the transfer of positivity.
It is not a new integer zero. A mechanism particular to the repeated
Lie recursion could still control the equal mark. The result rules out
an inference from the displayed finite inequalities, the common
deletion laws and support alone.

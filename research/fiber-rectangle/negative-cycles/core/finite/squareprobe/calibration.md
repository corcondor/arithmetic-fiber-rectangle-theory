# A nonzero reference in the same positive response as the unknown integer

**Yuta Shibahara (corcondor) × AI.** Unrefereed working proof, 1 January 2027.
Shibahara suggested studying $L_3=1728$ via the elliptic invariant, and
investigating the transfer from a positive measure to the single bracket.
This note puts the two questions into one experiment. No determination
of higher integers by a CM isomorphism class is assumed.

## 1. Low and high orders of a single response

Fix $m\ge3$ and $h=4m+2$. In the notation of [weights.md](weights.md)
take **all** tests $F_{j,a_j}$, where
$$
        2\le j\le m,\qquad a_j=2m+1-2j,\qquad
        B_j=2a_j+3=h-4j+3 .
$$
Thus the final odd generator at the top is $\sigma_5$ and the bottom
one is $\sigma_{4m-3}$. Write $L_{j,B_j}$ for the corresponding equal
integer in the convention of [the seed paper](../tenth/seed.md),
and $\mathscr D_j$ for the test on order $N^{-(h+j)}$ and weight $h-j$,
modulo products and lower depth in the specified lift.

There exist two rational laws $R_N^\pm$ on the standard signed tables
with just $2m+2$ additional columns. The matching at a single reference
column and all proper row marginals are the same. Both responses are
positive at every admissible size. For a single positive rational $b$
independent of $j$ and of the sign,
$$
     \mathscr D_j R^\pm
       =\pm b\, h!\,8m\,(-1)^{j+1}j!\,L_{j,B_j}.                 \tag{1}
$$
Here $R^\pm$ includes the sign $(-1)^{h/2}$ of the balanced spins. In
particular, either response gives the exact identity
$$
  \boxed{\displaystyle
     \frac{\mathscr D_m R^\pm}{\mathscr D_2 R^\pm}
      =\frac{(-1)^{m+1}m! L_m}{8(4^{2m-2}-6m+5)} .}             \tag{2}
$$
The denominator on the left is **always nonzero**. This is a ratio of
linear measurements on two lifted asymptotic coefficients. It is not
the ratio of two physical gaps or a limit of the unprocessed numbers.

**Proof.** Apply [the simultaneous construction](simultaneous.md) with
the bound of [hooks.md, §3](hooks.md), choosing
$P_{j+1}=(X_1+\cdots+X_{j+1})^h$ at every depth. The largest admissible
mask bound is $2m$, and there are two additional reference columns. This
choice does not need the desired integers as input. In (3) of
[weights.md](weights.md), $2j+a_j-1=2m$, so
$$
    2^{2j}(2j+a_j-1)j!/4^{j-1}=8m\,j!.
$$
This proves (1). At depth two the seed formula
$L_{2,B}=-4\cdot 2^{B-1}+6B-2$ gives
$L_{2,4m-3}=-4(4^{2m-2}-6m+5)<0$. Substitute in (1). The same proof
shows that the order $h+3$ test has the positive high-to-low ratio
$-3 L_{3,4m-9}/L_{2,4m-3}$ for every $m\ge3$, using the strict positivity
in [the seed theorem](../tenth/seed.md). A nonzero denominator cannot
by itself exclude a zero in the top numerator.

## 2. A concrete 14-row certificate

Take $m=3$, $h=14$. Six mask columns are enough. Use
$Y_i=X_i-X_6$, $1\le i\le5$, and the two reference columns of
[universal.md, §2](universal.md). The explicit distributions in
[design14.txt](design14.txt) need **nine binomial squares per sign**
and an unperturbed term. A line $w\mid a\mid t\mid b'$ means to use
$f=Y^a+tY^{b'}$ with probability $w/T$. Here
$$
   T=\frac{27953861706187}{119250},\qquad
   \delta=2^{-8},\qquad b=\frac{\delta^2}{T}
                         =\frac{59625}{915992140388335616}.
$$
Use the uniform law for the remaining probability. Use the increasing
order of the indices in each monomial to assign mask rows. The matching
can be $(1,2),(3,4),\ldots,(13,14)$ at column $A$.

The lower test has $j=2$, weight 12, and seed $\sigma_9$.
The upper test has $j=3$, weight 11, and seed $\sigma_5$. The results are
$$
 \begin{array}{c|rr}
       &\mathscr D_2/(b\,14!) &\mathscr D_3/(b\,14!)\\\hline
 R^+ & 46656& 248832\\
 R^- &-46656&-248832
 \end{array}
 \qquad \frac{\mathscr D_3 R^\pm}{\mathscr D_2 R^\pm}=\frac{16}{3}.
$$
Consequently (2) recovers $L_3=324\cdot16/3=1728$. The identification
with $j(i)$ uses the specific quadratic normalization in
[the CM proof](../tenth/bridge.md). The identity here supplies a separate
way to extract that integer using signed tables and two depths.

## 3. Construction and two independent checks

[design14.py](design14.py) uses the 19 formal symmetric coefficient
coordinates on three and four labels. The condition (1) of
[hooks.md](hooks.md) gives ten independent equations. All rows and
reductions here use rational arithmetic. Relative to these equations,
the possible difference observations on three, four, five and six labels
have ranks $2,6,9,9$. To see why exhaustive enumeration is sufficient,
differences from the last position generate the polynomial ring on
differences. By exchangeability it suffices to use one exponent sequence
for each unordered list of exponents on the other positions. In each
monomial expansion, the coefficients in the polynomial on charges differ
from moment values by their multinomial factors, which must be divided
out. The target is evaluation at equal marks on **each** of the two
supports, so it has the orbit cardinalities as coefficients. Neither
integer $L_{2,9}$ nor $L_3$ is used to set the distribution.

The algorithm produces 40 squares on each side, then deletes linear
dependencies until nine remain. In general, for any dependence among
positive-weight columns, orient its coefficients so some are positive.
Subtract the largest nonnegative multiple of this relation leaving all
weights nonnegative. This removes at least one square without changing
the result. Over the rationals this uses exact division, so the number
of squares never needs to exceed the dimension of the tested image.
We do not claim minimality of nine for this target.

[recover14.py](recover14.py) reads those eighteen lines without importing
the construction, any linear constraint or any Lie-symbol recurrence.
For $Y^\alpha$ use the mixed difference of total order 14 in the
coefficients of $\sum y_iY_i$. Starting points $1+16i$ keep all positive
marks distinct. The last charge is minus their sum. Evaluate each active
subset of size $j+1$ by actual cyclic deletion on both ordered quadratic
grids. If the whole active set is of size $j+1$ the denominator would
vanish. To avoid this, include a positive spectator when necessary, as
specified in the program. The mixed difference annihilates all terms
involving an unselected variable by total degree. For the normalized
transform $\Lambda(c\cdot X)^{14}/14!$ the mixed difference gives exactly
$\Lambda Y^\alpha$. The [6,863 distinct grids](recover14.txt) give the values in (1).
No term in the grid interpolation is an equal-mark grid. This verification
concerns the prescribed projection and rational laws, not direct
diagonalization of the $N+14$ spin system.

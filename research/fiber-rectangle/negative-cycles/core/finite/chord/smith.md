# Which primes identify adjacent cut orders? An all-depth Smith theorem

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Unrefereed. Shibahara proposed preserving ordered observations,
testing what an integral rectangle loses and tracking its arithmetic
at individual primes. AI developed the collapsed-row proof, the
translation criterion and the verification. The questions come
from [the rectangle and period paper](../rectangleperiods/README.md).
The $R$ in §4 is exactly the ratio from
[the sharp inequality](../rectangleperiods/elliptic/Sharp.pdf).

## 1. Result

Fix distinct odd integers $a,b\ge3$ and $r=n+1\ge2$. Set
$d=a-1,e=b-1,w=na+b$. For every convergent ordinary motivic MZV of
weight $w$ and depth $r$, take its vector of $r$ successive odd
cuts, in **order of removal**, using the normalization of
[the precision law](valuation.md). Keep only the following $r$
coordinates, indexed by $0\le j\le n$:
$$
                         a^j\,b\,a^{n-j}.
$$
The superscripts here mean repetition. Each such vector is integral.
Let $\Lambda$ be their $\mathbb Z$-span. Other slots are simply not
queried, including other partitions of the same weight. This
distinction ceases to matter for $(3,5)$.

Put $d_0=\min(d,e),e_0=\max(d,e)$. Define the squarefree integer
$$
 g=\prod_{\substack{p\ {\rm prime}\\
       (d_0,e_0)=(p^u-p^s,p^v-p^s)\\
       \text{for some integers }0\le s<u<v}}p .                 \tag{1}
$$
Equivalently, for each prime dividing $e_0-d_0$, take
$s=\nu_p(d_0)$ and test whether both $d_0+p^s$ and $e_0+p^s$ are
powers of $p$. The empty product is 1.

**Theorem.** For all these parameters
$$
 \boxed{\Lambda=
       \{v\in\mathbb Z^r:v_0\equiv v_1\equiv\cdots\equiv v_n\bmod g\}.}
                                                                    \tag{2}
$$
The Smith factors are $1,g,\ldots,g$ with $n$ copies of $g$.
Already one row sum for each **last index** suffices, using shuffle
regularization to form the sums (§3). In particular the image of
$\Delta^n v_0$, the single bracket, is **exactly** $g\mathbb Z$.
More generally the values of $\sum_j b_j v_j$ for integral $b_j$
generate the ideal
$$
             \big(\sum_j b_j,\,g b_0,\ldots,g b_n\big).
$$
Thus no new common prime or higher power occurs on increasing the
depth. These are claims about all integral choices of observable,
not nonvanishing at one prescribed diagonal.

For $a=3$ the classification simplifies to
$$
        g=\begin{cases}
        2& b=2^k-1,\quad k\ge3,\\
        3& b=3^k,\quad k\ge2,\\
        1& \text{otherwise}.
        \end{cases}                                             \tag{3}
$$
Indeed $p^u-p^s=2$ has only the solutions $4-2$ and $3-1$.
The two families are disjoint modulo 8. Examples are given in
[the exact output](smith.txt). The especially short family
$(3,5)$ even admits an inverse with just $2r-1$ MZVs in
[§4 of the precision law](valuation.md).

## 2. The polynomial calculation for the upper containment

Use exponents $s_i-1$ of an MZV in decreasing-index convention.
Let $T_k$ on a polynomial $F$ of $l$ slots be the following
operator making a polynomial of $l+1$ slots, for positive even $k$:
$$
 T_k F=\sum_{i=1}^{l}(x_i-x_{i+1})^k(F_{\hat i}-F_{\widehat{i+1}})
               + x_{l+1}^k F_{\widehat{l+1}} .                 \tag{4}
$$
Omission is in the new list. In particular $T_k1=x_1^k$ from
the empty list. This is the integral transpose of removal of
one cut of weight $k+1$. For adjacent exponents $u,v$, (4)
merges them to $u+v-k$ with factor
$(-1)^u\binom ku-(-1)^v\binom kv$ and no term at negative exponent.
The other possibility is the last exponent $k$, deleted with
coefficient 1. This is exactly the two-boundary calculation
[(3) of the chord theorem](theorem.md) at the unit-tangent path
from 0 to 1, after normalization by the odd zetas. It also works
at any shuffle-regularized word ending in a nonzero letter,
since all cut weights here are at least three.

Consequently the polynomial in column $j$ is
$$
              Q_j=T_d^j T_e T_d^{n-j} 1 .
$$
Its coefficient at $x_1^{s_1-1}\cdots x_r^{s_r-1}$ is the desired
entry for that MZV. Write
$$
 H(x,y)=([T_d,T_e]1)(x,y)=
 (x-y)^d(y^e-x^e)-(x-y)^e(y^d-x^d)+y^dx^e-y^ex^d.              \tag{5}
$$
The content of $H$ is exactly $g$, as proved in §4. This gives the
upper containment in (2) because $[T_d,T_e]$ is zero modulo this
content on **every** input.

For detail, in $[T_d,T_e]F$, terms on disjoint pairs, including
an independent terminal deletion, cancel. On a triple
$x=x_i,y=x_{i+1},z=x_{i+2}$, the coefficient of keeping just $z$
from this triple is
$$
 (x-y)^d\big((y-z)^e-(x-z)^e\big)
            +(y-z)^d(x-z)^e -(d\leftrightarrow e)
      =H(x-z,y-z).
$$
The coefficient of keeping $x$ is its negative and that of keeping
$y$ is zero. For the final two slots the coefficient of discarding
both is $H(x,y)$ by the same expansion including the terminal terms.
This proves the assertion, with no division. In particular the
same divisibility holds for the full integer coefficient polynomial
of the nested bracket $\sum_j(-1)^{n-j}\binom nj Q_j$.

## 3. A two-variable certificate for the reverse containment

Specialize $x_1=\cdots=x_n=x,\ x_{n+1}=y$. Write $q_j$ for the
result. Each row of the coefficient matrix of the $q_j$ really is
an integral combination of the allowed observations. For a fixed
exponent of $y$, sum all MZVs with that last index and the indicated
weight and depth. Include shuffle-regularized indices beginning with
ones. To remove an initial run of $k>0$ ones shuffle the word of
$k$ consecutive ones against the remaining convergent word, whose
first symbol is zero. The product is zero under shuffle regularization.
The term with all $k$ ones first occurs just once, so induction on
$k$ suffices **over the integers**. There is a zero symbol since
$w>r$.

On this specialization, (4) becomes a one-step recurrence
$$
 (T_k F)(x,\ldots,x,y)=(x-y)^k F(x,\ldots,x,y)
                   +\big(y^k-(x-y)^k\big)F(x,\ldots,x).
$$
At equal arguments all the columns at their respective weights are
the same power of $x$. Thus $q_j(x,x)=x^{nd+e}$, and for $0\le j<n$
$$
 \boxed{q_{j+1}-q_j=(x-y)^{jd}x^{(n-1-j)d}H(x,y).}              \tag{6}
$$
For example one can apply the displayed recurrence twice to a
common suffix. Its value at the mixed arguments cancels and its
value at equal arguments factors out. Each outer $T_d$ then
multiplies the difference by $(x-y)^d$.

Pass to the columns $q_0,(q_1-q_0)/g,\ldots,(q_n-q_{n-1})/g$.
Put $x=1,y=t$. They are independent modulo **every** prime:
the first has value 1 at $t=1$, the differences vanish there,
and the latter are the distinct powers $(1-t)^{jd}$ times
the same nonzero polynomial $H(1,t)/g$. Nonzero reduction
follows from primitivity and homogeneity. The row span of this
integer matrix is all of $\mathbb Z^r$ by Smith reduction.
Undoing the column transformation proves (2).

In fact there is a direct Bézout algorithm with **one variable**.
Take the difference columns first and write $h(t)=H(1,t)/g$.
Choose a polynomial coefficient functional $l$ with $l(h)=1$
by extended gcd. To extract a particular combination of the
differences, one may invert the integer matrix of the translates
$h(t)(1-t)^{jd}$ using Smith reduction. Alternatively expand in
$z=1-t$: multiplication by $h(1-z)$ is convolution by a primitive
coefficient list. Compute a left inverse of this finite convolution
over $\mathbb Z$ by the same maximal-minor criterion. The common
coordinate is evaluation at $t=1$.

Two corollaries of (6) are useful:
$$
 \sum_{j=0}^n(-1)^{n-j}\binom nj q_j =
       H(x,y)\big((x-y)^d-x^d\big)^{n-1}.                      \tag{7}
$$
The right side has content exactly $g$ by Gauss's lemma. And the
matrix taking *all* the weight-$w$ depth-$r$ MZVs to the slots,
reduced modulo $p^t$, has image of size
$p^{tr-n\min(t,\nu_p(g))}$. Thus rank 1 modulo an exceptional
prime means exactly a **one-digit** loss per difference, even at
arbitrarily high precision. Over a ring of prime power order
the statement is about image size, without using a field rank.

## 4. Translation symmetry of the ratio and exact content

Exchange $d,e$ if necessary, so $d<e$. As $d,e$ are even, setting
$x=-z,y=1$ in (5) shows that its vanishing modulo $p$ is equivalent
to
$$
          R(z+1)=R(z),\qquad R(z)=\frac{z^e-1}{z^d-1}
                             \quad\text{in }\mathbb F_p(z).     \tag{8}
$$
In particular this identity concerns **rational functions**, not
their values at the $p$ points of the finite field. The link with
the ratio from the elliptic comparison is exact.

Translation identifies the orders of $R-1$ at 0 and at 1.
Since $R-1=z^d(z^{e-d}-1)/(z^d-1)$ this gives
$$
                     d=p^{\nu_p(e-d)}-p^{\nu_p(d)} .
$$
Write $s=\nu_p(d)$ and $u=\nu_p(e-d)>s$. Both exponents are
multiples of $p^s$. Take out the common Frobenius power in (8)
and multiply numerator and denominator by $z$. The denominator
is now $z^{p^{u-s}}-z$, invariant under translation. Thus the
numerator $z^{e/p^s+1}-z$ is invariant as well. Precisely the
powers of $p$ satisfy $(z+1)^l=z^l+1$ for positive integral $l$:
write $l=p^h c$ with $p\nmid c$, and the first nonconstant
coefficient is $c$ at degree $p^h$. Hence $e=p^v-p^s$ with
$v>u$. Conversely these forms make both polynomials invariant.
This proves the prime list (1).

For the exact valuation take $k=p^{u-1}\le d$. Up to sign, the
coefficient of $z^k$ of (5) at $(-z,1)$ is
$\binom ek-\binom dk$. In the Vandermonde expansion, the term
$\binom{e-d}{k}$ has valuation 1 while the terms with
$1\le i<k$ in $\binom{e-d}{i}\binom d{k-i}$ have valuation
at least 2. In fact for $1\le i\le k$,
$\nu_p\binom{e-d}{i}=u-\nu_p(i)$ by cancelling the factors
$(e-d-j)/j$ for $0<j<i$. The coefficient at $k=d$ is covered
too, since the degree-$d$ term times $(1+z)^e-1$ has no constant
factor. Thus no exceptional prime occurs twice in the content.

## 5. What this does and does not resolve

A translation symmetry of the ratio is exactly the obstruction
to integral separation at one prime. The theorem gives the full
lattice at every depth and every odd pair, without a bound on
the degrees. For the original pair $g=1$. In particular, the
factor 5 seen on the all-odd choices in
[the binary calculation](valuation.md) is absent from the full
lattice. For $a=3,b=7$ one loses a factor 2 in every difference.
For $(3,9)$ the factor is 3. The **first pair for 41**, minimizing both ordered
weights with $a<b$, is
$
              (a,b)=(41,1681),\qquad g=41.
$
Indeed the smallest two exponents in (1) at this prime are
$41-1$ and $41^2-1$. The other primes dividing $1680-40=1640$
are 2 and 5 and neither passes the power test. This obstruction
already persists at every depth. It is distinct from the rank
drop for a fixed weight step at $(a,m)=(9,3)$ and from the trace
$41/8$ in the earlier norm calculation. Neither number alone
implies a common explanation.

All the choices of observable remain distinct from the prescribed
equal-weight graph coefficient. Even an exactly primitive polynomial
can vanish on a given curve or have a particular Taylor coefficient
zero. Neither (6) nor (7) proves $L_r\ne0$ at arbitrary $r$.

[Independent cut enumeration and exact reduction](smith.py) ·
[output](smith.txt).
